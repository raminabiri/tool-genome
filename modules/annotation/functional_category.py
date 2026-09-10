"""Functional category analysis for Genomepipe Phase 3.7.

Summarizes each genome's gene set by COG functional category -- a fixed,
organism-independent classification of 25 single-letter categories that
applies identically to any bacterium annotated against COG. No new
external tool or database is used: the category letters are already
present alongside COG IDs in the Dbxref field parsed in Phase 3.6
(e.g. cog=("COG0781", "K") -> "K" is the category, not a gene ID).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .functional_annotation import FunctionalAnnotationEntry

# Standard NCBI COG functional categories. Universal across bacteria --
# this is a fixed public classification scheme, not an organism-specific
# threshold or rule.
COG_CATEGORY_NAMES: dict[str, str] = {
    "J": "Translation, ribosomal structure and biogenesis",
    "A": "RNA processing and modification",
    "K": "Transcription",
    "L": "Replication, recombination and repair",
    "B": "Chromatin structure and dynamics",
    "D": "Cell cycle control, cell division, chromosome partitioning",
    "Y": "Nuclear structure",
    "V": "Defense mechanisms",
    "T": "Signal transduction mechanisms",
    "M": "Cell wall/membrane/envelope biogenesis",
    "N": "Cell motility",
    "Z": "Cytoskeleton",
    "W": "Extracellular structures",
    "U": "Intracellular trafficking, secretion, and vesicular transport",
    "O": "Posttranslational modification, protein turnover, chaperones",
    "C": "Energy production and conversion",
    "G": "Carbohydrate transport and metabolism",
    "E": "Amino acid transport and metabolism",
    "F": "Nucleotide transport and metabolism",
    "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism",
    "R": "General function prediction only",
    "S": "Function unknown",
}


@dataclass(frozen=True)
class FunctionalCategorySummary:
    genome_id: str
    total_genes: int
    genes_with_category: int
    category_counts: dict[str, int]


def _category_letters(cog_refs: tuple[str, ...]) -> tuple[str, ...]:
    # COG category letters ride alongside COG IDs in the same Dbxref
    # field (e.g. "COG0781,K"); IDs are "COG" + digits, categories are
    # single known letters.
    return tuple(ref for ref in cog_refs if ref in COG_CATEGORY_NAMES)


def summarize_functional_categories(
    genome_id: str,
    entries: tuple[FunctionalAnnotationEntry, ...],
) -> FunctionalCategorySummary:
    counts: dict[str, int] = {}
    genes_with_category = 0
    for entry in entries:
        letters = _category_letters(entry.cog)
        if letters:
            genes_with_category += 1
        for letter in letters:
            counts[letter] = counts.get(letter, 0) + 1
    return FunctionalCategorySummary(
        genome_id=genome_id,
        total_genes=len(entries),
        genes_with_category=genes_with_category,
        category_counts=counts,
    )


def build_functional_category_summaries(
    entries: tuple[FunctionalAnnotationEntry, ...],
) -> tuple[FunctionalCategorySummary, ...]:
    by_genome: dict[str, list[FunctionalAnnotationEntry]] = {}
    for entry in entries:
        by_genome.setdefault(entry.genome_id, []).append(entry)
    return tuple(
        summarize_functional_categories(genome_id, tuple(items))
        for genome_id, items in by_genome.items()
    )


def write_functional_category_summary(
    summaries: tuple[FunctionalCategorySummary, ...],
    output: Path,
) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    letters = sorted(COG_CATEGORY_NAMES)
    header = ["genome_id", "total_genes", "genes_with_category", *letters]
    lines = ["\t".join(header)]
    for summary in summaries:
        row = [
            summary.genome_id,
            str(summary.total_genes),
            str(summary.genes_with_category),
            *[str(summary.category_counts.get(letter, 0)) for letter in letters],
        ]
        lines.append("\t".join(row))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
