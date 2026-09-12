"""Parsing VFDB (via abricate) output into a cross-genome virulence
factor genotype matrix, for Genomepipe Phase 5.2/5.3/5.6.

VFDB's PRODUCT field follows a fixed schema across every organism in
the database: "(gene) description [VF name (VFxxxx) - VF class
(VFCxxxx)] [source strain]" -- this is VFDB's own standard annotation
format, not anything specific to one organism, so parsing it generically
here applies to any genome screened against vfdb.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path


def to_float(value: str | None) -> float:
    try:
        return float(value) if value else 0.0
    except ValueError:
        return 0.0


@dataclass(frozen=True)
class VirulenceHit:
    genome_id: str
    gene_symbol: str
    product: str
    virulence_factor: str
    virulence_factor_id: str
    virulence_class: str
    virulence_class_id: str
    database: str
    percent_coverage: float
    percent_identity: float
    contig: str = ""


_BRACKET_RE = re.compile(r"\[([^\[\]]+)\]")
_VF_PART_RE = re.compile(r"^(.*?)\s*\((VFC?\d+)\)\s*$")


def _parse_vf_annotation(product: str) -> tuple[str, str, str, str]:
    match = _BRACKET_RE.search(product)
    if not match or " - " not in match.group(1):
        return "", "", "", ""

    factor_part, _, class_part = match.group(1).partition(" - ")

    factor_match = _VF_PART_RE.match(factor_part.strip())
    factor_name, factor_id = (
        (factor_match.group(1), factor_match.group(2)) if factor_match else (factor_part.strip(), "")
    )

    class_match = _VF_PART_RE.match(class_part.strip())
    class_name, class_id = (
        (class_match.group(1), class_match.group(2)) if class_match else (class_part.strip(), "")
    )

    return factor_name, factor_id, class_name, class_id


def parse_vfdb_tsv(genome_id: str, tsv_path: Path | None, database_label: str = "vfdb") -> tuple[VirulenceHit, ...]:
    if tsv_path is None or not tsv_path.is_file():
        return ()

    hits: list[VirulenceHit] = []
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            product = row.get("PRODUCT", "")
            factor_name, factor_id, class_name, class_id = _parse_vf_annotation(product)
            hits.append(
                VirulenceHit(
                    genome_id=genome_id,
                    gene_symbol=row.get("GENE", ""),
                    product=product,
                    virulence_factor=factor_name,
                    virulence_factor_id=factor_id,
                    virulence_class=class_name,
                    virulence_class_id=class_id,
                    database=database_label,
                    percent_coverage=to_float(row.get("%COVERAGE")),
                    percent_identity=to_float(row.get("%IDENTITY")),
                    contig=row.get("SEQUENCE", ""),
                )
            )
    return tuple(hits)


def build_virulence_gene_matrix(hits: tuple[VirulenceHit, ...]) -> dict[str, dict[str, bool]]:
    matrix: dict[str, dict[str, bool]] = {}
    for hit in hits:
        gene = hit.gene_symbol or hit.virulence_factor
        matrix.setdefault(hit.genome_id, {})[gene] = True
    return matrix


def write_virulence_hits(hits: tuple[VirulenceHit, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "genome_id", "gene_symbol", "product", "virulence_factor", "virulence_factor_id",
        "virulence_class", "virulence_class_id", "database", "percent_coverage", "percent_identity",
    ]
    lines = ["\t".join(header)]
    for hit in hits:
        lines.append(
            "\t".join(
                [
                    hit.genome_id, hit.gene_symbol, hit.product, hit.virulence_factor,
                    hit.virulence_factor_id, hit.virulence_class, hit.virulence_class_id,
                    hit.database, str(hit.percent_coverage), str(hit.percent_identity),
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_virulence_gene_matrix(
    matrix: dict[str, dict[str, bool]],
    genome_ids: tuple[str, ...],
    output: Path,
) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    genes = sorted({gene for row in matrix.values() for gene in row})
    header = ["genome_id", *genes]
    lines = ["\t".join(header)]
    for genome_id in genome_ids:
        row = matrix.get(genome_id, {})
        lines.append("\t".join([genome_id, *("1" if gene in row else "0" for gene in genes)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class VirulenceGenomeSummary:
    genome_id: str
    total_genes: int
    virulence_classes: tuple[str, ...]


def build_virulence_report(
    hits: tuple[VirulenceHit, ...], genome_ids: tuple[str, ...]
) -> tuple[VirulenceGenomeSummary, ...]:
    by_genome: dict[str, list[VirulenceHit]] = {genome_id: [] for genome_id in genome_ids}
    for hit in hits:
        by_genome.setdefault(hit.genome_id, []).append(hit)

    summaries = []
    for genome_id in genome_ids:
        genome_hits = by_genome.get(genome_id, [])
        classes = tuple(sorted({hit.virulence_class for hit in genome_hits if hit.virulence_class}))
        summaries.append(VirulenceGenomeSummary(genome_id, len(genome_hits), classes))
    return tuple(summaries)


def write_virulence_report(summaries: tuple[VirulenceGenomeSummary, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "total_virulence_genes", "virulence_classes"]
    lines = ["\t".join(header)]
    for summary in summaries:
        lines.append(
            "\t".join([summary.genome_id, str(summary.total_genes), ",".join(summary.virulence_classes)])
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
