"""Cross-genome gene/protein catalog for Genomepipe Phase 3.5.

Parses standard GFF3 attributes (locus_tag, gene, product) -- the same
attribute keys both Prokka and Bakta emit -- so one catalog builder
covers any annotation tool without per-tool special-casing.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote

from .output_summary import AnnotationSummaryRow


@dataclass(frozen=True)
class GeneCatalogEntry:
    genome_id: str
    contig: str
    feature_type: str
    start: int
    end: int
    strand: str
    locus_tag: str
    gene: str
    product: str


def _parse_attributes(raw: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for pair in raw.split(";"):
        if "=" not in pair:
            continue
        key, _, value = pair.partition("=")
        attributes[key.strip()] = unquote(value.strip())
    return attributes


def parse_gff_genes(
    genome_id: str,
    gff_path: Path | None,
    feature_types: tuple[str, ...] = ("CDS",),
) -> tuple[GeneCatalogEntry, ...]:
    if gff_path is None or not gff_path.is_file():
        return ()

    entries: list[GeneCatalogEntry] = []
    with gff_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            contig, _source, feature_type, start, end, _score, strand, _frame, raw_attrs = fields
            if feature_type not in feature_types:
                continue
            attrs = _parse_attributes(raw_attrs)
            entries.append(
                GeneCatalogEntry(
                    genome_id=genome_id,
                    contig=contig,
                    feature_type=feature_type,
                    start=int(start),
                    end=int(end),
                    strand=strand,
                    locus_tag=attrs.get("locus_tag", attrs.get("ID", "")),
                    gene=attrs.get("gene", ""),
                    product=attrs.get("product", ""),
                )
            )
    return tuple(entries)


def build_gene_catalog(
    rows: tuple[AnnotationSummaryRow, ...],
    feature_types: tuple[str, ...] = ("CDS",),
) -> tuple[GeneCatalogEntry, ...]:
    catalog: list[GeneCatalogEntry] = []
    for row in rows:
        catalog.extend(parse_gff_genes(row.genome_id, row.gff_path, feature_types))
    return tuple(catalog)


def write_gene_catalog(entries: tuple[GeneCatalogEntry, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "contig", "feature_type", "start", "end", "strand", "locus_tag", "gene", "product"]
    lines = ["\t".join(header)]
    for entry in entries:
        lines.append(
            "\t".join(
                [
                    entry.genome_id,
                    entry.contig,
                    entry.feature_type,
                    str(entry.start),
                    str(entry.end),
                    entry.strand,
                    entry.locus_tag,
                    entry.gene,
                    entry.product,
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
