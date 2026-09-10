"""Functional annotation integration (COG/GO/KEGG) for Genomepipe Phase 3.6.

Reads the Dbxref cross-references annotation tools already embed in GFF3
attributes -- Bakta writes "Dbxref", Prokka writes "db_xref" -- rather than
invoking a separate functional-annotation tool or database. Coverage is
therefore tool-dependent: Bakta typically carries COG/GO/KEGG, Prokka
typically carries only COG.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .gff_features import iter_gff_features
from .output_summary import AnnotationSummaryRow

DBXREF_ATTRIBUTE_KEYS = ("dbxref", "db_xref", "db_xrefs")


@dataclass(frozen=True)
class FunctionalAnnotationEntry:
    genome_id: str
    locus_tag: str
    gene: str
    product: str
    cog: tuple[str, ...]
    go: tuple[str, ...]
    kegg: tuple[str, ...]


def _group_dbxref(attrs: dict[str, str]) -> dict[str, list[str]]:
    raw = ""
    for key, value in attrs.items():
        if key.lower() in DBXREF_ATTRIBUTE_KEYS:
            raw = value
            break

    grouped: dict[str, list[str]] = {}
    if not raw:
        return grouped
    for item in raw.split(","):
        if ":" not in item:
            continue
        source, _, ref_id = item.partition(":")
        grouped.setdefault(source.strip().upper(), []).append(ref_id.strip())
    return grouped


def parse_gff_functional_annotations(
    genome_id: str,
    gff_path: Path | None,
    feature_types: tuple[str, ...] = ("CDS",),
) -> tuple[FunctionalAnnotationEntry, ...]:
    entries: list[FunctionalAnnotationEntry] = []
    for _contig, _feature_type, _start, _end, _strand, attrs in iter_gff_features(gff_path, feature_types):
        grouped = _group_dbxref(attrs)
        entries.append(
            FunctionalAnnotationEntry(
                genome_id=genome_id,
                locus_tag=attrs.get("locus_tag", attrs.get("ID", "")),
                gene=attrs.get("gene", ""),
                product=attrs.get("product", ""),
                cog=tuple(grouped.get("COG", ())),
                go=tuple(grouped.get("GO", ())),
                kegg=tuple(grouped.get("KEGG", ())),
            )
        )
    return tuple(entries)


def build_functional_annotations(
    rows: tuple[AnnotationSummaryRow, ...],
    feature_types: tuple[str, ...] = ("CDS",),
) -> tuple[FunctionalAnnotationEntry, ...]:
    entries: list[FunctionalAnnotationEntry] = []
    for row in rows:
        entries.extend(parse_gff_functional_annotations(row.genome_id, row.gff_path, feature_types))
    return tuple(entries)


def write_functional_annotations(entries: tuple[FunctionalAnnotationEntry, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "locus_tag", "gene", "product", "cog", "go", "kegg"]
    lines = ["\t".join(header)]
    for entry in entries:
        lines.append(
            "\t".join(
                [
                    entry.genome_id,
                    entry.locus_tag,
                    entry.gene,
                    entry.product,
                    ",".join(entry.cog),
                    ",".join(entry.go),
                    ",".join(entry.kegg),
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
