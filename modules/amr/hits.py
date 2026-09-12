"""Parsing AMRFinderPlus output and cross-genome AMR genotype matrix
for Genomepipe Phase 4.2/4.4.

Reads AMRFinderPlus's own TSV column names (via DictReader) rather than
fixed column positions, so minor column-order/version differences in the
tool don't break parsing.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class AMRHit:
    genome_id: str
    gene_symbol: str
    sequence_name: str
    element_type: str
    element_subtype: str
    drug_class: str
    subclass: str
    method: str
    percent_coverage: float
    percent_identity: float
    contig: str = ""


def to_float(value: str | None) -> float:
    try:
        return float(value) if value else 0.0
    except ValueError:
        return 0.0


def _first(row: dict[str, str], *names: str) -> str:
    for name in names:
        value = row.get(name)
        if value:
            return value
    return ""


def parse_amrfinder_tsv(genome_id: str, tsv_path: Path | None) -> tuple[AMRHit, ...]:
    """Parse an AMRFinderPlus TSV report.

    Column names have changed across AMRFinderPlus versions (e.g.
    "Gene symbol" -> "Element symbol", "% Coverage of reference sequence"
    -> "% Coverage of reference" in 4.x); each field tries the current
    name first, then falls back to older ones.
    """
    if tsv_path is None or not tsv_path.is_file():
        return ()

    hits: list[AMRHit] = []
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            hits.append(
                AMRHit(
                    genome_id=genome_id,
                    gene_symbol=_first(row, "Element symbol", "Gene symbol"),
                    sequence_name=_first(row, "Element name", "Sequence name"),
                    element_type=_first(row, "Type", "Element type"),
                    element_subtype=_first(row, "Subtype", "Element subtype"),
                    drug_class=_first(row, "Class"),
                    subclass=_first(row, "Subclass"),
                    method=_first(row, "Method"),
                    percent_coverage=to_float(
                        _first(row, "% Coverage of reference", "% Coverage of reference sequence")
                    ),
                    percent_identity=to_float(
                        _first(row, "% Identity to reference", "% Identity to reference sequence")
                    ),
                    contig=_first(row, "Contig id"),
                )
            )
    return tuple(hits)


def build_amr_genotype_matrix(hits: tuple[AMRHit, ...]) -> dict[str, dict[str, bool]]:
    matrix: dict[str, dict[str, bool]] = {}
    for hit in hits:
        gene = hit.gene_symbol or hit.sequence_name
        matrix.setdefault(hit.genome_id, {})[gene] = True
    return matrix


def write_amr_hits(hits: tuple[AMRHit, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "genome_id", "gene_symbol", "sequence_name", "element_type", "element_subtype",
        "drug_class", "subclass", "method", "percent_coverage", "percent_identity",
    ]
    lines = ["\t".join(header)]
    for hit in hits:
        lines.append(
            "\t".join(
                [
                    hit.genome_id, hit.gene_symbol, hit.sequence_name, hit.element_type,
                    hit.element_subtype, hit.drug_class, hit.subclass, hit.method,
                    str(hit.percent_coverage), str(hit.percent_identity),
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_amr_genotype_matrix(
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
class AMRGenomeSummary:
    genome_id: str
    total_genes: int
    drug_classes: tuple[str, ...]


def build_amr_report(hits: tuple[AMRHit, ...], genome_ids: tuple[str, ...]) -> tuple[AMRGenomeSummary, ...]:
    by_genome: dict[str, list[AMRHit]] = {genome_id: [] for genome_id in genome_ids}
    for hit in hits:
        by_genome.setdefault(hit.genome_id, []).append(hit)

    summaries = []
    for genome_id in genome_ids:
        genome_hits = by_genome.get(genome_id, [])
        classes = tuple(sorted({hit.drug_class for hit in genome_hits if hit.drug_class}))
        summaries.append(AMRGenomeSummary(genome_id, len(genome_hits), classes))
    return tuple(summaries)


def write_amr_report(summaries: tuple[AMRGenomeSummary, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "total_amr_genes", "drug_classes"]
    lines = ["\t".join(header)]
    for summary in summaries:
        lines.append("\t".join([summary.genome_id, str(summary.total_genes), ",".join(summary.drug_classes)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
