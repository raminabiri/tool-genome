"""Tool-agnostic summary of annotation outputs for Genomepipe Phase 3.3.

Locates each tool's own output files by generic category (gff, genbank,
protein, nucleotide) via the tool profile's output_aliases, and derives
feature counts (CDS/tRNA/rRNA/...) directly from the GFF feature-type
column, which is standardized across annotation tools.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .engine import AnnotationJobPlan
from .executor import AnnotationRunResult


def resolve_output_files(plan: AnnotationJobPlan) -> dict[str, Path | None]:
    resolved: dict[str, Path | None] = {}
    for category, extension in plan.tool.output_aliases.items():
        matches = sorted(plan.output_dir.glob(f"*.{extension}"))
        resolved[category] = matches[0] if matches else None
    return resolved


def count_gff_features(gff_path: Path | None) -> dict[str, int]:
    counts: dict[str, int] = {}
    if gff_path is None or not gff_path.is_file():
        return counts
    with gff_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            feature_type = fields[2]
            counts[feature_type] = counts.get(feature_type, 0) + 1
    return counts


def count_fasta_records(fasta_path: Path | None) -> int:
    if fasta_path is None or not fasta_path.is_file():
        return 0
    with fasta_path.open("r", encoding="utf-8") as handle:
        return sum(1 for line in handle if line.startswith(">"))


def genome_length_from_fasta(fasta_path: Path | None) -> int | None:
    """Total sequence length (bp) across all records, or None if unavailable."""
    if fasta_path is None or not fasta_path.is_file():
        return None
    total = 0
    with fasta_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            total += len(line.strip())
    return total


@dataclass(frozen=True)
class AnnotationSummaryRow:
    genome_id: str
    tool: str
    executed: bool
    returncode: int | None
    valid: bool | None
    feature_counts: dict[str, int]
    protein_count: int
    gff_path: Path | None
    genbank_path: Path | None
    protein_path: Path | None
    nucleotide_path: Path | None


def build_summary_row(plan: AnnotationJobPlan, run_result: AnnotationRunResult) -> AnnotationSummaryRow:
    resolved = resolve_output_files(plan)
    gff_path = resolved.get("gff")
    return AnnotationSummaryRow(
        genome_id=plan.genome_id,
        tool=plan.tool.name,
        executed=run_result.executed,
        returncode=run_result.returncode,
        valid=run_result.validation.valid if run_result.validation is not None else None,
        feature_counts=count_gff_features(gff_path),
        protein_count=count_fasta_records(resolved.get("protein")),
        gff_path=gff_path,
        genbank_path=resolved.get("genbank"),
        protein_path=resolved.get("protein"),
        nucleotide_path=resolved.get("nucleotide"),
    )


def write_annotation_summary(rows: tuple[AnnotationSummaryRow, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    feature_keys = sorted({key for row in rows for key in row.feature_counts})
    header = [
        "genome_id", "tool", "executed", "returncode", "valid",
        *feature_keys, "protein_count", "gff_path", "genbank_path", "protein_path", "nucleotide_path",
    ]
    lines = ["\t".join(header)]
    for row in rows:
        values = [
            row.genome_id,
            row.tool,
            str(row.executed),
            "" if row.returncode is None else str(row.returncode),
            "" if row.valid is None else str(row.valid),
            *[str(row.feature_counts.get(key, 0)) for key in feature_keys],
            str(row.protein_count),
            str(row.gff_path) if row.gff_path else "",
            str(row.genbank_path) if row.genbank_path else "",
            str(row.protein_path) if row.protein_path else "",
            str(row.nucleotide_path) if row.nucleotide_path else "",
        ]
        lines.append("\t".join(values))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
