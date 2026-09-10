"""Post-annotation quality assessment for Genomepipe Phase 3.4.

Mirrors modules/qc/filtering.py: this never invents species-specific
thresholds. Every threshold is optional and caller-supplied; with no
thresholds set, only basic execution/output-completeness is checked.
"""

from dataclasses import dataclass

from .output_summary import AnnotationSummaryRow, genome_length_from_fasta


@dataclass(frozen=True)
class AnnotationQCCriteria:
    min_cds: int | None = None
    max_cds: int | None = None
    min_cds_per_mb: float | None = None
    max_cds_per_mb: float | None = None
    min_trna: int | None = None
    min_rrna: int | None = None


@dataclass(frozen=True)
class AnnotationQCResult:
    genome_id: str
    passed: bool
    reasons: tuple[str, ...] = ()


def assess_annotation_quality(
    row: AnnotationSummaryRow,
    criteria: AnnotationQCCriteria | None = None,
) -> AnnotationQCResult:
    criteria = criteria or AnnotationQCCriteria()
    reasons: list[str] = []

    if not row.executed or row.returncode != 0:
        reasons.append("annotation_not_executed")
    if row.valid is False:
        reasons.append("annotation_output_incomplete")

    cds = row.feature_counts.get("CDS", 0)
    if criteria.min_cds is not None and cds < criteria.min_cds:
        reasons.append("cds_below_threshold")
    if criteria.max_cds is not None and cds > criteria.max_cds:
        reasons.append("cds_above_threshold")

    if criteria.min_cds_per_mb is not None or criteria.max_cds_per_mb is not None:
        genome_length = genome_length_from_fasta(row.nucleotide_path)
        if not genome_length:
            reasons.append("genome_length_unavailable")
        else:
            cds_per_mb = cds / (genome_length / 1_000_000)
            if criteria.min_cds_per_mb is not None and cds_per_mb < criteria.min_cds_per_mb:
                reasons.append("cds_density_below_threshold")
            if criteria.max_cds_per_mb is not None and cds_per_mb > criteria.max_cds_per_mb:
                reasons.append("cds_density_above_threshold")

    trna = row.feature_counts.get("tRNA", 0)
    if criteria.min_trna is not None and trna < criteria.min_trna:
        reasons.append("trna_below_threshold")

    rrna = row.feature_counts.get("rRNA", 0)
    if criteria.min_rrna is not None and rrna < criteria.min_rrna:
        reasons.append("rrna_below_threshold")

    return AnnotationQCResult(row.genome_id, not reasons, tuple(reasons))
