"""Post-variant-calling quality assessment for Genomepipe Phase 11.6.

Mirrors modules/annotation/annotation_qc.py: never invents species-
specific thresholds. Every threshold is optional and caller-supplied;
with no thresholds set, only basic execution success is checked.
"""

from __future__ import annotations

from dataclasses import dataclass

from .snippy_core import CoreGenomeStats
from .snippy_screen import SnippyResult, SnippySummary


@dataclass(frozen=True)
class VariantQCCriteria:
    max_unaligned_fraction: float | None = None
    max_heterozygous_sites: int | None = None


@dataclass(frozen=True)
class VariantQCResult:
    genome_id: str
    passed: bool
    reasons: tuple[str, ...] = ()


def assess_variant_quality(
    genome_id: str,
    result: SnippyResult | None,
    summary: SnippySummary | None,
    core_stats: CoreGenomeStats | None = None,
    criteria: VariantQCCriteria | None = None,
) -> VariantQCResult:
    criteria = criteria or VariantQCCriteria()
    reasons: list[str] = []

    if result is None or not result.executed or result.returncode != 0:
        reasons.append("snippy_not_executed")
    if summary is None:
        reasons.append("no_variant_summary")

    if core_stats is not None:
        if criteria.max_unaligned_fraction is not None and (
            core_stats.unaligned_fraction > criteria.max_unaligned_fraction
        ):
            reasons.append("unaligned_fraction_above_threshold")
        if criteria.max_heterozygous_sites is not None and (
            core_stats.het > criteria.max_heterozygous_sites
        ):
            reasons.append("heterozygous_sites_above_threshold")

    return VariantQCResult(genome_id, not reasons, tuple(reasons))
