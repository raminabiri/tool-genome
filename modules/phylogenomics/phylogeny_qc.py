"""Post-phylogeny quality assessment for Genomepipe Phase 12.6.

Mirrors modules/annotation/annotation_qc.py: every threshold is optional
and caller-supplied; with no thresholds set, only execution success and
model-resolution are checked.
"""

from __future__ import annotations

from dataclasses import dataclass

from .iqtree_screen import IQTreeResult


@dataclass(frozen=True)
class PhylogenyQCCriteria:
    min_mean_bootstrap: float | None = None
    min_min_bootstrap: float | None = None


@dataclass(frozen=True)
class PhylogenyQCResult:
    passed: bool
    reasons: tuple[str, ...] = ()


def assess_phylogeny_quality(
    result: IQTreeResult | None,
    best_fit_model: str | None,
    tree=None,
    criteria: PhylogenyQCCriteria | None = None,
) -> PhylogenyQCResult:
    criteria = criteria or PhylogenyQCCriteria()
    reasons: list[str] = []

    if result is None or not result.executed or result.returncode != 0:
        reasons.append("iqtree_not_executed")
    if best_fit_model is None:
        reasons.append("no_best_fit_model")

    if tree is not None and (criteria.min_mean_bootstrap is not None or criteria.min_min_bootstrap is not None):
        supports = [c.confidence for c in tree.get_nonterminals() if c.confidence is not None]
        if not supports:
            reasons.append("no_bootstrap_support_values")
        else:
            mean_support = sum(supports) / len(supports)
            min_support = min(supports)
            if criteria.min_mean_bootstrap is not None and mean_support < criteria.min_mean_bootstrap:
                reasons.append("mean_bootstrap_below_threshold")
            if criteria.min_min_bootstrap is not None and min_support < criteria.min_min_bootstrap:
                reasons.append("min_bootstrap_below_threshold")

    return PhylogenyQCResult(not reasons, tuple(reasons))
