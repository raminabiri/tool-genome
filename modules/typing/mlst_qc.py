"""Typing quality control for MLST calls, Genomepipe Phase 9.6.

Mirrors modules/qc/filtering.py and modules/annotation/annotation_qc.py:
flags real, generic quality concerns in an mlst call -- no scheme was
matched, no ST was assigned, an allele is missing, or an allele matched
inexactly ("~"-prefixed, meaning a novel/imperfect variant) -- rather
than inventing organism-specific thresholds.
"""

from __future__ import annotations

from dataclasses import dataclass

from .mlst_screen import MLSTCall


@dataclass(frozen=True)
class MLSTQCResult:
    genome_id: str
    passed: bool
    reasons: tuple[str, ...] = ()


def assess_mlst_quality(genome_id: str, call: MLSTCall | None) -> MLSTQCResult:
    if call is None:
        return MLSTQCResult(genome_id, False, ("no_mlst_result",))

    reasons: list[str] = []
    if call.scheme in ("", "-"):
        reasons.append("no_matching_scheme")
    if call.sequence_type in ("", "-"):
        reasons.append("no_st_assigned")
    if any(allele_id in ("", "-") for allele_id in call.alleles.values()):
        reasons.append("missing_alleles")
    if any(allele_id.startswith("~") for allele_id in call.alleles.values()):
        reasons.append("inexact_alleles")

    return MLSTQCResult(genome_id, not reasons, tuple(reasons))
