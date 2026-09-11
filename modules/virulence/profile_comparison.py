"""Virulence profile comparison for Genomepipe Phase 5.5.

The pairwise-similarity and group-association logic itself is fully
generic over any genome_id x feature boolean matrix (not specific to
virulence genes), and now also used by Phase 6's toxin-antitoxin
comparison; it lives in modules.utils.profile_comparison. Re-exported
here under the original names so existing imports/tests are unaffected.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from modules.utils.profile_comparison import (
    GroupAssociationResult,
    PairwiseSimilarity,
    compare_groups,
    compute_pairwise_similarity,
    write_group_association,
    write_pairwise_similarity,
)

__all__ = [
    "PairwiseSimilarity",
    "compute_pairwise_similarity",
    "write_pairwise_similarity",
    "VirulenceGroupAssociationResult",
    "compare_virulence_groups",
    "write_virulence_group_association",
]


# Backward-compatible alias: same shape as the generic
# GroupAssociationResult, kept under its original name/field ("gene"
# instead of "feature") for existing callers.
@dataclass(frozen=True)
class VirulenceGroupAssociationResult:
    gene: str
    present_in_group: int
    present_outside_group: int
    absent_in_group: int
    absent_outside_group: int
    p_value: float


def compare_virulence_groups(
    matrix: dict[str, dict[str, bool]],
    groups: dict[str, bool],
    genes: tuple[str, ...] | None = None,
) -> tuple[VirulenceGroupAssociationResult, ...]:
    generic_results = compare_groups(matrix, groups, features=genes)
    return tuple(
        VirulenceGroupAssociationResult(
            gene=result.feature,
            present_in_group=result.present_in_group,
            present_outside_group=result.present_outside_group,
            absent_in_group=result.absent_in_group,
            absent_outside_group=result.absent_outside_group,
            p_value=result.p_value,
        )
        for result in generic_results
    )


def write_virulence_group_association(
    results: tuple[VirulenceGroupAssociationResult, ...], output: Path
) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "gene", "present_in_group", "present_outside_group",
        "absent_in_group", "absent_outside_group", "p_value",
    ]
    lines = ["\t".join(header)]
    for result in results:
        lines.append(
            "\t".join(
                [
                    result.gene,
                    str(result.present_in_group),
                    str(result.present_outside_group),
                    str(result.absent_in_group),
                    str(result.absent_outside_group),
                    f"{result.p_value:.6g}",
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
