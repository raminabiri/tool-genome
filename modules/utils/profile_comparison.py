"""Generic comparison over any genome_id x feature boolean matrix
(virulence genes, toxin-antitoxin systems, AMR genes, pangenome clusters,
...) -- shared so each domain doesn't reimplement the same two
operations:

1. Pairwise similarity between every genome (Jaccard index over feature
   sets) -- useful for clustering/visualization without any external
   grouping.
2. Group-vs-group feature association -- reuses the same dependency-free
   Fisher's exact test as AMR genotype-phenotype association
   (modules.utils.association), just with "group membership" in place of
   "phenotype". `groups` is any caller-supplied boolean per genome (e.g.
   clinical vs. environmental) -- this module has no notion of what the
   grouping means.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .association import fisher_exact_greater_p


@dataclass(frozen=True)
class PairwiseSimilarity:
    genome_a: str
    genome_b: str
    shared_features: int
    jaccard_index: float


def compute_pairwise_similarity(matrix: dict[str, dict[str, bool]]) -> tuple[PairwiseSimilarity, ...]:
    genome_ids = sorted(matrix.keys())
    feature_sets = {
        genome_id: {feature for feature, present in matrix.get(genome_id, {}).items() if present}
        for genome_id in genome_ids
    }

    results = []
    for i, genome_a in enumerate(genome_ids):
        for genome_b in genome_ids[i + 1 :]:
            set_a = feature_sets[genome_a]
            set_b = feature_sets[genome_b]
            union = set_a | set_b
            shared = set_a & set_b
            jaccard = len(shared) / len(union) if union else 1.0
            results.append(PairwiseSimilarity(genome_a, genome_b, len(shared), jaccard))
    return tuple(results)


def write_pairwise_similarity(results: tuple[PairwiseSimilarity, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_a", "genome_b", "shared_features", "jaccard_index"]
    lines = ["\t".join(header)]
    for result in results:
        lines.append(
            "\t".join(
                [result.genome_a, result.genome_b, str(result.shared_features), f"{result.jaccard_index:.6g}"]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class GroupAssociationResult:
    feature: str
    present_in_group: int
    present_outside_group: int
    absent_in_group: int
    absent_outside_group: int
    p_value: float


def compare_groups(
    matrix: dict[str, dict[str, bool]],
    groups: dict[str, bool],
    features: tuple[str, ...] | None = None,
) -> tuple[GroupAssociationResult, ...]:
    genome_ids = tuple(groups.keys())
    if features is None:
        features = tuple(sorted({feature for row in matrix.values() for feature in row}))

    results = []
    for feature in features:
        a = b = c = d = 0
        for genome_id in genome_ids:
            present = matrix.get(genome_id, {}).get(feature, False)
            in_group = groups[genome_id]
            if present and in_group:
                a += 1
            elif present and not in_group:
                b += 1
            elif not present and in_group:
                c += 1
            else:
                d += 1
        results.append(
            GroupAssociationResult(feature, a, b, c, d, fisher_exact_greater_p(a, b, c, d))
        )
    return tuple(results)


def write_group_association(results: tuple[GroupAssociationResult, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "feature", "present_in_group", "present_outside_group",
        "absent_in_group", "absent_outside_group", "p_value",
    ]
    lines = ["\t".join(header)]
    for result in results:
        lines.append(
            "\t".join(
                [
                    result.feature,
                    str(result.present_in_group),
                    str(result.present_outside_group),
                    str(result.absent_in_group),
                    str(result.absent_outside_group),
                    f"{result.p_value:.6g}",
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
