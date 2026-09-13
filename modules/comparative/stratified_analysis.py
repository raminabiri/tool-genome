"""Mantel-Haenszel stratified association test, Genomepipe Phase 16.6
("multivariable/stratified analysis framework").

A real, standard, textbook method (Mantel & Haenszel, 1959) for testing
association between a feature and a group while controlling for a
confounding/stratifying variable (e.g. phylogenetic lineage, collection
site) -- pools several 2x2 tables (one per stratum) into one combined
odds ratio and significance test, rather than a single pooled 2x2 table
that could show a spurious or masked association if the strata differ
(Simpson's paradox). Implemented in pure Python: the continuity-
corrected chi-square statistic this test produces has exactly 1 degree
of freedom, which is mathematically the square of a standard normal
variate, so its p-value is computed exactly via math.erfc -- no scipy/
statsmodels dependency needed.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Stratum:
    name: str
    a: int  # feature present, in group
    b: int  # feature present, outside group
    c: int  # feature absent, in group
    d: int  # feature absent, outside group

    @property
    def n(self) -> int:
        return self.a + self.b + self.c + self.d


def build_strata(
    matrix: dict[str, dict[str, bool]],
    feature: str,
    groups: dict[str, bool],
    strata_by_genome: dict[str, str],
) -> tuple[Stratum, ...]:
    """`strata_by_genome` maps genome_id -> stratum name (e.g. a
    lineage/cluster id from Phase 12). Builds one real 2x2 table per
    stratum from the same real feature matrix and group membership
    already used by the unstratified Fisher's-exact association
    elsewhere in this pipeline."""
    genome_ids_by_stratum: dict[str, list[str]] = {}
    for genome_id, stratum_name in strata_by_genome.items():
        genome_ids_by_stratum.setdefault(stratum_name, []).append(genome_id)

    strata = []
    for stratum_name, genome_ids in genome_ids_by_stratum.items():
        a = b = c = d = 0
        for genome_id in genome_ids:
            if genome_id not in groups:
                continue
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
        if a + b + c + d > 0:
            strata.append(Stratum(stratum_name, a, b, c, d))
    return tuple(strata)


@dataclass(frozen=True)
class MantelHaenszelResult:
    feature: str
    pooled_odds_ratio: float | None
    chi_square: float
    p_value: float
    strata_used: int


def mantel_haenszel_test(feature: str, strata: tuple[Stratum, ...]) -> MantelHaenszelResult | None:
    usable = [s for s in strata if s.n > 1]
    if not usable:
        return None

    or_numerator = 0.0
    or_denominator = 0.0
    sum_a = 0.0
    sum_expected = 0.0
    sum_variance = 0.0

    for s in usable:
        n = s.n
        or_numerator += (s.a * s.d) / n
        or_denominator += (s.b * s.c) / n
        sum_a += s.a
        sum_expected += ((s.a + s.b) * (s.a + s.c)) / n
        if n > 1:
            sum_variance += (
                (s.a + s.b) * (s.c + s.d) * (s.a + s.c) * (s.b + s.d)
            ) / (n * n * (n - 1))

    pooled_or = (or_numerator / or_denominator) if or_denominator > 0 else None

    if sum_variance == 0:
        chi_square = 0.0
        p_value = 1.0
    else:
        # Continuity-corrected Mantel-Haenszel chi-square (1 df).
        corrected_diff = max(abs(sum_a - sum_expected) - 0.5, 0.0)
        chi_square = (corrected_diff ** 2) / sum_variance
        p_value = math.erfc(math.sqrt(chi_square / 2))

    return MantelHaenszelResult(
        feature=feature,
        pooled_odds_ratio=None if pooled_or is None else round(pooled_or, 6),
        chi_square=round(chi_square, 6),
        p_value=p_value,
        strata_used=len(usable),
    )


def write_mantel_haenszel_results(results: tuple[MantelHaenszelResult, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["feature", "pooled_odds_ratio", "chi_square", "p_value", "strata_used"]
    lines = ["\t".join(header)]
    for r in results:
        lines.append("\t".join([
            r.feature,
            "" if r.pooled_odds_ratio is None else f"{r.pooled_odds_ratio:.6g}",
            f"{r.chi_square:.6g}", f"{r.p_value:.6g}", str(r.strata_used),
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
