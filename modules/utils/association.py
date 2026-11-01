"""Dependency-free Fisher's exact test, shared by any domain that tests
a genotype matrix against a boolean per-genome label (AMR genotype vs.
phenotype in modules.amr.association, virulence-gene vs. group membership
in modules.virulence.profile_comparison, etc).

Pure combinatorics via math.comb rather than pulling in a stats library
for one function.
"""

from __future__ import annotations

from math import comb


def fisher_exact_greater_p(a: int, b: int, c: int, d: int) -> float:
    """P(association >= observed) for the 2x2 table [[a, b], [c, d]]."""
    row1 = a + b
    row2 = c + d
    col1 = a + c
    n = row1 + row2
    if n == 0 or comb(n, col1) == 0:
        return 1.0

    # Integer sum, one int/int division at the end: with thousands of
    # genomes the terms exceed float range (int + float -> OverflowError),
    # while int/int true division is exact and only rounds the result.
    total = 0
    for k in range(a, min(row1, col1) + 1):
        total += comb(row1, k) * comb(row2, col1 - k)
    return min(total / comb(n, col1), 1.0)
