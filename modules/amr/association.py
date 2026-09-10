"""Genotype-phenotype association for Genomepipe Phase 4.5.

Generic by design: phenotype is any caller-supplied boolean per genome
(resistant/susceptible to whatever drug the caller means -- this module
has no notion of a specific drug or organism). Uses a dependency-free
one-sided Fisher's exact test (pure combinatorics via math.comb) rather
than pulling in a stats library for one function.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import comb
from pathlib import Path


def fisher_exact_greater_p(a: int, b: int, c: int, d: int) -> float:
    """P(association >= observed) for the 2x2 table [[a, b], [c, d]]."""
    row1 = a + b
    row2 = c + d
    col1 = a + c
    n = row1 + row2
    if n == 0 or comb(n, col1) == 0:
        return 1.0

    total = 0.0
    for k in range(a, min(row1, col1) + 1):
        total += comb(row1, k) * comb(row2, col1 - k)
    return min(total / comb(n, col1), 1.0)


@dataclass(frozen=True)
class AMRAssociationResult:
    gene: str
    present_and_positive: int
    present_and_negative: int
    absent_and_positive: int
    absent_and_negative: int
    p_value: float


def assess_amr_phenotype_association(
    matrix: dict[str, dict[str, bool]],
    phenotypes: dict[str, bool],
    genes: tuple[str, ...] | None = None,
) -> tuple[AMRAssociationResult, ...]:
    genome_ids = tuple(phenotypes.keys())
    if genes is None:
        genes = tuple(sorted({gene for row in matrix.values() for gene in row}))

    results = []
    for gene in genes:
        a = b = c = d = 0
        for genome_id in genome_ids:
            present = matrix.get(genome_id, {}).get(gene, False)
            positive = phenotypes[genome_id]
            if present and positive:
                a += 1
            elif present and not positive:
                b += 1
            elif not present and positive:
                c += 1
            else:
                d += 1
        results.append(AMRAssociationResult(gene, a, b, c, d, fisher_exact_greater_p(a, b, c, d)))
    return tuple(results)


def write_amr_association(results: tuple[AMRAssociationResult, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "gene", "present_and_positive", "present_and_negative",
        "absent_and_positive", "absent_and_negative", "p_value",
    ]
    lines = ["\t".join(header)]
    for result in results:
        lines.append(
            "\t".join(
                [
                    result.gene,
                    str(result.present_and_positive),
                    str(result.present_and_negative),
                    str(result.absent_and_positive),
                    str(result.absent_and_negative),
                    f"{result.p_value:.6g}",
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
