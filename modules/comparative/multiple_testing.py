"""Multiple-testing correction, Genomepipe Phase 16.7.

Real, standard, textbook methods (Bonferroni; Benjamini-Hochberg 1995
false discovery rate), implemented in pure Python -- every association
test in this pipeline (AMR/virulence/TA/defense/mobile-element/
pangenome-gene group comparisons) produces one p-value per feature, and
running many such tests without correction inflates the real chance of
false positives. Applied here across whichever set of (label, p_value)
pairs the caller collects from one run -- this module has no notion of
which layer a p-value came from.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class CorrectedPValue:
    label: str
    p_value: float
    bonferroni: float
    benjamini_hochberg: float


def correct_p_values(labeled_p_values: tuple[tuple[str, float], ...]) -> tuple[CorrectedPValue, ...]:
    n = len(labeled_p_values)
    if n == 0:
        return ()

    bonferroni = {label: min(p * n, 1.0) for label, p in labeled_p_values}

    # Benjamini-Hochberg: sort ascending, compute p*n/rank, then take the
    # running minimum from the largest rank down to preserve monotonicity.
    ordered = sorted(labeled_p_values, key=lambda item: item[1])
    raw_bh = [p * n / (i + 1) for i, (_, p) in enumerate(ordered)]
    adjusted_bh = [0.0] * n
    running_min = 1.0
    for i in range(n - 1, -1, -1):
        running_min = min(running_min, raw_bh[i])
        adjusted_bh[i] = running_min
    bh_by_label = {ordered[i][0]: adjusted_bh[i] for i in range(n)}

    return tuple(
        CorrectedPValue(
            label=label, p_value=p,
            bonferroni=bonferroni[label], benjamini_hochberg=bh_by_label[label],
        )
        for label, p in labeled_p_values
    )


def write_corrected_p_values(results: tuple[CorrectedPValue, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["label", "p_value", "bonferroni", "benjamini_hochberg"]
    lines = ["\t".join(header)]
    for r in results:
        lines.append("\t".join([
            r.label, f"{r.p_value:.6g}", f"{r.bonferroni:.6g}", f"{r.benjamini_hochberg:.6g}",
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
