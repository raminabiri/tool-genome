"""Root-to-tip regression (temporal-signal diagnostic), Genomepipe
Phase 14.5.

The same real, standard diagnostic tool like TempEst uses: regress each
genome's root-to-tip patristic distance against its sampling date to
check whether the tree carries a real molecular-clock-like temporal
signal. This is explicitly NOT a molecular-clock/phylodynamic model fit
(that needs a dedicated tool -- BEAST, TreeTime -- with an explicit
substitution-rate model); it is the same simple linear-regression
diagnostic TempEst reports (slope, R²), nothing more.

Real caveat, stated plainly rather than glossed over: this regression
is only meaningful on a properly ROOTED tree. IQ-TREE (Phase 12)
produces an unrooted tree; Bio.Phylo parses it with an arbitrary
internal root unless the caller re-roots it first (e.g. via a real
outgroup with Biopython's `tree.root_with_outgroup(...)` before calling
this). This module does not attempt automatic best-fitting-root search
(what TempEst itself does) -- rooting is the caller's responsibility.
"""

from __future__ import annotations

import statistics
from dataclasses import dataclass
from pathlib import Path

from modules.epidemiology.metadata import EpiMetadataRow


@dataclass(frozen=True)
class RootToTipPoint:
    genome_id: str
    decimal_year: float
    root_to_tip_distance: float


def compute_root_to_tip_distances(tree) -> dict[str, float]:
    root = tree.root
    return {terminal.name: tree.distance(root, terminal) for terminal in tree.get_terminals()}


def build_root_to_tip_points(tree, epi_rows: tuple[EpiMetadataRow, ...]) -> tuple[RootToTipPoint, ...]:
    distances = compute_root_to_tip_distances(tree)
    points = []
    for row in epi_rows:
        if row.decimal_year is None or row.genome_id not in distances:
            continue
        points.append(RootToTipPoint(
            genome_id=row.genome_id,
            decimal_year=row.decimal_year,
            root_to_tip_distance=distances[row.genome_id],
        ))
    return tuple(points)


@dataclass(frozen=True)
class RootToTipRegressionResult:
    slope: float
    intercept: float
    r_squared: float
    n: int


def fit_root_to_tip_regression(points: tuple[RootToTipPoint, ...]) -> RootToTipRegressionResult | None:
    if len(points) < 2:
        return None

    x = [p.decimal_year for p in points]
    y = [p.root_to_tip_distance for p in points]

    mean_x = statistics.mean(x)
    mean_y = statistics.mean(y)

    ss_xx = sum((xi - mean_x) ** 2 for xi in x)
    if ss_xx == 0:
        return None

    ss_xy = sum((xi - mean_x) * (yi - mean_y) for xi, yi in zip(x, y))
    ss_yy = sum((yi - mean_y) ** 2 for yi in y)

    slope = ss_xy / ss_xx
    intercept = mean_y - slope * mean_x
    r_squared = 0.0 if ss_yy == 0 else (ss_xy ** 2) / (ss_xx * ss_yy)

    return RootToTipRegressionResult(
        slope=round(slope, 8), intercept=round(intercept, 6),
        r_squared=round(r_squared, 6), n=len(points),
    )


def write_root_to_tip_points(points: tuple[RootToTipPoint, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "decimal_year", "root_to_tip_distance"]
    lines = ["\t".join(header)]
    for p in points:
        lines.append("\t".join([p.genome_id, str(p.decimal_year), str(p.root_to_tip_distance)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
