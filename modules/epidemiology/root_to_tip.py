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

import csv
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

# --------------------------------------------------------------- phased run

@dataclass(frozen=True)
class TemporalSignalSummary:
    output_file: Path
    dated_tips: int
    sampling_span_years: float
    slope_per_year: float
    r_squared: float
    implied_root_year: float | None
    verdict: str


def run_temporal_signal(project_root: Path) -> TemporalSignalSummary | None:
    """The temporal-signal check, from files on disk.

    The runner's own epidemiology stage computes this only when the
    phylogeny ran in the same process, so a phased project -- which is how
    a large run is done -- never gets it. This reads the tree and the dates
    that are already on disk, and writes the verdict next to them, because
    "no temporal signal" is a result the manuscript has to state, not a
    silence.
    """
    from modules.epidemiology.resistance_emergence import midpoint_root, parse_newick

    treefile = project_root / "output" / "phylogeny" / "tree.treefile"
    epi_file = project_root / "output" / "epidemiology" / "epi_metadata.tsv"
    if not treefile.is_file() or not epi_file.is_file():
        return None
    tree = midpoint_root(parse_newick(treefile.read_text(encoding="utf-8")))
    depth = {0: 0.0}
    for node in reversed(tree.postorder):
        for child in tree.children[node]:
            depth[child] = depth[node] + max(tree.length[child], 0.0)
    years: dict[str, float] = {}
    with epi_file.open(newline="", encoding="utf-8", errors="replace") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                years[row["genome_id"]] = float(row["decimal_year"])
            except (KeyError, TypeError, ValueError):
                continue
    points = tuple(RootToTipPoint(name, years[name], depth[node])
                   for name, node in tree.tips().items() if name in years)
    if len(points) < 3:
        return None
    output = project_root / "output" / "epidemiology" / "root_to_tip.tsv"
    write_root_to_tip_points(points, output)
    fit = fit_root_to_tip_regression(points)
    if fit is None:
        return None
    span = max(p.decimal_year for p in points) - min(p.decimal_year for p in points)
    root_year = -fit.intercept / fit.slope if fit.slope > 0 else None
    # A clock-like tree gives a positive slope and a regression that explains
    # a real share of the spread. Below that, a dated analysis would be
    # fitting noise, and the honest output is the refusal.
    verdict = ("clock-like enough for dating" if fit.slope > 0 and fit.r_squared >= 0.2
               else "weak" if fit.slope > 0 and fit.r_squared >= 0.05
               else "no temporal signal -- do not date this tree")
    summary = TemporalSignalSummary(output, fit.n, round(span, 1), fit.slope, fit.r_squared,
                                    None if root_year is None else round(root_year, 1), verdict)
    lines = ["\t".join(["dated_tips", "sampling_span_years", "slope_per_year", "r_squared",
                        "implied_root_year", "verdict"]),
             "\t".join([str(summary.dated_tips), str(summary.sampling_span_years),
                        f"{summary.slope_per_year:.3e}", str(summary.r_squared),
                        "" if summary.implied_root_year is None else str(summary.implied_root_year),
                        summary.verdict])]
    (project_root / "output" / "epidemiology" / "temporal_signal.tsv").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    return summary
