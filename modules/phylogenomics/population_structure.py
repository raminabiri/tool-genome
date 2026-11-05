"""Data-driven population structure from the core tree -- for ANY organism.

The pipeline deliberately ships no lineage distance threshold, because no
single threshold is right across bacteria (see tree_analysis's docstring).
This module does not invent one either, and it reports TWO methods because
the first one can fail visibly:

    single linkage   the method a distance threshold implies. The COMPLETE
                     cluster-count curve is computed exactly, in one pass,
                     over every threshold the tree can produce, and the
                     threshold in the widest plateau is chosen. This is
                     written out as a diagnostic, because single linkage
                     chains: if one chain of close pairs links two
                     populations, they merge, and the largest group swallows
                     the data at every useful threshold. When that happens
                     the curve says so and no threshold is accepted.
    average linkage  hierarchical clustering on the same patristic
                     distances, with the number of groups chosen by the
                     silhouette score -- how much tighter a genome sits with
                     its own group than with the nearest other one. This is
                     the assignment the pipeline keeps.

Both curves are written beside the assignment, so a reader can see where the
choice came from, see how strong it is, and disagree.

Three things are then reported, pass or fail:

    geography_concordance()  do the clusters line up with continents? For a
                             species whose populations are known to be
                             continental this is a real external test. The
                             adjusted Rand index is reported whichever way
                             it comes out.
    sampling_bias()          the tree is built on a SUBSET of the project's
                             genomes (for genomepipe, the complete-assembly
                             subset). That subset is not a random sample of
                             the whole, and any claim about geography made on
                             the tree inherits its skew. This compares the
                             two country compositions per country and names
                             the countries the tree dropped entirely.
    plateau width            how robust the chosen threshold is.

Nothing here is species knowledge. Two conventions in the continent table
are arbitrary and stated so the reader can see them: Russia is filed under
Europe and Turkey under Asia, both transcontinental.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score

from modules.epidemiology.resistance_emergence import Tree, midpoint_root, parse_newick, read_epi

CONTINENT_FILE = Path(__file__).resolve().parent.parent / "epidemiology" / "reference_data" / "country_continent.tsv"

# Values that sit in a country column but are not a country. A genome with
# one of these has no geography and must not be given one.
NON_COUNTRY = frozenset({
    "", "missing", "not determined", "unknown", "not applicable",
    "not collected", "na", "n/a", "none", "null", "-",
})

LINEAGE_RANGE = (2, 40)      # "lineage": the broad, deep split
CLUSTER_RANGE = (41, 200)    # "cluster": the tight, recent grouping
CURVE_ROWS = 400             # how many rows of the single-linkage curve to write

# A partition whose biggest group holds this much of the data carries almost
# no information, however good its plateau looks -- it is chaining, not
# structure, and it is refused rather than reported.
MAX_GROUP_FRACTION = 0.5


def is_country(value: str) -> bool:
    return value.strip().lower() not in NON_COUNTRY


def read_continents(path: Path = CONTINENT_FILE) -> dict[str, str]:
    out: dict[str, str] = {}
    if not path.is_file():
        return out
    for line in path.read_text(encoding="utf-8").splitlines()[1:]:
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) >= 2:
            out[fields[0].strip()] = fields[1].strip()
    return out


# ------------------------------------------------------- patristic distances

def all_pairs_patristic(tree: Tree) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray]:
    """Every tip-to-tip patristic distance, exactly, in O(n^2) total work.

    For each internal node, the pairs whose most recent common ancestor IS
    that node are exactly the cross-product of two different child subtrees,
    and for those d(a,b) = depth(a) + depth(b) - 2*depth(node). Walking the
    nodes therefore visits every pair once and never recomputes a path.
    """
    n_nodes = len(tree.parent)
    depth = np.zeros(n_nodes, dtype=np.float64)
    for node in reversed(tree.postorder):          # root first
        if node != 0:
            depth[node] = depth[tree.parent[node]] + tree.length[node]

    tip_index: dict[int, int] = {}
    names: list[str] = []
    for node in range(n_nodes):
        if not tree.children[node] and tree.name[node] is not None:
            tip_index[node] = len(names)
            names.append(tree.name[node])

    # subtree tip lists, built bottom-up and released as soon as consumed
    below: dict[int, np.ndarray] = {}
    left_parts: list[np.ndarray] = []
    right_parts: list[np.ndarray] = []
    dist_parts: list[np.ndarray] = []

    for node in tree.postorder:                    # children before parents
        if node in tip_index:
            below[node] = np.array([node], dtype=np.int64)
            continue
        kids = [below.pop(child) for child in tree.children[node] if child in below]
        if not kids:
            continue
        for i in range(len(kids)):
            for j in range(i + 1, len(kids)):
                a, b = kids[i], kids[j]
                block = np.add.outer(depth[a], depth[b]) - 2.0 * depth[node]
                left_parts.append(np.repeat([tip_index[x] for x in a], len(b)))
                right_parts.append(np.tile([tip_index[x] for x in b], len(a)))
                dist_parts.append(block.ravel())
        below[node] = np.concatenate(kids)

    if not dist_parts:
        return names, np.empty(0, np.int64), np.empty(0, np.int64), np.empty(0, np.float64)
    return (names,
            np.concatenate(left_parts).astype(np.int64),
            np.concatenate(right_parts).astype(np.int64),
            np.concatenate(dist_parts))


# ------------------------------------------------------------- linkage curve

@dataclass(frozen=True)
class CurveRow:
    threshold: float
    clusters: int
    largest_cluster: int
    singletons: int


class _Union:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))
        self.size = [1] * n
        self.count = n
        self.largest = 1 if n else 0

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x: int, y: int) -> None:
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return
        if self.size[rx] < self.size[ry]:
            rx, ry = ry, rx
        self.parent[ry] = rx
        self.size[rx] += self.size[ry]
        self.count -= 1
        self.largest = max(self.largest, self.size[rx])

    def singletons(self) -> int:
        return sum(1 for i in range(len(self.parent)) if self.find(i) == i and self.size[i] == 1)


def linkage_curve(n_tips: int, left: np.ndarray, right: np.ndarray,
                  dist: np.ndarray, rows: int = CURVE_ROWS) -> list[CurveRow]:
    """The exact cluster count at every threshold, thinned to `rows` rows.

    Single-linkage at threshold t is the connected components of the pairs
    with distance <= t, so sorting the pairs once and merging in order gives
    every threshold's answer in a single pass -- no clustering is ever redone.
    """
    if n_tips == 0:
        return []
    order = np.argsort(dist, kind="stable")
    uf = _Union(n_tips)
    curve = [CurveRow(0.0, n_tips, 1, n_tips)]
    if len(order) == 0:
        return curve
    # record whenever the count drops past a stride, and at every distinct
    # distance once the count is small enough to matter
    stride = max(1, n_tips // max(1, rows))
    last_recorded = n_tips
    for position in order:
        uf.union(int(left[position]), int(right[position]))
        if last_recorded - uf.count >= stride or uf.count <= 1:
            curve.append(CurveRow(float(dist[position]), uf.count, uf.largest, uf.singletons()))
            last_recorded = uf.count
    if curve[-1].clusters != uf.count:
        curve.append(CurveRow(float(dist[order[-1]]), uf.count, uf.largest, uf.singletons()))
    return curve


@dataclass(frozen=True)
class ThresholdChoice:
    threshold: float
    clusters: int
    plateau_low: float
    plateau_high: float
    plateau_width: float
    reason: str


def pick_threshold(curve: list[CurveRow], bounds: tuple[int, int],
                   n_tips: int = 0,
                   max_group_fraction: float = MAX_GROUP_FRACTION) -> ThresholdChoice | None:
    """The widest plateau whose cluster count falls inside `bounds`, unless
    single linkage has chained, in which case nothing is returned.

    A plateau is a run of thresholds over which the cluster count is
    unchanged; its width is how far the threshold can move without changing
    the answer. The widest one is chosen and its width reported, because a
    narrow winner is a warning, not a result.

    The guard matters more than the plateau. Single linkage merges two
    populations as soon as ONE pair of genomes bridges them, so on a
    recombining species the largest group can hold most of the data at every
    threshold that gives a usable number of groups. Such a partition is
    refused here instead of being dressed up as a lineage scheme.
    """
    low, high = bounds
    eligible = [(row, nxt) for row, nxt in zip(curve, curve[1:])
                if low <= row.clusters <= high]
    if not eligible:
        return None
    if n_tips:
        kept = [pair for pair in eligible
                if pair[0].largest_cluster <= max_group_fraction * n_tips]
        if not kept:
            return None
        eligible = kept
    row, nxt = max(eligible, key=lambda pair: pair[1].threshold - pair[0].threshold)
    width = nxt.threshold - row.threshold
    span = curve[-1].threshold or 1.0
    reason = (f"widest plateau with {low}-{high} clusters: the count stays at "
              f"{row.clusters} from {row.threshold:.6g} to {nxt.threshold:.6g} "
              f"({100 * width / span:.1f}% of the tree's distance range)")
    # the midpoint of a plateau is the least arbitrary point inside it
    return ThresholdChoice(row.threshold + width / 2, row.clusters,
                           row.threshold, nxt.threshold, width, reason)


def chaining_report(curve: list[CurveRow], bounds: tuple[int, int], n_tips: int) -> str:
    """What single linkage did, in words, whether or not it was usable."""
    low, high = bounds
    inside = [row for row in curve if low <= row.clusters <= high]
    if not inside or not n_tips:
        return "no threshold gives a usable number of groups"
    best = min(inside, key=lambda row: row.largest_cluster)
    fraction = best.largest_cluster / n_tips
    if fraction > MAX_GROUP_FRACTION:
        return (f"single linkage chains: across every threshold giving {low}-{high} groups "
                f"the smallest the largest group ever gets is {best.largest_cluster} of "
                f"{n_tips} genomes ({100 * fraction:.0f}%), so no distance threshold "
                f"defines lineages here")
    return (f"single linkage usable: at {best.clusters} groups the largest holds "
            f"{best.largest_cluster} of {n_tips} genomes ({100 * fraction:.0f}%)")


# ------------------------------------------------- average linkage (the keeper)

@dataclass(frozen=True)
class SilhouetteRow:
    groups: int
    silhouette: float
    largest_group: int
    largest_group_fraction: float
    singletons: int


@dataclass(frozen=True)
class GroupingChoice:
    level: str
    method: str
    groups: int
    silhouette: float
    largest_group: int
    largest_group_fraction: float
    reason: str


def square_matrix(n: int, left: np.ndarray, right: np.ndarray, dist: np.ndarray) -> np.ndarray:
    matrix = np.zeros((n, n), dtype=np.float64)
    matrix[left, right] = dist
    matrix[right, left] = dist
    return matrix


def silhouette_curve(matrix: np.ndarray, k_values: range | list[int]) -> list[SilhouetteRow]:
    """Average-linkage clustering at each k, scored by silhouette on the same
    distances. The whole curve is reported, not just its winner."""
    n = matrix.shape[0]
    if n < 3:
        return []
    tree = linkage(squareform(matrix, checks=False), method="average")
    rows = []
    for k in k_values:
        if k < 2 or k >= n:
            continue
        labels = fcluster(tree, t=k, criterion="maxclust")
        sizes = np.bincount(labels)[1:]
        if len(set(labels)) < 2:
            continue
        score = float(silhouette_score(matrix, labels, metric="precomputed"))
        rows.append(SilhouetteRow(int(len(sizes[sizes > 0])), round(score, 6),
                                  int(sizes.max()), round(float(sizes.max()) / n, 4),
                                  int((sizes == 1).sum())))
    return rows


def pick_groups(level: str, curve: list[SilhouetteRow],
                max_group_fraction: float = 0.9) -> GroupingChoice | None:
    """The k with the best silhouette, refusing a k whose largest group holds
    nearly everything -- a high score on a 1-vs-rest split is not structure."""
    usable = [row for row in curve if row.largest_group_fraction <= max_group_fraction]
    if not usable:
        return None
    best = max(usable, key=lambda row: row.silhouette)
    strength = ("well-separated groups" if best.silhouette >= 0.5
                else "real but weak separation" if best.silhouette >= 0.25
                else "no clear separation -- the groups are a convenience, not populations")
    reason = (f"best silhouette over k={usable[0].groups}-{usable[-1].groups}: "
              f"{best.silhouette:.3f} at {best.groups} groups, largest holding "
              f"{best.largest_group} genomes ({100 * best.largest_group_fraction:.0f}%); "
              f"{strength}")
    return GroupingChoice(level, "average linkage on patristic distances, k by silhouette",
                          best.groups, best.silhouette, best.largest_group,
                          best.largest_group_fraction, reason)


def groups_at(names: list[str], matrix: np.ndarray, k: int) -> dict[str, str]:
    tree = linkage(squareform(matrix, checks=False), method="average")
    labels = fcluster(tree, t=k, criterion="maxclust")
    sizes: dict[int, int] = {}
    for label in labels:
        sizes[int(label)] = sizes.get(int(label), 0) + 1
    ranked = sorted(sizes, key=lambda label: (-sizes[label], label))
    renumber = {label: f"{i + 1}" for i, label in enumerate(ranked)}
    return {names[i]: renumber[int(labels[i])] for i in range(len(names))}


def clusters_at(names: list[str], left: np.ndarray, right: np.ndarray,
                dist: np.ndarray, threshold: float) -> dict[str, str]:
    uf = _Union(len(names))
    keep = np.flatnonzero(dist <= threshold)
    for position in keep:
        uf.union(int(left[position]), int(right[position]))
    roots = [uf.find(i) for i in range(len(names))]
    # number the groups from largest to smallest, so group 1 is the biggest
    sizes: dict[int, int] = {}
    for root in roots:
        sizes[root] = sizes.get(root, 0) + 1
    ranked = sorted(sizes, key=lambda r: (-sizes[r], r))
    label = {root: f"{i + 1}" for i, root in enumerate(ranked)}
    return {names[i]: label[roots[i]] for i in range(len(names))}


# ------------------------------------------------------------- the two tests

@dataclass(frozen=True)
class ConcordanceRow:
    level: str
    groups: int
    genomes_with_continent: int
    continents: int
    adjusted_rand: float
    purity: float
    verdict: str


def adjusted_rand(labels_a: list[str], labels_b: list[str]) -> float:
    """Adjusted Rand index -- agreement between two partitions, corrected
    for the agreement two random partitions of the same shape would reach.
    0 is chance, 1 is identity."""
    table: dict[tuple[str, str], int] = {}
    rows: dict[str, int] = {}
    cols: dict[str, int] = {}
    for a, b in zip(labels_a, labels_b):
        table[(a, b)] = table.get((a, b), 0) + 1
        rows[a] = rows.get(a, 0) + 1
        cols[b] = cols.get(b, 0) + 1
    n = len(labels_a)
    if n < 2:
        return 0.0

    def choose2(k: int) -> float:
        return k * (k - 1) / 2

    sum_ij = sum(choose2(v) for v in table.values())
    sum_i = sum(choose2(v) for v in rows.values())
    sum_j = sum(choose2(v) for v in cols.values())
    expected = sum_i * sum_j / choose2(n) if n > 1 else 0.0
    maximum = (sum_i + sum_j) / 2
    if maximum == expected:
        return 0.0
    return (sum_ij - expected) / (maximum - expected)


def geography_concordance(level: str, groups: dict[str, str],
                          continent_of: dict[str, str]) -> ConcordanceRow:
    paired = [(g, continent_of[g]) for g in groups if continent_of.get(g)]
    if len(paired) < 2:
        return ConcordanceRow(level, len(set(groups.values())), len(paired), 0, 0.0, 0.0,
                              "no continent metadata -- cannot test")
    group_labels = [groups[g] for g, _ in paired]
    continent_labels = [c for _, c in paired]
    ari = adjusted_rand(group_labels, continent_labels)

    by_group: dict[str, dict[str, int]] = {}
    for g_label, c_label in zip(group_labels, continent_labels):
        by_group.setdefault(g_label, {})[c_label] = by_group.setdefault(g_label, {}).get(c_label, 0) + 1
    dominant = sum(max(counts.values()) for counts in by_group.values())
    purity = dominant / len(paired)

    verdict = ("clusters track continents" if ari >= 0.3
               else "partial geographic signal" if ari >= 0.1
               else "clusters do not track continents")
    return ConcordanceRow(level, len(set(groups.values())), len(paired),
                          len(set(continent_labels)), ari, purity, verdict)


@dataclass(frozen=True)
class BiasRow:
    country: str
    genomes_all: int
    genomes_in_tree: int
    percent_all: float
    percent_in_tree: float
    representation_ratio: float
    note: str


def sampling_bias(all_ids: set[str], tree_ids: set[str],
                  country_of: dict[str, str]) -> list[BiasRow]:
    """How the tree's country composition differs from the whole project's.

    The tree is built on a subset, and the subset was not drawn at random.
    Any statement about geography made on the tree is a statement about this
    composition, so the composition is reported next to it. A country with a
    representation ratio far below 1 cannot contribute evidence of spread:
    absence of evidence there is not evidence of absence.
    """
    def tally(ids: set[str]) -> dict[str, int]:
        counts: dict[str, int] = {}
        for genome in ids:
            country = country_of.get(genome, "")
            if country and is_country(country):
                counts[country] = counts.get(country, 0) + 1
        return counts

    counts_all, counts_tree = tally(all_ids), tally(tree_ids)
    total_all = sum(counts_all.values()) or 1
    total_tree = sum(counts_tree.values()) or 1

    rows = []
    for country in sorted(counts_all, key=lambda c: -counts_all[c]):
        n_all = counts_all[country]
        n_tree = counts_tree.get(country, 0)
        pct_all = 100 * n_all / total_all
        pct_tree = 100 * n_tree / total_tree
        ratio = pct_tree / pct_all if pct_all else 0.0
        note = ("dropped from the tree entirely -- no geographic claim can cover it" if n_tree == 0
                else "severely under-represented -- spread involving it is undetectable" if ratio < 0.25
                else "under-represented" if ratio < 0.5
                else "over-represented" if ratio >= 2
                else "")
        rows.append(BiasRow(country, n_all, n_tree, round(pct_all, 3),
                            round(pct_tree, 3), round(ratio, 3), note))
    return rows


# ------------------------------------------------------------------- runner

@dataclass(frozen=True)
class PopulationStructureSummary:
    output_dir: Path
    tips: int
    lineage: GroupingChoice | None
    cluster: GroupingChoice | None
    single_linkage_lineage: ThresholdChoice | None
    chaining: str
    concordance: list[ConcordanceRow]
    countries_dropped: int
    countries_total: int


def _write_rows(rows, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        output.write_text("", encoding="utf-8")
        return
    fields = list(rows[0].__dataclass_fields__)
    lines = ["\t".join(fields)]
    for row in rows:
        lines.append("\t".join(str(getattr(row, f)) for f in fields))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _read_ids(path: Path) -> set[str]:
    return set(path.read_text(encoding="utf-8").split()) if path.is_file() else set()


def run_population_structure(project_root: Path) -> PopulationStructureSummary | None:
    """Reads the tree from disk, so this runs in a phased project where the
    phylogeny was built by an earlier, separate process."""
    treefile = project_root / "output" / "phylogeny" / "tree.treefile"
    if not treefile.is_file():
        return None
    out = project_root / "output" / "phylogeny"

    tree = midpoint_root(parse_newick(treefile.read_text(encoding="utf-8")))
    names, left, right, dist = all_pairs_patristic(tree)
    n = len(names)

    # --- method 1: the distance threshold, as a diagnostic
    curve = linkage_curve(n, left, right, dist)
    _write_rows(curve, out / "cluster_threshold_curve.tsv")
    single = pick_threshold(curve, LINEAGE_RANGE, n)
    chaining = chaining_report(curve, LINEAGE_RANGE, n)
    if single is not None:
        _write_rows([single], out / "threshold_choice.tsv")
    else:
        (out / "threshold_choice.tsv").write_text(
            "threshold\tclusters\treason\n\t\t" + chaining + "\n", encoding="utf-8")

    # --- method 2: average linkage, which is the assignment that is kept
    matrix = square_matrix(n, left, right, dist)
    lineage_curve_rows = silhouette_curve(matrix, range(LINEAGE_RANGE[0], LINEAGE_RANGE[1] + 1))
    cluster_curve_rows = silhouette_curve(matrix, range(CLUSTER_RANGE[0], CLUSTER_RANGE[1] + 1, 5))
    _write_rows(lineage_curve_rows + cluster_curve_rows, out / "silhouette_curve.tsv")

    lineage = pick_groups("lineage", lineage_curve_rows)
    cluster = pick_groups("cluster", cluster_curve_rows)
    _write_rows([c for c in (lineage, cluster) if c is not None], out / "grouping_choice.tsv")

    lineage_map = groups_at(names, matrix, lineage.groups) if lineage else {}
    cluster_map = groups_at(names, matrix, cluster.groups) if cluster else {}

    # --- geography
    epi = read_epi(project_root / "output" / "epidemiology" / "epi_metadata.tsv")
    country_of = {genome: country for genome, (country, _year) in epi.items()}
    continents = read_continents()
    continent_of = {genome: continents.get(country, "")
                    for genome, country in country_of.items() if is_country(country)}

    concordance = []
    if lineage_map:
        concordance.append(geography_concordance("lineage", lineage_map, continent_of))
    if cluster_map:
        concordance.append(geography_concordance("cluster", cluster_map, continent_of))
    _write_rows(concordance, out / "population_geography.tsv")

    header = ["genome_id", "lineage_id", "cluster_id", "country", "continent"]
    lines = ["\t".join(header)]
    for name in names:
        country = country_of.get(name, "")
        lines.append("\t".join([
            name, lineage_map.get(name, ""), cluster_map.get(name, ""),
            country if is_country(country) else "", continent_of.get(name, ""),
        ]))
    (out / "lineage_assignments.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # --- per-lineage composition, for the figure and the table
    if lineage_map:
        composition: dict[str, dict[str, int]] = {}
        for name, group in lineage_map.items():
            key = continent_of.get(name, "") or "no metadata"
            composition.setdefault(group, {})[key] = composition.setdefault(group, {}).get(key, 0) + 1
        keys = sorted({k for row in composition.values() for k in row})
        lines = ["\t".join(["lineage_id", "genomes", *keys])]
        for group in sorted(composition, key=lambda g: int(g)):
            row = composition[group]
            lines.append("\t".join([group, str(sum(row.values())),
                                     *[str(row.get(k, 0)) for k in keys]]))
        (out / "lineage_composition.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    all_ids = _read_ids(project_root / "non_redundant_genome_ids.txt") or set(country_of)
    bias = sampling_bias(all_ids, set(names), country_of)
    _write_rows(bias, out / "sampling_bias.tsv")

    return PopulationStructureSummary(
        out, n, lineage, cluster, single, chaining, concordance,
        sum(1 for row in bias if row.genomes_in_tree == 0), len(bias))
