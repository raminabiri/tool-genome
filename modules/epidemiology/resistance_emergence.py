"""How many times did each resistance determinant arise, and how far did it
spread clonally? -- for ANY organism, from output already on disk.

For every resistance determinant (AMR gene or catalog point mutation, as in
resistance_trends.resistance_by_genome) carried by >= `min_carriers` tips of
the core-genome tree:

    * Fitch parsimony on the midpoint-rooted tree, root assumed susceptible:
      minimum number of independent gains (origins) and losses.
    * The same count with the determinant shuffled over the same number of
      tips (`permutations` times): expected gains if carriage were unrelated
      to ancestry. gains/expected ~ 1 -> homoplastic, repeated independent
      emergence (convergent evolution); << 1 -> few origins, clonal spread.
      p_clonal = fraction of shuffles with <= the observed gains.
    * Each origin's clade of carriers (until a loss): size, countries, years.

Optional exclusions: with input/excluded_determinants.tsv (determinant,
reason) those determinants are left out of BOTH tables -- for a catalog
entry that tracks ancestry rather than resistance (a lineage marker), which
would otherwise show up as the clearest "clonal spread" and inflate its
drug class's prevalence. They are listed with their carrier counts in
excluded_determinants.tsv, never silently dropped.

Optional ecological link: with input/antibiotic_consumption.tsv
(country, drug_class, consumption[, unit]) -- e.g. WHO GLASS / ECDC DDD per
1000 inhabitants per day -- per-country resistance prevalence over ALL
screened genomes is compared with consumption (Spearman, and a
genome-level logistic regression on log consumption). Without that file a
template listing the project's countries and drug classes is written.

Outputs (output/resistance_emergence/):
    determinant_origins.tsv     one row per determinant
    excluded_determinants.tsv   determinants excluded by the input file
    origin_clusters.tsv         one row per origin (clade of carriers)
    consumption_by_country.tsv  country x drug_class prevalence + consumption
    consumption_association.tsv per drug_class: Spearman rho/p, logistic OR;
                                subset "all", plus for each sensitivity country
                                "excluding <c>" (rest) and "<c> only" (its
                                prevalence and consumption, no test)
    consumption_template.tsv    (only when no consumption file exists)

Caveats: parsimony gives a minimum; a midpoint root is an assumption;
public genomes are not a random sample (outbreak clustering inflates clonal
signal); country-level consumption vs prevalence is ecological, not causal.
"""

from __future__ import annotations

import math
import random
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from modules.epidemiology.resistance_trends import (
    DEFAULT_EVIDENCE_LEVELS,
    _read_tsv,
    fit_logistic,
    resistance_by_genome,
    write_rows,
)

EXCLUSIONS_FILE = "excluded_determinants.tsv"
MIN_CARRIERS = 5
PERMUTATIONS = 200
MIN_COUNTRY_GENOMES = 20
CONSUMPTION_FILE = "antibiotic_consumption.tsv"

_TOKEN = re.compile(r"[(),;]|[^(),;]+")


# ------------------------------------------------------------------ tree

@dataclass
class Tree:
    """Rooted tree as arrays; node 0 is the root, children listed before
    parents in `postorder`."""
    parent: list[int]
    children: list[list[int]]
    length: list[float]
    name: list[str | None]

    @property
    def postorder(self) -> list[int]:
        order, stack = [], [0]
        while stack:
            node = stack.pop()
            order.append(node)
            stack.extend(self.children[node])
        return order[::-1]

    def tips(self) -> dict[str, int]:
        return {n: i for i, n in enumerate(self.name) if n is not None and not self.children[i]}


def parse_newick(text: str) -> Tree:
    """Iterative Newick parser (deep caterpillar trees overflow recursive
    ones). Internal labels (support values) are dropped."""
    parent, children, length, name = [-1], [[]], [0.0], [None]
    current = 0
    previous = None
    for token in _TOKEN.findall(text.strip()):
        if token == "(":
            if previous is not None:  # the outermost "(" is the root itself
                parent.append(current); children.append([]); length.append(0.0); name.append(None)
                children[current].append(len(parent) - 1)
                current = len(parent) - 1
        elif token == ")":
            closed = current
            current = parent[current]
            previous = ")"
            last_closed = closed
            continue
        elif token == ",":
            pass
        elif token == ";":
            break
        else:
            label, _, value = token.partition(":")
            if previous == ")":
                length[last_closed] = float(value) if value else 0.0
            else:
                parent.append(current); children.append([]); length.append(float(value) if value else 0.0)
                name.append(label.strip("'"))
                children[current].append(len(parent) - 1)
        previous = token
    return Tree(parent, children, length, name)


def midpoint_root(tree: Tree) -> Tree:
    """Re-root at the midpoint of the longest tip-to-tip path."""
    n = len(tree.parent)
    adjacency: list[list[tuple[int, float]]] = [[] for _ in range(n)]
    for node in range(1, n):
        adjacency[node].append((tree.parent[node], tree.length[node]))
        adjacency[tree.parent[node]].append((node, tree.length[node]))

    def farthest(start: int) -> tuple[int, list[float], list[int]]:
        dist, via = [-1.0] * n, [-1] * n
        dist[start] = 0.0
        stack = [start]
        while stack:
            node = stack.pop()
            for other, w in adjacency[node]:
                if dist[other] < 0:
                    dist[other], via[other] = dist[node] + w, node
                    stack.append(other)
        tips = [i for i in range(n) if not tree.children[i] and tree.name[i] is not None]
        end = max(tips, key=lambda i: dist[i])
        return end, dist, via

    a, _, _ = farthest(next(i for i in range(n) if not tree.children[i]))
    b, dist, via = farthest(a)
    half = dist[b] / 2
    node = b  # walk from b towards a until the midpoint edge
    while dist[via[node]] > half:
        node = via[node]
    upper = via[node]  # midpoint lies on edge upper--node
    edge = dist[node] - dist[upper]
    to_node = dist[node] - half

    # New root between `upper` and `node`; rebuild by traversal.
    new_parent, new_children, new_length, new_name = [-1], [[]], [0.0], [None]
    mapping: dict[int, int] = {}
    stack = [(node, 0, max(to_node, 0.0), upper), (upper, 0, max(edge - to_node, 0.0), node)]
    while stack:
        old, new_par, w, came_from = stack.pop()
        new = len(new_parent)
        mapping[old] = new
        new_parent.append(new_par); new_children.append([]); new_length.append(w); new_name.append(tree.name[old])
        new_children[new_par].append(new)
        for other, ow in adjacency[old]:
            if other != came_from:
                stack.append((other, new, ow, old))
    # Former root/internal nodes of degree 2 are harmless for parsimony.
    return Tree(new_parent, new_children, new_length, new_name)


# ------------------------------------------------------------------ parsimony

def fitch(tree: Tree, carriers: set[int], order: list[int] | None = None) -> tuple[list[int], int, int]:
    """Binary Fitch with the root preferring 0 (susceptible). Returns
    (state per node, gains, losses)."""
    order = order or tree.postorder
    sets = [0] * len(tree.parent)  # bitmask: 1 = {0}, 2 = {1}, 3 = {0,1}
    for node in order:
        kids = tree.children[node]
        if not kids:
            sets[node] = 2 if node in carriers else 1
            continue
        inter, union = 3, 0
        for k in kids:
            inter &= sets[k]
            union |= sets[k]
        sets[node] = inter or union
    state = [0] * len(tree.parent)
    gains = losses = 0
    root_set = sets[0]
    state[0] = 0 if root_set & 1 else 1
    if state[0] == 1:
        gains += 1
    for node in reversed(order):
        if node == 0:
            continue
        p = state[tree.parent[node]]
        own = sets[node]
        state[node] = p if own & (1 << p) else (1 if own == 2 else 0)
        if p == 0 and state[node] == 1:
            gains += 1
        elif p == 1 and state[node] == 0:
            losses += 1
    return state, gains, losses


def origin_clades(tree: Tree, state: list[int]) -> list[list[int]]:
    """Carrier tips below each gain (until a loss)."""
    clades = []
    roots = [n for n in range(len(state)) if state[n] == 1 and (n == 0 or state[tree.parent[n]] == 0)]
    for start in roots:
        tips, stack = [], [start]
        while stack:
            node = stack.pop()
            if state[node] != 1:
                continue
            if not tree.children[node]:
                tips.append(node)
            stack.extend(tree.children[node])
        clades.append(tips)
    return clades


# ------------------------------------------------------------------ main analysis

@dataclass(frozen=True)
class OriginRow:
    determinant: str
    drug_class: str
    carriers_in_tree: int
    gains: int
    losses: int
    expected_gains_random: float
    gains_ratio: float
    p_clonal: float
    largest_clade: int
    fraction_in_clades_ge2: float
    countries: int
    largest_clade_countries: str
    pattern: str


@dataclass(frozen=True)
class ClusterRow:
    determinant: str
    origin: int
    size: int
    countries: str
    first_year: str
    last_year: str
    genomes: str


def _pattern(ratio: float, p_clonal: float) -> str:
    if p_clonal < 0.05 and ratio < 0.5:
        return "clonal spread"
    if ratio >= 0.8:
        return "repeated emergence"
    return "mixed"


def _determinants(resistance: dict[str, dict[str, set[str]]]) -> dict[str, tuple[str, set[str]]]:
    out: dict[str, tuple[str, set[str]]] = {}
    for genome, classes in resistance.items():
        for cls, determinants in classes.items():
            for d in determinants:
                out.setdefault(d, (cls, set()))[1].add(genome)
    return out


@dataclass(frozen=True)
class ExcludedRow:
    determinant: str
    drug_class: str
    carriers: int
    reason: str


def drop_determinants(
    resistance: dict[str, dict[str, set[str]]], excluded: dict[str, str],
) -> tuple[dict[str, dict[str, set[str]]], list[ExcludedRow]]:
    """Remove `excluded` determinants (and any drug class left with none)
    from a resistance_by_genome mapping; also returns what was removed."""
    counts: dict[str, tuple[str, int]] = {}
    kept: dict[str, dict[str, set[str]]] = {}
    for genome, classes in resistance.items():
        for cls, determinants in classes.items():
            remaining = {d for d in determinants if d not in excluded}
            for d in determinants - remaining:
                cls_seen, n = counts.get(d, (cls, 0))
                counts[d] = (cls_seen, n + 1)
            if remaining:
                kept.setdefault(genome, {})[cls] = remaining
    rows = [ExcludedRow(d, cls, n, excluded[d]) for d, (cls, n) in sorted(counts.items())]
    rows += [ExcludedRow(d, "", 0, reason) for d, reason in sorted(excluded.items()) if d not in counts]
    return kept, rows


def read_exclusions(path: Path) -> dict[str, str]:
    return {
        row["determinant"].strip(): row.get("reason", "").strip()
        for row in _read_tsv(path) if row.get("determinant", "").strip()
    }


def emergence_tables(
    tree: Tree,
    resistance: dict[str, dict[str, set[str]]],
    epi: dict[str, tuple[str, str]],
    min_carriers: int = MIN_CARRIERS,
    permutations: int = PERMUTATIONS,
    seed: int = 1,
) -> tuple[list[OriginRow], list[ClusterRow]]:
    tip_index = tree.tips()
    order = tree.postorder
    rng = random.Random(seed)
    tip_nodes = list(tip_index.values())
    origins, clusters = [], []
    for determinant, (cls, genomes) in sorted(_determinants(resistance).items()):
        carriers = {tip_index[g] for g in genomes if g in tip_index}
        if len(carriers) < min_carriers or len(carriers) > len(tip_nodes) - min_carriers:
            continue
        state, gains, losses = fitch(tree, carriers, order)
        random_gains = [fitch(tree, set(rng.sample(tip_nodes, len(carriers))), order)[1] for _ in range(permutations)]
        expected = float(np.mean(random_gains)) if random_gains else float("nan")
        p_clonal = (1 + sum(g <= gains for g in random_gains)) / (1 + len(random_gains))
        clades = sorted(origin_clades(tree, state), key=len, reverse=True)
        sizes = [len(c) for c in clades]
        all_countries = {epi.get(tree.name[t], ("", ""))[0] for t in carriers} - {""}
        largest_countries = Counter(epi.get(tree.name[t], ("", ""))[0] for t in clades[0]) if clades else Counter()
        ratio = gains / expected if expected else float("nan")
        origins.append(OriginRow(
            determinant, cls, len(carriers), gains, losses, round(expected, 2), round(ratio, 3),
            round(p_clonal, 4), sizes[0] if sizes else 0,
            round(sum(s for s in sizes if s >= 2) / len(carriers), 3), len(all_countries),
            ";".join(f"{c}:{n}" for c, n in largest_countries.most_common(5) if c), _pattern(ratio, p_clonal),
        ))
        for number, clade in enumerate(clades, 1):
            names = [tree.name[t] for t in clade]
            years = sorted(epi[n][1] for n in names if n in epi and epi[n][1])
            countries = Counter(epi[n][0] for n in names if n in epi and epi[n][0])
            clusters.append(ClusterRow(
                determinant, number, len(clade), ";".join(f"{c}:{k}" for c, k in countries.most_common()),
                years[0] if years else "", years[-1] if years else "", ";".join(sorted(names)),
            ))
    return origins, clusters


# ------------------------------------------------------------------ consumption link

@dataclass(frozen=True)
class CountryRow:
    country: str
    drug_class: str
    n_genomes: int
    resistant: int
    prevalence: float
    consumption: str


@dataclass(frozen=True)
class AssociationRow:
    subset: str
    drug_class: str
    countries: int
    genomes: int
    spearman_rho: str
    spearman_p: str
    odds_ratio_per_log_consumption: str
    or_ci_low: str
    or_ci_high: str
    note: str


def _fmt(value: float) -> str:
    return "" if value is None or (isinstance(value, float) and math.isnan(value)) else f"{value:.4g}"


def consumption_tables(
    resistance: dict[str, dict[str, set[str]]],
    epi: dict[str, tuple[str, str]],
    screened: set[str],
    consumption: dict[tuple[str, str], float],
    min_genomes: int = MIN_COUNTRY_GENOMES,
    exclude: frozenset[str] = frozenset(),
    subset: str = "all",
) -> tuple[list[CountryRow], list[AssociationRow]]:
    by_country: dict[str, list[str]] = defaultdict(list)
    for genome in screened:
        country = epi.get(genome, ("", ""))[0]
        if country and country not in exclude:
            by_country[country].append(genome)
    classes = sorted({cls for g in screened for cls in resistance.get(g, {})} | {c for _, c in consumption})
    rows, assoc = [], []
    for cls in classes:
        xs, ys, genome_x, genome_y = [], [], [], []
        for country, genomes in sorted(by_country.items()):
            if len(genomes) < min_genomes:
                continue
            flags = [cls in resistance.get(g, {}) for g in genomes]
            use = consumption.get((country, cls))
            rows.append(CountryRow(country, cls, len(genomes), sum(flags), round(sum(flags) / len(genomes), 4),
                                   _fmt(use) if use is not None else ""))
            if use is not None and use > 0:
                xs.append(use); ys.append(sum(flags) / len(genomes))
                genome_x.extend([math.log(use)] * len(flags)); genome_y.extend(int(f) for f in flags)
        if len(xs) < 4:
            if consumption:
                assoc.append(AssociationRow(subset, cls, len(xs), len(genome_y), "", "", "", "", "",
                                            "fewer than 4 countries with both consumption and >= "
                                            f"{min_genomes} genomes"))
            continue
        if len(set(ys)) == 1:
            assoc.append(AssociationRow(subset, cls, len(xs), len(genome_y), "", "", "", "", "",
                                        f"no variation: resistance prevalence {ys[0]:.3g} in every country"))
            continue
        rho, p = spearmanr(xs, ys)
        design = np.column_stack([np.ones(len(genome_x)), np.array(genome_x)])
        fit = fit_logistic(design, np.array(genome_y, dtype=float))
        odds = low = high = ""
        if fit is not None:
            se = math.sqrt(fit.cov[1, 1])
            odds, low, high = (_fmt(math.exp(fit.coef[1] + k * 1.96 * se)) for k in (0, -1, 1))
        # rho weighs every country equally; the OR pools genomes, so the
        # most-sequenced countries dominate it and the two can disagree in
        # sign. The OR's CI ignores clustering within countries (too narrow).
        assoc.append(AssociationRow(subset, cls, len(xs), len(genome_y), _fmt(rho), _fmt(p), odds, low, high,
                                    "ecological (country-level) association, not causal; "
                                    "sequenced genomes are not a random sample; rho: countries equally weighted, "
                                    "OR: genomes pooled (large countries dominate; CI ignores clustering)"))
    return rows, assoc


def single_country_rows(country_rows: list[CountryRow], country: str) -> list[AssociationRow]:
    """One country on its own: no across-country test, just its numbers."""
    return [
        AssociationRow(f"{country} only", r.drug_class, 1, r.n_genomes, "", "", "", "", "",
                       f"prevalence {r.prevalence:.3g} ({r.resistant}/{r.n_genomes}); consumption "
                       + (r.consumption or "not available"))
        for r in country_rows if r.country == country
    ]


def read_consumption(path: Path) -> dict[tuple[str, str], float]:
    out = {}
    for row in _read_tsv(path):
        try:
            out[(row["country"].strip(), row["drug_class"].strip().upper())] = float(row["consumption"])
        except (KeyError, ValueError):
            continue
    return out


# ------------------------------------------------------------------ runner

@dataclass(frozen=True)
class EmergenceSummary:
    determinants: int
    clonal: int
    repeated: int
    consumption_classes: int
    output_dir: Path


def read_epi(path: Path) -> dict[str, tuple[str, str]]:
    """{genome_id: (country, year)} from epidemiology/epi_metadata.tsv."""
    out = {}
    for row in _read_tsv(path):
        country = row.get("country", "") or row.get("geo_location", "").split(":", 1)[0].strip()
        try:
            year = str(int(float(row.get("decimal_year", ""))))
        except ValueError:
            year = ""
        out[row["genome_id"]] = (country, year)
    return out


def run_resistance_emergence(
    project_root: Path,
    evidence_levels: tuple[str, ...] = DEFAULT_EVIDENCE_LEVELS,
    min_carriers: int = MIN_CARRIERS,
    permutations: int = PERMUTATIONS,
    sensitivity_exclude: tuple[str, ...] = (),
) -> EmergenceSummary:
    """sensitivity_exclude: countries whose consumption figure is doubtful
    (e.g. a hospital-only panel): association redone without each, and the
    country reported on its own."""
    output_root = project_root / "output"
    treefile = output_root / "phylogeny" / "tree.treefile"
    if not treefile.is_file():
        raise FileNotFoundError(f"{treefile} missing -- run Phylogenomics first")
    amr = output_root / "amr"
    resistance = resistance_by_genome(_read_tsv(amr / "amr_hits.tsv"), _read_tsv(amr / "point_mutation_calls.tsv"),
                                      evidence_levels)
    screened = {r["genome_id"] for r in _read_tsv(amr / "amr_report.tsv")}
    epi = read_epi(output_root / "epidemiology" / "epi_metadata.tsv")
    tree = midpoint_root(parse_newick(treefile.read_text(encoding="utf-8")))

    out = output_root / "resistance_emergence"
    resistance, excluded_rows = drop_determinants(
        resistance, read_exclusions(project_root / "input" / EXCLUSIONS_FILE))
    write_rows(excluded_rows, out / EXCLUSIONS_FILE)
    origins, clusters = emergence_tables(tree, resistance, epi, min_carriers, permutations)
    write_rows(origins, out / "determinant_origins.tsv")
    write_rows(clusters, out / "origin_clusters.tsv")

    consumption_path = project_root / "input" / CONSUMPTION_FILE
    consumption = read_consumption(consumption_path)
    country_rows, assoc = consumption_tables(resistance, epi, screened, consumption)
    if consumption:
        for country in sensitivity_exclude:
            assoc += consumption_tables(resistance, epi, screened, consumption,
                                        exclude=frozenset({country}), subset=f"excluding {country}")[1]
            assoc += single_country_rows(country_rows, country)
    write_rows(country_rows, out / "consumption_by_country.tsv")
    write_rows(assoc, out / "consumption_association.tsv")
    if not consumption:
        template = sorted({(r.country, r.drug_class) for r in country_rows})
        (out / "consumption_template.tsv").write_text(
            "country\tdrug_class\tconsumption\tunit\n"
            + "".join(f"{c}\t{d}\t\tDDD per 1000 inhabitants per day\n" for c, d in template),
            encoding="utf-8",
        )
    return EmergenceSummary(
        len(origins), sum(o.pattern == "clonal spread" for o in origins),
        sum(o.pattern == "repeated emergence" for o in origins), len(assoc), out,
    )
