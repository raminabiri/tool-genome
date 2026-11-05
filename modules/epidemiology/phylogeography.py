"""Where a determinant arose, and whether it crossed borders -- for ANY organism.

The emergence phase answers "how many times did this determinant appear on
the tree". A paper that claims global spread has to answer the next
question: did each appearance stay in one country, or did its clade reach
several? Those are different stories -- local selection repeated in many
places, versus one event exported.

Both come from the same parsimony the emergence phase already uses, with
the tip trait being the country instead of carriage:

    country_changes()       the minimum number of country changes the whole
                            tree needs (Fitch, multi-state), against a null
                            built by shuffling countries across tips -- a
                            count far below the null is geographic structure
    determinant_geography() per determinant: how many of its independent
                            gains stayed inside one country, how many span
                            two or more, and which countries the largest
                            multi-country clade holds

Parsimony counts the MINIMUM number of changes, so every number here is a
lower bound, and it says nothing about direction or date. That is the
honest limit of the method; a migration rate or a dated origin needs a
phylodynamic model, not this.
"""

from __future__ import annotations

import random
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from modules.epidemiology.resistance_emergence import (
    EXCLUSIONS_FILE,
    MIN_CARRIERS,
    PERMUTATIONS,
    Tree,
    _determinants,
    drop_determinants,
    fitch,
    midpoint_root,
    origin_clades,
    parse_newick,
    read_epi,
    read_exclusions,
)
from modules.epidemiology.resistance_trends import (
    DEFAULT_EVIDENCE_LEVELS,
    _read_tsv,
    resistance_by_genome,
    write_rows,
)


@dataclass(frozen=True)
class GeographyRow:
    determinant: str
    drug_class: str
    carriers_in_tree: int
    gains: int
    countries: int
    gains_single_country: int
    gains_multi_country: int
    fraction_exported: float
    largest_multi_country_clade: int
    largest_multi_country_countries: str
    pattern: str


@dataclass(frozen=True)
class StructureRow:
    tips_with_country: int
    countries: int
    country_changes: int
    expected_changes_random: float
    changes_ratio: float
    p_structured: float


def fitch_multistate(tree: Tree, states: dict[int, str], order: list[int] | None = None) -> int:
    """Minimum number of state changes on the tree (multi-state Fitch).

    Tips with no state are ignored: a genome without a country must not
    invent one. Internal nodes take the intersection of their children's
    sets, or the union when the intersection is empty -- each empty
    intersection is one change.
    """
    order = order or tree.postorder
    sets: list[frozenset[str] | None] = [None] * len(tree.parent)
    changes = 0
    for node in order:
        kids = [k for k in tree.children[node] if sets[k] is not None]
        if not tree.children[node]:
            value = states.get(node)
            sets[node] = frozenset({value}) if value else None
            continue
        if not kids:
            sets[node] = None
            continue
        intersection = frozenset.intersection(*(sets[k] for k in kids))  # type: ignore[arg-type]
        if intersection:
            sets[node] = intersection
        else:
            sets[node] = frozenset().union(*(sets[k] for k in kids))  # type: ignore[arg-type]
            changes += len(kids) - 1
    return changes


def country_changes(tree: Tree, epi: dict[str, tuple[str, str]],
                    permutations: int = PERMUTATIONS, seed: int = 1) -> StructureRow | None:
    """Minimum country changes on the tree, against a shuffled null."""
    tip_index = tree.tips()
    states = {node: epi.get(name, ("", ""))[0] for name, node in tip_index.items()}
    states = {node: country for node, country in states.items() if country}
    if len(states) < 2:
        return None
    order = tree.postorder
    observed = fitch_multistate(tree, states, order)
    nodes = list(states)
    labels = list(states.values())
    rng = random.Random(seed)
    null = []
    for _ in range(permutations):
        shuffled = labels[:]
        rng.shuffle(shuffled)
        null.append(fitch_multistate(tree, dict(zip(nodes, shuffled)), order))
    expected = sum(null) / len(null)
    p = (1 + sum(1 for value in null if value <= observed)) / (1 + len(null))
    return StructureRow(len(states), len(set(labels)), observed, round(expected, 1),
                        round(observed / expected, 3) if expected else float("nan"), round(p, 4))


def _pattern(single: int, multi: int, countries: int) -> str:
    """A determinant whose carriers have no country at all is unknown, not
    local: absent metadata must never read as a finding."""
    if not countries:
        return "no country metadata"
    if not (single + multi):
        return "no gain"
    exported = multi / (single + multi)
    if exported >= 0.5:
        return "cross-border spread"
    if exported <= 0.1:
        return "local emergence"
    return "mixed"


def determinant_geography(tree: Tree, resistance: dict[str, dict[str, set[str]]],
                          epi: dict[str, tuple[str, str]],
                          min_carriers: int = MIN_CARRIERS) -> list[GeographyRow]:
    """Per determinant: how many gains stayed in one country, how many spread."""
    tip_index = tree.tips()
    order = tree.postorder
    rows = []
    for determinant, (drug_class, genomes) in sorted(_determinants(resistance).items()):
        carriers = {tip_index[g] for g in genomes if g in tip_index}
        if len(carriers) < min_carriers:
            continue
        state, _gains, _losses = fitch(tree, carriers, order)
        clades = origin_clades(tree, state)
        single = multi = 0
        widest: list[str] = []
        widest_size = 0
        for clade in clades:
            countries = {epi.get(tree.name[t] or "", ("", ""))[0] for t in clade} - {""}
            if len(countries) <= 1:
                single += 1
            else:
                multi += 1
                if len(clade) > widest_size:
                    widest_size, widest = len(clade), sorted(countries)
        all_countries = {epi.get(tree.name[t] or "", ("", ""))[0] for t in carriers} - {""}
        total = single + multi
        rows.append(GeographyRow(
            determinant, drug_class, len(carriers), total, len(all_countries), single, multi,
            round(multi / total, 3) if total else float("nan"), widest_size,
            ";".join(widest[:6]), _pattern(single, multi, len(all_countries))))
    return rows


# ------------------------------------------------- could we have seen it?

@dataclass(frozen=True)
class PowerRow:
    determinant: str
    drug_class: str
    carriers_in_tree: int
    gains: int
    gains_multi_country: int
    largest_gain: int
    expected_multi_tree_sampling: float
    expected_multi_collection_sampling: float
    detectable: str
    reading: str


def _multi_country_gains(clades: list[list[int]], country_of: dict[int, str]) -> int:
    multi = 0
    for clade in clades:
        countries = {country_of.get(tip, "") for tip in clade} - {""}
        if len(countries) > 1:
            multi += 1
    return multi


def geographic_power(tree: Tree, resistance: dict[str, dict[str, set[str]]],
                     epi: dict[str, tuple[str, str]],
                     collection_countries: list[str] | None = None,
                     min_carriers: int = MIN_CARRIERS,
                     permutations: int = PERMUTATIONS,
                     seed: int = 1) -> list[PowerRow]:
    """Could this tree have shown cross-border spread even if it existed?

    Finding that every gain stayed inside one country is only evidence of
    local emergence if the analysis COULD have found the opposite. Here it
    might not have been able to: a clade of three genomes drawn from a
    collection where one country supplies a third of everything will often
    be single-country by arithmetic alone.

    So the tree and the carriage are held fixed -- the real clades, at their
    real sizes -- and only the country labels are reshuffled, twice:

        tree sampling        labels drawn from the countries the TREE holds.
                             This asks whether the observed confinement is
                             more than this tree's own composition implies.
        collection sampling  labels drawn from the countries the whole
                             COLLECTION holds. The tree is a biased subset,
                             and this is the composition the paper's claim is
                             really about.

    If both expectations are near zero, the analysis had no power and a
    negative result says nothing. That verdict is the output, whichever way
    it falls.
    """
    tip_index = tree.tips()
    order = tree.postorder
    tree_countries = [epi.get(name, ("", ""))[0] for name in tip_index
                      if epi.get(name, ("", ""))[0]]
    pool = [c for c in (collection_countries or tree_countries) if c]
    if not tree_countries or not pool:
        return []

    rng = random.Random(seed)
    rows = []
    for determinant, (drug_class, genomes) in sorted(_determinants(resistance).items()):
        carriers = {tip_index[g] for g in genomes if g in tip_index}
        if len(carriers) < min_carriers:
            continue
        state, _gains, _losses = fitch(tree, carriers, order)
        clades = origin_clades(tree, state)
        if not clades:
            continue

        observed_country = {tip_index[name]: epi.get(name, ("", ""))[0] for name in tip_index}
        observed_multi = _multi_country_gains(clades, observed_country)
        largest = max(len(clade) for clade in clades)

        def expected(labels: list[str]) -> float:
            total = 0
            for _ in range(permutations):
                drawn = {tip: labels[rng.randrange(len(labels))] for clade in clades for tip in clade}
                total += _multi_country_gains(clades, drawn)
            return total / permutations

        from_tree = expected(tree_countries)
        from_collection = expected(pool)

        # A tenth of a gain expected by chance means the test cannot see one.
        ceiling = max(from_tree, from_collection)
        if ceiling < 0.1:
            detectable = "no"
            reading = ("the clades are too small, or the sampling too concentrated, for a "
                       "multi-country clade to appear even by chance -- a single-country result "
                       "here is not evidence of local emergence")
        elif observed_multi == 0:
            detectable = "yes"
            reading = (f"chance alone would have produced about {ceiling:.1f} multi-country "
                       f"clade(s) and none were seen, so the confinement is a real result")
        else:
            reading = (f"{observed_multi} multi-country clade(s) observed against about "
                       f"{ceiling:.1f} expected by chance")
            detectable = "yes"

        rows.append(PowerRow(
            determinant, drug_class, len(carriers), len(clades), observed_multi, largest,
            round(from_tree, 3), round(from_collection, 3), detectable, reading))
    return rows


@dataclass(frozen=True)
class PhylogeographySummary:
    output_dir: Path
    determinants: int
    local: int
    cross_border: int
    structure: StructureRow | None
    undetectable: int = 0
    """Determinants for which this tree could not have shown cross-border
    spread even if it existed -- a local result there means nothing."""
    power_tested: int = 0


def _collection_countries(project_root: Path) -> list[str]:
    """Every country in the WHOLE collection, one entry per genome, so its
    composition -- not the tree's -- can be used as a null."""
    epi = read_epi(project_root / "output" / "epidemiology" / "epi_metadata.tsv")
    ids_file = project_root / "non_redundant_genome_ids.txt"
    ids = set(ids_file.read_text(encoding="utf-8").split()) if ids_file.is_file() else set(epi)
    return [country for genome, (country, _year) in epi.items()
            if genome in ids and country and country.strip().lower() not in
            {"", "missing", "not determined", "unknown", "na"}]


def run_phylogeography(project_root: Path,
                       evidence_levels: tuple[str, ...] = DEFAULT_EVIDENCE_LEVELS,
                       min_carriers: int = MIN_CARRIERS,
                       permutations: int = PERMUTATIONS) -> PhylogeographySummary:
    """Reads the same files, tree and exclusion list as the emergence phase,
    so both describe one determinant set."""
    out = project_root / "output" / "resistance_emergence"
    treefile = project_root / "output" / "phylogeny" / "tree.treefile"
    if not treefile.is_file():
        raise FileNotFoundError(f"{treefile} missing -- run Phylogenomics first")
    amr = project_root / "output" / "amr"
    resistance = resistance_by_genome(_read_tsv(amr / "amr_hits.tsv"),
                                      _read_tsv(amr / "point_mutation_calls.tsv"), evidence_levels)
    resistance, _excluded = drop_determinants(
        resistance, read_exclusions(project_root / "input" / EXCLUSIONS_FILE))
    tree = midpoint_root(parse_newick(treefile.read_text(encoding="utf-8")))
    epi = read_epi(project_root / "output" / "epidemiology" / "epi_metadata.tsv")
    rows = determinant_geography(tree, resistance, epi, min_carriers)
    write_rows(rows, out / "determinant_geography.tsv")

    # The same question asked backwards: could this tree have shown spread?
    # The collection's country list comes from the whole project, not the
    # tree, because the tree is a biased subset of it.
    collection = _collection_countries(project_root)
    power = geographic_power(tree, resistance, epi, collection, min_carriers, permutations)
    write_rows(power, out / "geographic_power.tsv")
    structure = country_changes(tree, epi, permutations)
    if structure is not None:
        write_rows([structure], out / "country_structure.tsv")
    return PhylogeographySummary(
        out, len(rows),
        sum(1 for r in rows if r.pattern == "local emergence"),
        sum(1 for r in rows if r.pattern == "cross-border spread"), structure,
        sum(1 for r in power if r.detectable == "no"), len(power))
