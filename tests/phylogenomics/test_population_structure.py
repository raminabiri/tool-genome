"""Population structure: the distances must be exact, the chaining guard must
fire, and a tree with real groups must be found to have them."""

from __future__ import annotations

from io import StringIO
from pathlib import Path

import pytest
from Bio import Phylo

from modules.epidemiology.resistance_emergence import parse_newick
from modules.phylogenomics.population_structure import (
    CurveRow,
    adjusted_rand,
    all_pairs_patristic,
    chaining_report,
    clusters_at,
    geography_concordance,
    groups_at,
    is_country,
    linkage_curve,
    pick_groups,
    pick_threshold,
    read_continents,
    run_population_structure,
    sampling_bias,
    silhouette_curve,
    square_matrix,
)

SMALL = "(((A:0.1,B:0.2):0.3,(C:0.05,D:0.15):0.25):0.1,(E:0.4,F:0.1):0.2);"


def _bio_distances(newick: str) -> dict[tuple[str, str], float]:
    tree = Phylo.read(StringIO(newick), "newick")
    tips = tree.get_terminals()
    out = {}
    for i, a in enumerate(tips):
        for b in tips[i + 1:]:
            out[tuple(sorted((a.name, b.name)))] = round(tree.distance(a, b), 9)
    return out


def test_patristic_distances_match_biopython():
    """The fast all-pairs walk must agree with Bio.Phylo pair by pair -- this
    is the one place a wrong number would silently poison everything after."""
    names, left, right, dist = all_pairs_patristic(parse_newick(SMALL))
    mine = {tuple(sorted((names[l], names[r]))): round(float(d), 9)
            for l, r, d in zip(left, right, dist)}
    assert mine == _bio_distances(SMALL)


def test_every_pair_is_visited_exactly_once():
    names, left, _right, dist = all_pairs_patristic(parse_newick(SMALL))
    assert len(dist) == len(names) * (len(names) - 1) // 2


def test_linkage_curve_ends_in_one_cluster():
    names, left, right, dist = all_pairs_patristic(parse_newick(SMALL))
    curve = linkage_curve(len(names), left, right, dist)
    assert curve[0].clusters == len(names)
    assert curve[-1].clusters == 1
    assert [row.clusters for row in curve] == sorted((r.clusters for r in curve), reverse=True)


def test_clusters_at_threshold_groups_the_close_pairs():
    names, left, right, dist = all_pairs_patristic(parse_newick(SMALL))
    groups = clusters_at(names, left, right, dist, 0.4)
    assert groups["A"] == groups["B"]
    assert groups["C"] == groups["D"]
    assert groups["A"] != groups["C"]


def test_chaining_guard_refuses_a_one_versus_rest_split():
    """A plateau whose largest group holds most of the data is chaining, and
    pick_threshold must return nothing rather than dress it up as lineages."""
    curve = [CurveRow(0.0, 100, 1, 100), CurveRow(0.5, 3, 97, 1), CurveRow(0.9, 1, 100, 0)]
    assert pick_threshold(curve, (2, 40), n_tips=100) is None
    assert pick_threshold(curve, (2, 40)) is not None  # n_tips unset = guard off
    assert "chains" in chaining_report(curve, (2, 40), 100)


def test_chaining_report_passes_a_balanced_tree():
    curve = [CurveRow(0.0, 100, 1, 100), CurveRow(0.5, 4, 30, 0), CurveRow(0.9, 1, 100, 0)]
    assert "usable" in chaining_report(curve, (2, 40), 100)


def test_average_linkage_finds_two_real_groups():
    """Two tight clades joined by a long branch: average linkage must split
    them, and the silhouette must say the split is good."""
    left_clade = ",".join(f"L{i}:0.01" for i in range(6))
    right_clade = ",".join(f"R{i}:0.01" for i in range(6))
    newick = f"(({left_clade}):0.5,({right_clade}):0.5);"
    names, l, r, d = all_pairs_patristic(parse_newick(newick))
    matrix = square_matrix(len(names), l, r, d)
    curve = silhouette_curve(matrix, range(2, 6))
    choice = pick_groups("lineage", curve)
    assert choice is not None
    assert choice.groups == 2
    assert choice.silhouette > 0.5
    groups = groups_at(names, matrix, 2)
    assert len({groups[f"L{i}"] for i in range(6)}) == 1
    assert groups["L0"] != groups["R0"]


def test_pick_groups_refuses_an_all_in_one_partition():
    from modules.phylogenomics.population_structure import SilhouetteRow
    curve = [SilhouetteRow(2, 0.99, 99, 0.99, 0), SilhouetteRow(3, 0.10, 50, 0.50, 0)]
    choice = pick_groups("lineage", curve)
    assert choice.groups == 3  # the 0.99 score is on a 1-vs-rest split
    assert "no clear separation" in choice.reason


def test_adjusted_rand_is_one_for_identical_partitions_and_zero_for_chance():
    assert adjusted_rand(list("aabb"), list("xxyy")) == pytest.approx(1.0)
    assert adjusted_rand(list("aabb"), list("xyxy")) < 0.1


def test_geography_concordance_reports_without_metadata():
    row = geography_concordance("lineage", {"g1": "1", "g2": "2"}, {})
    assert row.adjusted_rand == 0.0
    assert "cannot test" in row.verdict


def test_placeholder_country_values_are_not_countries():
    assert not is_country("missing")
    assert not is_country("not determined")
    assert not is_country("")
    assert is_country("Iran")


def test_continent_table_covers_its_countries_once():
    continents = read_continents()
    assert continents["Iran"] == "Asia"
    assert continents["Brazil"] == "South America"
    assert len(set(continents.values())) == 6


def test_sampling_bias_names_the_countries_the_tree_dropped():
    """The tree is a subset; a country the subset lost cannot carry a
    geographic claim, and the row has to say so."""
    country_of = {f"a{i}": "Bhutan" for i in range(10)}
    country_of.update({f"b{i}": "Spain" for i in range(10)})
    all_ids = set(country_of)
    tree_ids = {f"b{i}" for i in range(10)}
    rows = {row.country: row for row in sampling_bias(all_ids, tree_ids, country_of)}
    assert rows["Bhutan"].genomes_in_tree == 0
    assert "dropped from the tree entirely" in rows["Bhutan"].note
    assert rows["Spain"].representation_ratio == pytest.approx(2.0)
    assert "over-represented" in rows["Spain"].note


def test_placeholder_countries_are_left_out_of_the_bias_table():
    country_of = {"g1": "missing", "g2": "not determined", "g3": "Iran"}
    rows = sampling_bias(set(country_of), {"g3"}, country_of)
    assert [row.country for row in rows] == ["Iran"]


def test_bare_project_returns_none(tmp_path: Path):
    assert run_population_structure(tmp_path) is None


def test_runs_end_to_end_in_a_project(tmp_path: Path):
    phylo = tmp_path / "output" / "phylogeny"
    phylo.mkdir(parents=True)
    left_clade = ",".join(f"L{i}:0.01" for i in range(8))
    right_clade = ",".join(f"R{i}:0.01" for i in range(8))
    (phylo / "tree.treefile").write_text(f"(({left_clade}):0.5,({right_clade}):0.5);\n")

    epi = tmp_path / "output" / "epidemiology"
    epi.mkdir(parents=True)
    lines = ["genome_id\tcollection_date\tdecimal_year\tgeo_location\tcountry"]
    for i in range(8):
        lines.append(f"L{i}\t\t\tSpain\tSpain")
        lines.append(f"R{i}\t\t\tJapan\tJapan")
    (epi / "epi_metadata.tsv").write_text("\n".join(lines) + "\n")

    summary = run_population_structure(tmp_path)
    assert summary is not None
    assert summary.tips == 16
    assert summary.lineage.groups == 2
    assert summary.concordance[0].adjusted_rand == pytest.approx(1.0)
    assert (phylo / "lineage_assignments.tsv").is_file()
    assert (phylo / "sampling_bias.tsv").is_file()
    assert (phylo / "silhouette_curve.tsv").is_file()

    assigned = (phylo / "lineage_assignments.tsv").read_text().splitlines()
    assert len(assigned) == 17  # header + 16 genomes, none left blank
    assert all(line.split("\t")[1] for line in assigned[1:])
