from modules.epidemiology.phylogeography import (
    country_changes,
    determinant_geography,
    fitch_multistate,
)
from modules.epidemiology.resistance_emergence import midpoint_root, parse_newick


def _tree(names: list[str]):
    level = [f"{n}:1" for n in names]
    while len(level) > 1:
        level = [f"({level[i]},{level[i + 1]}):1" for i in range(0, len(level), 2)]
    return midpoint_root(parse_newick(level[0].rsplit(":", 1)[0] + ";"))


def test_fitch_multistate_counts_the_minimum_number_of_changes():
    tree = _tree(["g0", "g1", "g2", "g3"])
    tips = tree.tips()
    # Two clean blocks: one change separates them.
    blocks = {tips["g0"]: "Iran", tips["g1"]: "Iran", tips["g2"]: "Japan", tips["g3"]: "Japan"}
    assert fitch_multistate(tree, blocks) == 1
    # Alternating tips need more changes than two blocks of the same labels.
    mixed = {tips["g0"]: "Iran", tips["g1"]: "Japan", tips["g2"]: "Iran", tips["g3"]: "Japan"}
    assert fitch_multistate(tree, mixed) > fitch_multistate(tree, blocks)
    # One country everywhere needs none.
    assert fitch_multistate(tree, {node: "Iran" for node in tips.values()}) == 0


def test_fitch_multistate_ignores_tips_without_a_country():
    tree = _tree(["g0", "g1", "g2", "g3"])
    tips = tree.tips()
    # g2/g3 unknown: the known tips agree, so nothing changes.
    assert fitch_multistate(tree, {tips["g0"]: "Iran", tips["g1"]: "Iran"}) == 0


def test_country_changes_compares_the_tree_with_shuffled_countries():
    names = [f"g{i}" for i in range(16)]
    tree = _tree(names)
    tips = tree.tips()
    # Geographic blocks: far fewer changes than any shuffle.
    epi = {name: ("Iran" if index < 8 else "Japan", "") for index, name in enumerate(names)}
    row = country_changes(tree, epi, permutations=50)
    assert (row.tips_with_country, row.countries) == (16, 2)
    assert row.country_changes == 1
    assert row.expected_changes_random > row.country_changes
    assert row.p_structured < 0.05
    assert country_changes(tree, {}, permutations=10) is None


def test_determinant_geography_separates_local_emergence_from_cross_border_spread():
    names = [f"g{i}" for i in range(16)]
    tree = _tree(names)
    epi = {name: ("Iran" if index < 8 else "Japan", "") for index, name in enumerate(names)}
    resistance = {
        # Five carriers, all in one block and one country: local.
        **{f"g{i}": {"MACROLIDE": {"local_mut"}} for i in range(5)},
    }
    rows = {r.determinant: r for r in determinant_geography(tree, resistance, epi, min_carriers=5)}
    assert rows["local_mut"].countries == 1
    assert rows["local_mut"].gains_multi_country == 0
    assert rows["local_mut"].pattern == "local emergence"

    # With the countries interleaved instead of blocked, a clade of two
    # neighbouring tips already holds both: carriage crossed the border.
    interleaved = {name: ("Iran" if index % 2 == 0 else "Japan", "")
                   for index, name in enumerate(names)}
    spread = {f"g{i}": {"MACROLIDE": {"spread_mut"}} for i in range(5)}
    rows = {r.determinant: r for r in determinant_geography(tree, spread, interleaved, min_carriers=5)}
    row = rows["spread_mut"]
    assert row.countries == 2
    assert row.gains_multi_country >= 1
    assert "Iran" in row.largest_multi_country_countries
    assert row.pattern in ("cross-border spread", "mixed")


def test_a_determinant_whose_carriers_have_no_country_is_not_called_local():
    names = [f"g{i}" for i in range(16)]
    tree = _tree(names)
    carried = {f"g{i}": {"MACROLIDE": {"unknown_mut"}} for i in range(5)}
    rows = determinant_geography(tree, carried, {}, min_carriers=5)
    assert [r.pattern for r in rows] == ["no country metadata"]
    assert rows[0].countries == 0
