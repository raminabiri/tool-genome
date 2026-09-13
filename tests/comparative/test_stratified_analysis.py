from pathlib import Path

from modules.comparative.stratified_analysis import (
    Stratum,
    build_strata,
    mantel_haenszel_test,
    write_mantel_haenszel_results,
)


def test_build_strata_computes_real_2x2_counts():
    matrix = {
        "G001": {"geneX": True}, "G002": {"geneX": True},
        "G003": {"geneX": False}, "G004": {"geneX": False},
    }
    groups = {"G001": True, "G002": False, "G003": True, "G004": False}
    strata_by_genome = {"G001": "lineageA", "G002": "lineageA", "G003": "lineageB", "G004": "lineageB"}

    strata = build_strata(matrix, "geneX", groups, strata_by_genome)

    by_name = {s.name: s for s in strata}
    assert by_name["lineageA"].a == 1  # present + in-group
    assert by_name["lineageA"].b == 1  # present + outside group
    assert by_name["lineageB"].c == 1  # absent + in-group
    assert by_name["lineageB"].d == 1  # absent + outside group


def test_build_strata_ignores_genomes_not_in_groups():
    matrix = {"G001": {"geneX": True}}
    groups: dict = {}
    strata_by_genome = {"G001": "lineageA"}

    strata = build_strata(matrix, "geneX", groups, strata_by_genome)

    assert strata == ()


def test_mantel_haenszel_returns_none_with_no_usable_strata():
    assert mantel_haenszel_test("geneX", ()) is None


def test_mantel_haenszel_no_real_association_gives_high_p_value():
    # Two strata, each with identical presence rate in-group and
    # outside-group (50% either way) -- no real association anywhere.
    strata = (
        Stratum("lineageA", a=10, b=10, c=10, d=10),
        Stratum("lineageB", a=8, b=8, c=8, d=8),
    )

    result = mantel_haenszel_test("geneX", strata)

    assert result is not None
    assert result.p_value > 0.9
    assert result.strata_used == 2


def test_mantel_haenszel_strong_consistent_association_gives_low_p_value():
    # Two strata, each showing the SAME strong real association
    # (feature almost always present in-group, almost never outside).
    strata = (
        Stratum("lineageA", a=18, b=2, c=2, d=18),
        Stratum("lineageB", a=16, b=1, c=1, d=16),
    )

    result = mantel_haenszel_test("geneX", strata)

    assert result is not None
    assert result.p_value < 0.01
    assert result.pooled_odds_ratio is not None
    assert result.pooled_odds_ratio > 1.0


def test_mantel_haenszel_ignores_single_genome_strata():
    strata = (Stratum("lineageA", a=1, b=0, c=0, d=0),)

    result = mantel_haenszel_test("geneX", strata)

    assert result is None


def test_write_mantel_haenszel_results(tmp_path: Path):
    strata = (Stratum("lineageA", a=18, b=2, c=2, d=18), Stratum("lineageB", a=16, b=1, c=1, d=16))
    result = mantel_haenszel_test("geneX", strata)
    output = tmp_path / "mh_results.tsv"

    write_mantel_haenszel_results((result,), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["feature", "pooled_odds_ratio", "chi_square", "p_value", "strata_used"]
    assert lines[1].startswith("geneX\t")
