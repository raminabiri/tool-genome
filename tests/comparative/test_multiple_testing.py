from pathlib import Path

from modules.comparative.multiple_testing import correct_p_values, write_corrected_p_values


def test_correct_p_values_empty_returns_empty():
    assert correct_p_values(()) == ()


def test_bonferroni_correction_real_example():
    # 5 tests: bonferroni = min(p * 5, 1.0) for each.
    values = (("a", 0.005), ("b", 0.011), ("c", 0.02), ("d", 0.04), ("e", 0.13))

    results = correct_p_values(values)

    by_label = {r.label: r for r in results}
    assert round(by_label["a"].bonferroni, 5) == 0.025
    assert round(by_label["b"].bonferroni, 5) == 0.055
    assert round(by_label["c"].bonferroni, 5) == 0.1
    assert round(by_label["d"].bonferroni, 5) == 0.2
    assert round(by_label["e"].bonferroni, 5) == 0.65


def test_bonferroni_correction_caps_at_one():
    values = (("a", 0.5), ("b", 0.5), ("c", 0.5))

    results = correct_p_values(values)

    assert all(r.bonferroni == 1.0 for r in results)


def test_benjamini_hochberg_real_hand_computed_example():
    # Hand-computed reference values (matches R's p.adjust(method="BH")
    # for this exact input): raw p*n/rank taken as a running minimum
    # from the largest rank down.
    values = (("a", 0.005), ("b", 0.011), ("c", 0.02), ("d", 0.04), ("e", 0.13))

    results = correct_p_values(values)

    by_label = {r.label: r for r in results}
    assert round(by_label["a"].benjamini_hochberg, 5) == 0.025
    assert round(by_label["b"].benjamini_hochberg, 5) == 0.0275
    assert round(by_label["c"].benjamini_hochberg, 5) == round(0.02 * 5 / 3, 5)
    assert round(by_label["d"].benjamini_hochberg, 5) == 0.05
    assert round(by_label["e"].benjamini_hochberg, 5) == 0.13


def test_benjamini_hochberg_is_monotonic_nondecreasing_in_rank_order():
    values = (("a", 0.001), ("b", 0.5), ("c", 0.01), ("d", 0.3), ("e", 0.2))

    results = correct_p_values(values)

    ordered = sorted(results, key=lambda r: r.p_value)
    bh_values = [r.benjamini_hochberg for r in ordered]
    assert bh_values == sorted(bh_values)


def test_write_corrected_p_values(tmp_path: Path):
    results = correct_p_values((("geneA", 0.01), ("geneB", 0.2)))
    output = tmp_path / "corrected.tsv"

    write_corrected_p_values(results, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["label", "p_value", "bonferroni", "benjamini_hochberg"]
    assert len(lines) == 3
