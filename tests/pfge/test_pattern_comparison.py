from __future__ import annotations

from pathlib import Path

from modules.pfge.enzyme_digest import FragmentResult
from modules.pfge.pattern_comparison import (
    group_by_pattern,
    patterns_similar,
    write_pattern_groups,
)


def test_patterns_similar_identical():
    assert patterns_similar((100, 200, 300), (100, 200, 300))


def test_patterns_similar_within_tolerance():
    assert patterns_similar((1000, 500), (1005, 497), tolerance_percent=1.0)


def test_patterns_similar_outside_tolerance():
    assert not patterns_similar((1000, 500), (1050, 500), tolerance_percent=1.0)


def test_patterns_similar_different_fragment_count():
    assert not patterns_similar((100, 200, 300), (100, 500))


def test_patterns_similar_handles_zero_length():
    assert patterns_similar((0,), (0,))


def test_group_by_pattern_collapses_identical_patterns():
    results = (
        FragmentResult("g1", "NotI", (1000, 500)),
        FragmentResult("g2", "NotI", (1000, 500)),
        FragmentResult("g3", "NotI", (700, 300)),
    )
    groups = group_by_pattern(results)
    assert len(groups) == 2
    assert groups[0].representative.genome_id == "g1"
    assert groups[0].member_genome_ids == ("g1", "g2")
    assert groups[0].size == 2
    assert groups[1].representative.genome_id == "g3"
    assert groups[1].member_genome_ids == ("g3",)


def test_group_by_pattern_respects_tolerance():
    results = (
        FragmentResult("g1", "NotI", (1000,)),
        FragmentResult("g2", "NotI", (1005,)),
        FragmentResult("g3", "NotI", (1200,)),
    )
    groups = group_by_pattern(results, tolerance_percent=1.0)
    assert len(groups) == 2
    assert groups[0].member_genome_ids == ("g1", "g2")
    assert groups[1].member_genome_ids == ("g3",)


def test_group_by_pattern_empty_input():
    assert group_by_pattern(()) == ()


def test_write_pattern_groups(tmp_path: Path):
    results = (
        FragmentResult("g1", "NotI", (1000, 500)),
        FragmentResult("g2", "NotI", (1000, 500)),
    )
    groups = group_by_pattern(results)
    output = tmp_path / "pattern_groups_NotI.tsv"
    write_pattern_groups(groups, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == [
        "pattern_group", "representative_genome_id", "member_count", "member_genome_ids",
    ]
    assert lines[1] == "1\tg1\t2\tg1,g2"
