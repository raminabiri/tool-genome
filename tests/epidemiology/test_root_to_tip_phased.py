from pathlib import Path

from modules.epidemiology.root_to_tip import run_temporal_signal


def _project(tmp_path: Path, clocklike: bool) -> Path:
    """Eight tips. With clocklike=True a tip's distance from the root grows
    with its sampling year; otherwise the years are scrambled against it."""
    root = tmp_path / ("clock" if clocklike else "noise")
    (root / "output" / "phylogeny").mkdir(parents=True)
    (root / "output" / "epidemiology").mkdir(parents=True)
    # A ladder: g0 shortest from the root, g7 longest.
    newick = "g0:1"
    for index in range(1, 8):
        newick = f"({newick},g{index}:{index + 1}):1"
    (root / "output" / "phylogeny" / "tree.treefile").write_text(newick + ";")
    years = list(range(2000, 2008)) if clocklike else [2003, 2001, 2007, 2000, 2005, 2002, 2006, 2004]
    lines = ["genome_id\tcollection_date\tdecimal_year\tgeo_location\tcountry"]
    for index, year in enumerate(years):
        lines.append(f"g{index}\t{year}-01-01\t{year}.0\t\tIran")
    (root / "output" / "epidemiology" / "epi_metadata.tsv").write_text("\n".join(lines) + "\n")
    return root


def test_a_clocklike_tree_is_reported_as_datable(tmp_path):
    summary = run_temporal_signal(_project(tmp_path, clocklike=True))
    assert summary.dated_tips == 8
    assert summary.slope_per_year > 0
    assert summary.r_squared > 0.2
    assert summary.verdict == "clock-like enough for dating"
    assert (summary.output_file.parent / "temporal_signal.tsv").is_file()


def test_scrambled_dates_are_reported_as_no_signal(tmp_path):
    summary = run_temporal_signal(_project(tmp_path, clocklike=False))
    assert summary.r_squared < 0.2
    assert "do not date" in summary.verdict or summary.verdict == "weak"


def test_a_project_without_a_tree_or_dates_gets_nothing(tmp_path):
    bare = tmp_path / "bare"
    (bare / "output").mkdir(parents=True)
    assert run_temporal_signal(bare) is None
