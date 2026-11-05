"""Recombination: the numbers must be computed the way the docstring claims,
and the comparison must report a changed answer rather than smooth it over."""

from __future__ import annotations

from pathlib import Path

import pytest

from modules.phylogenomics.recombination import (
    NO_CLONAL_FRAME,
    OUTPUT_DIR,
    PREFIX,
    OriginComparison,
    alignment_shape,
    compare_origins,
    count_blocks,
    gubbins_command,
    r_over_m,
    read_per_branch,
    run_gubbins,
    summarise,
    verdict,
    write_comparison,
)


def test_command_uses_the_full_alignment_and_a_cheap_tree_builder():
    """Gubbins rebuilds the tree every iteration, so the builder choice is
    what decides whether the run finishes at all."""
    command = gubbins_command(Path("core.full.aln"), Path("out"), 12, "fasttree", 5)
    assert command[0] == "run_gubbins.py"
    assert command[-1] == "core.full.aln"
    assert "--tree-builder" in command and command[command.index("--tree-builder") + 1] == "fasttree"
    assert command[command.index("--threads") + 1] == "12"


def test_r_over_m_sums_before_dividing():
    """Averaging per-branch ratios would let a branch with one substitution
    outvote a branch with a thousand."""
    rows = [
        {"Num of SNPs Inside Recombinations": "100", "Num of SNPs Outside Recombinations": "50"},
        {"Num of SNPs Inside Recombinations": "2", "Num of SNPs Outside Recombinations": "1"},
    ]
    ratio, counted = r_over_m(rows)
    assert ratio == pytest.approx(102 / 51)
    assert counted == 2


def test_r_over_m_reads_the_older_column_names():
    rows = [{"Num of Substitutions Inside Recombinations": "30",
             "Num of Substitutions Outside Recombinations": "10"}]
    assert r_over_m(rows)[0] == pytest.approx(3.0)


def test_r_over_m_handles_no_point_mutations():
    assert r_over_m([{"Num of SNPs Inside Recombinations": "5",
                      "Num of SNPs Outside Recombinations": "0"}])[0] == float("inf")
    assert r_over_m([])[0] == 0.0


def test_verdict_calls_a_missing_clonal_frame_what_it_is():
    """The point of the threshold: once most of the alignment is imported,
    a cleaner tree is not what you have -- you have no tree."""
    assert "no usable clonal frame" in verdict(NO_CLONAL_FRAME + 0.1, 0.4)
    assert "dominates" in verdict(0.1, 2.0)
    assert "not dominant" in verdict(0.05, 0.3)
    assert verdict(0.0, 0.0) == "no recombination detected"


def test_alignment_shape_streams_without_loading(tmp_path: Path):
    """These alignments are gigabytes; reading one into memory would kill the
    process it runs in."""
    path = tmp_path / "a.aln"
    path.write_text(">a\nACGT\nACGT\n>b\nACGTACGT\n>c\nACGTACGT\n", encoding="utf-8")
    assert alignment_shape(path) == (3, 8)
    assert alignment_shape(tmp_path / "missing.aln") == (0, 0)


def test_count_blocks_ignores_gff_headers(tmp_path: Path):
    gff = tmp_path / "r.gff"
    gff.write_text("##gff-version 3\n##sequence-region x\nx\t.\t.\t1\t9\t.\t.\t.\t.\n"
                   "x\t.\t.\t20\t30\t.\t.\t.\t.\n", encoding="utf-8")
    assert count_blocks(gff) == 2
    assert count_blocks(tmp_path / "none.gff") == 0


def test_run_gubbins_refuses_without_the_full_alignment(tmp_path: Path):
    messages = []
    assert run_gubbins(tmp_path, log=messages.append) is None
    assert any("missing" in m for m in messages)


def test_run_gubbins_reuses_a_finished_run(tmp_path: Path):
    """A finished run must never be repeated by accident -- it costs days."""
    alignment = tmp_path / "output" / "variants" / "core" / "core.full.aln"
    alignment.parent.mkdir(parents=True)
    alignment.write_text(">a\nACGT\n", encoding="utf-8")
    out = tmp_path / "output" / OUTPUT_DIR
    out.mkdir(parents=True)
    (out / f"{PREFIX}.done").write_text("", encoding="utf-8")
    messages = []
    assert run_gubbins(tmp_path, log=messages.append) == out
    assert any("reusing" in m for m in messages)


def test_summarise_returns_none_without_statistics(tmp_path: Path):
    assert summarise(tmp_path) is None


def test_summarise_reports_the_fraction_removed(tmp_path: Path):
    out = tmp_path / "output" / OUTPUT_DIR
    out.mkdir(parents=True)
    (out / f"{PREFIX}.per_branch_statistics.csv").write_text(
        "Node,Num of SNPs Inside Recombinations,Num of SNPs Outside Recombinations\n"
        "n1,60,40\n", encoding="utf-8")
    (out / f"{PREFIX}.filtered_polymorphic_sites.fasta").write_text(
        ">a\nACGT\n>b\nACGT\n", encoding="utf-8")
    core = tmp_path / "output" / "variants" / "core"
    core.mkdir(parents=True)
    (core / "core.full.aln").write_text(">a\n" + "A" * 10 + "\n>b\n" + "A" * 10 + "\n",
                                        encoding="utf-8")
    summary = summarise(tmp_path)
    assert summary.alignment_sites == 10
    assert summary.recombinant_sites == 6
    assert summary.recombinant_fraction == pytest.approx(0.6)
    assert summary.r_over_m == pytest.approx(1.5)
    assert "no usable clonal frame" in summary.verdict


def test_compare_origins_needs_both_trees(tmp_path: Path):
    assert compare_origins(tmp_path) == []


def test_comparison_table_round_trips(tmp_path: Path):
    rows = [OriginComparison("rrl_A2143G", "MACROLIDE", 222, 210, 172, 9, -163,
                             "0.005", "0.6", "repeated emergence", "clonal spread",
                             "changes under the correction")]
    out = tmp_path / "c.tsv"
    write_comparison(rows, out)
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "determinant"
    assert "changes under the correction" in lines[1]


def test_empty_comparison_writes_an_empty_file_not_a_header(tmp_path: Path):
    out = tmp_path / "c.tsv"
    write_comparison([], out)
    assert out.read_text(encoding="utf-8") == ""


def test_read_per_branch_tolerates_a_missing_file(tmp_path: Path):
    assert read_per_branch(tmp_path / "nope.csv") == []
