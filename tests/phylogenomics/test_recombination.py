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


def test_summarise_measures_the_union_and_the_typical_branch(tmp_path: Path):
    """Two different numbers, both reported: how much of the alignment was
    imported SOMEWHERE in the tree, and how much a typical branch carries.
    The first is near one for any recombining species; only the second says
    whether a clonal frame survives."""
    out = tmp_path / "output" / OUTPUT_DIR
    out.mkdir(parents=True)
    (out / f"{PREFIX}.per_branch_statistics.csv").write_text(
        "Node\tNumber of SNPs Inside Recombinations\tNumber of SNPs Outside Recombinations\t"
        "Genome Length\tBases in Recombinations Excluding Gaps\n"
        "n1\t60\t40\t1000\t10\n"
        "n2\t60\t40\t1000\t30\n", encoding="utf-8")
    (out / f"{PREFIX}.recombination_predictions.gff").write_text(
        "##gff-version 3\n"
        "x\t.\t.\t1\t4\t.\t.\t.\t.\n"
        "x\t.\t.\t3\t6\t.\t.\t.\t.\n", encoding="utf-8")
    core = tmp_path / "output" / "variants" / "core"
    core.mkdir(parents=True)
    (core / "core.full.aln").write_text(">a\n" + "A" * 10 + "\n>b\n" + "A" * 10 + "\n",
                                        encoding="utf-8")

    summary = summarise(tmp_path)
    assert summary.alignment_sites == 10
    assert summary.recombinant_sites == 6          # union of 1-4 and 3-6, not 4+4
    assert summary.recombinant_fraction == pytest.approx(0.6)
    assert summary.branch_fraction_median == pytest.approx(0.03)
    assert summary.branch_fraction_max == pytest.approx(0.03)
    assert summary.r_over_m == pytest.approx(1.5)
    # the union is 60% but the typical branch imports 3%, so the frame survives
    assert "no usable clonal frame" not in summary.verdict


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


# ---------------------------- the two bugs that produced plausible wrong numbers

def test_the_per_branch_file_is_tab_separated_despite_its_csv_name(tmp_path: Path):
    """Real bug: Gubbins names the file .csv and writes tabs. Reading it as
    CSV put the whole line in one field, every column lookup missed, and r/m
    came out as a clean 0.0 -- a wrong number indistinguishable from a real
    one."""
    path = tmp_path / "gubbins.per_branch_statistics.csv"
    path.write_text(
        "Node\tTotal SNPs\tNumber of SNPs Inside Recombinations\t"
        "Number of SNPs Outside Recombinations\n"
        "n1\t150\t50\t100\n", encoding="utf-8")
    rows = read_per_branch(path)
    assert len(rows) == 1
    assert rows[0]["Number of SNPs Inside Recombinations"] == "50"
    assert r_over_m(rows)[0] == pytest.approx(0.5)


def test_a_genuinely_comma_separated_file_still_parses(tmp_path: Path):
    path = tmp_path / "stats.csv"
    path.write_text("Node,Number of SNPs Inside Recombinations,"
                    "Number of SNPs Outside Recombinations\nn1,30,10\n", encoding="utf-8")
    assert r_over_m(read_per_branch(path))[0] == pytest.approx(3.0)


def test_the_modern_column_spelling_is_read(tmp_path: Path):
    """Gubbins 3.x writes "Number of ..."; the reader only knew "Num of ..."."""
    rows = [{"Number of SNPs Inside Recombinations": "40",
             "Number of SNPs Outside Recombinations": "10"}]
    assert r_over_m(rows)[0] == pytest.approx(4.0)


def test_recombinant_union_merges_overlapping_blocks(tmp_path: Path):
    """Counting every block's length would double-count positions that many
    branches imported, and can exceed the genome length."""
    from modules.phylogenomics.recombination import recombinant_union

    gff = tmp_path / "r.gff"
    gff.write_text("##gff-version 3\n"
                   "x\t.\t.\t1\t100\t.\t.\t.\t.\n"
                   "x\t.\t.\t50\t200\t.\t.\t.\t.\n"      # overlaps the first
                   "x\t.\t.\t500\t600\t.\t.\t.\t.\n", encoding="utf-8")
    assert recombinant_union(gff) == 200 + 101


def test_branch_fractions_use_each_branch_own_genome_length():
    from modules.phylogenomics.recombination import branch_fractions

    rows = [
        {"Genome Length": "1000", "Bases in Recombinations Excluding Gaps": "100"},
        {"Genome Length": "1000", "Bases in Recombinations Excluding Gaps": "500"},
        {"Genome Length": "0", "Bases in Recombinations Excluding Gaps": "5"},  # skipped
    ]
    assert branch_fractions(rows) == [0.1, 0.5]


def test_verdict_rests_on_the_typical_branch_not_the_union():
    """The bug this encodes: a species where almost every position is imported
    somewhere in the tree, but each lineage is nearly clonal, has a perfectly
    usable clonal frame. Judging it on the union said the opposite."""
    assert "not dominant" in verdict(0.0013, 0.024)
    assert "no usable clonal frame" in verdict(0.40, 0.024)
    assert "dominates" in verdict(0.01, 2.5)


def test_pruning_keeps_the_tips_and_collapses_the_rest():
    """The confound this removes: the correction runs on a subsample, so
    comparing its tree against the full one measures the subsampling, not the
    recombination -- a determinant simply falls below the carrier threshold
    and reads as 'changed'."""
    from modules.epidemiology.resistance_emergence import midpoint_root, parse_newick
    from modules.phylogenomics.recombination import prune_tree

    tree = midpoint_root(parse_newick(
        "(((a:0.1,b:0.1):0.2,(c:0.1,d:0.1):0.2):0.3,(e:0.1,f:0.1):0.3);"))
    pruned = prune_tree(tree, {"a", "c", "e"})
    assert set(pruned.tips()) == {"a", "c", "e"}
    # every internal node left behind must still have at least two children
    for node, kids in enumerate(pruned.children):
        assert len(kids) != 1, f"node {node} was left with a single child"


def test_pruning_adds_the_collapsed_branch_lengths_on():
    """A collapsed node's branch must not vanish, or the pruned tree is
    shorter than the clade it stands for."""
    from modules.epidemiology.resistance_emergence import midpoint_root, parse_newick
    from modules.phylogenomics.recombination import prune_tree

    tree = midpoint_root(parse_newick("((a:0.1,b:0.1):0.5,(c:0.1,d:0.1):0.5);"))
    pruned = prune_tree(tree, {"a", "c"})
    tips = pruned.tips()
    total = sum(pruned.length[node] for node in tips.values())
    assert total == pytest.approx(1.2)   # 0.1+0.5 for each surviving tip


def test_pruning_a_tree_to_all_its_tips_changes_nothing():
    from modules.epidemiology.resistance_emergence import midpoint_root, parse_newick
    from modules.phylogenomics.recombination import prune_tree

    tree = midpoint_root(parse_newick("((a:0.1,b:0.1):0.2,(c:0.1,d:0.1):0.2);"))
    pruned = prune_tree(tree, set(tree.tips()))
    assert set(pruned.tips()) == set(tree.tips())
