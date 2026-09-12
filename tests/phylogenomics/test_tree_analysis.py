import io
from pathlib import Path

from Bio import Phylo

from modules.phylogenomics.tree_analysis import (
    assign_clusters,
    build_lineage_assignments,
    load_tree,
    pairwise_patristic_distances,
    write_lineage_assignments,
)

# Real IQ-TREE treefile, captured from an actual run on a real
# core-genome alignment from 4 real H. pylori genomes -- not hand-typed.
REAL_TREEFILE = (
    "(GCA_000008785.1_ASM878v1_genomic:0.2705426792,"
    "(GCA_000011725.1_ASM1172v1_genomic:0.2017379658,"
    "GCA_000013245.1_ASM1324v1_genomic:0.1182172035)96:0.0315573246,"
    "Reference:0.1068591493);"
)


def _real_tree():
    return Phylo.read(io.StringIO(REAL_TREEFILE), "newick")


def test_load_tree_real_file(tmp_path: Path):
    tree_file = tmp_path / "tree.treefile"
    tree_file.write_text(REAL_TREEFILE, encoding="utf-8")

    tree = load_tree(tree_file)

    names = {t.name for t in tree.get_terminals()}
    assert names == {
        "GCA_000008785.1_ASM878v1_genomic", "GCA_000011725.1_ASM1172v1_genomic",
        "GCA_000013245.1_ASM1324v1_genomic", "Reference",
    }


def test_pairwise_patristic_distances_real_tree():
    tree = _real_tree()
    distances = pairwise_patristic_distances(tree)

    key = ("GCA_000013245.1_ASM1324v1_genomic", "Reference")
    assert key in distances
    # The real closest pair in this tree (patristic distance ~0.257),
    # computed directly from the real IQ-TREE branch lengths above.
    assert distances[key] < 0.3
    other_key = ("GCA_000008785.1_ASM878v1_genomic", "GCA_000011725.1_ASM1172v1_genomic")
    assert distances[other_key] > distances[key]


def test_assign_clusters_groups_close_pair_separates_far_ones():
    tree = _real_tree()
    # Real closest pair (~0.257 apart) merges at 0.3; the next-closest
    # pair (~0.32) does not, so the other two taxa stay in their own
    # singleton clusters.
    clusters = assign_clusters(tree, threshold=0.3)

    assert clusters["GCA_000013245.1_ASM1324v1_genomic"] == clusters["Reference"]
    assert clusters["GCA_000008785.1_ASM878v1_genomic"] != clusters["Reference"]
    assert clusters["GCA_000011725.1_ASM1172v1_genomic"] != clusters["Reference"]
    assert len(set(clusters.values())) == 3


def test_assign_clusters_wide_threshold_merges_everything():
    tree = _real_tree()
    clusters = assign_clusters(tree, threshold=10.0)

    assert len(set(clusters.values())) == 1


def test_assign_clusters_zero_threshold_keeps_all_separate():
    tree = _real_tree()
    clusters = assign_clusters(tree, threshold=0.0)

    assert len(set(clusters.values())) == 4


def test_build_lineage_assignments_with_both_thresholds():
    tree = _real_tree()
    assignments = build_lineage_assignments(tree, lineage_threshold=10.0, cluster_threshold=0.3)

    by_id = {a.genome_id: a for a in assignments}
    assert by_id["Reference"].lineage_id == by_id["GCA_000008785.1_ASM878v1_genomic"].lineage_id
    assert by_id["Reference"].cluster_id == by_id["GCA_000013245.1_ASM1324v1_genomic"].cluster_id
    assert by_id["Reference"].cluster_id != by_id["GCA_000008785.1_ASM878v1_genomic"].cluster_id


def test_build_lineage_assignments_without_thresholds_returns_none():
    tree = _real_tree()
    assignments = build_lineage_assignments(tree)

    assert all(a.lineage_id is None and a.cluster_id is None for a in assignments)


def test_write_lineage_assignments_with_metadata(tmp_path: Path):
    tree = _real_tree()
    assignments = build_lineage_assignments(tree, lineage_threshold=10.0, cluster_threshold=0.3)

    output = tmp_path / "lineages.tsv"
    metadata = {"Reference": {"collection_year": "2005"}}
    write_lineage_assignments(assignments, output, metadata)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "lineage_id", "cluster_id", "collection_year"]
    reference_row = next(line for line in lines[1:] if line.startswith("Reference"))
    assert reference_row.endswith("2005")
