from pathlib import Path

from modules.utils.profile_comparison import (
    compare_groups,
    compute_pairwise_similarity,
    write_group_association,
    write_pairwise_similarity,
)


def test_compute_pairwise_similarity_identical_genomes():
    matrix = {"G001": {"x": True, "y": True}, "G002": {"x": True, "y": True}}
    results = compute_pairwise_similarity(matrix)
    assert len(results) == 1
    assert results[0].shared_features == 2
    assert results[0].jaccard_index == 1.0


def test_compute_pairwise_similarity_partial_overlap():
    matrix = {"G001": {"x": True, "y": True}, "G002": {"x": True}}
    results = compute_pairwise_similarity(matrix)
    assert results[0].shared_features == 1
    assert abs(results[0].jaccard_index - 0.5) < 1e-9


def test_write_pairwise_similarity(tmp_path: Path):
    matrix = {"G001": {"x": True}, "G002": {"x": True}}
    results = compute_pairwise_similarity(matrix)
    output = tmp_path / "sim.tsv"
    write_pairwise_similarity(results, output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_a", "genome_b", "shared_features", "jaccard_index"]


def test_compare_groups_detects_enriched_feature():
    matrix = {"G001": {"x": True}, "G002": {"x": True}, "G003": {}, "G004": {}}
    groups = {"G001": True, "G002": True, "G003": False, "G004": False}
    results = compare_groups(matrix, groups, features=("x",))
    assert len(results) == 1
    assert results[0].present_in_group == 2
    assert results[0].present_outside_group == 0


def test_write_group_association(tmp_path: Path):
    matrix = {"G001": {"x": True}, "G002": {}}
    groups = {"G001": True, "G002": False}
    results = compare_groups(matrix, groups, features=("x",))
    output = tmp_path / "assoc.tsv"
    write_group_association(results, output)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "feature"
    assert "x" in lines[1]
