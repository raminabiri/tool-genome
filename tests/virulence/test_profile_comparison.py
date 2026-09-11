from pathlib import Path

from modules.virulence.profile_comparison import (
    compare_virulence_groups,
    compute_pairwise_similarity,
    write_pairwise_similarity,
    write_virulence_group_association,
)


def test_compute_pairwise_similarity_identical_genomes():
    matrix = {
        "G001": {"cagA": True, "vacA": True},
        "G002": {"cagA": True, "vacA": True},
    }
    results = compute_pairwise_similarity(matrix)

    assert len(results) == 1
    assert results[0].shared_features == 2
    assert results[0].jaccard_index == 1.0


def test_compute_pairwise_similarity_partial_overlap():
    matrix = {
        "G001": {"cagA": True, "vacA": True},
        "G002": {"cagA": True},
    }
    results = compute_pairwise_similarity(matrix)

    assert results[0].shared_features == 1
    assert abs(results[0].jaccard_index - 0.5) < 1e-9


def test_compute_pairwise_similarity_no_genes_is_fully_similar():
    matrix = {"G001": {}, "G002": {}}
    results = compute_pairwise_similarity(matrix)
    assert results[0].jaccard_index == 1.0


def test_write_pairwise_similarity(tmp_path: Path):
    matrix = {"G001": {"cagA": True}, "G002": {"cagA": True}}
    results = compute_pairwise_similarity(matrix)

    output = tmp_path / "similarity.tsv"
    write_pairwise_similarity(results, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_a", "genome_b", "shared_features", "jaccard_index"]
    assert lines[1].split("\t")[:3] == ["G001", "G002", "1"]


def test_compare_virulence_groups_detects_enriched_gene():
    matrix = {
        "G001": {"cagA": True},
        "G002": {"cagA": True},
        "G003": {},
        "G004": {},
    }
    groups = {"G001": True, "G002": True, "G003": False, "G004": False}

    results = compare_virulence_groups(matrix, groups, genes=("cagA",))

    assert len(results) == 1
    result = results[0]
    assert result.present_in_group == 2
    assert result.present_outside_group == 0
    assert result.p_value < 0.5


def test_write_virulence_group_association(tmp_path: Path):
    matrix = {"G001": {"cagA": True}, "G002": {}}
    groups = {"G001": True, "G002": False}
    results = compare_virulence_groups(matrix, groups, genes=("cagA",))

    output = tmp_path / "association.tsv"
    write_virulence_group_association(results, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "gene"
    assert "cagA" in lines[1]
