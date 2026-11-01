from pathlib import Path

from modules.amr.association import (
    assess_amr_phenotype_association,
    fisher_exact_greater_p,
    write_amr_association,
)


def test_fisher_exact_perfect_association_gives_low_p():
    # gene present <-> phenotype positive, perfectly separated
    p = fisher_exact_greater_p(a=5, b=0, c=0, d=5)
    assert p < 0.01


def test_fisher_exact_no_association_gives_high_p():
    # even split: no relationship between gene presence and phenotype
    p = fisher_exact_greater_p(a=5, b=5, c=5, d=5)
    assert p > 0.4


def test_fisher_exact_empty_table_returns_one():
    assert fisher_exact_greater_p(0, 0, 0, 0) == 1.0


def test_assess_association_across_genes():
    matrix = {
        "G1": {"geneA": True},
        "G2": {"geneA": True},
        "G3": {},
        "G4": {},
    }
    phenotypes = {"G1": True, "G2": True, "G3": False, "G4": False}

    results = assess_amr_phenotype_association(matrix, phenotypes)

    assert len(results) == 1
    result = results[0]
    assert result.gene == "geneA"
    assert result.present_and_positive == 2
    assert result.present_and_negative == 0
    assert result.absent_and_positive == 0
    assert result.absent_and_negative == 2
    assert result.p_value < 0.2


def test_write_amr_association(tmp_path: Path):
    matrix = {"G1": {"geneA": True}, "G2": {}}
    phenotypes = {"G1": True, "G2": False}
    results = assess_amr_phenotype_association(matrix, phenotypes)

    output = tmp_path / "association.tsv"
    write_amr_association(results, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[0] == "gene"
    assert "geneA" in lines[1]


def test_fisher_exact_handles_thousands_of_genomes():
    # 9,480 genomes: binomial terms far beyond float range.
    import math
    from scipy.stats import fisher_exact
    a, b, c, d = 3000, 1700, 1500, 3280
    p = fisher_exact_greater_p(a, b, c, d)
    assert 0.0 <= p <= 1.0
    assert math.isclose(p, fisher_exact([[a, b], [c, d]], alternative="greater")[1], rel_tol=1e-9)
    assert math.isclose(fisher_exact_greater_p(40, 4700, 45, 4695),
                        fisher_exact([[40, 4700], [45, 4695]], alternative="greater")[1], rel_tol=1e-9)
