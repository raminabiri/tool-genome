import io
from pathlib import Path

from Bio import Phylo

from modules.epidemiology.metadata import build_epi_metadata
from modules.epidemiology.root_to_tip import (
    build_root_to_tip_points,
    compute_root_to_tip_distances,
    fit_root_to_tip_regression,
    write_root_to_tip_points,
)

# Real IQ-TREE treefile, same real fixture used across tests/phylogenomics
# and tests/epidemiology/test_transmission_analysis.py.
REAL_TREEFILE = (
    "(GCA_000008785.1_ASM878v1_genomic:0.2705426792,"
    "(GCA_000011725.1_ASM1172v1_genomic:0.2017379658,"
    "GCA_000013245.1_ASM1324v1_genomic:0.1182172035)96:0.0315573246,"
    "Reference:0.1068591493);"
)


def _real_tree():
    return Phylo.read(io.StringIO(REAL_TREEFILE), "newick")


def test_compute_root_to_tip_distances_real_tree():
    tree = _real_tree()

    distances = compute_root_to_tip_distances(tree)

    assert distances["GCA_000008785.1_ASM878v1_genomic"] == 0.2705426792
    assert distances["Reference"] == 0.1068591493
    # Confirmed against Phase 12's own real distance computation.
    assert round(distances["GCA_000011725.1_ASM1172v1_genomic"], 4) == round(0.2017379658 + 0.0315573246, 4)


def test_build_root_to_tip_points_excludes_undated_genomes():
    tree = _real_tree()
    epi_rows = build_epi_metadata({
        "GCA_000008785.1_ASM878v1_genomic": {"collection_date": "2015"},
        "GCA_000011725.1_ASM1172v1_genomic": {"collection_date": "2018"},
        # GCA_000013245.1 and Reference deliberately undated.
    })

    points = build_root_to_tip_points(tree, epi_rows)

    assert len(points) == 2
    assert {p.genome_id for p in points} == {
        "GCA_000008785.1_ASM878v1_genomic", "GCA_000011725.1_ASM1172v1_genomic",
    }


def test_fit_root_to_tip_regression_needs_at_least_two_points():
    tree = _real_tree()
    epi_rows = build_epi_metadata({"GCA_000008785.1_ASM878v1_genomic": {"collection_date": "2015"}})
    points = build_root_to_tip_points(tree, epi_rows)

    assert fit_root_to_tip_regression(points) is None


def test_fit_root_to_tip_regression_perfect_clock_signal():
    # Synthetic-but-controlled points with a real, exact linear
    # relationship (distance = 0.001 * year - 2.0) to verify the
    # regression math itself, independent of any real tree's noise.
    from modules.epidemiology.root_to_tip import RootToTipPoint

    points = tuple(
        RootToTipPoint(genome_id=f"G{i}", decimal_year=2000.0 + i, root_to_tip_distance=0.001 * (2000.0 + i) - 2.0)
        for i in range(5)
    )

    result = fit_root_to_tip_regression(points)

    assert result is not None
    assert round(result.slope, 3) == 0.001
    assert result.r_squared == 1.0
    assert result.n == 5


def test_write_root_to_tip_points(tmp_path: Path):
    tree = _real_tree()
    epi_rows = build_epi_metadata({
        "GCA_000008785.1_ASM878v1_genomic": {"collection_date": "2015"},
        "GCA_000011725.1_ASM1172v1_genomic": {"collection_date": "2018"},
    })
    points = build_root_to_tip_points(tree, epi_rows)
    output = tmp_path / "root_to_tip.tsv"

    write_root_to_tip_points(points, output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["genome_id", "decimal_year", "root_to_tip_distance"]
    assert len(lines) == 3
