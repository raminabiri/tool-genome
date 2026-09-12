import io

from Bio import Phylo

from modules.phylogenomics.iqtree_screen import IQTreeResult
from modules.phylogenomics.phylogeny_qc import PhylogenyQCCriteria, assess_phylogeny_quality

REAL_TREEFILE = (
    "(GCA_000008785.1_ASM878v1_genomic:0.2705426792,"
    "(GCA_000011725.1_ASM1172v1_genomic:0.2017379658,"
    "GCA_000013245.1_ASM1324v1_genomic:0.1182172035)96:0.0315573246,"
    "Reference:0.1068591493);"
)


def _real_tree():
    return Phylo.read(io.StringIO(REAL_TREEFILE), "newick")


def test_passes_with_successful_execution_no_criteria():
    result = IQTreeResult(executed=True, returncode=0, stderr="")
    qc = assess_phylogeny_quality(result, "TVM+ASC")

    assert qc.passed is True
    assert qc.reasons == ()


def test_fails_when_not_executed():
    qc = assess_phylogeny_quality(None, None)
    assert qc.passed is False
    assert "iqtree_not_executed" in qc.reasons
    assert "no_best_fit_model" in qc.reasons


def test_fails_when_returncode_nonzero():
    result = IQTreeResult(executed=True, returncode=1, stderr="boom")
    qc = assess_phylogeny_quality(result, "TVM+ASC")
    assert qc.passed is False
    assert "iqtree_not_executed" in qc.reasons


def test_flags_low_mean_bootstrap_when_threshold_set():
    result = IQTreeResult(executed=True, returncode=0, stderr="")
    tree = _real_tree()  # real single internal node has confidence=96

    qc = assess_phylogeny_quality(
        result, "TVM+ASC", tree, PhylogenyQCCriteria(min_mean_bootstrap=99.0),
    )

    assert qc.passed is False
    assert "mean_bootstrap_below_threshold" in qc.reasons


def test_passes_bootstrap_threshold_when_met():
    result = IQTreeResult(executed=True, returncode=0, stderr="")
    tree = _real_tree()

    qc = assess_phylogeny_quality(
        result, "TVM+ASC", tree, PhylogenyQCCriteria(min_mean_bootstrap=90.0, min_min_bootstrap=90.0),
    )

    assert qc.passed is True


def test_no_bootstrap_flag_without_criteria():
    result = IQTreeResult(executed=True, returncode=0, stderr="")
    tree = _real_tree()

    qc = assess_phylogeny_quality(result, "TVM+ASC", tree)

    assert qc.passed is True
