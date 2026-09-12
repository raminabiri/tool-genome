from modules.genome_comparison.snippy_core import CoreGenomeStats
from modules.genome_comparison.snippy_screen import SnippyResult, SnippySummary
from modules.genome_comparison.variant_qc import VariantQCCriteria, assess_variant_quality


def test_passes_with_successful_execution_no_criteria():
    result = SnippyResult(genome_id="G001", executed=True, returncode=0, stderr="")
    summary = SnippySummary(genome_id="G001", reference="ref.gbff", variant_counts={"VariantTotal": 100})

    qc = assess_variant_quality("G001", result, summary)

    assert qc.passed is True
    assert qc.reasons == ()


def test_fails_when_snippy_not_executed():
    qc = assess_variant_quality("G001", None, None)
    assert qc.passed is False
    assert "snippy_not_executed" in qc.reasons
    assert "no_variant_summary" in qc.reasons


def test_fails_when_returncode_nonzero():
    result = SnippyResult(genome_id="G001", executed=True, returncode=1, stderr="boom")
    qc = assess_variant_quality("G001", result, None)
    assert qc.passed is False
    assert "snippy_not_executed" in qc.reasons


def test_flags_high_unaligned_fraction_when_threshold_set():
    result = SnippyResult(genome_id="G001", executed=True, returncode=0, stderr="")
    summary = SnippySummary(genome_id="G001", reference="ref.gbff", variant_counts={"VariantTotal": 100})
    core_stats = CoreGenomeStats(
        genome_id="G001", length=1_000_000, aligned=400_000, unaligned=600_000,
        variant=100, het=0, masked=0, lowcov=0,
    )

    qc = assess_variant_quality(
        "G001", result, summary, core_stats, VariantQCCriteria(max_unaligned_fraction=0.3),
    )

    assert qc.passed is False
    assert "unaligned_fraction_above_threshold" in qc.reasons


def test_no_unaligned_flag_without_criteria():
    result = SnippyResult(genome_id="G001", executed=True, returncode=0, stderr="")
    summary = SnippySummary(genome_id="G001", reference="ref.gbff", variant_counts={"VariantTotal": 100})
    core_stats = CoreGenomeStats(
        genome_id="G001", length=1_000_000, aligned=400_000, unaligned=600_000,
        variant=100, het=0, masked=0, lowcov=0,
    )

    qc = assess_variant_quality("G001", result, summary, core_stats)

    assert qc.passed is True
