from pathlib import Path

from modules.annotation.annotation_qc import AnnotationQCCriteria, assess_annotation_quality
from modules.annotation.output_summary import AnnotationSummaryRow


def _row(**overrides) -> AnnotationSummaryRow:
    defaults = dict(
        genome_id="G001",
        tool="bakta",
        executed=True,
        returncode=0,
        valid=True,
        feature_counts={"CDS": 1500, "tRNA": 36, "rRNA": 6},
        protein_count=1500,
        gff_path=None,
        genbank_path=None,
        protein_path=None,
        nucleotide_path=None,
    )
    defaults.update(overrides)
    return AnnotationSummaryRow(**defaults)


def test_passes_with_no_thresholds_when_execution_succeeded():
    result = assess_annotation_quality(_row())
    assert result.passed is True
    assert result.reasons == ()


def test_fails_when_not_executed():
    result = assess_annotation_quality(_row(executed=False, returncode=None))
    assert result.passed is False
    assert "annotation_not_executed" in result.reasons


def test_fails_when_output_invalid():
    result = assess_annotation_quality(_row(valid=False))
    assert result.passed is False
    assert "annotation_output_incomplete" in result.reasons


def test_flags_low_cds_and_trna_when_thresholds_set():
    row = _row(feature_counts={"CDS": 5, "tRNA": 1, "rRNA": 0})
    criteria = AnnotationQCCriteria(min_cds=100, min_trna=20, min_rrna=1)

    result = assess_annotation_quality(row, criteria)

    assert result.passed is False
    assert "cds_below_threshold" in result.reasons
    assert "trna_below_threshold" in result.reasons
    assert "rrna_below_threshold" in result.reasons


def test_cds_density_uses_genome_length_from_nucleotide_fasta(tmp_path: Path):
    fasta = tmp_path / "genome.fna"
    fasta.write_text(">contig1\n" + ("A" * 1_000_000) + "\n")

    row = _row(feature_counts={"CDS": 2000, "tRNA": 36, "rRNA": 6}, nucleotide_path=fasta)
    criteria = AnnotationQCCriteria(max_cds_per_mb=1500)

    result = assess_annotation_quality(row, criteria)

    assert result.passed is False
    assert "cds_density_above_threshold" in result.reasons


def test_cds_density_check_reports_missing_genome_length_when_no_fasta():
    row = _row(nucleotide_path=None)
    criteria = AnnotationQCCriteria(min_cds_per_mb=500)

    result = assess_annotation_quality(row, criteria)

    assert result.passed is False
    assert "genome_length_unavailable" in result.reasons
