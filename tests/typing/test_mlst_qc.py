from modules.typing.mlst_qc import assess_mlst_quality
from modules.typing.mlst_screen import MLSTCall


def test_passes_with_clean_exact_call():
    call = MLSTCall(
        genome_id="G001", scheme="helicobacter", sequence_type="3033",
        alleles={"atpA": "2568", "efp": "53"},
    )
    result = assess_mlst_quality("G001", call)
    assert result.passed is True
    assert result.reasons == ()


def test_fails_when_no_result_at_all():
    result = assess_mlst_quality("G001", None)
    assert result.passed is False
    assert result.reasons == ("no_mlst_result",)


def test_fails_when_no_scheme_matched():
    call = MLSTCall(genome_id="G001", scheme="-", sequence_type="-", alleles={})
    result = assess_mlst_quality("G001", call)
    assert result.passed is False
    assert "no_matching_scheme" in result.reasons
    assert "no_st_assigned" in result.reasons


def test_flags_missing_alleles():
    call = MLSTCall(
        genome_id="G001", scheme="helicobacter", sequence_type="3033",
        alleles={"atpA": "2568", "efp": "-"},
    )
    result = assess_mlst_quality("G001", call)
    assert result.passed is False
    assert "missing_alleles" in result.reasons


def test_flags_inexact_alleles():
    call = MLSTCall(
        genome_id="G001", scheme="helicobacter", sequence_type="3033",
        alleles={"atpA": "~2568"},
    )
    result = assess_mlst_quality("G001", call)
    assert result.passed is False
    assert "inexact_alleles" in result.reasons
