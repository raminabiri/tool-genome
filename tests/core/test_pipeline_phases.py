from modules.core.pipeline_phases import (
    PHASE_HARD_PREREQUISITES,
    PHASE_ICONS,
    PHASE_OUTPUT_DIRS,
    PHASE_OUTPUT_MARKERS,
    PHASE_SHORT_LABELS,
    PHASE_STATUS_ICON,
    OPTIONAL_PHASES,
)


def test_all_19_stages_present_and_consistent():
    expected = set(range(1, 20))
    assert set(PHASE_OUTPUT_MARKERS) == expected
    assert set(PHASE_OUTPUT_DIRS) == expected
    assert set(PHASE_SHORT_LABELS) == expected
    assert set(PHASE_ICONS) == expected


def test_recombination_manuscript_and_amp_markers_match_runtime_phases():
    assert PHASE_OUTPUT_MARKERS[17] == "recombination/recombination_summary.tsv"
    assert PHASE_OUTPUT_MARKERS[18] == "manuscript/manuscript.md"
    assert PHASE_OUTPUT_MARKERS[19] == "antimicrobial_peptides/amp_summary.tsv"
    assert PHASE_SHORT_LABELS[17] == "Recombination"
    assert PHASE_SHORT_LABELS[18] == "Manuscript"
    assert PHASE_SHORT_LABELS[19] == "AMP Candidates"


def test_amp_screen_is_optional_in_the_dashboard():
    assert OPTIONAL_PHASES == frozenset({19})


def test_hard_prerequisites_reference_real_phase_numbers():
    for phase_number, prereq_number in PHASE_HARD_PREREQUISITES.items():
        assert phase_number in PHASE_SHORT_LABELS
        assert prereq_number in PHASE_SHORT_LABELS


def test_status_icon_covers_every_real_status():
    assert set(PHASE_STATUS_ICON) == {"done", "running", "pending"}


def test_no_organism_hardcoded_in_phase_data():
    blob = " ".join(PHASE_SHORT_LABELS.values()) + " ".join(
        "/".join(dirs) for dirs in PHASE_OUTPUT_DIRS.values()
    )
    assert "pylori" not in blob.lower() and "helicobacter" not in blob.lower()
