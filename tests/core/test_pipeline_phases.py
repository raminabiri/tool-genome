from modules.core.pipeline_phases import (
    PHASE_HARD_PREREQUISITES,
    PHASE_ICONS,
    PHASE_OUTPUT_DIRS,
    PHASE_OUTPUT_MARKERS,
    PHASE_SHORT_LABELS,
    PHASE_STATUS_ICON,
)


def test_all_16_stages_present_and_consistent():
    expected = set(range(1, 17))
    assert set(PHASE_OUTPUT_MARKERS) == expected
    assert set(PHASE_OUTPUT_DIRS) == expected
    assert set(PHASE_SHORT_LABELS) == expected
    assert set(PHASE_ICONS) == expected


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
