from pathlib import Path

import pytest

from modules.annotation.modes import (
    ANNOTATION_MODES,
    DEFAULT_MODE,
    load_annotation_mode,
    save_annotation_mode,
)
from modules.annotation.tool_profiles import get_tool_profile


def test_default_mode_is_bakta_light_when_nothing_saved(tmp_path: Path):
    mode = load_annotation_mode(tmp_path)
    assert mode.key == DEFAULT_MODE == "bakta_light"
    assert mode.tool == "bakta"
    assert mode.database is not None


def test_save_and_load_round_trip(tmp_path: Path):
    save_annotation_mode(tmp_path, "prokka")
    mode = load_annotation_mode(tmp_path)
    assert mode.tool == "prokka"
    assert mode.database is None


def test_full_and_light_use_different_databases():
    assert ANNOTATION_MODES["bakta_full"].database != ANNOTATION_MODES["bakta_light"].database


def test_every_mode_maps_to_a_registered_tool_profile():
    for mode in ANNOTATION_MODES.values():
        assert get_tool_profile(mode.tool).name == mode.tool


def test_unknown_mode_is_rejected(tmp_path: Path):
    with pytest.raises(ValueError):
        save_annotation_mode(tmp_path, "something_else")
    (tmp_path / "selected_annotation_mode.txt").write_text("bogus", encoding="utf-8")
    with pytest.raises(ValueError):
        load_annotation_mode(tmp_path)
