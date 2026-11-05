"""The palette check must be arithmetic, not opinion: known colours have known
distances, and the real palette must stay inside the limits it claims."""

from __future__ import annotations

import pytest

from modules.manuscript.palette_check import (
    CONTRAST_FLOOR,
    NORMAL_FLOOR,
    VISIONS,
    check_palette,
    contrast_ratio,
    delta,
    hex_to_linear,
    relative_luminance,
    simulate,
    to_oklab,
)
from modules.manuscript.svg import CATEGORICAL_SLOTS, PALETTE, SCATTER_PALETTE, SURFACE, categorical


def test_a_colour_has_no_distance_from_itself():
    for vision in VISIONS:
        assert delta("#2a78d6", "#2a78d6", vision) == pytest.approx(0.0, abs=1e-9)


def test_black_and_white_are_the_farthest_apart():
    assert delta("#000000", "#ffffff", "normal") == pytest.approx(100.0, abs=0.5)


def test_short_hex_is_read_the_same_as_long():
    assert hex_to_linear("#fff") == hex_to_linear("#ffffff")
    with pytest.raises(ValueError):
        hex_to_linear("#ff")


def test_oklab_lightness_tracks_brightness():
    dark = to_oklab(hex_to_linear("#111111"))[0]
    light = to_oklab(hex_to_linear("#eeeeee"))[0]
    assert dark < light


def test_red_and_green_collapse_for_a_deuteranope_but_not_for_normal_vision():
    """The check is worth nothing if it cannot catch the textbook case."""
    assert delta("#d00000", "#00a000", "normal") > NORMAL_FLOOR
    assert delta("#d00000", "#00a000", "deuteranopia") < delta("#d00000", "#00a000", "normal") / 3


def test_blue_and_orange_survive_every_dichromacy():
    """The pair the field reaches for first must come out passing."""
    assert all(delta("#2a78d6", "#eb6834", vision) > 15 for vision in VISIONS)


def test_normal_vision_leaves_a_colour_untouched():
    linear = hex_to_linear("#eb6834")
    assert simulate(linear, "normal") == linear


def test_an_unknown_vision_is_refused():
    with pytest.raises(ValueError, match="unknown vision"):
        simulate(hex_to_linear("#000000"), "monochromacy")


def test_contrast_ratio_is_symmetric_and_bounded():
    assert contrast_ratio("#000000", "#ffffff") == pytest.approx(21.0, abs=0.05)
    assert contrast_ratio("#ffffff", "#000000") == pytest.approx(21.0, abs=0.05)
    assert contrast_ratio("#888888", "#888888") == pytest.approx(1.0)
    assert relative_luminance("#ffffff") == pytest.approx(1.0, abs=1e-9)


def test_the_slots_the_figures_actually_use_all_pass():
    """This is the test that protects the published figures: every adjacent
    pair of the slots taken in order has to clear the floors."""
    report = check_palette(PALETTE[:CATEGORICAL_SLOTS], SURFACE)
    assert report.failures == []
    assert report.usable_slots == CATEGORICAL_SLOTS


def test_the_scatter_palette_passes_with_every_pair_in_play():
    report = check_palette(SCATTER_PALETTE, SURFACE, adjacent_only=False)
    assert report.failures == []


def test_the_full_eight_slot_palette_is_known_to_break_past_six():
    """CATEGORICAL_SLOTS is not a guess -- taking a seventh hue in order is a
    measured failure, and if that ever stops being true the constant should be
    raised deliberately rather than by accident."""
    report = check_palette(PALETTE, SURFACE)
    assert report.usable_slots == CATEGORICAL_SLOTS
    assert any(p.slot_a == 6 and p.slot_b == 7 and p.status == "FAIL" for p in report.pairs)


def test_contrast_warnings_are_reported_rather_than_hidden():
    report = check_palette(PALETTE[:CATEGORICAL_SLOTS], SURFACE)
    assert all(c.status in {"PASS", "WARN"} for c in report.contrasts)
    assert all(c.ratio >= CONTRAST_FLOOR for c in report.contrasts if c.status == "PASS")


def test_categorical_refuses_to_cycle_or_overrun():
    assert categorical(0) == PALETTE[0]
    assert categorical(CATEGORICAL_SLOTS - 1) == PALETTE[CATEGORICAL_SLOTS - 1]
    with pytest.raises(IndexError, match="validated range"):
        categorical(CATEGORICAL_SLOTS)
    with pytest.raises(IndexError):
        categorical(-1)


def test_report_table_has_a_row_per_pair_and_per_colour():
    report = check_palette(PALETTE[:4], SURFACE)
    lines = report.as_table().strip().splitlines()
    assert len(lines) == 1 + 3 + 4  # header + adjacent pairs + contrast rows
