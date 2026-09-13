from pathlib import Path

from modules.pfge.gel_diagram import render_gel_svg


def test_render_gel_svg_basic_structure(tmp_path: Path):
    lanes = {"G001": (50000, 20000, 5000), "G002": (48000, 21000)}
    output = tmp_path / "gel.svg"

    render_gel_svg(lanes, "NotI", output)

    content = output.read_text(encoding="utf-8")
    assert content.startswith("<svg")
    assert content.endswith("</svg>\n")
    assert "NotI" in content
    assert "G001" in content
    assert "G002" in content


def test_render_gel_svg_labels_exact_fragment_sizes(tmp_path: Path):
    lanes = {"G001": (12345,)}
    output = tmp_path / "gel.svg"

    render_gel_svg(lanes, "XbaI", output)

    content = output.read_text(encoding="utf-8")
    assert "12345" in content


def test_render_gel_svg_handles_empty_lanes(tmp_path: Path):
    output = tmp_path / "gel.svg"

    render_gel_svg({}, "NotI", output)

    content = output.read_text(encoding="utf-8")
    assert content.startswith("<svg")


def test_render_gel_svg_larger_fragment_plotted_higher(tmp_path: Path):
    # Real convention: larger fragments migrate less, so they sit closer
    # to the top of the gel (smaller y coordinate in SVG space).
    lanes = {"G001": (100000, 1000)}
    output = tmp_path / "gel.svg"

    render_gel_svg(lanes, "NotI", output)

    content = output.read_text(encoding="utf-8")
    import re
    rects = re.findall(r'<rect x="[\d.]+" y="([\d.]+)"[^/]*fill="#e8e8e8"', content)
    assert len(rects) == 2
    y_large, y_small = float(rects[0]), float(rects[1])
    assert y_large < y_small
