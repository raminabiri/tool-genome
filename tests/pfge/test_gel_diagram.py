from pathlib import Path

from modules.pfge.gel_diagram import render_gel_batches, render_gel_svg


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


def test_render_gel_batches_single_batch_when_under_limit(tmp_path: Path):
    lanes = {f"G{i:03d}": (10000 + i,) for i in range(5)}

    written = render_gel_batches(lanes, "NotI", tmp_path, lanes_per_gel=20)

    assert written == (tmp_path / "gel_NotI_batch1.svg",)
    assert written[0].is_file()
    content = written[0].read_text(encoding="utf-8")
    for genome_id in lanes:
        assert genome_id in content


def test_render_gel_batches_splits_across_multiple_images(tmp_path: Path):
    lanes = {f"G{i:03d}": (10000 + i,) for i in range(45)}

    written = render_gel_batches(lanes, "NotI", tmp_path, lanes_per_gel=20)

    assert len(written) == 3
    assert written[0].name == "gel_NotI_batch1.svg"
    assert written[1].name == "gel_NotI_batch2.svg"
    assert written[2].name == "gel_NotI_batch3.svg"
    for path in written:
        assert path.is_file()

    # Every genome appears in exactly one batch file, none dropped/duplicated.
    all_ids = list(lanes.keys())
    seen = []
    for path in written:
        content = path.read_text(encoding="utf-8")
        for genome_id in all_ids:
            if genome_id in content:
                seen.append(genome_id)
    assert sorted(seen) == sorted(all_ids)


def test_render_gel_batches_empty_lanes_writes_nothing(tmp_path: Path):
    written = render_gel_batches({}, "NotI", tmp_path, lanes_per_gel=20)
    assert written == ()
    assert list(tmp_path.iterdir()) == []


def test_render_gel_batches_rejects_non_positive_lanes_per_gel(tmp_path: Path):
    import pytest
    with pytest.raises(ValueError):
        render_gel_batches({"G001": (1000,)}, "NotI", tmp_path, lanes_per_gel=0)
