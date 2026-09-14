"""Hypothetical PFGE gel diagram rendering, Genomepipe Phase 15.

A simple, dependency-free SVG rendering -- one lane per genome, bands
positioned by a log scale of fragment size (the same schematic
convention real restriction-mapping/gel-diagram tools use: larger
fragments migrate less, so they sit near the top), each band labeled
with its real, exact fragment size in bp. This is explicitly
illustrative/schematic, NOT a physically calibrated migration-distance
prediction -- real PFGE migration also depends on pulse time, voltage,
and agarose percentage, none of which this pipeline has any way to
know -- but the fragment sizes themselves and their relative order are
exact and real, computed by modules.pfge.enzyme_digest.
"""

from __future__ import annotations

import math
from pathlib import Path

DEFAULT_LANES_PER_GEL = 20


def render_gel_svg(
    lanes: dict[str, tuple[int, ...]],
    enzyme_name: str,
    output: Path,
) -> None:
    all_sizes = [size for sizes in lanes.values() for size in sizes if size > 0]
    if all_sizes:
        min_log = math.log10(min(all_sizes))
        max_log = math.log10(max(all_sizes))
        if min_log == max_log:
            min_log -= 0.5
            max_log += 0.5
    else:
        min_log, max_log = 0.0, 1.0

    lane_width = 100
    left_margin = 10
    top_margin = 40
    plot_height = 400
    bottom_margin = 20
    width = left_margin + lane_width * max(len(lanes), 1) + 10
    height = top_margin + plot_height + bottom_margin

    def y_for_size(size: int) -> float:
        log_size = math.log10(size) if size > 0 else min_log
        fraction = (log_size - min_log) / (max_log - min_log) if max_log != min_log else 0.5
        return top_margin + (1 - fraction) * plot_height

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        f'<rect width="{width}" height="{height}" fill="#111111"/>',
        f'<text x="10" y="20" font-size="14" fill="white">PFGE (in silico) -- {enzyme_name}</text>',
    ]

    for i, (genome_id, sizes) in enumerate(lanes.items()):
        x = left_margin + i * lane_width
        parts.append(
            f'<text x="{x}" y="{top_margin - 8}" font-size="9" fill="white">{genome_id}</text>'
        )
        for size in sizes:
            y = y_for_size(size)
            parts.append(
                f'<rect x="{x}" y="{y:.1f}" width="{lane_width - 25}" height="4" fill="#e8e8e8"/>'
            )
            parts.append(
                f'<text x="{x + lane_width - 20}" y="{y + 4:.1f}" font-size="8" fill="#cccccc">{size}</text>'
            )

    parts.append("</svg>")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(parts) + "\n", encoding="utf-8")


def render_gel_batches(
    lanes: dict[str, tuple[int, ...]],
    enzyme_name: str,
    output_dir: Path,
    lanes_per_gel: int = DEFAULT_LANES_PER_GEL,
) -> tuple[Path, ...]:
    """Split a real, potentially large lane set into multiple gel images
    of at most `lanes_per_gel` lanes each -- a real gel has a physical
    lane-count limit (commonly cited around 20-26 wells), so one image
    per <= lanes_per_gel genomes mirrors how this many isolates would
    actually be run in real PFGE practice, rather than cramming every
    genome onto one unrealistically wide image."""
    if lanes_per_gel <= 0:
        raise ValueError("lanes_per_gel must be a positive integer")

    items = list(lanes.items())
    if not items:
        return ()

    output_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    total_batches = (len(items) + lanes_per_gel - 1) // lanes_per_gel

    for batch_index in range(total_batches):
        batch_items = items[batch_index * lanes_per_gel: (batch_index + 1) * lanes_per_gel]
        batch_path = output_dir / f"gel_{enzyme_name}_batch{batch_index + 1}.svg"
        render_gel_svg(dict(batch_items), enzyme_name, batch_path)
        written.append(batch_path)

    return tuple(written)
