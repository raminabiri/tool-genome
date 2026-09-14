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

    # Real gel images with many bands per lane need real room to stay
    # legible: a fixed 400px plot height crushes dozens of log-scaled
    # bands into a few pixels of vertical space, and long real genome
    # identifiers (e.g. "GCA_000444495.1_UM114_genomic") overflow a
    # horizontal header into the next lane. Both are fixed here: lane
    # headers are drawn diagonally (the same convention used for dense
    # angled column headers in real figures) so their length no longer
    # bounds lane width, and plot height scales with the busiest lane's
    # real band count instead of staying fixed regardless of how many
    # bands must fit.
    max_bands = max((len(sizes) for sizes in lanes.values()), default=0)
    lane_width = 90
    left_margin = 10
    top_margin = 170
    plot_height = max(500, min(3000, max_bands * 22))
    bottom_margin = 20
    width = left_margin + lane_width * max(len(lanes), 1) + 40
    height = top_margin + plot_height + bottom_margin

    # A real band's size label is only drawn when it would not collide
    # with the previous label already drawn in the same lane -- printing
    # overlapping digits on top of each other is less readable than
    # simply omitting a label for a band packed too tightly against its
    # neighbor's. The band (rect) itself is still always drawn, so every
    # real fragment remains visible even where its exact size is not.
    min_label_gap_px = 11

    def y_for_size(size: int) -> float:
        log_size = math.log10(size) if size > 0 else min_log
        fraction = (log_size - min_log) / (max_log - min_log) if max_log != min_log else 0.5
        return top_margin + (1 - fraction) * plot_height

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        f'<rect width="{width}" height="{height}" fill="#111111"/>',
        f'<text x="10" y="20" font-size="16" fill="white">PFGE (in silico) -- {enzyme_name}</text>',
    ]

    for i, (genome_id, sizes) in enumerate(lanes.items()):
        x = left_margin + i * lane_width
        parts.append(
            f'<text x="{x + 4}" y="{top_margin - 10}" font-size="11" fill="white" '
            f'text-anchor="start" transform="rotate(-55 {x + 4} {top_margin - 10})">{genome_id}</text>'
        )
        last_label_y: float | None = None
        for size in sizes:
            y = y_for_size(size)
            parts.append(
                f'<rect x="{x}" y="{y:.1f}" width="{lane_width - 22}" height="3.5" fill="#e8e8e8"/>'
            )
            if last_label_y is None or (y - last_label_y) >= min_label_gap_px:
                parts.append(
                    f'<text x="{x + lane_width - 18}" y="{y + 4:.1f}" font-size="9" '
                    f'fill="#f0f0f0">{size}</text>'
                )
                last_label_y = y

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
