"""Parses Panaroo's real summary_statistics.txt, Genomepipe Phase 10.7.

The core/soft-core/shell/cloud percentage bands (99-100%/95-99%/15-95%/
0-15%) are Panaroo's own real, standard classification -- the same
convention Roary and the pangenomics field generally use -- not
something this module invents; it only parses Panaroo's own real
computed counts.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class PangenomeStats:
    core_genes: int
    soft_core_genes: int
    shell_genes: int
    cloud_genes: int
    total_genes: int


def parse_summary_statistics(path: Path | None) -> PangenomeStats | None:
    if path is None or not path.is_file():
        return None

    values: dict[str, int] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        label = fields[0]
        count = int(fields[-1])
        values[label] = count

    if "Total genes" not in values:
        return None

    return PangenomeStats(
        core_genes=values.get("Core genes", 0),
        soft_core_genes=values.get("Soft core genes", 0),
        shell_genes=values.get("Shell genes", 0),
        cloud_genes=values.get("Cloud genes", 0),
        total_genes=values["Total genes"],
    )


def write_pangenome_stats(stats: PangenomeStats, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["core_genes", "soft_core_genes", "shell_genes", "cloud_genes", "total_genes"]
    values = [stats.core_genes, stats.soft_core_genes, stats.shell_genes, stats.cloud_genes, stats.total_genes]
    output.write_text("\t".join(header) + "\n" + "\t".join(str(v) for v in values) + "\n", encoding="utf-8")


_CATEGORY_COLORS = {
    "Core": "#2c7fb8",
    "Soft-core": "#7fcdbb",
    "Shell": "#edf8b1",
    "Cloud": "#f0f0f0",
}


def render_pangenome_stats_svg(stats: PangenomeStats, output: Path) -> None:
    """A simple, dependency-free horizontal bar chart -- illustrative,
    not a publication-grade plotting library output."""
    categories = [
        ("Core", stats.core_genes),
        ("Soft-core", stats.soft_core_genes),
        ("Shell", stats.shell_genes),
        ("Cloud", stats.cloud_genes),
    ]
    max_count = max((count for _, count in categories), default=1) or 1
    width, bar_height, gap, left_margin = 500, 30, 12, 110

    svg_height = len(categories) * (bar_height + gap) + gap
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{svg_height}" '
        f'viewBox="0 0 {width} {svg_height}">',
        f'<rect width="{width}" height="{svg_height}" fill="white"/>',
    ]
    for i, (label, count) in enumerate(categories):
        y = gap + i * (bar_height + gap)
        bar_width = int((width - left_margin - 60) * count / max_count) if max_count else 0
        color = _CATEGORY_COLORS.get(label, "#999999")
        parts.append(f'<text x="0" y="{y + bar_height / 2 + 5}" font-size="14">{label}</text>')
        parts.append(f'<rect x="{left_margin}" y="{y}" width="{bar_width}" height="{bar_height}" fill="{color}"/>')
        parts.append(
            f'<text x="{left_margin + bar_width + 8}" y="{y + bar_height / 2 + 5}" font-size="14">{count}</text>'
        )
    parts.append("</svg>")

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(parts) + "\n", encoding="utf-8")
