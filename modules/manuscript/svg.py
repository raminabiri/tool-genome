"""A small SVG toolkit for publication figures -- no plotting dependency.

The pipeline deliberately has no matplotlib (see modules/pfge/gel_diagram.py
and pangenomics/pangenome_stats.py, which also write SVG by hand), and a
journal wants vector figures anyway. This module is the shared drawing
layer the manuscript figures are built on: a canvas, linear scales,
recessive axes, and the palette.

The palette and mark specs follow the project's data-visualisation
guidance: categorical hues taken in fixed slot order (never cycled, never
generated), one axis per panel, thin marks, recessive grid and axes, and a
legend whenever a panel carries more than one series. Scatter-type panels
use the first three slots only, which is the documented all-pairs-safe
subset. These are print figures, so there is no hover layer; the numbers
behind every panel are in the project's own TSV outputs, which serves as
the table view.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

# Categorical slots, in fixed order. Light-mode values of the validated
# default palette; a figure must take them from the front, never cycle.
PALETTE = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
           "#e87ba4", "#008300", "#6250d6", "#e34948")
# Scatter, bubble and small-multiple panels put every pair in play at once,
# where only the first three slots clear the separation floors.
SCATTER_PALETTE = PALETTE[:3]
# Slots 6 and 7 collapse to a perceptual distance of 3.5 under tritanopia
# (modules/manuscript/palette_check.py, run by run_figures), so taking hues in
# order stops at six. Beyond that, colour is the wrong encoding: use position,
# shape, a direct label or small multiples instead of inventing a seventh hue.
CATEGORICAL_SLOTS = 6


def categorical(index: int) -> str:
    """The index-th categorical hue, in fixed order, never cycled.

    Cycling would hand two different series the same colour, and running past
    CATEGORICAL_SLOTS would hand them two colours a colour-blind reader cannot
    tell apart. Both are silent mistakes in a printed figure, so both raise
    here instead."""
    if not 0 <= index < CATEGORICAL_SLOTS:
        raise IndexError(
            f"categorical slot {index} is out of the validated range 0-{CATEGORICAL_SLOTS - 1}; "
            "fold the remaining categories into one, or separate them by something other "
            "than colour")
    return PALETTE[index]
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
GRID = "#e4e3df"
MARK_SOFT = "#c9c8c3"

FONT = "Helvetica, Arial, sans-serif"
TITLE_SIZE = 13
LABEL_SIZE = 10
TICK_SIZE = 9


def escape(text: str) -> str:
    return (str(text).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def scale(domain: tuple[float, float], extent: tuple[float, float]) -> Callable[[float], float]:
    """Linear mapping from data to canvas, flat when the domain is a point."""
    low, high = domain
    start, end = extent
    if high == low:
        return lambda value: (start + end) / 2
    factor = (end - start) / (high - low)
    return lambda value: start + (value - low) * factor


def nice_ticks(low: float, high: float, count: int = 5) -> list[float]:
    """Round tick values covering [low, high]."""
    if high <= low:
        return [low]
    raw = (high - low) / max(count, 1)
    magnitude = 10 ** int(f"{raw:e}".split("e")[1])
    for multiple in (1, 2, 2.5, 5, 10):
        step = magnitude * multiple
        if raw <= step:
            break
    first = step * int(low / step)
    ticks = []
    value = first
    while value <= high + step / 2:
        if value >= low - step / 2:
            ticks.append(round(value, 10))
        value += step
    return ticks


@dataclass
class Panel:
    """A plot area in canvas coordinates (y grows downward)."""
    left: float
    top: float
    width: float
    height: float

    @property
    def right(self) -> float:
        return self.left + self.width

    @property
    def bottom(self) -> float:
        return self.top + self.height


@dataclass
class Figure:
    width: float
    height: float
    parts: list[str] = field(default_factory=list)

    def rect(self, x: float, y: float, width: float, height: float, fill: str,
             radius: float = 0, stroke: str | None = None, stroke_width: float = 1,
             opacity: float | None = None) -> None:
        if width <= 0 or height <= 0:
            return
        extra = f' stroke="{stroke}" stroke-width="{stroke_width}"' if stroke else ""
        extra += f' opacity="{opacity}"' if opacity is not None else ""
        self.parts.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{width:.2f}" height="{height:.2f}" '
            f'rx="{radius}" fill="{fill}"{extra}/>')

    def line(self, x1: float, y1: float, x2: float, y2: float, stroke: str = GRID,
             width: float = 1, dash: str | None = None) -> None:
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        self.parts.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{stroke}" stroke-width="{width}"{extra}/>')

    def circle(self, x: float, y: float, radius: float, fill: str,
               stroke: str = SURFACE, stroke_width: float = 2) -> None:
        self.parts.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius:.2f}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="{stroke_width}"/>')

    def text(self, x: float, y: float, value: str, size: float = LABEL_SIZE, fill: str = INK,
             anchor: str = "start", weight: str = "normal", rotate: float | None = None) -> None:
        transform = f' transform="rotate({rotate} {x:.2f} {y:.2f})"' if rotate else ""
        self.parts.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT}" font-size="{size}" '
            f'fill="{fill}" text-anchor="{anchor}" font-weight="{weight}"{transform}>'
            f'{escape(value)}</text>')

    def path(self, commands: str, stroke: str = INK_SOFT, width: float = 1,
             fill: str = "none") -> None:
        self.parts.append(
            f'<path d="{commands}" fill="{fill}" stroke="{stroke}" stroke-width="{width}"/>')

    # ---------------------------------------------------------------- axes

    def panel_title(self, panel: Panel, title: str, subtitle: str = "") -> None:
        self.text(panel.left, panel.top - 22, title, TITLE_SIZE, INK, weight="bold")
        if subtitle:
            self.text(panel.left, panel.top - 8, subtitle, TICK_SIZE, INK_SOFT)

    def x_axis(self, panel: Panel, to_x: Callable[[float], float], ticks: list[float],
               title: str = "", fmt: Callable[[float], str] = lambda v: f"{v:g}") -> None:
        self.line(panel.left, panel.bottom, panel.right, panel.bottom, MARK_SOFT, 1)
        for value in ticks:
            x = to_x(value)
            self.line(x, panel.bottom, x, panel.bottom + 4, MARK_SOFT, 1)
            self.text(x, panel.bottom + 15, fmt(value), TICK_SIZE, INK_SOFT, anchor="middle")
        if title:
            self.text(panel.left + panel.width / 2, panel.bottom + 34, title, LABEL_SIZE,
                      INK_SOFT, anchor="middle")

    def y_axis(self, panel: Panel, to_y: Callable[[float], float], ticks: list[float],
               title: str = "", fmt: Callable[[float], str] = lambda v: f"{v:g}",
               grid: bool = True) -> None:
        for value in ticks:
            y = to_y(value)
            if grid:
                self.line(panel.left, y, panel.right, y, GRID, 1)
            self.text(panel.left - 7, y + 3, fmt(value), TICK_SIZE, INK_SOFT, anchor="end")
        self.line(panel.left, panel.top, panel.left, panel.bottom, MARK_SOFT, 1)
        if title:
            self.text(panel.left - 42, panel.top + panel.height / 2, title, LABEL_SIZE, INK_SOFT,
                      anchor="middle", rotate=-90)

    def legend(self, x: float, y: float, entries: list[tuple[str, str]], gap: float = 15) -> None:
        """Identity is never colour alone: every series is named here."""
        for index, (label, colour) in enumerate(entries):
            top = y + index * gap
            self.rect(x, top - 7, 9, 9, colour, radius=2)
            self.text(x + 14, top + 1, label, TICK_SIZE, INK_SOFT)

    def legend_row(self, x: float, y: float, entries: list[tuple[str, str]],
                   gap: float = 110) -> None:
        """A legend laid out left to right, for placing under a panel where
        it cannot collide with the marks or the title."""
        for index, (label, colour) in enumerate(entries):
            left = x + index * gap
            self.rect(left, y - 7, 9, 9, colour, radius=2)
            self.text(left + 14, y + 1, label, TICK_SIZE, INK_SOFT)

    def bar_value(self, x: float, top: float, panel: "Panel", value: str) -> None:
        """The value of a bar: above it, or just inside when the bar runs to
        the top of the panel and a label above would hit the title."""
        inside = top - panel.top < 14
        self.text(x, top + (12 if inside else -5), value, 8,
                  SURFACE if inside else INK_SOFT, anchor="middle")

    def save(self, path: Path, title: str = "") -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        head = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.width:.0f}" '
                f'height="{self.height:.0f}" viewBox="0 0 {self.width:.0f} {self.height:.0f}">')
        description = f"<title>{escape(title)}</title>" if title else ""
        body = "".join(self.parts)
        path.write_text(
            f'{head}{description}<rect width="100%" height="100%" fill="{SURFACE}"/>{body}</svg>\n',
            encoding="utf-8")
        return path
