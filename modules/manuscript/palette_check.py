"""Is the figure palette readable -- including by a colour-blind reader?

Journals ask for figures that do not depend on colour alone, and "it looks
fine to me" is not an answer: whether two hues stay apart under colour-vision
deficiency is arithmetic, so it is computed here rather than judged.

Each adjacent pair of palette slots is checked four times -- normal vision and
the three dichromacies -- as a perceptual distance in OKLab, a space built so
that equal numeric steps look like equal steps. Every mark on a figure is also
checked for contrast against the figure's own background.

    OKLab                 Ottosson's 2020 perceptual colour space
    dichromat simulation  Smith-Pokorny LMS with the Vienot, Brettel &
                          Mollon (1999) dichromat projections
    contrast              the WCAG 2.1 relative-luminance ratio

The thresholds are the ones the field uses: a pair under DELTA_FLOOR is
indistinguishable and fails; a pair between DELTA_FLOOR and DELTA_TARGET
passes only if the figure also separates the two by shape, position or a
direct label; normal vision has its own higher floor, because a pair that
full-colour readers cannot separate is broken for everyone.
"""

from __future__ import annotations

from dataclasses import dataclass

DELTA_TARGET = 8.0        # comfortable separation, OKLab x100
DELTA_FLOOR = 6.0         # legal only with a second, non-colour encoding
NORMAL_FLOOR = 15.0       # full-colour vision: below this the pair is broken
CONTRAST_FLOOR = 3.0      # a mark against its background (WCAG non-text)

VISIONS = ("normal", "protanopia", "deuteranopia", "tritanopia")


def _srgb_to_linear(channel: float) -> float:
    return channel / 12.92 if channel <= 0.04045 else ((channel + 0.055) / 1.055) ** 2.4


def _linear_to_srgb(channel: float) -> float:
    channel = max(0.0, min(1.0, channel))
    return channel * 12.92 if channel <= 0.0031308 else 1.055 * channel ** (1 / 2.4) - 0.055


def hex_to_linear(value: str) -> tuple[float, float, float]:
    text = value.lstrip("#")
    if len(text) == 3:
        text = "".join(c * 2 for c in text)
    if len(text) != 6:
        raise ValueError(f"not a hex colour: {value!r}")
    return tuple(_srgb_to_linear(int(text[i:i + 2], 16) / 255) for i in (0, 2, 4))  # type: ignore[return-value]


def to_oklab(linear: tuple[float, float, float]) -> tuple[float, float, float]:
    r, g, b = linear
    l = 0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b
    m = 0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b
    s = 0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b
    l_, m_, s_ = (v ** (1 / 3) if v > 0 else -((-v) ** (1 / 3)) for v in (l, m, s))
    return (0.2104542553 * l_ + 0.7936177850 * m_ - 0.0040720468 * s_,
            1.9779984951 * l_ - 2.4285922050 * m_ + 0.4505937099 * s_,
            0.0259040371 * l_ + 0.7827717662 * m_ - 0.8086757660 * s_)


# Smith-Pokorny cone fundamentals, and their inverse
_TO_LMS = ((17.8824, 43.5161, 4.11935),
           (3.45565, 27.1554, 3.86714),
           (0.0299566, 0.184309, 1.46709))
_FROM_LMS = ((0.0809444479, -0.130504409, 0.116721066),
             (-0.0102485335, 0.0540193266, -0.113614708),
             (-0.000365296938, -0.00412161469, 0.693511405))


def _matmul(matrix, vector):
    return tuple(sum(row[i] * vector[i] for i in range(3)) for row in matrix)


def simulate(linear: tuple[float, float, float], vision: str) -> tuple[float, float, float]:
    """The same colour as a dichromat sees it, in linear sRGB."""
    if vision == "normal":
        return linear
    long_, medium, short = _matmul(_TO_LMS, linear)
    if vision == "protanopia":
        long_ = 2.02344 * medium - 2.52581 * short
    elif vision == "deuteranopia":
        medium = 0.494207 * long_ + 1.24827 * short
    elif vision == "tritanopia":
        short = -0.395913 * long_ + 0.801109 * medium
    else:
        raise ValueError(f"unknown vision {vision!r} -- expected one of {VISIONS}")
    return _matmul(_FROM_LMS, (long_, medium, short))


def delta(first: str, second: str, vision: str) -> float:
    """Perceptual distance between two colours under one kind of vision,
    OKLab scaled by 100 so the numbers read like Delta E."""
    a = to_oklab(simulate(hex_to_linear(first), vision))
    b = to_oklab(simulate(hex_to_linear(second), vision))
    return 100 * sum((a[i] - b[i]) ** 2 for i in range(3)) ** 0.5


def relative_luminance(value: str) -> float:
    r, g, b = hex_to_linear(value)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def contrast_ratio(first: str, second: str) -> float:
    a, b = relative_luminance(first), relative_luminance(second)
    lighter, darker = max(a, b), min(a, b)
    return (lighter + 0.05) / (darker + 0.05)


@dataclass(frozen=True)
class PairResult:
    slot_a: int
    slot_b: int
    colour_a: str
    colour_b: str
    worst_vision: str
    worst_delta: float
    normal_delta: float
    status: str

    @property
    def passed(self) -> bool:
        return self.status == "PASS"


@dataclass(frozen=True)
class ContrastResult:
    colour: str
    slot: int
    ratio: float
    status: str


@dataclass(frozen=True)
class PaletteReport:
    pairs: list[PairResult]
    contrasts: list[ContrastResult]
    usable_slots: int

    @property
    def failures(self) -> list[PairResult]:
        return [p for p in self.pairs if p.status == "FAIL"]

    @property
    def conditional(self) -> list[PairResult]:
        return [p for p in self.pairs if p.status == "NEEDS SECOND ENCODING"]

    def as_table(self) -> str:
        lines = ["slot_a\tslot_b\tcolour_a\tcolour_b\tworst_vision\tworst_delta\tnormal_delta\tstatus"]
        for p in self.pairs:
            lines.append(f"{p.slot_a}\t{p.slot_b}\t{p.colour_a}\t{p.colour_b}\t{p.worst_vision}\t"
                         f"{p.worst_delta:.2f}\t{p.normal_delta:.2f}\t{p.status}")
        for c in self.contrasts:
            lines.append(f"{c.slot}\t-\t{c.colour}\tsurface\tcontrast\t{c.ratio:.2f}\t-\t{c.status}")
        return "\n".join(lines) + "\n"


def check_palette(palette, surface: str, adjacent_only: bool = True) -> PaletteReport:
    """Every adjacent slot pair, or every pair when adjacent_only is False.

    Adjacent pairs are what a chart with a handful of series actually puts
    next to each other; a scatter or small-multiple panel puts them ALL in
    play at once, and then every pair has to clear the floors.
    """
    palette = list(palette)
    combos = ([(i, i + 1) for i in range(len(palette) - 1)] if adjacent_only
              else [(i, j) for i in range(len(palette)) for j in range(i + 1, len(palette))])

    pairs = []
    for i, j in combos:
        first, second = palette[i], palette[j]
        deltas = {vision: delta(first, second, vision) for vision in VISIONS}
        worst_vision = min(deltas, key=lambda v: deltas[v])
        worst = deltas[worst_vision]
        normal = deltas["normal"]
        if normal < NORMAL_FLOOR:
            status = "FAIL"      # broken for full-colour vision -- never excusable
        elif worst < DELTA_FLOOR:
            status = "FAIL"
        elif worst < DELTA_TARGET:
            status = "NEEDS SECOND ENCODING"
        else:
            status = "PASS"
        pairs.append(PairResult(i + 1, j + 1, first, second, worst_vision, worst, normal, status))

    contrasts = []
    for i, colour in enumerate(palette):
        ratio = contrast_ratio(colour, surface)
        contrasts.append(ContrastResult(colour, i + 1, ratio,
                                        "PASS" if ratio >= CONTRAST_FLOOR else "WARN"))

    # how many slots can be used in order before the first failing adjacent pair
    usable = len(palette)
    for pair in pairs:
        if pair.status == "FAIL" and pair.slot_b == pair.slot_a + 1:
            usable = pair.slot_a
            break
    return PaletteReport(pairs, contrasts, usable)
