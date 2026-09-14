"""PFGE pattern (pulsotype) comparison, Genomepipe Phase 15 extension.

Real molecular epidemiology compares PFGE band patterns with a tolerance
window rather than requiring byte-for-byte identical band positions --
gel-image-based tools such as BioNumerics compute a Dice/band-matching
coefficient allowing a small position tolerance, and criteria such as
Tenover et al. 1995 classify isolates as indistinguishable/closely
related/possibly related by band-count differences, not exact-pixel
agreement. This module adapts that same real convention to this
pipeline's exact in-silico fragment-length data (computed by
modules.pfge.enzyme_digest): two patterns are considered the same
pulsotype if they have the same fragment count and each corresponding
fragment (both sorted largest-first, as enzyme_digest already returns
them) agrees within a caller-supplied relative tolerance -- never an
exact-equality requirement, since real PFGE band-sizing (and, here, the
choice of tolerance) always allows some measurement slack.
"""

from __future__ import annotations

from dataclasses import dataclass

from modules.pfge.enzyme_digest import FragmentResult

DEFAULT_TOLERANCE_PERCENT = 1.0


def patterns_similar(
    a: tuple[int, ...],
    b: tuple[int, ...],
    tolerance_percent: float = DEFAULT_TOLERANCE_PERCENT,
) -> bool:
    if len(a) != len(b):
        return False
    for size_a, size_b in zip(a, b):
        if size_a == 0 and size_b == 0:
            continue
        larger = max(size_a, size_b)
        if larger == 0:
            continue
        if abs(size_a - size_b) / larger * 100.0 > tolerance_percent:
            return False
    return True


@dataclass(frozen=True)
class PatternGroup:
    representative: FragmentResult
    member_genome_ids: tuple[str, ...]

    @property
    def size(self) -> int:
        return len(self.member_genome_ids)


def group_by_pattern(
    results: tuple[FragmentResult, ...],
    tolerance_percent: float = DEFAULT_TOLERANCE_PERCENT,
) -> tuple[PatternGroup, ...]:
    """Group genomes with the same real pulsotype, one representative per
    group. Order-stable: the first genome encountered with a new pattern
    becomes that group's representative, and later matches are appended
    to it rather than starting a new group."""
    groups: list[list[FragmentResult]] = []

    for result in results:
        placed = False
        for group in groups:
            if patterns_similar(group[0].fragment_lengths, result.fragment_lengths, tolerance_percent):
                group.append(result)
                placed = True
                break
        if not placed:
            groups.append([result])

    return tuple(
        PatternGroup(
            representative=group[0],
            member_genome_ids=tuple(r.genome_id for r in group),
        )
        for group in groups
    )


def write_pattern_groups(groups: tuple[PatternGroup, ...], output) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["pattern_group", "representative_genome_id", "member_count", "member_genome_ids"]
    lines = ["\t".join(header)]
    for index, group in enumerate(groups, 1):
        lines.append("\t".join([
            str(index),
            group.representative.genome_id,
            str(group.size),
            ",".join(group.member_genome_ids),
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
