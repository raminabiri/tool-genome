"""Combined plasmid/IS/prophage-hallmark/genomic-island mobile-element
profile, Genomepipe Phase 8.5 (profile matrix) / 8.6 (HGT-associated
feature analysis -- reuses modules.utils.profile_comparison directly for
group association, like every other phase's association subphase does).

Genomic island count is passed in rather than recomputed: IslandPath-
DIMOB (Phase 5) already detects genomic islands generically (nothing
about its method is specific to "pathogenicity" -- that was just this
pipeline's framing when it was first wired); re-running the same tool
a second time under a different name would be wasteful.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .plasmid_screen import PlasmidHit
from ..utils.pfam_hmm import DomtbloutHit


@dataclass(frozen=True)
class MobileElementProfile:
    genome_id: str
    plasmid_replicons: tuple[str, ...]
    is_elements: int
    prophage_hallmark_genes: int
    genomic_islands: int


def build_mobile_element_profile(
    genome_id: str,
    plasmid_hits: tuple[PlasmidHit, ...],
    is_hits: tuple[DomtbloutHit, ...],
    prophage_hits: tuple[DomtbloutHit, ...],
    genomic_island_count: int = 0,
) -> MobileElementProfile:
    return MobileElementProfile(
        genome_id=genome_id,
        plasmid_replicons=tuple(sorted({hit.replicon for hit in plasmid_hits})),
        is_elements=len(is_hits),
        prophage_hallmark_genes=len(prophage_hits),
        genomic_islands=genomic_island_count,
    )


def build_mobile_element_matrix(
    profiles: tuple[MobileElementProfile, ...],
) -> dict[str, dict[str, bool]]:
    matrix: dict[str, dict[str, bool]] = {}
    for profile in profiles:
        row = matrix.setdefault(profile.genome_id, {})
        if profile.plasmid_replicons:
            row["plasmid"] = True
        if profile.is_elements > 0:
            row["is_element"] = True
        if profile.prophage_hallmark_genes > 0:
            row["prophage_hallmark"] = True
        if profile.genomic_islands > 0:
            row["genomic_island"] = True
    return matrix


def write_mobile_element_matrix(
    matrix: dict[str, dict[str, bool]], genome_ids: tuple[str, ...], output: Path
) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    features = sorted({feature for row in matrix.values() for feature in row})
    header = ["genome_id", *features]
    lines = ["\t".join(header)]
    for genome_id in genome_ids:
        row = matrix.get(genome_id, {})
        lines.append("\t".join([genome_id, *("1" if f in row else "0" for f in features)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_mobile_element_report(profiles: tuple[MobileElementProfile, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "plasmid_replicons", "is_elements", "prophage_hallmark_genes", "genomic_islands"]
    lines = ["\t".join(header)]
    for profile in profiles:
        lines.append(
            "\t".join(
                [
                    profile.genome_id,
                    ",".join(profile.plasmid_replicons),
                    str(profile.is_elements),
                    str(profile.prophage_hallmark_genes),
                    str(profile.genomic_islands),
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
