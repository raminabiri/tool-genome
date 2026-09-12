"""Combined CRISPR/Cas/Restriction-Modification defense-system profile,
Genomepipe Phase 7.6 (profile matrix) / 7.7 (association reuses
modules.utils.profile_comparison directly, like AMR/virulence/TA do).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from ..utils.pfam_hmm import DomtbloutHit
from .cas_domains import cas_types_for_domains
from .rm_domains import rm_mechanisms_for_domains


@dataclass(frozen=True)
class DefenseGenomeProfile:
    genome_id: str
    crispr_arrays: int
    cas_types: tuple[str, ...]
    rm_mechanisms: tuple[str, ...]


def build_defense_profile(
    genome_id: str,
    crispr_array_count: int,
    cas_hits: tuple[DomtbloutHit, ...],
    rm_hits: tuple[DomtbloutHit, ...],
) -> DefenseGenomeProfile:
    cas_domain_names = frozenset(hit.domain for hit in cas_hits)
    rm_domain_names = frozenset(hit.domain for hit in rm_hits)
    return DefenseGenomeProfile(
        genome_id=genome_id,
        crispr_arrays=crispr_array_count,
        cas_types=cas_types_for_domains(cas_domain_names),
        rm_mechanisms=rm_mechanisms_for_domains(rm_domain_names),
    )


def build_defense_matrix(profiles: tuple[DefenseGenomeProfile, ...]) -> dict[str, dict[str, bool]]:
    matrix: dict[str, dict[str, bool]] = {}
    for profile in profiles:
        row = matrix.setdefault(profile.genome_id, {})
        if profile.crispr_arrays > 0:
            row["crispr_array"] = True
        for cas_type in profile.cas_types:
            row[f"cas_{cas_type}"] = True
        for mechanism in profile.rm_mechanisms:
            row[f"rm_{mechanism}"] = True
    return matrix


def write_defense_matrix(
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


def write_defense_report(profiles: tuple[DefenseGenomeProfile, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "crispr_arrays", "cas_types", "rm_mechanisms"]
    lines = ["\t".join(header)]
    for profile in profiles:
        lines.append(
            "\t".join(
                [
                    profile.genome_id,
                    str(profile.crispr_arrays),
                    ",".join(profile.cas_types),
                    ",".join(profile.rm_mechanisms),
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
