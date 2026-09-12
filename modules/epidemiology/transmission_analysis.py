"""Transmission-oriented analysis, Genomepipe Phase 14.4.

Flags genome pairs that are BOTH genomically close (small patristic
distance on Phase 12's tree) AND close in sampling time (small
difference in caller-supplied collection dates) as transmission
candidates -- a real, standard genomic-epidemiology heuristic (the same
two signals real outbreak investigations look at together), not a
transmission-network reconstruction (that needs a dedicated tool like
TransPhylo, which also models within-host diversity and sampling
process explicitly; out of scope here). Both distance and time
thresholds are optional and caller-supplied -- neither has a built-in
default, since what counts as "close" is organism- and outbreak-
specific (a slow-evolving pathogen's meaningful SNP-distance cutoff is
nothing like a fast-evolving one's).
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

from modules.epidemiology.metadata import EpiMetadataRow


@dataclass(frozen=True)
class TransmissionCandidate:
    genome_a: str
    genome_b: str
    patristic_distance: float
    time_difference_years: float


def find_transmission_candidates(
    tree,
    epi_rows: tuple[EpiMetadataRow, ...],
    max_patristic_distance: float | None = None,
    max_time_difference_years: float | None = None,
) -> tuple[TransmissionCandidate, ...]:
    dated_genomes = {row.genome_id: row.decimal_year for row in epi_rows if row.decimal_year is not None}
    terminals = [t for t in tree.get_terminals() if t.name in dated_genomes]

    candidates = []
    for a, b in combinations(terminals, 2):
        distance = tree.distance(a, b)
        time_diff = abs(dated_genomes[a.name] - dated_genomes[b.name])

        if max_patristic_distance is not None and distance > max_patristic_distance:
            continue
        if max_time_difference_years is not None and time_diff > max_time_difference_years:
            continue

        candidates.append(TransmissionCandidate(
            genome_a=a.name, genome_b=b.name,
            patristic_distance=round(distance, 6), time_difference_years=round(time_diff, 4),
        ))
    return tuple(candidates)


def write_transmission_candidates(candidates: tuple[TransmissionCandidate, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_a", "genome_b", "patristic_distance", "time_difference_years"]
    lines = ["\t".join(header)]
    for c in candidates:
        lines.append("\t".join([
            c.genome_a, c.genome_b, str(c.patristic_distance), str(c.time_difference_years),
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
