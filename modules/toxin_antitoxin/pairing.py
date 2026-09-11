"""Pairing toxin and antitoxin hits into putative TA operons by genomic
proximity, for Genomepipe Phase 6.2 (pair identification) and 6.3
(classification -- ta_type on each pair serves as the system class).

Real type II TA operons have the toxin and antitoxin genes adjacent
(often overlapping by a few bp, or separated by a short intergenic gap)
on the same contig -- this is bacterial operon biology in general, not
specific to any one species, so `max_distance` is caller-tunable rather
than a hardcoded organism-specific value.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path

from .hits import TAHit


def merge_overlapping_hits(hits: tuple[TAHit, ...], merge_gap: int = 30) -> tuple[TAHit, ...]:
    """Collapses near-duplicate/overlapping hits of the same role on the
    same contig into one representative locus. Many similar TADB
    reference entries routinely all hit the same real locus; without this,
    pairing would produce many redundant pairs for one true TA system."""
    by_group: dict[tuple[str, str], list[TAHit]] = {}
    for hit in hits:
        by_group.setdefault((hit.contig, hit.role), []).append(hit)

    merged: list[TAHit] = []
    for group in by_group.values():
        group = sorted(group, key=lambda h: h.start)
        current = group[0]
        for hit in group[1:]:
            if hit.start <= current.end + merge_gap:
                best = current if current.percent_identity >= hit.percent_identity else hit
                current = replace(
                    best,
                    start=min(current.start, hit.start),
                    end=max(current.end, hit.end),
                )
            else:
                merged.append(current)
                current = hit
        merged.append(current)
    return tuple(merged)


def _gap(a: TAHit, b: TAHit) -> int:
    if a.end < b.start:
        return b.start - a.end
    if b.end < a.start:
        return a.start - b.end
    return 0  # overlapping


@dataclass(frozen=True)
class TAPair:
    genome_id: str
    contig: str
    ta_type: str
    toxin: TAHit
    antitoxin: TAHit
    distance: int


def pair_toxin_antitoxin(hits: tuple[TAHit, ...], max_distance: int = 300) -> tuple[TAPair, ...]:
    """Greedy nearest-neighbor pairing: each toxin locus is paired with
    its closest not-yet-used antitoxin locus on the same contig, provided
    the gap is within max_distance bp."""
    merged = merge_overlapping_hits(hits)
    toxins = [h for h in merged if h.role == "toxin"]
    antitoxins = [h for h in merged if h.role == "antitoxin"]

    pairs: list[TAPair] = []
    used: set[int] = set()

    for toxin in toxins:
        best_idx = None
        best_distance = None
        for idx, antitoxin in enumerate(antitoxins):
            if idx in used or antitoxin.contig != toxin.contig:
                continue
            distance = _gap(toxin, antitoxin)
            if distance <= max_distance and (best_distance is None or distance < best_distance):
                best_distance = distance
                best_idx = idx
        if best_idx is not None:
            used.add(best_idx)
            pairs.append(
                TAPair(
                    genome_id=toxin.genome_id,
                    contig=toxin.contig,
                    ta_type=toxin.ta_type,
                    toxin=toxin,
                    antitoxin=antitoxins[best_idx],
                    distance=best_distance,
                )
            )
    return tuple(pairs)


def write_ta_pairs(pairs: tuple[TAPair, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "genome_id", "contig", "ta_type",
        "toxin_description", "toxin_start", "toxin_end", "toxin_identity",
        "antitoxin_description", "antitoxin_start", "antitoxin_end", "antitoxin_identity",
        "distance_bp",
    ]
    lines = ["\t".join(header)]
    for pair in pairs:
        lines.append(
            "\t".join(
                [
                    pair.genome_id, pair.contig, pair.ta_type,
                    pair.toxin.description, str(pair.toxin.start), str(pair.toxin.end),
                    str(pair.toxin.percent_identity),
                    pair.antitoxin.description, str(pair.antitoxin.start), str(pair.antitoxin.end),
                    str(pair.antitoxin.percent_identity),
                    str(pair.distance),
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_ta_matrix(pairs: tuple[TAPair, ...]) -> dict[str, dict[str, bool]]:
    """genome_id -> {ta_type: present}, for Phase 6.4. Granularity is
    ta_type (e.g. "type_II") rather than individual TADB reference ids,
    since a single real locus routinely matches many near-identical TADB
    entries -- ta_type is the comparable, non-redundant unit here."""
    matrix: dict[str, dict[str, bool]] = {}
    for pair in pairs:
        matrix.setdefault(pair.genome_id, {})[pair.ta_type] = True
    return matrix


def write_ta_matrix(matrix: dict[str, dict[str, bool]], genome_ids: tuple[str, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    ta_types = sorted({ta_type for row in matrix.values() for ta_type in row})
    header = ["genome_id", *ta_types]
    lines = ["\t".join(header)]
    for genome_id in genome_ids:
        row = matrix.get(genome_id, {})
        lines.append("\t".join([genome_id, *("1" if t in row else "0" for t in ta_types)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class TAGenomeSummary:
    genome_id: str
    total_pairs: int
    ta_types: tuple[str, ...]


def build_ta_report(pairs: tuple[TAPair, ...], genome_ids: tuple[str, ...]) -> tuple[TAGenomeSummary, ...]:
    by_genome: dict[str, list[TAPair]] = {genome_id: [] for genome_id in genome_ids}
    for pair in pairs:
        by_genome.setdefault(pair.genome_id, []).append(pair)

    summaries = []
    for genome_id in genome_ids:
        genome_pairs = by_genome.get(genome_id, [])
        ta_types = tuple(sorted({pair.ta_type for pair in genome_pairs}))
        summaries.append(TAGenomeSummary(genome_id, len(genome_pairs), ta_types))
    return tuple(summaries)


def write_ta_report(summaries: tuple[TAGenomeSummary, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "total_ta_pairs", "ta_types"]
    lines = ["\t".join(header)]
    for summary in summaries:
        lines.append("\t".join([summary.genome_id, str(summary.total_pairs), ",".join(summary.ta_types)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
