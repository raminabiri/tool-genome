"""Plasmid replicon classification and inter-genome plasmid-relatedness
network, Genomepipe Phase 13.1/13.5.

Both build directly on Phase 8's real PlasmidFinder hits
(modules.mobile_elements.plasmid_screen.PlasmidHit) -- no new screening,
just a different view over the same real data: per-genome replicon
summary, and which genome pairs share an identical replicon type (a
real, standard signal of possible plasmid relatedness/transfer, not
proof of actual transfer -- two unrelated plasmids can carry the same
mobilizable replicon).
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

from modules.mobile_elements.plasmid_screen import PlasmidHit


@dataclass(frozen=True)
class PlasmidClassification:
    genome_id: str
    replicon_types: tuple[str, ...]
    plasmid_contig_count: int


def build_plasmid_classification(plasmid_hits: tuple[PlasmidHit, ...]) -> tuple[PlasmidClassification, ...]:
    by_genome: dict[str, list[PlasmidHit]] = {}
    for hit in plasmid_hits:
        by_genome.setdefault(hit.genome_id, []).append(hit)

    classifications = []
    for genome_id, hits in by_genome.items():
        replicon_types = tuple(sorted({hit.replicon for hit in hits}))
        contigs = {hit.contig for hit in hits}
        classifications.append(PlasmidClassification(genome_id, replicon_types, len(contigs)))
    return tuple(classifications)


def write_plasmid_classification(classifications: tuple[PlasmidClassification, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "replicon_types", "plasmid_contig_count"]
    lines = ["\t".join(header)]
    for c in classifications:
        lines.append("\t".join([c.genome_id, ",".join(c.replicon_types), str(c.plasmid_contig_count)]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class PlasmidNetworkEdge:
    genome_a: str
    genome_b: str
    shared_replicons: tuple[str, ...]


def build_plasmid_network(plasmid_hits: tuple[PlasmidHit, ...]) -> tuple[PlasmidNetworkEdge, ...]:
    replicons_by_genome: dict[str, set[str]] = {}
    for hit in plasmid_hits:
        replicons_by_genome.setdefault(hit.genome_id, set()).add(hit.replicon)

    genome_ids = sorted(replicons_by_genome)
    edges = []
    for genome_a, genome_b in combinations(genome_ids, 2):
        shared = tuple(sorted(replicons_by_genome[genome_a] & replicons_by_genome[genome_b]))
        if shared:
            edges.append(PlasmidNetworkEdge(genome_a, genome_b, shared))
    return tuple(edges)


def write_plasmid_network(edges: tuple[PlasmidNetworkEdge, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_a", "genome_b", "shared_replicons", "shared_count"]
    lines = ["\t".join(header)]
    for e in edges:
        lines.append(
            "\t".join([e.genome_a, e.genome_b, ",".join(e.shared_replicons), str(len(e.shared_replicons))])
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
