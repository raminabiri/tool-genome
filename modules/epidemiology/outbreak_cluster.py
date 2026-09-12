"""Outbreak/cluster epidemiological summary, Genomepipe Phase 14.3.

Joins Phase 12's real genomic clusters (modules.phylogenomics.
tree_analysis.LineageAssignment -- single-linkage grouping by patristic
tree distance) with caller-supplied temporal/geographic metadata. This
does not define what an "outbreak" is biologically; it only describes,
per genomic cluster, the date range and locations observed among the
genomes already grouped together in Phase 12 -- a real, standard first
step in outbreak investigation (are genomically-related cases also
close in time/place?), not a claim of confirmed transmission.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from modules.epidemiology.metadata import EpiMetadataRow
from modules.phylogenomics.tree_analysis import LineageAssignment


@dataclass(frozen=True)
class ClusterEpiSummary:
    cluster_id: str
    genome_ids: tuple[str, ...]
    earliest_date: str
    latest_date: str
    locations: tuple[str, ...]


def build_cluster_epi_summary(
    assignments: tuple[LineageAssignment, ...],
    epi_rows: tuple[EpiMetadataRow, ...],
) -> tuple[ClusterEpiSummary, ...]:
    epi_by_genome = {row.genome_id: row for row in epi_rows}

    genomes_by_cluster: dict[str, list[str]] = {}
    for assignment in assignments:
        if assignment.cluster_id is not None:
            genomes_by_cluster.setdefault(assignment.cluster_id, []).append(assignment.genome_id)

    summaries = []
    for cluster_id, genome_ids in genomes_by_cluster.items():
        dated = [
            (epi_by_genome[gid].decimal_year, epi_by_genome[gid].collection_date)
            for gid in genome_ids
            if gid in epi_by_genome and epi_by_genome[gid].decimal_year is not None
        ]
        earliest = min(dated, default=(None, ""))[1]
        latest = max(dated, default=(None, ""))[1]

        locations = tuple(sorted({
            epi_by_genome[gid].geo_location
            for gid in genome_ids
            if gid in epi_by_genome and epi_by_genome[gid].geo_location
        }))

        summaries.append(ClusterEpiSummary(
            cluster_id=cluster_id,
            genome_ids=tuple(sorted(genome_ids)),
            earliest_date=earliest,
            latest_date=latest,
            locations=locations,
        ))
    return tuple(sorted(summaries, key=lambda s: s.cluster_id))


def write_cluster_epi_summary(summaries: tuple[ClusterEpiSummary, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["cluster_id", "genome_count", "genome_ids", "earliest_date", "latest_date", "locations"]
    lines = ["\t".join(header)]
    for s in summaries:
        lines.append("\t".join([
            s.cluster_id, str(len(s.genome_ids)), ",".join(s.genome_ids),
            s.earliest_date, s.latest_date, ",".join(s.locations),
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
