"""Per-genome genomic epidemiology report, Genomepipe Phase 14.6.

One row per genome combining Phase 12's cluster assignment with this
phase's temporal/geographic metadata and root-to-tip distance -- the
single reference table an outbreak investigation would actually read,
rather than five separate files that all need to be joined by hand.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from modules.epidemiology.metadata import EpiMetadataRow
from modules.phylogenomics.tree_analysis import LineageAssignment


@dataclass(frozen=True)
class EpidemiologyReportRow:
    genome_id: str
    lineage_id: str
    cluster_id: str
    collection_date: str
    geo_location: str
    root_to_tip_distance: str


def build_epidemiology_report(
    assignments: tuple[LineageAssignment, ...],
    epi_rows: tuple[EpiMetadataRow, ...],
    root_to_tip_distances: dict[str, float] | None = None,
) -> tuple[EpidemiologyReportRow, ...]:
    epi_by_genome = {row.genome_id: row for row in epi_rows}
    root_to_tip_distances = root_to_tip_distances or {}

    rows = []
    for assignment in assignments:
        epi = epi_by_genome.get(assignment.genome_id)
        distance = root_to_tip_distances.get(assignment.genome_id)
        rows.append(EpidemiologyReportRow(
            genome_id=assignment.genome_id,
            lineage_id=assignment.lineage_id or "",
            cluster_id=assignment.cluster_id or "",
            collection_date=epi.collection_date if epi else "",
            geo_location=epi.geo_location if epi else "",
            root_to_tip_distance="" if distance is None else str(distance),
        ))
    return tuple(rows)


def write_epidemiology_report(rows: tuple[EpidemiologyReportRow, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "genome_id", "lineage_id", "cluster_id", "collection_date", "geo_location", "root_to_tip_distance",
    ]
    lines = ["\t".join(header)]
    for r in rows:
        lines.append("\t".join([
            r.genome_id, r.lineage_id, r.cluster_id, r.collection_date, r.geo_location, r.root_to_tip_distance,
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
