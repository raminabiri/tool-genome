"""Plasmid replicon typing via PlasmidFinder (through the shared abricate
wrapper), Genomepipe Phase 8.1.

PlasmidFinder identifies replicon (Inc-type) markers -- real, established
evidence a contig is plasmid-derived -- but is not full plasmid
mobility/relaxase typing (MOB-suite territory; its conda/pip dependency
resolution failed repeatedly in this environment after real attempts,
see commit history). Treat "plasmid replicon found" as solid evidence of
a plasmid; absence of a hit does not rule one out (novel/untyped
replicons exist).
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path


def to_float(value: str | None) -> float:
    try:
        return float(value) if value else 0.0
    except ValueError:
        return 0.0


@dataclass(frozen=True)
class PlasmidHit:
    genome_id: str
    replicon: str
    product: str
    contig: str
    start: int
    end: int
    percent_coverage: float
    percent_identity: float


def parse_plasmidfinder_tsv(genome_id: str, tsv_path: Path | None) -> tuple[PlasmidHit, ...]:
    if tsv_path is None or not tsv_path.is_file():
        return ()

    hits: list[PlasmidHit] = []
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            hits.append(
                PlasmidHit(
                    genome_id=genome_id,
                    replicon=row.get("GENE", ""),
                    product=row.get("PRODUCT", ""),
                    contig=row.get("SEQUENCE", ""),
                    start=int(row["START"]) if row.get("START") else 0,
                    end=int(row["END"]) if row.get("END") else 0,
                    percent_coverage=to_float(row.get("%COVERAGE")),
                    percent_identity=to_float(row.get("%IDENTITY")),
                )
            )
    return tuple(hits)


def write_plasmid_hits(hits: tuple[PlasmidHit, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "genome_id", "replicon", "product", "contig", "start", "end",
        "percent_coverage", "percent_identity",
    ]
    lines = ["\t".join(header)]
    for hit in hits:
        lines.append(
            "\t".join(
                [
                    hit.genome_id, hit.replicon, hit.product, hit.contig,
                    str(hit.start), str(hit.end),
                    str(hit.percent_coverage), str(hit.percent_identity),
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
