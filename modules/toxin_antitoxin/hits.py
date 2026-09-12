"""Parsing blastn output into cross-genome toxin-antitoxin hits, a
presence/absence matrix, and a per-genome report, for Genomepipe
Phase 6.2-6.4.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

BLAST_COLUMNS = (
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
)


@dataclass(frozen=True)
class TAHit:
    genome_id: str
    contig: str
    role: str  # "toxin" or "antitoxin"
    ta_type: str  # e.g. "type_II"
    reference_id: str
    description: str
    start: int
    end: int
    percent_identity: float
    evalue: float
    # "blast_tadb" (literal-sequence match against TADB) or "pfam_hmm"
    # (domain-profile match, modules.toxin_antitoxin.pfam_screen) -- these
    # are different kinds of evidence with different confidence semantics,
    # so callers reading percent_identity should check source first: for
    # pfam_hmm hits it holds the HMM bitscore, not a real percent identity
    # (HMM search has no such concept), kept only so the existing
    # merge/pairing code's tie-breaking works unchanged for both sources.
    source: str = "blast_tadb"


def _parse_reference_id(sseqid: str) -> tuple[str, str, str]:
    # database.py tags subjects as "role|ta_type|index|description".
    parts = sseqid.split("|", 3)
    while len(parts) < 4:
        parts.append("")
    role, ta_type, _index, description = parts
    return role, ta_type, description.replace("_", " ")


def parse_ta_blast_tsv(
    genome_id: str, tsv_path: Path | None, min_identity: float = 70.0
) -> tuple[TAHit, ...]:
    if tsv_path is None or not tsv_path.is_file():
        return ()

    hits: list[TAHit] = []
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", fieldnames=BLAST_COLUMNS)
        for row in reader:
            pident = float(row["pident"])
            if pident < min_identity:
                continue
            role, ta_type, description = _parse_reference_id(row["sseqid"])
            qstart, qend = int(row["qstart"]), int(row["qend"])
            hits.append(
                TAHit(
                    genome_id=genome_id,
                    contig=row["qseqid"],
                    role=role,
                    ta_type=ta_type,
                    reference_id=row["sseqid"],
                    description=description,
                    start=min(qstart, qend),
                    end=max(qstart, qend),
                    percent_identity=pident,
                    evalue=float(row["evalue"]),
                )
            )
    return tuple(hits)


def write_ta_hits(hits: tuple[TAHit, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = [
        "genome_id", "contig", "role", "ta_type", "reference_id",
        "description", "start", "end", "percent_identity", "evalue", "source",
    ]
    lines = ["\t".join(header)]
    for hit in hits:
        lines.append(
            "\t".join(
                [
                    hit.genome_id, hit.contig, hit.role, hit.ta_type, hit.reference_id,
                    hit.description, str(hit.start), str(hit.end),
                    str(hit.percent_identity), str(hit.evalue), hit.source,
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
