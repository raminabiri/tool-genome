"""Persists real, already-computed per-genome QC results (modules.qc.
qc_report.GenomeQCRecord + its checksum) so a resumed run does not have
to re-parse and re-hash every genome file it already validated in an
earlier run -- the real, measured cost for a project this size (a real
multi-thousand-genome collection re-validated on every restart, ~37ms/
genome here) is the actual root cause of a resumed run looking silent/
frozen for several real minutes before anything else can proceed.

Same append-only, TSV, "trust but verify against the real file on disk"
pattern used elsewhere in this codebase (modules.download.manifest,
modules.download.biosample_metadata) -- a cache entry is only ever a
hint; modules.core.runner still verifies the genome's real standardized
output file actually exists on disk before treating a cached PASS as
still valid, exactly like the Annotation stage's own
"already has valid output on disk" resume check.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from modules.qc.qc_report import GenomeQCRecord


@dataclass(frozen=True)
class QCCacheEntry:
    original_genome_id: str
    qc_record: GenomeQCRecord
    checksum_sha256: str


def cache_path(output_root: Path) -> Path:
    return output_root / "qc" / "qc_cache.tsv"


_FIELDS = (
    "original_genome_id", "genome_id", "status", "sequence_count", "total_bases",
    "n50", "gc_percent", "invalid_bases", "errors", "checksum_sha256", "input_path",
)


def load_qc_cache(path: Path) -> dict[str, QCCacheEntry]:
    """Keyed by the ORIGINAL (pre-normalization) genome_id -- that's the
    only identifier known before real QC work would otherwise run.
    Empty (not an error) when no cache exists yet for this project."""
    if not path.is_file():
        return {}
    entries: dict[str, QCCacheEntry] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            qc_record = GenomeQCRecord(
                genome_id=row["genome_id"],
                path=Path(row["input_path"]),
                status=row["status"],
                sequence_count=int(row["sequence_count"]),
                total_bases=int(row["total_bases"]),
                n50=int(row["n50"]),
                gc_percent=float(row["gc_percent"]),
                invalid_bases=int(row["invalid_bases"]),
                errors=tuple(row["errors"].split("|")) if row["errors"] else (),
            )
            entries[row["original_genome_id"]] = QCCacheEntry(
                original_genome_id=row["original_genome_id"],
                qc_record=qc_record,
                checksum_sha256=row["checksum_sha256"],
            )
    return entries


def append_qc_cache_entry(path: Path, entry: QCCacheEntry) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    is_new = not path.is_file()
    with path.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        if is_new:
            writer.writerow(_FIELDS)
        qc = entry.qc_record
        writer.writerow([
            entry.original_genome_id,
            qc.genome_id,
            qc.status,
            qc.sequence_count,
            qc.total_bases,
            qc.n50,
            f"{qc.gc_percent:.6f}",
            qc.invalid_bases,
            "|".join(qc.errors),
            entry.checksum_sha256,
            str(qc.path),
        ])
