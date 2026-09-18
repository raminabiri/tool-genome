"""Structured, append-only record of what was actually downloaded per
source database for a project -- lets the webapp's Report page show
real per-database genome counts instead of only a final on-disk total.

Written incrementally by download_genomes() (modules.core.cli), one
entry per source per download run, right after that source's own real
download call reports how many it fetched. Never inferred/guessed after
the fact, and never touched for projects whose genomes were acquired
before this manifest existed -- load_manifest() on those simply returns
an empty tuple, and callers must say so honestly rather than fabricate
a number.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path


def manifest_path(genome_dir: Path) -> Path:
    """genome_dir is always <project>/input/genomes -- the manifest lives
    one level up, alongside it, not inside it (it is not itself genome
    data GenomeInputManager should ever scan)."""
    return genome_dir.parent / "download_manifest.jsonl"


def record_download(genome_dir: Path, source: str, organism: str, count: int) -> None:
    path = manifest_path(genome_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    entry = {
        "source": source,
        "organism": organism,
        "count": count,
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }
    with path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(entry) + "\n")


def load_manifest(genome_dir: Path) -> tuple[dict, ...]:
    path = manifest_path(genome_dir)
    if not path.is_file():
        return ()
    entries = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line:
            entries.append(json.loads(line))
    return tuple(entries)


def summarize_by_source(entries: tuple[dict, ...]) -> dict[str, int]:
    """Total real genomes recorded per source across every download run
    for this project (a source downloaded from twice is summed, not
    overwritten)."""
    totals: dict[str, int] = {}
    for entry in entries:
        totals[entry["source"]] = totals.get(entry["source"], 0) + entry["count"]
    return totals
