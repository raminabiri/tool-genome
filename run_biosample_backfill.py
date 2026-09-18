"""Backfills real NCBI BioSample collection_date/geo_loc_name for a
project's ALREADY-DOWNLOADED genomes -- for projects (like this one's
real ~13,200-genome H. pylori collection) whose genomes were acquired
before NCBI.fetch_biosample_metadata() / modules.download.biosample_metadata
existed. Does NOT re-download any genome sequence -- only queries NCBI's
own metadata endpoint (`datasets summary genome accession ...`) for
accessions already on disk, in batches, exactly like download_genomes()
does for a fresh download.

Only NCBI/GTDB-sourced genomes can be backfilled this way (genome_id
must follow the "<accession>_..." naming convention) -- others (e.g.
BV-BRC) are skipped and counted, not guessed at. Resumable: accessions
already recorded in biosample_metadata.tsv are skipped, so an
interrupted run can just be re-run.

Usage:
    .venv/bin/python3 run_biosample_backfill.py --project NAME [--batch-size 150]
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from modules.download.biosample_metadata import (  # noqa: E402
    accession_from_genome_id,
    recorded_accessions,
    write_biosample_metadata,
)
from modules.download.ncbi import NCBI  # noqa: E402
from modules.qc.input_manager import GenomeInputManager  # noqa: E402

PROJECTS_ROOT = ROOT / "projects"


def _chunks(items: list[str], size: int):
    for start in range(0, len(items), size):
        yield items[start:start + size]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--project", required=True)
    parser.add_argument("--batch-size", type=int, default=150)
    args = parser.parse_args()

    project_root = PROJECTS_ROOT / args.project
    genome_dir = project_root / "input" / "genomes"
    if not genome_dir.is_dir():
        raise SystemExit(f"No {genome_dir} -- is '{args.project}' a real project with genomes?")

    genomes = GenomeInputManager(genome_dir).discover()
    print(f"Discovered {len(genomes)} real genome file(s) under {genome_dir}")

    accessions_by_genome_id = {g.genome_id: accession_from_genome_id(g.genome_id) for g in genomes}
    all_accessions = sorted({acc for acc in accessions_by_genome_id.values() if acc})
    not_ncbi_named = sum(1 for acc in accessions_by_genome_id.values() if acc is None)
    print(f"{len(all_accessions)} real, distinct NCBI/GTDB-style accession(s) found "
          f"({not_ncbi_named} genome file(s) don't follow that naming convention -- skipped, not guessed at)")

    already_done = recorded_accessions(genome_dir)
    pending = [acc for acc in all_accessions if acc not in already_done]
    print(f"{len(already_done)} accession(s) already recorded, {len(pending)} left to fetch")

    if not pending:
        print("Nothing to do.")
        return

    ncbi = NCBI(organism="", genome_dir=genome_dir, conda_env="genomepipe_tools")
    batches = list(_chunks(pending, args.batch_size))
    done = 0
    failed_batches = 0
    start = time.monotonic()

    for i, batch in enumerate(batches, start=1):
        try:
            metadata = ncbi.fetch_biosample_metadata(batch)
            write_biosample_metadata(genome_dir, metadata)
            done += len(batch)
        except (RuntimeError, OSError) as exc:  # noqa: BLE001 -- log and keep going, this is a real long batch job
            failed_batches += 1
            print(f"  batch {i}/{len(batches)} FAILED ({len(batch)} accessions): {exc}")
            continue
        elapsed = time.monotonic() - start
        print(f"  batch {i}/{len(batches)}: {done}/{len(pending)} accessions fetched ({elapsed:.0f}s elapsed)")

    print(f"Done. {done} fetched, {failed_batches} batch(es) failed (re-run this script to retry only those).")


if __name__ == "__main__":
    main()
