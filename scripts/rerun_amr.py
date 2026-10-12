"""Re-run ONLY the AMR phase (AMRFinderPlus + abricate + mutation catalog)
for a project, then refresh sample metadata and resistance trends --
without touching any other phase's output. Works for any organism.

Resumable: per-genome outputs already on disk are reused (abricate TSVs,
AMRFinderPlus TSVs, point-mutation call files), so after an interruption
just run it again. To force a genome to be redone, delete its files under
output/amr/.

Usage:
    .venv/bin/python scripts/rerun_amr.py --project NAME [--wait-for-file PATH]

--wait-for-file: wait (polling every 5 min) until PATH exists and has
been modified after this script started -- e.g. the main run's
output/amr/amr_report.tsv, so this starts only after the running
pipeline has finished its own AMR phase and the two never write output/amr/
at the same time.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

import run_full_pipeline_phased as phased  # noqa: E402


def wait_for_fresh_file(path: Path, since: float, poll_seconds: int = 300) -> None:
    while not (path.is_file() and path.stat().st_mtime > since):
        print(f"waiting for {path} to be (re)written...", flush=True)
        time.sleep(poll_seconds)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--project", required=True)
    parser.add_argument("--wait-for-file", type=Path)
    args = parser.parse_args(argv)

    project_root = REPO_ROOT / "projects" / args.project
    config = project_root / "config" / "project.yaml"
    if not config.is_file():
        parser.error(f"no such project config: {config}")

    if args.wait_for_file:
        wait_for_fresh_file(args.wait_for_file, time.time())

    full_ids, _complete_ids = phased.compute_or_load_genome_selection(project_root)
    phased.stage_amr(config, full_ids)
    phased.regenerate_project_report(project_root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
