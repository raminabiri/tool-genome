"""Resistance prevalence by drug class x country x year, trend (odds
ratio per year) and projection -- from a project's AMR output already on
disk; any organism. Also refreshes output/epidemiology/epi_metadata.tsv
from the project's metadata files first.

Usage:
    .venv/bin/python3 run_resistance_trends.py --project NAME \
        [--include-candidate] [--include-abricate] [--projection-year 2030] \
        [--min-genomes 30] [--min-years 4]

Output: projects/NAME/output/resistance_trends/{prevalence_by_year,trends}.tsv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT))

from modules.epidemiology.resistance_trends import run_resistance_trends  # noqa: E402
from run_full_pipeline_phased import compute_or_load_genome_selection, refresh_epi_metadata  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--project", required=True)
    parser.add_argument("--include-candidate", action="store_true",
                        help="also count catalog sites with evidence=candidate (e.g. loss-of-function)")
    parser.add_argument("--include-abricate", action="store_true",
                        help="also count abricate (CARD) gene presence as resistance")
    parser.add_argument("--projection-year", type=int)
    parser.add_argument("--min-genomes", type=int, default=30)
    parser.add_argument("--min-years", type=int, default=4)
    args = parser.parse_args(argv)

    project_root = REPO_ROOT / "projects" / args.project
    config = project_root / "config" / "project.yaml"
    full_ids, _ = compute_or_load_genome_selection(project_root)
    refresh_epi_metadata(config, full_ids)
    evidence = ("established", "candidate") if args.include_candidate else ("established",)
    summary = run_resistance_trends(
        project_root / "output", evidence_levels=evidence, include_abricate=args.include_abricate,
        projection_year=args.projection_year, min_genomes=args.min_genomes, min_years=args.min_years,
    )
    print(f"{summary.genomes_with_time_and_place}/{summary.genomes_screened} screened genomes have year + country; "
          f"drug classes: {', '.join(summary.drug_classes) or 'none'}; projection year {summary.projection_year}")
    print(f"Output: {summary.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
