"""Quick manual trial of the Genomepipe pipeline (Phases 1-5) on the
existing 5-genome H. pylori test set. Not part of the automated test
suite -- just a convenience script so you can run and inspect the
pipeline yourself.

Usage:
    .venv/bin/python3 try_pipeline.py
"""

from pathlib import Path

from modules.core.runner import run_existing_project

CONFIG = Path("projects/helicobacter_pylori/input/test_run_5/config/project.yaml")

result = run_existing_project(
    CONFIG,
    # limit=None processes all 5 genomes in this test set. Set limit=1
    # for a much faster first look.
    limit=None,
    cpus=4,
    # --- Phase 3: Annotation ---
    execute_annotation=True,
    annotation_tool="bakta",  # or "prokka" (much faster, no big DB needed)
    annotation_conda_env="genomepipe_tools",
    annotation_database=Path("tools/bakta_db/extracted/db"),  # only used by bakta
    # --- Phase 4: AMR ---
    execute_amr=True,
    amr_conda_env="genomepipe_tools",
    amr_organism="Helicobacter_pylori",
    amr_extra_abricate_databases=("card",),
    # --- Phase 5: Virulence & Pathogenicity ---
    execute_virulence=True,
    virulence_conda_env="genomepipe_tools",
    islandpath_conda_env="islandpath_env",
)

print(result)
