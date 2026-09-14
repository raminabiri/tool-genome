"""Direct, scripted pipeline run for this project folder -- copy this whole
Projects/<Name>/ folder for a new organism, edit config/project.yaml's
organism field, and edit the execute_*/*_conda_env flags below as needed.

Run from the repository root: .venv/bin/python3 Projects/Helico/run.py
"""

from pathlib import Path

from modules.core.runner import run_existing_project

CONFIG = Path(__file__).resolve().parent / "config" / "project.yaml"

# Real conda env names this pipeline's other projects use (see
# modules/core/pipeline_stages.py) -- adjust only if you set up envs
# under different names.
result = run_existing_project(
    CONFIG,
    execute_annotation=True,
    annotation_conda_env="genomepipe_tools",
    execute_amr=True,
    amr_conda_env="genomepipe_tools",
    execute_virulence=True,
    virulence_conda_env="genomepipe_tools",
    # execute_toxin_antitoxin=True, ta_conda_env="genomepipe_tools",
    # execute_defense=True, defense_conda_env="genomepipe_tools",
    # execute_mobile_elements=True, mge_conda_env="genomepipe_tools",
    # execute_typing=True, mlst_conda_env="mlst_env",
    # execute_variants=True, variants_conda_env="snippy_env",
    # execute_phylogeny=True, phylogeny_conda_env="iqtree_env",
    # execute_plasmid_hgt=True,
    # execute_epidemiology=True,
    # execute_pangenomics=True, pangenomics_conda_env="panaroo_env",
    # execute_pfge=True, pfge_enzymes=("NotI",),
    # execute_integration=True,
)

print(result)
