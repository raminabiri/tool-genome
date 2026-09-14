# Project template

This folder is a self-contained project workspace for one organism. Copy the
whole `Projects/<Name>/` folder to start a new project for a different
organism — only `config/project.yaml` needs editing (the `organism` field,
and the `name`).

## Layout

- `config/project.yaml` — the pipeline's own config file. Edit `project.organism`
  for a new species; everything else can usually stay as-is.
- `input/genomes/` — put the real genome FASTA files (`.fna`/`.fasta`/`.fa`)
  here, in as many subfolders as you like (genome discovery is recursive).
- `output/` — everything the pipeline itself writes when you run it against
  this `config/project.yaml`: QC reports, standardized genomes, annotation,
  AMR/virulence/toxin-antitoxin/defense/mobile-element reports, typing,
  variants, phylogeny, plasmid/HGT, epidemiology, pangenomics, PFGE gel
  images, comparative/integrated analysis, provenance records, run logs,
  and the SQLite run-history database. The pipeline creates every one of
  these subfolders itself as each stage runs — nothing here needs to be
  pre-made by hand.
- `figures/` — for you to collect final, publication-ready figures pulled
  out of `output/` (e.g. a chosen PFGE gel image, a pangenome chart) once
  you've picked which ones go in a paper.
- `tables/` — same idea, for finalized/exported tables (e.g. `.xlsx` copies
  of a `output/.../*.tsv` file, once it's ready for a manuscript).
- `manuscript/` — article drafts specific to this project/organism.

## Running

This template is meant for direct, scripted runs (not the interactive
`python3 genomepipe.py` wizard, which always creates its own project folder
under `projects/` instead of using a path you give it). From the repository
root:

```python
from pathlib import Path
from modules.core.runner import run_existing_project

result = run_existing_project(
    Path("Projects/Helico/config/project.yaml"),
    execute_annotation=True,
    annotation_conda_env="bakta_env",
    # ... add whichever other execute_* / *_conda_env options you need,
    # e.g. execute_pfge=True, pfge_enzymes=("NotI",)
)
print(result)
```

Or copy `run.py` (in this same folder) and edit it directly.
