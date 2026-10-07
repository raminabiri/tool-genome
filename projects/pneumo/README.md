# *Streptococcus pneumoniae* project

Project workspace for *Streptococcus pneumoniae*. Genomes were downloaded from NCBI with
`scripts/night_run.sh` / `scripts/ncbi_dl_v2.sh` (overnight run started
Fri 2026-10-02).

## Layout

- `config/project.yaml` -- the pipeline's config (`name: pneumo`,
  `organism: Streptococcus pneumoniae`); points at `input`/`output` (relative paths).
- `input/genomes/` -- the real NCBI assemblies, split into `complete/`,
  `contig/` (etc.) subfolders; genome discovery is recursive.
  `download.log` there is the downloader's log.
- `output/` -- everything the pipeline writes when run against this config:
  QC reports, standardized genomes, annotation, AMR/virulence/toxin-
  antitoxin/defense/mobile-element reports, typing, variants, phylogeny,
  plasmid/HGT, epidemiology, pangenomics, PFGE gel images, comparative/
  integrated analysis, provenance records, run logs, and the SQLite
  run-history database. The pipeline creates every subfolder itself.
- `figures/` -- final, publication-ready figures picked out of `output/`.
- `tables/` -- finalized/exported tables (e.g. `.xlsx` copies of
  `output/.../*.tsv` files) for a manuscript.
- `manuscript/` -- article drafts specific to this project.

## Running

Either select this project in the web dashboard (`launch_webapp.sh`), or run
it directly from the repository root:

```bash
.venv/bin/python3 projects/pneumo/run.py
```

Edit the `execute_*` / `*_conda_env` flags in `run.py` to choose stages.
