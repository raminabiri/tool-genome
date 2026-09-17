# Helicobacter pylori project (consolidated)

The single project workspace for *H. pylori* -- previously scattered across
`projects/helicobacter_pylori`, `projects/helicobacter_pylori_case_study`,
`projects/Helico`, and `projects/hp`; those were merged into this one folder
and removed (2026-09-14).

## Layout

- `config/project.yaml` -- points at `input`/`output` (relative paths).
- `input/genomes/` -- the real, canonical genome collection: 13,207 real
  *H. pylori* assemblies (NCBI), already extracted and ready to use.
- `input/metadata/` -- real NCBI datasets metadata CSVs for the collection.
- `input/ena/` -- real ENA-side accession/dedup metadata.
- `output/` -- cleared as of 2026-09-14; the pipeline will recreate every
  subfolder (qc/, standardized/, annotation/, amr/, ..., pfge/,
  comparative/, integration/, provenance/, logs/, benchmark/,
  genomepipe_runs.db) as each stage runs.
- `figures/`, `tables/` -- for curated, publication-ready material pulled
  out of `output/` once you've picked what goes in a paper.
- `manuscript/` -- article drafts and case-study sub-projects. See
  `manuscript/case_study/` (run via `manuscripts/case_study/run_case_study.py`
  at the repository root) for the 50-genome Briefings-manuscript case study;
  it is a self-contained sub-project (its own config/input/output) so it
  doesn't mix with a full-collection run's output.

## Running

Full pipeline over the real collection (see `run.py` in this folder, or
call `run_existing_project` directly against `config/project.yaml`).
Consider `limit=N` or `genome_ids=(...)` for a first pass rather than all
13,207 genomes unattended -- see the comments in `run.py`.
