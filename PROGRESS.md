# PROGRESS (updated 2026-10-12 20:35)

## 1. Current goal
Finish the `helicobacter_pylori` 13-phase run (9,480 genomes) with CORRECT
AMR data (point mutations + time/place) for a publishable resistance-trend
analysis. Everything new must be organism-agnostic (user requirement: other
bacteria too; H. pylori is only the first catalog).

## 2. Done so far
- Phase 1 Annotation complete: 9,480/9,480 `valid=True` (Bakta light).
- Main run (PID 201804, `--phases 1,2,3,4,5,6,7,9,10,11,12,13`) is in phase 2,
  genome ~8,900/9,480 at 18:50; phases 3-13 follow automatically.
- Disk: user deleted ~90 GB on 2026-10-08 (db.tar.xz, light tar+parts, pip
  cache, Bakta *.svg). Now 201 GB free (78%). Kept png, embl, json, conda pkgs.
- `guide/` folder (Persian, numbered): 01 run, 02 disk, 03 genome maps,
  04 bugs/fixes, 05 AMR + trends. Update it with every new issue/fix.
- `scripts/rebuild_genome_maps.sh`: rebuilds svg/png offline from .json (~7 s/genome).
- AMR fix + new generic modules (see 3). Tested on a 40-genome scratch copy:
  AMRFinderPlus 0 failures; gyrA calls match AMRFinderPlus exactly.
- 23S/16S numbering verified on 400 real genomes: ref rrl 2058/2059 = H. pylori
  A2142/A2143 (motif GACGG[A]AAGAC); A2143G 15%, A2142G 2.5%; neighbours invariant.
- Tests: 683 passed (24 new).
- RUNNING (detached): `scripts/rerun_amr.py --project helicobacter_pylori
  --wait-for-file projects/helicobacter_pylori/output/amr/amr_report.tsv`
  (PID 1541444, log `output/logs/amr_rerun.log`). Waits for the main run's
  phase 2 to finish, then re-runs phase 2 only (~12-14 h), then trends + report.

- 2026-10-12: RESUME for phases 3-7 (+10): per-genome outputs were saved
  but always recomputed, so a reboot restarted phase 3 at genome 1 (~2000
  done were redone). NEW `modules/utils/step_reuse.py` (`StepReuse`, ledger
  `_completed.txt` per output dir, pre-ledger dirs bootstrapped from files
  on disk except the newest = possibly partial). `runner.py` param
  `reuse_existing_outputs`; set True in stage_virulence/TA/defense/
  mobile_elements/typing/plasmid_hgt. Tests 689 passed (6 new,
  `tests/utils/test_step_reuse.py`). guide/04 item 11.
- `rerun_amr.py` (PID 1541444) died 2026-10-09 22:57 at 4420/9480; the
  user's later phase 2-13 run (new code) finished phase 2. Phase 3 is now
  running from the dashboard (PID 12548, `--phase 3`, OLD code) - user
  must stop + restart it from the dashboard to get the resume.

- 2026-10-12: Resume verified live (phase 3 jumped to ~2200 in minutes).
- IslandPath fix: Dimob closes its .ptt after contig 1 (GenomeUtils.pm),
  so drafts were analysed on contig 1 only (774/2003 empty, rest partial;
  old "612443..26349" was a junction-spanning island). Wrapper now merges
  contigs (Biopython) -> runs Dimob -> maps back; new `*.islands.tsv`
  (island_id, contig, start, end, end_contig, length); old `*.islands.txt`
  are wrong and ignored. Verified on 3 real genomes (draft 0->3, 1->5,
  complete 1->1 identical). pathogenicity_islands.tsv has contig columns.
- IQ-TREE resume: `execute_iqtree` drops -redo when ckp.gz newer than the
  alignment; "previous run successfully finished" + treefile -> rc 0.
- Tests 696 passed. Committed + pushed on agent/phase-2-6-integrated
  (campylojej/pneumo deletions NOT committed - ask user).
- No resume possible inside single whole-collection jobs: phase 11
  Panaroo, 12 PFGE, 13 Integration (rerun from start if stopped). Phase 8
  snippy has no per-genome resume (not in this project's run list).

## 3. Files changed (uncommitted)
- NEW `modules/amr/amrfinder_support.py`: DB resolve (explicit > env
  `GENOMEPIPE_AMRFINDER_DB` > Bakta-light bundle > full Bakta > conda default);
  organism -> AMRFinderPlus name (species, then genus, else None) via taxgroup.tsv.
- NEW `modules/amr/point_mutations.py`: catalog-driven blastn screen
  (substitution / region / loss_of_function), multi-copy aware, per-genome
  resumable call files, ref-base validation on catalog load.
- NEW `modules/amr/mutation_catalogs/Helicobacter_pylori/{catalog.tsv,
  reference_genes.fna,README.md}` (ref 26695, GCF_000008525.1).
- NEW `modules/epidemiology/sample_metadata.py` (user sample_metadata.tsv >
  biosample_metadata.tsv; GCA<->GCF twin; date ranges <=3 y; years <1950 dropped).
- NEW `modules/epidemiology/resistance_trends.py` (Wilson CI, IRLS logistic,
  ALL / ALL_adjusted (country FE) / per country, projection with CI).
- `modules/epidemiology/metadata.py`: `country` field + column.
- `modules/core/runner.py`: params `amr_mutation_catalog`, `reuse_existing_amr`;
  WARNING on AMRFinderPlus failure; result fields `amr_failed`,
  `point_mutation_hits_found`; writes `amr/point_mutation_calls.tsv`.
- `run_full_pipeline_phased.py`: `stage_amr` passes organism/DB/catalog/reuse,
  then `stage_resistance_trends`; `refresh_epi_metadata` before integration.
- `modules/core/cli.py`: same AMR resolution for the interactive path.
- NEW `run_resistance_trends.py`, `scripts/rerun_amr.py`,
  `scripts/build_mutation_reference.py`, `scripts/rebuild_genome_maps.sh`.
- Tests: NEW `tests/amr/test_amrfinder_support.py`, `test_point_mutations.py`,
  `tests/epidemiology/test_sample_metadata.py`, `test_resistance_trends.py`;
  `tests/epidemiology/test_epi_metadata.py` (country column).
- `guide/*` (new), `PROGRESS.md`.

## 4. Key decisions and rejected approaches
- Generic catalog engine instead of H. pylori code: user wants all bacteria.
- Own blastn catalog instead of RGI: RGI not installed; AMRFinderPlus lacks
  H. pylori 23S/16S/rdxA/frxA; catalog runs offline.
- Evidence levels: `established` counted in trends; `candidate` (rpoB region,
  rdxA/frxA LoF) only with `--include-candidate`. Reason: frxA "L39*" in ~55%
  and rpoB V538I look like natural polymorphisms.
- abricate/CARD hits excluded from trends: gene presence (e.g. hp1181 efflux,
  found in every genome) is not resistance.
- Re-run phase 2 in a separate process after the main run's phase 2 instead
  of stopping the main run: no lost progress; the two never write amr/ at once.
- No statsmodels (not installed): own IRLS logistic + scipy normal p-values.
- Keep png (paper figures), embl (ENA submission), json (map rebuild).
- Bakta light for the remaining annotation (full DB I/O-bound, ~5 min/genome).
- Keep `tools/bakta_db/extracted/` (84 GB): full mode + TA phase `pfam.h3m`.

## 5. Known bugs
- Main run's own phase 2 output is still the OLD broken one (process loaded
  old code): no AMRFinderPlus results, only abricate. Fixed by the re-run.
- `annotation_qc_pass=0, annotation_qc_fail=9480` in every reuse-path phase
  summary (pre-existing, seen in pipeline.log); real outputs look fine. Unexplained.
- frxA_LoF "L39*" in ~55% of genomes -> probably not resistance; catalog row
  needs expert review (also rpoB RRDR region row).
- Re-run and main-run phases 3+ both rewrite shared summary files
  (qc_report.tsv, annotation_summary.tsv) - identical content, small race risk.
- git: `projects/campylojej` and `projects/pneumo` show as deleted (happened
  before this session, not by Claude). Ask user whether intentional.
- Environmental: GNOME suspend, "Happ" VPN flapping, ollama load, full disk
  (`OSError: [Errno 28] No space left on device` in `modules/qc/qc_report.py`
  line 49, 2026-10-07) can kill runs.

## 6. Next steps (priority order)
0. Running phase 3 (PID 22936, started 20:38) uses OLD IslandPath code:
   user must stop + restart phase 3 once more; VFDB results are reused,
   IslandPath is recomputed for all 9480 (~4 s each, ~11 h total).
0b. Optionally delete old `virulence/islandpath/*.islands.txt`.
1. Check `tail output/logs/amr_rerun.log` and `grep FAILED` in it; confirm it
   started after main phase 2 and finishes (`Resistance trends:` line).
2. Review `output/resistance_trends/trends.tsv` + `prevalence_by_year.tsv` and
   `amr/point_mutation_calls.tsv` (A2143G ~15%, gyrA ~19%/8% expected).
3. Investigate `annotation_qc_fail=9480` in reuse path (`runner.py`, annotation QC).
4. Ask user about campylojej/pneumo deletion; then commit the new work on
   branch `agent/phase-2-6-integrated` (only when user asks).
5. Expert review of `Helicobacter_pylori/catalog.tsv`; decide frxA/rpoB rows.
6. Add sampling-bias weights (1/cluster size from phylogeny, phase 9) to
   `run_resistance_trends(weights=...)` once the tree exists.
7. Add a catalog for a second organism (e.g. Campylobacter) to prove genericity.
8. Update bilingual README (fa/en) for AMR catalog + trends features.
9. Manuscript-writing feature: deferred; do not start without go-ahead.
