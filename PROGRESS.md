# PROGRESS (handoff 2026-10-30 17:15)

## 1. Current goal
Finish `helicobacter_pylori` (9,480 genomes) for a Nature Communications
paper: one story = global emergence/spread of AMR in H. pylori. Axes:
(1) convergent origins on the tree + country antibiotic consumption,
(2) population-aware GWAS on the pangenome, (3) ESM-2 scoring of rdxA/frxA
missense (metronidazole). No wet lab. Code stays organism-agnostic; every
phase resumes after a stop/reboot; dashboard must work without Claude.
NOW: phase 11 (Panaroo, 2 batches) running; then 13, then 14-16.

## 2. Done so far
- Phases 1-10 and 12 DONE. Phase 9: IQ-TREE GTR+G4, 1,526 taxa, 244,476
  parsimony-informative sites, LogL -56,047,114.4, UFBoot converged at
  it.510 (corr 0.991), finished 2026-10-30 02:32. PFGE: 2 enzymes, 18,664
  pattern groups.
- Phase 11 RUNNING since 2026-10-30 16:23 in user unit `gp-phase11`
  (MemoryMax 22G), batch 1/2 (763 genomes); at 16:59 anon 5.7 GiB.
  Est. ~4 h/batch + merge, ~9-10 h total. Log: output/logs/pipeline.log.
- Panaroo pilots (scratchpad, strict, -t 12): 100 g 519 s; 200 g 1,547 s;
  400 g 4,873 s, peak anon 9.70 GiB near the END. Time ~n^1.66, memory
  ~n^0.9 -> 1,525 in one run ~32 GiB (> cap). Merge test on same 200
  genomes: 2x100+merge 2,162 s vs single 1,547 s; merged core 1213/shell
  402/cloud 1699/total 3363 vs single 1181/447/1904/3585.
- Phases 14-16 BUILT + tested, NOT RUN (user: only after Panaroo).
  Envs: pyseer_env (pyseer 1.4.2), esm_env (torch 2.15 CPU, fair-esm 2.0.0;
  ESM weights download on first run, ~2.5 GB).
- Consumption table: projects/helicobacter_pylori/input/antibiotic_consumption.tsv
  (+ _by_year): Klein et al. 2024 PNAS Dataset S1 (IQVIA, 67 countries,
  2016-2023) / World Bank population -> DDD/1000/day. 33 of 54 countries
  with >= 20 genomes (6,779 genomes); no Iran/Bhutan/Bangladesh; no
  metronidazole class. Sanity: macrolide Sweden 0.63, Japan 3.3, Turkey 4.1.
- Dashboard (system service `genomepipe-webapp`, port 8501): launches via
  webapp/launcher.py (systemd-run --user, MemoryMax 22G, Restart=on-failure
  x3, OOMPolicy=continue, run record output/logs/active_run.json cleared on
  clean exit or Stop); always autorefreshes (4 s live / 30 s idle); live
  phase pages show memory (anon) + last log lines; IQ-TREE panel.
  All 16 pages render (Streamlit AppTest, no exceptions). Linger=yes.
- Metadata: tree genomes country 94% / year 47%; all 9,480: 92% / 69%.
- Dereplication useless for H. pylori: 1,519 unique -> 1,383 at <=1000 SNPs.
- Tests: 739 passed (`.venv/bin/python -m pytest -q`).
- Git: branch `agent/phase-2-6-integrated`, pushed to 01e9d3f; see 11-01 notes for latest commit.

- 2026-10-30 night: phase 11 batch 1 (763) OOM-killed twice at 22G
  (18:40, 21:55). Attempt 3 started 22:18 with live override
  `set-property --runtime MemoryMax=27G MemorySwapMax=6G` (Chrome closed).
  Watcher unit `gp-phase11-watch` (scratchpad phase11_fallback.sh, log
  phase11_fallback.log): on OOM it moves pangenomics/batches ->
  batches_oom_763_HHMM, sets PANAROO_BATCH_SIZE=510, relaunches via
  launcher with 27G. NOTE: manifest is reused when the genome SET matches,
  so changing batch size alone does NOT re-split (must move manifest).
- 2026-10-31: with 27G+6G swap BOTH batches finished (batch_00 02:53,
  batch_01 07:28; peak 26.8G RAM + 4.1G swap). panaroo-merge (07:28) was
  OOM-killed at 13:51 (peak 27G + swap 4.9G). Watcher stopped by hand
  before it could move the finished batches. Unit gp-phase11 left hanging
  (main python + orphan loky workers, 0.7G; capture_output pipe held by
  orphans => subprocess.run hangs after OOM).
- 14:40 merge retry: new PANAROO_MERGE_THREADS=4 (PanarooConfig.merge_threads,
  runner pangenomics_merge_threads; test added, 740 passed). Relaunched via
  launcher with 27G + runtime MemorySwapMax=6G; both batches reused.
  If OOM again: try panaroo-merge --merge_paralogs (must go in Methods).
- 11-01 06:47: merge at final clean stage (where it OOM'd before),
  panaroo-merge main proc RSS 25 GiB (threads do NOT lower this peak).
  User added temp swap /swap2.img 16G (not in fstab; remove later:
  `sudo swapoff /swap2.img && sudo rm /swap2.img`); unit MemorySwapMax=20G.
- 11-01 07:27: merge OOM AGAIN at 27G RAM + 20G swap (both at cap) =>
  panaroo-merge of 2x763 needs > 47 GiB; dead end on this machine. Unit
  hangs again (orphans). Proposed: phase 15 on unitigs (unitig-caller;
  AMR in Hp is mostly point mutations), pangenome via PPanGGOLiN or
  per-batch Panaroo -- awaiting user decision.
- 11-01 14:37 (user: "do what you think best"): switched phase 11 to
  PPanGGOLiN (new modules/pangenomics/ppanggolin_screen.py, runner
  pangenomics_tool, PANGENOME_TOOL="ppanggolin"; env ppanggolin_env 2.3.2;
  pilot 100 genomes 37 s / 0.95 GB; core 1,169 vs Panaroo ~1,180, cloud
  larger). Phase 15 now unitig GWAS by default (unitig-caller 1.3.2 in
  unitig_env; pyseer --kmers; prereq 15<-9). Runner logs non-zero
  pangenome exit as ERROR (137 = likely OOM). 744 tests passed.
  Phase 11 relaunched 14:37 (22G cap; anon ~8 GiB at clustering).
  Panaroo batch outputs kept in pangenomics/batches (could delete later).
- 11-01 14:58: PHASE 11 DONE (PPanGGOLiN, 1,526 genomes, 7.5 min). First
  try OOM'd only in `all`'s forked flat-file writers (~9 GiB each); fixed:
  `all --no_flat_files` + `write_pangenome -c 1` (745 tests). Result: core
  1,155 / soft 82 / shell 404 / cloud 12,642 / total 14,283; unique 6,152
  (likely many fragments from drafts -- check before interpreting).
  PPanGGOLiN partitions: persistent 1,244 / shell 1,012 / cloud 12,027.
  Leftover panaroo-merge temp dirs pangenomics/tmpd06zuhve, tmpglwl5aji.
- 11-01 16:51: phases 13 + 14 DONE. Fixed Fisher OverflowError
  (modules/utils/association.py: int sum; test vs scipy; 746 passed).
  Phase 14: 19 determinants, 2 clonal / 16 repeated. rrl_A2143G 222
  carriers, 172 gains, ratio 0.88 (repeated; largest clade 8).
  Clonal: pbp1a_S543R (333, ratio 0.44, clade 123 Spain/Chile/Portugal/
  Colombia -- maybe lineage marker, not AMR: review), gyrA_N87 (ratio 0.66,
  clade 64 USA/Colombia). gyrA_D91/N87 position rows overlap allele rows.
  Consumption (33 countries): BL rho 0.37 p 0.033, QUIN 0.35 p 0.045,
  MAC 0.28 p 0.11, TET ~0; none survive 4-test Bonferroni; rho and OR
  disagree in sign for MAC/QUIN (check); RIFAMYCIN rho empty.
  Phase 13 cross-layer tests trivial (AMR/virulence in ~all genomes).
- 11-01 17:08: phase 14 fixes + rerun. Position-only catalog sites now
  named by observed allele (gyrA_N87+K -> gyrA_N87K) so AMRFinder POINTX and
  catalog calls merge (resistance_trends._point_determinants). Consumption:
  OR 95% CI columns, "no variation" note (RIFAMYCIN: 0 resistant), weighting
  caveat. Now 20 determinants, 2 clonal (pbp1a_S543R, catA1). gyrA_N87T
  ratio 0.55, clade 22 USA. MACROLIDE OR 0.84 (0.78-0.90) vs rho +0.28:
  China (1,304 genomes, 36% resistant, consumption 0.52 DID -- implausibly
  low, likely IQVIA hospital-only panel). Without China: MAC rho 0.38
  p 0.031; QUIN 0.39 p 0.028; BL 0.31 p 0.083. Decision needed on China.
- 11-01 17:16: China sensitivity (user: "all" + "excluding China" + "China
  only"): run_resistance_emergence(sensitivity_exclude=...), constant
  CONSUMPTION_SENSITIVITY_EXCLUDE=("China",); subset column. Excl. China:
  MAC rho 0.38 p 0.031, OR 1.55 (1.37-1.76) -- sign now agrees; QUIN rho
  0.39 p 0.028; BL 0.31 p 0.083. China only: MAC 36.5% at 0.52 DID.
- pbp1a_S543R literature: only listed as a novel candidate (Vietnam,
  PMC8812189), no MIC/transformation evidence; known AMX resistance is in
  SKN402-404 / KTG555-557 motifs. Our data: 1,840/9,480 (19%) carry it;
  Sweden 20%, Israel 61%, Iberia ~50%, Turkey/Iran ~43%, East Asia <=7% --
  follows ancestry (hpEurope-like), far above reported AMX resistance.
  => lineage polymorphism; EXCLUDED 11-01 (user yes). New
  input/excluded_determinants.tsv (determinant, reason) ->
  drop_determinants/read_exclusions, removed from BOTH phase-14 tables and
  listed with carrier counts in output/.../excluded_determinants.tsv; the
  file holds the full justification for Methods. 750 tests.
  After exclusion: 19 determinants, 1 clonal (catA1, only 5 carriers), 17
  repeated, gyrA_N87T mixed. BETA-LACTAM consumption link collapses: rho
  0.37 p 0.033 -> 0.25 p 0.17 (excl. China 0.29 p 0.11), OR 1.59 -> 1.13.
  So the earlier beta-lactam signal was driven by that lineage marker; only
  MACROLIDE (excl. China) and QUINOLONE remain, neither past Bonferroni.
- Committed e1f8c32 + pushed (branch agent/phase-2-6-integrated). GitHub repo
  renamed to tool-genome; origin URL updated.

## 3. Files changed (uncommitted)
- New: webapp/launcher.py, webapp/genomepipe-resume.service,
  modules/epidemiology/resistance_emergence.py (phase 14),
  modules/gwas/pyseer_screen.py (15), modules/ml_prediction/protein_lm.py +
  esm_score.py (16), scripts/ufboot_from_checkpoint.py,
  scripts/build_consumption_table.py; tests for each (epidemiology, gwas,
  ml_prediction, webapp/test_phase_launch).
- webapp/app.py: launcher wiring, live-run panel, IQ-TREE panel, consumption
  upload on phase 14 page, Working page stage fix, autorefresh.
- run_full_pipeline_phased.py: phases 14-16 (labels, stages, builder),
  PANAROO_BATCH_SIZE=765, phylogeny settings.
- modules/core/pipeline_phases.py (16 phases, prereqs 14<-9, 15<-11, 16<-2),
  modules/docx_report.py (Persian labels), modules/core/runner.py
  (pangenomics_batch_size, phylogeny_bootstrap_convergence=0.95,
  phylogeny_max_iterations, snp-sites, -mem/-m).
- modules/pangenomics/panaroo_screen.py: --remove-invalid-genes,
  execute_panaroo_batched (fixed-seed shuffle, manifest.tsv, per-batch
  .panaroo_done, panaroo-merge).
- modules/phylogenomics/iqtree_screen.py: -bcor/-nm, resume drops -redo and
  reruns the args of the last `Command:` line in tree.log.
- Phase 8/9 earlier: step_reuse.py (ledger_dir), snippy_{screen,core}.py,
  snp_sites.py (.done marker). Tests updated for 16 phases.

## 4. Key decisions and rejected approaches
- Git holds ONLY code + pipeline assets (user rule; never projects/).
- Panaroo: 2 batches (user choice over my 3-batch advice: closer to a single
  run; accepts losing ~8 h if OOM). Rejected: single run (~32 GiB, OOM near
  end, no resume); 4 batches (more merge loss); all 9,480 drafts in 700-batches
  (~2 days + unknown merge, fragmented genes inflate cloud).
- UFBoot -bcor 0.95 default for NEW projects (0.99 cost days); current tree
  kept 0.99. Rejected: changing args mid-run (IQ-TREE then keeps only the
  initial tree; tested), stopping early (UFBoot written only at the end).
- IQ-TREE over FastTree; fixed GTR+G4 (ModelFinder ignores -mem, ~49 GB).
- MemoryMax=22G (OS/desktop ~6 GB). OOMPolicy=continue: no 3x 4-h retries.
- Phase 14 parsimony: midpoint root, root susceptible, 200 shuffles;
  pattern = clonal spread (p<0.05, ratio<0.5) / repeated (ratio>=0.8).
- Phase 16: wild-type-marginal ESM LLR, threshold -7 (heuristic, unvalidated).
- Consumption: PNAS 2024 by-class data over WHO GLASS (dashboard only).
- One Nature Comms paper with all three axes + a separate software paper;
  no salami slicing. Manuscript: do not start without go-ahead.

## 5. Known bugs
- Boot resume service not enabled (`systemctl --user is-enabled
  genomepipe-resume.service` -> `not-found`); classifier blocked
  "[Unauthorized Persistence]". User must run:
  `cp webapp/genomepipe-resume.service ~/.config/systemd/user/ &&
   systemctl --user daemon-reload && systemctl --user enable genomepipe-resume.service`
- Launch success/warning message is erased by the immediate st.rerun().
- `find_running_pipeline_pid` / `pkill -f` match any cmdline containing the
  pattern; a `pkill -f` killed its own Monitor shell (exit 144).
- fconst sanity: invariant-site GC 29% vs reference 38.5%; check `snp-sites -C`.
- `annotation_qc_pass=0, annotation_qc_fail=9480` in reuse-path summaries.
- frxA_LoF "L39*" in ~55% of genomes; frxA/rdxA/rpoB catalog rows need review.
- MLST 7,468/9,480 `ST=-`; 51.6% of islands span a contig junction. Unverified.
- Past IQ-TREE OOM: `ERROR: Not enough memory, allocation of 48860895872
  bytes failed (bad_alloc)`; kernel `Out of memory: Killed process (iqtree)`.
- Environmental: reboots/power loss, `OSError: [Errno 28] No space left on
  device` (qc_report.py:49) once; disk now 206 GB free.

- OOM'd Panaroo (returncode 137) is logged as "finished" with zeros, not
  as a failure.
- Dashboard (pre-18:35) showed only 13 phases: service needs restart after
  changes to imported modules (Streamlit reloads only app.py).
- MLST `ST=-` is mostly biology (novel alleles 4,190; partial 2,669;
  new combos 290; missing 319). Proposed: PopPUNK/fastbaps populations,
  MLST reason column -- awaiting go-ahead.

## 6. Next steps (priority order, one session each)
1. (phase 11 done) User sudo: remove /swap2.img; restart genomepipe-webapp.
2. Phase 14 open: pbp1a_S543R lineage marker vs AMR (NCBI AMRFinder POINTX
   row); China consumption (exclude / sensitivity?).
3. Phase 15 GWAS (pyseer) -- check hits against the tree for lineage effects.
4. Phase 16 ESM (first run downloads weights); compare missense-LoF calls
   with any published metronidazole MIC data.
5. Commit + push all code (code only), then Docker packaging plan for students.
6. Fix data issues before writing: ST=-, frxA L39*, junction islands,
   annotation_qc counters, fconst GC.
7. Show launch notice after rerun; pgrep false positives.
