# PROGRESS (handoff 2026-11-02 17:00)

## 1. Current goal
Finish `helicobacter_pylori` (9,480 genomes) for a Nature Communications
paper: one story = global emergence/spread of AMR in H. pylori. Axes:
(1) convergent origins on the tree + country antibiotic consumption,
(2) population-aware GWAS, (3) ESM-2 scoring of rdxA/frxA missense
(metronidazole). No wet lab. Code stays organism-agnostic; every phase
resumes after a stop/reboot; dashboard must work without Claude.
NOW: phases 1-14 DONE; phase 15 STOPPED part-way (see 2); 16 not run.

## 2. Done so far
- Phase 11 DONE 11-01 with **PPanGGOLiN** (1,526 genomes, 7.5 min): core
  1,155 / soft 82 / shell 404 / cloud 12,642 / total 14,283; unique 6,152
  (likely draft fragments -- check before any cloud claim). Panaroo could
  NOT do this set at all (see 4).
- Phase 14 DONE 11-01: **19 determinants on the tree, 17 repeated emergence,
  1 clonal (catA1, 5 carriers), gyrA_N87T mixed** (75 carriers, ratio 0.55,
  clade 22 USA). rrl_A2143G: 222 carriers, 172 independent gains, ratio
  0.88, largest clade 8 -- the paper's central result (convergent).
- Consumption (33 countries, 6,778 genomes; Klein et al. 2024 PNAS Dataset
  S1 / World Bank), subsets all / excluding China / China only: MACROLIDE
  excl. China rho 0.38 p 0.031, OR 1.55 (1.37-1.76); QUINOLONE rho 0.39
  p 0.028; BETA-LACTAM 0.29 p 0.11; TETRACYCLINE ~0; RIFAMYCIN no variation
  (0 resistant). **None survives Bonferroni.**
- **Phase 15 INCOMPLETE.** Ran 11-01 17:39-19:58, then the unit was stopped
  externally (journal "Stopping gp-phase15.service"; NOT an OOM -- peak
  3.7G, no swap). Done: unitigs.pyseer 15,664,732 unitigs / 51 GB (reused on
  a rerun), similarity.tsv, phenotypes.tsv (6 classes), BETA-LACTAM only.
  No gwas_summary.tsv / significant_hits.tsv. ~2.3 h per class => ~12 h all.
- Phase 16 BUILT + tested, NOT RUN. esm_env (torch 2.15 CPU, fair-esm 2.0.0);
  weights download on first run, ~2.5 GB.
- Tests: **750 passed** (`.venv/bin/python -m pytest -q`). Git: branch
  `agent/phase-2-6-integrated` pushed through **f49f7f5**; GitHub repo
  renamed `tool-genome`, origin URL updated. Disk 149 GB free.

## 3. Files changed (all committed except PROGRESS.md)
- New: pangenomics/ppanggolin_screen.py, gwas/pyseer_screen.py,
  epidemiology/resistance_emergence.py, ml_prediction/{protein_lm,esm_score}.py,
  webapp/launcher.py, scripts/{build_consumption_table,ufboot_from_checkpoint}.py.
- resistance_emergence.py: drop_determinants/read_exclusions
  (input/excluded_determinants.tsv), consumption subsets, OR 95% CI.
- resistance_trends.py: _point_determinants -- a position-only catalog site
  takes the observed allele (gyrA_N87 + "K" -> gyrA_N87K) so AMRFinder
  POINTX and catalog calls of one mutation merge.
- runner.py: pangenomics_tool, pangenomics_merge_threads, non-zero pangenome
  exit logged as ERROR; pipeline_phases.py prereq 15 <- 9; association.py
  Fisher sums as int; run_full_pipeline_phased.py PANGENOME_TOOL,
  CONSUMPTION_SENSITIVITY_EXCLUDE=("China",).
- NOT in git (user rule, restated 11-01): projects/ -- including
  input/excluded_determinants.tsv and its justification. Back up `projects/`
  separately; the user writes the project report themselves.

## 4. Key decisions and rejected approaches
- Git holds ONLY code + pipeline assets: no project data, no project notes.
- **Panaroo abandoned for this set.** 2 batches of 763 finished only at 27G
  RAM + 6G swap, then panaroo-merge OOM'd twice, the second time at 27G +
  20G swap => needs > 47 GiB. Rejected: -t 4 for the merge (memory is in the
  main process, not the workers; cost 16 h), 64G+ swap (unknown ceiling,
  days of thrashing), --merge_paralogs (changes the result).
- Phase 15 on unitigs, not gene presence/absence: AMR here is mostly point
  mutations, which a gene matrix cannot see. Gene mode kept as an option.
- pbp1a_S543R EXCLUDED from phase 14 (user yes): no MIC/transformation
  evidence, outside the established PBP1A motifs (SKN402-404, KTG555-557),
  carried by 19% of genomes and distributed by ancestry (Israel 61%, Iberia
  ~50%, Sweden 20%, China 2%). It had been the clearest "clonal spread" (333
  carriers, ratio 0.44, clade 123) and alone created the beta-lactam
  consumption signal (rho 0.37 p 0.033 -> 0.25 p 0.17, OR 1.59 -> 1.13).
- China kept with sensitivity subsets, not dropped: 0.52 macrolide DID is
  implausibly low (below Sweden) at 36.5% resistance, likely an IQVIA
  hospital-only panel, but dropping it outright would be unjustified.
- UFBoot -bcor 0.95 for NEW projects (0.99 costs days); this tree kept 0.99.
  Rejected: changing args mid-run (IQ-TREE keeps only the initial tree),
  stopping early (UFBoot written only at the end).
- IQ-TREE over FastTree; fixed GTR+G4 (ModelFinder ignores -mem, ~49 GB).
  Phase 14 parsimony: midpoint root, root susceptible, 200 shuffles; clonal
  = p<0.05 and ratio<0.5. Phase 16: wild-type-marginal ESM LLR, cutoff -7.
- One Nature Comms paper (all three axes) + a separate software paper.
  Manuscript: do not start without go-ahead.

## 5. Known bugs (exact messages)
- A tool OOM-killed under `conda run` leaves orphans holding the stdout
  pipe, so `subprocess.run(capture_output=True)` never returns and the unit
  stays "active" while dead. Twice with panaroo-merge; worked around in
  ppanggolin_screen (writes to a file). Panaroo path still affected.
- FIXED 11-01, watch for it elsewhere: `OverflowError: int too large to
  convert to float` at modules/utils/association.py:26 (Fisher exact, 9,480
  genomes) -- now an int sum, verified against scipy.
- Streamlit reloads only app.py, so after editing an imported module
  `sudo systemctl restart genomepipe-webapp` is required (the dashboard
  showed 13 phases for 4 days).
- Boot resume service not enabled (`systemctl --user is-enabled
  genomepipe-resume.service` -> `not-found`); a classifier blocked
  "[Unauthorized Persistence]". User must run: `cp
  webapp/genomepipe-resume.service ~/.config/systemd/user/ && systemctl
  --user daemon-reload && systemctl --user enable genomepipe-resume.service`
- Launch notice erased by st.rerun(); `find_running_pipeline_pid`/`pkill -f`
  match any matching cmdline (one `pkill -f` killed its own shell, exit 144).
- MLST 7,468/9,480 `ST=-`, mostly biology: novel alleles 4,190, partial
  2,669, new combos 290, missing locus 319. PopPUNK/fastbaps + an MLST
  reason column proposed, NOT approved.
- Verify before writing: frxA_LoF "L39*" in ~55% of genomes (frxA/rdxA/rpoB
  catalog rows); 51.6% of islands span a contig junction;
  `annotation_qc_pass=0, annotation_qc_fail=9480` in reuse-path summaries;
  invariant-site GC 29% vs reference 38.5% (check `snp-sites -C`).

## 6. Next steps (priority order, one session each)
1. Ask why phase 15 was stopped; add a per-class `.done` marker (a rerun
   currently redoes BETA-LACTAM; only unitigs.pyseer is reused), rerun it
   (~12 h, unitigs reused).
2. Read gwas_summary.tsv + significant_hits.tsv: check top unitigs against
   the tree for lineage effects and whether known sites (23S A2143G,
   gyrA 87/91) come out. Then free the 51 GB unitigs.pyseer.
3. Phase 16 ESM (first run downloads ~2.5 GB of weights); compare
   missense/LoF calls with published metronidazole MIC data.
4. Reclaim disk: `sudo swapoff /swap2.img && sudo rm /swap2.img`; delete
   pangenomics/{batches,tmpd06zuhve,tmpglwl5aji}.
5. Check the 6,152 single-genome gene families before any pangenome claim.
6. Fix the data issues in 5; Docker packaging plan for students.
