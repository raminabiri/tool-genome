# PROGRESS

## 1. Current goal
Get the `helicobacter_pylori` project's full 13-phase run to complete on real
data (9,480 genomes) via the Streamlit webapp, after a multi-day stretch of
the run repeatedly dying mid-Annotation for several different real,
external/environmental reasons (not application logic bugs in the pipeline
algorithms themselves). Webapp UI is otherwise in a stable, user-approved
layout; only bug fixes and small placement tweaks remain in flight.

## 2. Done so far
- Diagnosed and fixed 4 real, distinct causes of "the pipeline keeps
  stopping on its own":
  1. Stale annotation output dir after interruption (Bakta refuses to
     overwrite) — fixed earlier in the session (`shutil.rmtree` before retry).
  2. QC re-validating all genomes from scratch on every restart — fixed via
     `modules/core/qc_cache.py`.
  3. Uncaught exceptions in the per-genome annotation call silently killing
     the *entire* run with zero trace (stdout/stderr were sent to
     `DEVNULL`) — fixed (see Files changed).
  4. A bare `"conda"` string relied on `$PATH`, which the webapp's own
     server process did not reliably have — every conda-wrapped tool call
     across the whole codebase (17 files) had this same latent bug — fixed
     with a shared resolver.
- Also found (not a code bug, environment-level, documented in agent
  memory): GNOME's 2-hour auto-suspend timer, and the "Happ" VPN client's
  own restart-flapping, both independently killed the background pipeline
  process at different points. Auto-suspend disabled via `gsettings`.
- Fixed a real display bug: Running Status said "nothing in progress" while
  a real bakta process was live, because a stale "done" marker (written by
  the conda-bug-corrupted run) took priority over live-process detection.
- Removed a UX bug: clicking "Run Selected" with Variant Calling checked
  but no reference genome set used to block *every* selected phase with a
  red error and start nothing. Now Variant Calling alone is silently
  dropped if unset; everything else still runs.
- Moved the "Run Selected" button to directly under the top project/status
  row (user-requested placement) — confirmed via screenshot.
- Full test suite: 654 passed (grew from 589 at the start of this stretch).
- As of last check (2026-09-30 18:22), the run is alive and progressing
  normally through real Bakta annotation (genome 1802/9480, no crashes
  since the last fix batch).

- **2026-10-04: switched annotation to Bakta light.** Full Bakta ran at a
  steady ~5 min/genome (~12/h, ~3 weeks for the remaining ~7k genomes):
  the 46 GB `psc.dmnd` doesn't fit in this 30 GB machine's page cache, so
  diamond re-read it from disk per genome while CPU sat 66-90% idle (I/O
  bound, not a slowdown/regression). User chose Bakta light for everything
  going forward (no comparison wanted). Added a per-project annotation mode
  (Settings page: Bakta light [default] / Bakta full / Prokka). Light DB
  installed at `/data/1/databases/bakta_db_light/db-light` (outside repo;
  `tools/**` is deny-listed for the agent; override with env
  `GENOMEPIPE_BAKTA_LIGHT_DB`), md5 verified, AMRFinderPlus DB 2026-08-07.1.
  Real test genome: 1:22 per genome. Already-annotated 2,607 genomes kept
  (full DB); run relaunched 2026-10-04 17:24 from genome 2608 with light DB
  (previous run had died 01:09 with no traceback - machine reboot/power).

- **2026-10-07: run died on a full disk.** Disk filled ~04:13; annotation
  of genomes 6651-6697 (47) failed with returncode=1, then the run crashed
  06:50 (`OSError: [Errno 28] No space left on device` in
  `qc_report.py`). Space since freed (132 GB free, 86% used); run NOT yet
  relaunched. Projects total ~354 GB (H. pylori 225G, campylojej 64G,
  pneumo 65G).
- **2026-10-07: repo cleanup.** `projects/campylojej` and `projects/pneumo`
  were unedited copies of the Myco template (config said Myco /
  M. tuberculosis) - fixed name/organism, wrote real READMEs/run.py;
  removed Myco. Committed `scripts/ncbi_dl*.sh`, `night_run.sh`,
  CLAUDE.md, PROGRESS.md, `.claude/settings.json`. Pushed all 27 commits.

## 3. Files changed (this stretch)
- `modules/annotation/modes.py` (new) + `tests/annotation/test_modes.py`;
  `run_full_pipeline_phased.py`, `webapp/app.py` (Settings selector),
  `modules/core/cli.py`, READMEs - annotation mode wiring.
- `webapp/app.py` — crash log capture instead of `DEVNULL`; `phase_progress()`
  live-status-over-stale-marker fix; Run Selected button relocated; Variant
  Calling no longer blocks the whole run.
- `modules/core/runner.py` — try/except around `execute_plan()` per genome.
- `modules/utils/conda_exec.py` (new) — `resolve_conda_executable()`.
- `modules/annotation/engine.py` + 16 other modules across `amr/`,
  `defense/`, `download/`, `genome_comparison/`, `pangenomics/`,
  `phylogenomics/`, `toxin_antitoxin/`, `typing/`, `utils/`, `virulence/` —
  all switched from bare `"conda"` to `resolve_conda_executable()`.
- Matching test files updated/added under `tests/` for every module above,
  plus `tests/utils/test_conda_exec.py`, `tests/webapp/test_progress_parsing.py`
  (new live-vs-stale-marker case), `tests/core/test_runner.py` (new
  crash-recovery case).
- Agent memory updated: `genomepipe_tooling_reference.md` (VPN flapping,
  memory pressure, GNOME auto-suspend — three distinct real environmental
  kill causes, all now documented with evidence).

## 4. Key decisions and rejected approaches
- **Silently drop Variant Calling vs. blocking the whole run**: chosen
  because Variant Calling is checked by default and most runs don't have a
  reference set yet; blocking everything over one optional phase was worse
  UX than skipping just that phase. Rejected: leaving the hard block in
  place — user explicitly asked to remove it.
- **Central `resolve_conda_executable()` helper vs. per-file fix**: chosen
  because the identical bare-`"conda"` bug existed in 17 files; a shared
  resolver avoids the same class of bug recurring in a future new module.
- **Catch exceptions per-genome in `runner.py` vs. wrapping the whole
  phase loop**: per-genome chosen so one genome's failure doesn't cost the
  other ~9,479 already-processed/queued genomes.
- **Disabling GNOME auto-suspend via `gsettings` vs. a code-side
  keep-alive hack**: chosen because the actual cause is a desktop power
  setting, not something genomepipe should work around in application code.

## 5. Known bugs
- None currently open in application code. Test suite is green (659/659).
- Environmental/external (not genomepipe bugs, but can still interrupt a
  run and look like one): the "Happ" VPN client on this machine restarts
  itself every ~55s during flapping episodes (confirmed via `journalctl`,
  unrelated to genomepipe); real concurrent heavy `ollama` inference jobs
  can create real memory/swap pressure. Neither has a code-side fix — see
  agent memory `genomepipe_tooling_reference.md` for exact evidence and
  detection steps if "keeps stopping" recurs.

## 6. Next steps (priority order)
0. Relaunch the `helicobacter_pylori` run (it died 2026-10-07 on a full
   disk) and confirm genomes 6651-6697 get re-annotated, not skipped as
   done. Watch disk space - overnight NCBI downloads compete for it.
1. Let the current `helicobacter_pylori` run finish Annotation (phase 1)
   for real, then confirm phases 2-13 complete without a fresh regression
   (watch `pipeline_crash.log` for anything unexpected — it now actually
   captures crashes instead of discarding them).
2. Once phase 1 is genuinely complete, regenerate/verify the project
   report and confirm `annotation_success` vs `annotation_failed` counts
   look real (no repeat of the earlier conda-bug false-failure spike).
3. Re-visit the two open product questions from earlier in the session:
   (a) whether BioSample collection-year/geo-location coverage (currently
   72.4%/90.3% backfilled) is sufficient for downstream epi/ML use, (b) ML
   prediction module — confirm it runs end-to-end against this project's
   real integrated output once Integration (phase 13) completes.
4. Manuscript-writing feature (Claude-API-connected draft writer) — still
   explicitly deferred by the user ("همه رو انجام بده به جز منیوسکریپت");
   do not start without a fresh go-ahead.
5. Bilingual README (fa/en) — keep updating per the standing rule whenever
   a new phase/feature is added; no outstanding gap known right now.
