"""webapp/app.py is a script, not a package (no __init__.py anywhere in
this repo) -- inserted onto sys.path directly, same way running
`streamlit run webapp/app.py` itself resolves it."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "webapp"))

import app  # noqa: E402


def _line(stage: str, current: int, total: int, timestamp: str = "2026-09-19 21:06:44,180") -> str:
    return f"{timestamp} | INFO | {stage} {current}/{total}: some_genome_id starting..."


def test_latest_phase_progress_skips_trailing_qc_lines():
    """Real bug this reproduces: a run interrupted mid-Annotation, then
    restarted and interrupted AGAIN during the QC re-validation pass
    that always runs first -- the log's absolute-latest line is a QC
    line, but the real, still-unfinished phase is Annotation."""
    lines = [
        _line("Annotation", 121, 9480),
        _line("QC", 6931, 9481),
    ]
    assert app._latest_phase_progress(lines) == ("Annotation", 121, 9480)


def test_latest_progress_still_returns_the_absolute_latest_qc_line():
    """_latest_progress (used for the live QC-in-progress indicator and
    the Working page) must still see the real latest QC activity --
    only _latest_phase_progress (used to decide what Continue resumes)
    skips QC lines."""
    lines = [
        _line("Annotation", 121, 9480),
        _line("QC", 6931, 9481),
    ]
    assert app._latest_progress(lines) == ("QC", 6931, 9481)


def test_latest_phase_progress_returns_none_when_only_qc_lines_exist():
    lines = [_line("QC", 100, 9481), _line("QC", 101, 9481)]
    assert app._latest_phase_progress(lines) is None


def test_latest_phase_progress_recognizes_amp_candidate_screening():
    line = _line("Antimicrobial peptide prediction", 17, 100)
    assert app._latest_phase_progress([line]) == ("Antimicrobial peptide prediction", 17, 100)


def test_amp_phase_is_not_selected_by_default(monkeypatch):
    monkeypatch.setattr(app.st, "session_state", {})

    selected = app._current_selected_phases()

    assert set(range(1, 19)).issubset(selected)
    assert 19 not in selected


def test_phase_progress_marks_annotation_interrupted_despite_trailing_qc_lines(tmp_path, monkeypatch):
    """End-to-end (for the webapp's own pure logic): phase_progress()
    must report Annotation as "running"/interrupted (not "pending") so
    the Running Project panel's Continue button actually appears,
    exactly reproducing the real project's own log shape that triggered
    this bug."""
    project_root = tmp_path / "demo"
    log_path = project_root / "output" / "logs" / "pipeline.log"
    log_path.parent.mkdir(parents=True)
    log_path.write_text(
        _line("Annotation", 121, 9480) + "\n" + _line("QC", 6931, 9481) + "\n", encoding="utf-8",
    )

    monkeypatch.setattr(app, "find_running_pipeline_pid", lambda: None)

    progress = app.phase_progress(project_root)

    assert progress[1]["status"] == "running"
    assert progress[1]["current"] == 121
    assert progress[1]["total"] == 9480
    assert progress[1]["live"] is False


def test_phase_progress_tracks_recombination_manuscript_and_amp_outputs(tmp_path, monkeypatch):
    output = tmp_path / "output"
    for relative in (
        "recombination/recombination_summary.tsv",
        "manuscript/manuscript.md",
    ):
        marker = output / relative
        marker.parent.mkdir(parents=True, exist_ok=True)
        marker.write_text("complete\n", encoding="utf-8")
    log_path = output / "logs" / "pipeline.log"
    log_path.parent.mkdir(parents=True)
    log_path.write_text(_line("Antimicrobial peptide prediction", 17, 100) + "\n", encoding="utf-8")

    monkeypatch.setattr(app, "find_running_pipeline_pid", lambda: None)

    progress = app.phase_progress(tmp_path)

    assert progress[17]["status"] == "done"
    assert progress[18]["status"] == "done"
    assert progress[19]["status"] == "running"
    assert (progress[19]["current"], progress[19]["total"]) == (17, 100)


def test_phase_progress_live_run_overrides_a_stale_done_marker(tmp_path, monkeypatch):
    """Real bug: a phase's output marker can already exist from an earlier
    pass that completed with wrong results (e.g. every remaining genome
    instantly failed because "conda" was not on $PATH) -- if a process is
    genuinely alive and the log's latest phase-attributed line is that
    same phase, it must show as "running"/live, not "done", or the
    Running Status panel wrongly says "nothing in progress" while a real
    bakta process is actively re-annotating genomes right now."""
    project_root = tmp_path / "demo"
    output_root = project_root / "output"
    log_path = output_root / "logs" / "pipeline.log"
    log_path.parent.mkdir(parents=True)
    log_path.write_text(_line("Annotation", 7710, 9480) + "\n", encoding="utf-8")

    marker_path = output_root / "annotation" / "annotation_summary.tsv"
    marker_path.parent.mkdir(parents=True)
    marker_path.write_text("genome_id\tstatus\n", encoding="utf-8")

    monkeypatch.setattr(app, "find_running_pipeline_pid", lambda: 12345)

    progress = app.phase_progress(project_root)

    assert progress[1]["status"] == "running"
    assert progress[1]["live"] is True
    assert progress[1]["current"] == 7710


def test_phase_progress_shows_live_single_job_phase_from_its_command_line(tmp_path, monkeypatch):
    """Real bug: phase 9 (one IQ-TREE job) logs no X/Y progress line, so the
    dashboard showed the last logged phase (Variant calling 9479/9479) as
    "running now" and phase 9 as "Pending". The process's own --phase wins."""
    project_root = tmp_path / "demo"
    log_path = project_root / "output" / "logs" / "pipeline.log"
    log_path.parent.mkdir(parents=True)
    log_path.write_text(_line("Variant calling", 9479, 9479) + "\n", encoding="utf-8")

    monkeypatch.setattr(app, "find_running_pipeline_pid", lambda: 12345)
    monkeypatch.setattr(app, "running_pipeline_phase", lambda pid: 9)

    progress = app.phase_progress(project_root)

    assert progress[9]["status"] == "running"
    assert progress[9]["live"] is True
    assert progress[9]["current"] is None
    assert progress[8]["live"] is False


def test_running_pipeline_phase_is_none_for_a_process_without_phase_flag():
    import os

    assert app.running_pipeline_phase(os.getpid()) is None


def test_iqtree_log_status_model_estimation_then_candidate_set():
    lines = [
        "1. Current log-likelihood: -56101326.693",
        "12. Current log-likelihood: -56101233.199",
        "Optimal log-likelihood: -56101233.184",
        "Computing ML distances based on estimated model parameters...",
        "|             INITIALIZING CANDIDATE TREE SET                      |",
        "Generating 98 parsimony trees... ",
    ]
    status = app.iqtree_log_status(lines)
    assert status["step"] == "3/5 Building candidate trees (parsimony)"
    assert status["lnl"] == -56101233.184
    assert status["iteration"] is None
    assert status["last_line"] == "Generating 98 parsimony trees..."


def test_iqtree_log_status_tree_search_iteration():
    lines = [
        "BETTER TREE FOUND at iteration 3: -56000000.5",
        "Iteration 10 / LogL: -56000100.2 / Time: 3h:1m:2s (12h:5m:3s left)",
    ]
    status = app.iqtree_log_status(lines)
    assert status["step"] == "5/5 Tree search + ultrafast bootstrap"
    assert status["iteration"] == 10
    assert status["lnl"] == -56000100.2
    assert status["best_lnl"] == -56000000.5
    assert (status["elapsed"], status["left"]) == ("3h:1m:2s", "12h:5m:3s")


def test_iqtree_remaining_work_estimates_initial_nni_from_logged_durations():
    from datetime import datetime

    lines = [
        "Time:    Wed Oct 21 00:56:21 2026",
        "Parameters optimization took 7 rounds (1800.0 sec)",
        "|             INITIALIZING CANDIDATE TREE SET                      |",
        "Generating 98 parsimony trees... 1800.0 second",
        "Do NNI search on 20 best initial trees",
        "BETTER TREE FOUND at iteration 2: -56058755.512",
    ]
    status = app.iqtree_log_status(lines)
    assert status["step"] == "4/5 NNI search on best initial trees"
    assert (status["nni_trees"], status["nni_done"], status["nni_started_seconds"]) == (20, 2, 3600.0)
    # NNI began 01:56:21; tree 2 logged 02:56:21 -> 30 min per tree.
    rows = app.iqtree_remaining_work(status, datetime(2026, 10, 21, 3, 26, 21), datetime(2026, 10, 21, 2, 56, 21))
    assert rows[0] == ("4/5 NNI search on best initial trees", "~3/20 trees done, ~8 h 30 min left (~30 min per tree)")
    assert rows[1][0] == "5/5 Tree search + ultrafast bootstrap" and "≥ 50 h 00 min" in rows[1][1]


def test_iqtree_remaining_work_uses_iqtree_estimate_during_tree_search():
    from datetime import datetime

    lines = ["|               OPTIMIZING CANDIDATE TREE SET                      |",
             "Iteration 30 / LogL: -56000100.2 / Time: 3h:1m:2s (12h:5m:3s left)"]
    status = app.iqtree_log_status(lines)
    rows = app.iqtree_remaining_work(status, datetime.now(), datetime.now())
    assert [step for step, _ in rows] == ["5/5 Tree search + ultrafast bootstrap", "Finalizing tree"]
    assert "12h:5m:3s left" in rows[0][1]


def test_gwas_class_progress_counts_only_the_classes_pyseer_runs(tmp_path):
    from webapp.app import gwas_class_progress
    gwas = tmp_path / "output" / "gwas"
    gwas.mkdir(parents=True)
    assert gwas_class_progress(tmp_path) is None
    # RARE has 3 cases, below MIN_CASES, so pyseer skips it and it never
    # gets a marker -- it must not count towards the total either.
    rows = ["samples\tMACROLIDE\tQUINOLONE\tRARE"]
    for index in range(60):
        rows.append("\t".join([
            f"g{index}",
            "1" if index < 25 else "0",
            "1" if index < 25 else "0",
            "1" if index < 3 else "0",
        ]))
    (gwas / "phenotypes.tsv").write_text("\n".join(rows) + "\n")
    assert gwas_class_progress(tmp_path) == (0, 2)
    (gwas / "MACROLIDE.done").write_text("")
    assert gwas_class_progress(tmp_path) == (1, 2)
    (gwas / "QUINOLONE.done").write_text("")
    assert gwas_class_progress(tmp_path) == (2, 2)
