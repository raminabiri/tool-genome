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
