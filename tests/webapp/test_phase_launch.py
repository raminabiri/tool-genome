"""Dashboard phase launches (webapp/launcher.py): capped, restartable
`systemd-run --user` unit with a run record first, plain detached child
only as a fallback; the record drives resume after a reboot."""

import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "webapp"))

import launcher  # noqa: E402


class _Done:
    def __init__(self, returncode, stderr="", stdout=""):
        self.returncode = returncode
        self.stderr = stderr
        self.stdout = stdout


def _patch(monkeypatch, env, systemd_rc, stderr=""):
    calls = {"run": [], "popen": []}
    monkeypatch.setattr(launcher, "user_systemd_env", lambda: env)
    def fake_run(command, **kwargs):
        calls["run"].append(command)
        if command[0] != "systemd-run":
            return _Done(0)
        return _Done(systemd_rc, stderr=stderr)
    monkeypatch.setattr(subprocess, "run", fake_run)
    monkeypatch.setattr(subprocess, "Popen", lambda command, **kwargs: calls["popen"].append(command))
    return calls


def _project(tmp_path):
    project = tmp_path / "hp"
    (project / "output" / "logs").mkdir(parents=True)
    return project, project / "output" / "logs" / "pipeline_crash.log"


def test_launch_uses_capped_restartable_unit_and_writes_record(monkeypatch, tmp_path):
    calls = _patch(monkeypatch, env={"XDG_RUNTIME_DIR": "/run/user/1000"}, systemd_rc=0)
    project, log = _project(tmp_path)
    assert launcher.launch_pipeline("hp", project, ["--phase", "9"], "gp-phase9", log) is True
    launch = calls["run"][-1]
    assert launch[:4] == ["systemd-run", "--user", "--unit=gp-phase9", "--collect"]
    assert f"MemoryMax={launcher.PHASE_MEMORY_MAX}" in launch and "Restart=on-failure" in launch
    assert "OOMPolicy=continue" in launch
    assert any(part.startswith("ExecStopPost=") and "finish" in part for part in launch)
    assert launch[-4:] == ["--project", "hp", "--phase", "9"]
    assert json.loads(launcher.record_path(project).read_text())["unit"] == "gp-phase9"
    assert calls["popen"] == []


def test_failed_systemd_run_falls_back_without_record(monkeypatch, tmp_path):
    calls = _patch(monkeypatch, env={"XDG_RUNTIME_DIR": "/run/user/1000"}, systemd_rc=1,
                   stderr="Failed to start transient service unit: Unit gp-phases.service already exists.")
    project, log = _project(tmp_path)
    assert launcher.launch_pipeline("hp", project, ["--phases", "9,11"], "gp-phases", log) is False
    assert calls["popen"][0][-2:] == ["--phases", "9,11"]
    assert not launcher.record_path(project).exists()
    # The fallback child has no memory cap: the log must say so, with the reason.
    warning = log.read_text(encoding="utf-8")
    assert "WITHOUT a memory cap" in warning and "already exists" in warning


def test_no_user_manager_launches_plain_child(monkeypatch, tmp_path):
    calls = _patch(monkeypatch, env=None, systemd_rc=0)
    project, log = _project(tmp_path)
    assert launcher.launch_pipeline("hp", project, ["--phase", "11"], "gp-phase11", log) is False
    assert calls["run"] == []


def test_finish_keeps_record_unless_clean_exit(tmp_path):
    record = tmp_path / "active_run.json"
    record.write_text("{}")
    assert launcher.finish(record, "killed", "TERM") is False and record.exists()
    assert launcher.finish(record, "exited", "1") is False and record.exists()
    assert launcher.finish(record, "exited", "0") is True and not record.exists()


def test_resume_relaunches_unfinished_and_drops_finished(monkeypatch, tmp_path):
    launched = []
    monkeypatch.setattr(launcher, "launch_pipeline", lambda *args: launched.append(args))
    unfinished, _ = _project(tmp_path / "a")
    launcher.record_path(unfinished).write_text(json.dumps({"project": "a", "args": ["--phase", "11"], "unit": "gp-phase11"}))
    finished, _ = _project(tmp_path / "b")
    launcher.record_path(finished).write_text(json.dumps({"project": "b", "args": ["--phase", "9"], "unit": "gp-phase9"}))
    marker = finished / "output" / "phylogeny" / "done.tsv"
    marker.parent.mkdir(parents=True)
    marker.write_text("x")
    import os
    os.utime(launcher.record_path(finished), (1, 1))
    markers = {9: "phylogeny/done.tsv", 11: "pangenomics/stats.tsv"}

    assert launcher.resume_interrupted_runs(tmp_path, markers, running_pid=None) == []  # glob is */output/...
    assert launcher.resume_interrupted_runs(tmp_path / "a", markers, None) == ["a"]
    assert launcher.resume_interrupted_runs(tmp_path / "b", markers, None) == []
    assert not launcher.record_path(finished).exists()
    assert launcher.resume_interrupted_runs(tmp_path / "a", markers, running_pid=123) == []
