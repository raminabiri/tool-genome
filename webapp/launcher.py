"""Launching pipeline runs so they survive without anyone watching.

Each run is its own `systemd-run --user` unit (gp-phase<N>, or gp-phases
for a batch) with a memory cap, automatic restart after a crash/OOM kill
(at most RESTART_BURST times; every phase resumes from its own ledger or
checkpoint), and a run record (output/logs/active_run.json). The record is
removed by the unit's ExecStopPost only on a clean exit (rc 0), so after a
reboot `python webapp/launcher.py resume` (genomepipe-resume.service, a
user unit started at boot -- needs `loginctl enable-linger`) relaunches
every run that was cut off. The dashboard's Stop removes the record first,
so a deliberate stop is never resumed.

Stdlib only at import time: ExecStopPost runs `launcher.py finish` and
must not pull in the whole pipeline.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PIPELINE_SCRIPT = ROOT / "run_full_pipeline_phased.py"

# 22G leaves ~6 GB for the OS/desktop on this 30 GiB box.
PHASE_MEMORY_MAX = "22G"
PHASE_UNIT_PREFIX = "gp-phase"
RESTART_BURST = 3
RECORD_NAME = "active_run.json"


def record_path(project_dir: Path) -> Path:
    return project_dir / "output" / "logs" / RECORD_NAME


def user_systemd_env() -> dict[str, str] | None:
    """Environment that lets this process reach the user's systemd manager
    (a system service has no XDG_RUNTIME_DIR/DBUS), or None if that
    manager isn't running (user not logged in and lingering disabled)."""
    runtime_dir = Path(f"/run/user/{os.getuid()}")
    if not (runtime_dir / "bus").exists():
        return None
    env = dict(os.environ)
    env["XDG_RUNTIME_DIR"] = str(runtime_dir)
    env["DBUS_SESSION_BUS_ADDRESS"] = f"unix:path={runtime_dir / 'bus'}"
    return env


def capped_launch_command(command: list[str], unit: str, log_path: Path, record: Path) -> list[str]:
    return [
        "systemd-run", "--user", f"--unit={unit}", "--collect",
        "-p", f"MemoryMax={PHASE_MEMORY_MAX}", "-p", "MemorySwapMax=0",
        "-p", "Restart=on-failure", "-p", "RestartSec=60",
        # An OOM kill hits only the offending tool; the phase logs the failure
        # and exits instead of the unit restarting the same hours-long step
        # into the same memory wall.
        "-p", "OOMPolicy=continue",
        "-p", "StartLimitIntervalSec=6h", "-p", f"StartLimitBurst={RESTART_BURST}",
        "-p", f'ExecStopPost="{sys.executable}" "{Path(__file__).resolve()}" finish "{record}"',
        f"--working-directory={ROOT}",
        "-p", f"StandardOutput=append:{log_path}", "-p", f"StandardError=append:{log_path}",
        *command,
    ]


def launch_pipeline(project_name: str, project_dir: Path, pipeline_args: list[str], unit: str, log_path: Path) -> bool:
    """Start the pipeline under a capped, restartable user unit with a run
    record; falls back to a plain detached child (uncapped, no record) if
    the user manager is unreachable or systemd-run fails. Returns True if
    the run is capped."""
    command = [sys.executable, str(PIPELINE_SCRIPT), "--project", project_name, *pipeline_args]
    log_path.parent.mkdir(parents=True, exist_ok=True)
    env = user_systemd_env()
    if env is not None:
        record = record_path(project_dir)
        record.write_text(json.dumps({
            "project": project_name, "args": pipeline_args, "unit": unit,
            "started": datetime.now().isoformat(timespec="seconds"),
        }), encoding="utf-8")
        # A failed earlier run leaves the unit name taken until reset.
        subprocess.run(["systemctl", "--user", "reset-failed", unit], env=env, capture_output=True, timeout=10)
        try:
            result = subprocess.run(
                capped_launch_command(command, unit, log_path, record), env=env, capture_output=True, text=True, timeout=30,
            )
        except (OSError, subprocess.TimeoutExpired):
            result = None
        if result is not None and result.returncode == 0:
            return True
        record.unlink(missing_ok=True)
        # The fallback below has NO memory cap, which on a small box is how
        # a phase takes the whole machine down -- say why it happened in the
        # phase's own log instead of failing over in silence.
        reason = (result.stderr or result.stdout or "").strip() if result is not None else \
            "systemd-run could not be started"
        with log_path.open("a", encoding="utf-8") as log_file:
            log_file.write(f"WARNING: systemd-run failed, running {unit} WITHOUT a memory cap: "
                           f"{reason or 'no error output'}\n")
    with log_path.open("ab") as log_file:
        subprocess.Popen(
            command,
            cwd=str(ROOT),
            stdout=log_file,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
    return False


def clear_record(project_dir: Path) -> None:
    record_path(project_dir).unlink(missing_ok=True)


def finish(record: Path, exit_code: str | None, exit_status: str | None) -> bool:
    """ExecStopPost hook: drop the record only on a clean exit. A crash, OOM
    kill or shutdown (EXIT_CODE=killed) keeps it for restart/resume."""
    if exit_code == "exited" and exit_status == "0":
        record.unlink(missing_ok=True)
        return True
    return False


def _requested_phases(args: list[str]) -> list[int]:
    for flag in ("--phase", "--phases"):
        if flag in args and args.index(flag) + 1 < len(args):
            return [int(p) for p in args[args.index(flag) + 1].split(",") if p.strip().isdigit()]
    return []


def resume_interrupted_runs(projects_root: Path, output_markers: dict[int, str], running_pid: int | None) -> list[str]:
    """Relaunch every run whose record survived (cut off by a reboot or
    power loss). Skips everything if a pipeline is already running, and
    drops a record whose phases all finished after it was written."""
    resumed: list[str] = []
    if running_pid is not None:
        return resumed
    for record in sorted(projects_root.glob(f"*/output/logs/{RECORD_NAME}")):
        try:
            data = json.loads(record.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        project_dir = record.parents[2]
        written = record.stat().st_mtime
        markers = [project_dir / "output" / output_markers[p] for p in _requested_phases(data["args"]) if p in output_markers]
        if markers and all(m.is_file() and m.stat().st_mtime > written for m in markers):
            record.unlink(missing_ok=True)
            continue
        launch_pipeline(data["project"], project_dir, data["args"], data["unit"],
                        project_dir / "output" / "logs" / "pipeline_crash.log")
        resumed.append(data["project"])
        break  # one run at a time: the pipeline refuses a second concurrent run
    return resumed


def main(argv: list[str]) -> int:
    if len(argv) == 2 and argv[0] == "finish":
        finish(Path(argv[1]), os.environ.get("EXIT_CODE"), os.environ.get("EXIT_STATUS"))
        return 0
    if argv == ["resume"]:
        sys.path.insert(0, str(ROOT))
        from modules.core.pipeline_phases import PHASE_OUTPUT_MARKERS
        from run_full_pipeline_phased import PROJECTS_ROOT, find_running_pipeline_pid
        resumed = resume_interrupted_runs(PROJECTS_ROOT, PHASE_OUTPUT_MARKERS, find_running_pipeline_pid())
        print(f"resumed: {', '.join(resumed) or 'nothing'}")
        return 0
    print("usage: launcher.py finish <record> | resume", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
