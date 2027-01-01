"""Genomepipe local web dashboard (Stage 1 of 3 -- see webapp/README.md).

A single-user, local-only Streamlit app. The home page is a clean icon
grid -- one icon per phase, plus Working / Settings / Help -- and shows
no run status by itself; live progress only appears after clicking
Working. Each phase icon opens that phase's own page: its real status,
a Run button, and its real output files.

Launching a phase spawns run_full_pipeline_phased.py --phase N as a
detached subprocess -- guarded by find_running_pipeline_pid(), which
scans the live process table directly (not a lock file) so it also
detects a run started the plain terminal way, before this UI ever
touched it. Run it in a second terminal, independent of any pipeline
run already going:

    .venv/bin/python -m streamlit run webapp/app.py

Then open the URL it prints (usually http://localhost:8501).
"""

from __future__ import annotations

import csv
import io
import re
import os
import secrets
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd
import streamlit as st
from streamlit_autorefresh import st_autorefresh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from run_full_pipeline_phased import (  # noqa: E402
    PHASE_LABELS,
    PROJECTS_ROOT,
    _discover_project_candidates,
    _suggest_reference_candidates,
    compute_or_load_genome_selection,
    find_running_pipeline_pid,
    running_pipeline_phase,
    stop_running_pipeline,
)
from modules.annotation.modes import ANNOTATION_MODES, load_annotation_mode, save_annotation_mode  # noqa: E402
from modules.core.cli import EXECUTABLE_DOWNLOAD_SOURCES, slugify_project_name  # noqa: E402
from modules.core.pipeline_phases import (  # noqa: E402
    PHASE_HARD_PREREQUISITES,
    PHASE_ICONS,
    PHASE_OUTPUT_DIRS,
    PHASE_OUTPUT_MARKERS,
    PHASE_SHORT_LABELS,
    PHASE_STATUS_ICON,
    OPTIONAL_PHASES,
)
from modules.core.qc_cache import cache_path as qc_cache_path_for, load_qc_cache  # noqa: E402
from modules.docx_report import write_docx_report  # noqa: E402
from modules.gwas.pyseer_screen import CLASS_DONE, MIN_CASES  # noqa: E402
from modules.download.biosample_metadata import load_biosample_metadata_as_epi_raw  # noqa: E402
from modules.download.manifest import load_manifest, summarize_by_source  # noqa: E402
from modules.ml_prediction.classifier import MODEL_BUILDERS, train_and_evaluate  # noqa: E402
from modules.ml_prediction.feature_matrix import build_feature_matrix, load_integrated_rows  # noqa: E402
from modules.ml_prediction.ml_report import (  # noqa: E402
    write_feature_importances,
    write_predictions,
    write_summary,
)
from modules.project_report import collect_report_data, write_narrative_report  # noqa: E402
from modules.qc.input_manager import GenomeInputManager  # noqa: E402
from get_genomes import find_running_download_pid  # noqa: E402
from modules.epidemiology.resistance_emergence import CONSUMPTION_FILE  # noqa: E402
import workspace
import start_page as start
from launcher import (  # noqa: E402
    PHASE_MEMORY_MAX,
    PHASE_UNIT_PREFIX,
    clear_record,
    launch_pipeline,
    user_systemd_env,
)

PASSWORD_FILE = Path(__file__).resolve().parent / "password.txt"
PIPELINE_SCRIPT = ROOT / "run_full_pipeline_phased.py"
GET_GENOMES_SCRIPT = ROOT / "get_genomes.py"

# Icons for the real, working download sources (EXECUTABLE_DOWNLOAD_SOURCES
# in modules.core.cli -- DDBJ/IMG exist as adapters but aren't wired to
# real automatic execution, so they're deliberately not offered here).
DOWNLOAD_SOURCE_ICONS = {
    "ncbi": ("📚", "NCBI"),
    "ena": ("🇪🇺", "ENA"),
    "gtdb": ("🌍", "GTDB"),
    "bvbrc": ("🦠", "BV-BRC"),
    "sra": ("🧫", "SRA (reads)"),
    "uniprot": ("🔬", "UniProt (proteins)"),
}
assert set(DOWNLOAD_SOURCE_ICONS) == EXECUTABLE_DOWNLOAD_SOURCES, (
    "DOWNLOAD_SOURCE_ICONS has drifted out of sync with modules.core.cli's real working sources"
)

# Off by default per explicit request (single-user, local-only tool --
# the password prompt was pure friction with no one else to keep out).
# Set to True to bring the login page back; _login_gate() itself is
# untouched below, so re-enabling is exactly this one flag.
REQUIRE_LOGIN = False

APP_DESCRIPTION = (
    "Genomepipe is a modular, organism-agnostic pipeline for bacterial genomic analysis. "
    "It covers quality control, functional annotation, AMR and virulence screening, "
    "antimicrobial peptide candidate prediction, "
    "toxin-antitoxin and defense systems, mobile elements, variant calling, phylogenomics, "
    "pangenomics, in silico PFGE, and an integrated cross-layer report. "
    "Every analysis is driven by caller-supplied configuration, never hardcoded to one organism."
)

# A real log line this pipeline's own runner.py writes for every
# per-genome loop, across every stage -- "<timestamp> | INFO | <Stage
# name> <done>/<total>: ...". One generic pattern covers all of them;
# no per-stage special-casing.
PROGRESS_LINE = re.compile(r"^\S+ [\d:,]+ \| INFO \| (.+?) (\d+)/(\d+):")

# Which per-genome log stage belongs to each real pipeline phase
# name belongs to -- Phylogenomics, Pangenomics, and Integration are
# single-shot (one tool call / one pure-Python pass), not per-genome
# loops, so they never appear in a "N/M:" log line (handled separately
# via their own output marker in phase_statuses). "Mobile elements" is
# ambiguous on its own: both the standalone Mobile Elements stage (6)
# and Plasmid & HGT (10, which re-screens mobile elements internally --
# see run_full_pipeline_phased.py) emit identically-named log lines;
# phase_statuses() disambiguates using stage 6's own done/pending state.
STAGE_TO_PHASE = {
    "Annotation": 1,
    "AMR": 2,
    "Virulence": 3,
    "Toxin-Antitoxin": 4,
    "Defense systems": 5,
    "Mobile elements": 6,
    "Typing": 7,
    "Variant calling": 8,
    "PFGE": 12,
    "Antimicrobial peptide prediction": 19,
}

# The rest of the stage data (labels/icons/output-file locations)
# lives in modules.core.pipeline_phases now -- shared with
# modules.project_report, which needs the exact same "what output file
# means this stage is done" facts to write its narrative report. Only
# this webapp needs live progress parsing (STAGE_TO_PHASE above), since
# a narrative report only ever asks "done or not," never "what's the
# live %."


def _get_or_create_password() -> str:
    if not PASSWORD_FILE.is_file():
        PASSWORD_FILE.write_text(secrets.token_hex(4), encoding="utf-8")
    return PASSWORD_FILE.read_text(encoding="utf-8").strip()


def _login_gate() -> bool:
    if st.session_state.get("authenticated"):
        return True

    st.title("🧬 Genomepipe")
    password = _get_or_create_password()
    entered = st.text_input("Password", type="password")
    if st.button("Log in"):
        if entered == password:
            st.session_state["authenticated"] = True
            st.rerun()
        else:
            st.error("Wrong password.")
    st.caption(f"Current password is stored in and changeable at:\n{PASSWORD_FILE}")
    return False


def _latest_progress(log_lines: list[str]) -> tuple[str, int, int] | None:
    for line in reversed(log_lines):
        match = PROGRESS_LINE.match(line)
        if match:
            return match.group(1), int(match.group(2)), int(match.group(3))
    return None


def _latest_phase_progress(log_lines: list[str]) -> tuple[str, int, int] | None:
    """Same as _latest_progress, but skips any line whose stage name
    isn't one of the 19 real phases (i.e. skips "QC" lines). QC is a
    mandatory re-validation pass re-run before EVERY phase, not a phase
    itself -- real bug this fixes: a run that was interrupted during a
    LATER QC re-validation pass (after already having made real,
    unfinished progress on a phase) used to make the whole "Running
    Project" panel fall through to "nothing in progress," with no
    Continue button at all, because the log's absolute-latest line was
    a QC line with no phase attribution -- even though a real phase was
    genuinely still interrupted and resumable."""
    for line in reversed(log_lines):
        match = PROGRESS_LINE.match(line)
        if match and match.group(1) in STAGE_TO_PHASE:
            return match.group(1), int(match.group(2)), int(match.group(3))
    return None


def phase_progress(project_root: Path) -> dict[int, dict]:
    """Per stage (1-19): {"status": "done"/"running"/"pending", "current":
    int|None, "total": int|None, "live": bool}, determined from real
    state on disk. "running" means the log's last progress line belongs
    to this stage and its aggregate output marker isn't written yet --
    true whether or not a process happens to be alive right now (a log
    line survives a restart; this is what makes an interrupted stage
    show as resumable instead of silently looking like "pending" again).
    "live" is True only for the one stage (if any) a real, currently-
    running process is actively working on -- a separate, real-time-only
    question from "running", answered by find_running_pipeline_pid()."""
    output_root = project_root / "output"
    log_path = output_root / "logs" / "pipeline.log"
    running_pid = find_running_pipeline_pid()
    process_alive = running_pid is not None
    command_phase = running_pipeline_phase(running_pid) if running_pid is not None else None

    done: dict[int, bool] = {
        phase_number: (output_root / marker).is_file()
        for phase_number, marker in PHASE_OUTPUT_MARKERS.items()
    }

    log_phase = None
    progress_counts: tuple[int, int] | None = None
    if log_path.is_file():
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
        progress = _latest_phase_progress(lines)
        if progress:
            stage_name, current, total = progress
            log_phase = STAGE_TO_PHASE.get(stage_name)
            progress_counts = (current, total)
            # "Mobile elements" log lines are ambiguous between stage 6
            # (standalone) and stage 10 (Plasmid & HGT, which re-screens
            # mobile elements internally) -- if 6 is already done, this
            # run must be 10's internal re-screen, not a second run of 6.
            if stage_name == "Mobile elements" and done.get(6):
                log_phase = 10

    # A live single-job phase (e.g. 9) logs no X/Y line, so the last progress
    # line belongs to an earlier phase; the process's own --phase wins then.
    if command_phase is not None and command_phase != log_phase and command_phase in PHASE_OUTPUT_MARKERS:
        log_phase = command_phase
        progress_counts = None

    result: dict[int, dict] = {}
    for phase_number in PHASE_OUTPUT_MARKERS:
        is_live_here = process_alive and phase_number == log_phase and (
            progress_counts is not None or phase_number == command_phase
        )
        if is_live_here:
            # A real, currently-alive process working on this exact phase
            # takes priority over an existing "done" marker -- the marker
            # can be stale (e.g. a previous pass through this phase wrote
            # it with real but incomplete/wrong results, like a bare
            # "conda" FileNotFoundError silently failing every remaining
            # genome) and this live run is actively rewriting it right
            # now. Showing "done" here would hide genuinely-in-progress
            # work and make the Running Status panel say "nothing in
            # progress" while a real bakta process is running.
            current, total = progress_counts if progress_counts is not None else (None, None)
            result[phase_number] = {"status": "running", "current": current, "total": total, "live": True}
        elif done[phase_number]:
            result[phase_number] = {"status": "done", "current": None, "total": None, "live": False}
        elif phase_number == log_phase and progress_counts is not None:
            current, total = progress_counts
            result[phase_number] = {
                "status": "running", "current": current, "total": total,
                "live": process_alive,
            }
        else:
            result[phase_number] = {"status": "pending", "current": None, "total": None, "live": False}
    return result


def phase_statuses(project_root: Path) -> dict[int, str]:
    """Thin wrapper over phase_progress() for callers that only need the
    plain status string."""
    return {phase_number: info["status"] for phase_number, info in phase_progress(project_root).items()}


PHYLOGENY_SERVICE = "gp-phase9"
_IQTREE_LNL = re.compile(r"^\d+\. Current log-likelihood: (-?[\d.]+)")
_IQTREE_ITERATION = re.compile(r"^Iteration (\d+) / LogL: (-?[\d.]+) / Time: (\S+)(?: \((\S+) left\))?")
_IQTREE_BETTER = re.compile(r"^BETTER TREE FOUND at iteration (\d+): (-?[\d.]+)")
_IQTREE_RUN_START = re.compile(r"^Time:\s+(\w{3} \w{3} +\d+ [\d:]+ \d{4})$")
_IQTREE_NNI_START = re.compile(r"^Do NNI search on (\d+) best initial trees")
# Wall-clock durations IQ-TREE logs for its sequential steps; summed from the
# run's start time they give when the NNI step began (the log has no clock).
_IQTREE_DURATIONS = (
    re.compile(r"^Parameters optimization took .*\(([\d.]+) sec\)"),
    re.compile(r"^Computing ML distances took ([\d.]+) sec"),
    re.compile(r"^Generating \d+ parsimony trees\.\.\. ([\d.]+) second"),
    re.compile(r"^Computing log-likelihood of \d+ initial trees \.\.\. ([\d.]+) second"),
)
IQTREE_MIN_UNSUCCESSFUL_ITERATIONS = 100  # IQ-TREE default -nstop
IQTREE_MAX_ITERATIONS = 1000  # IQ-TREE default -nm
# (marker substring, human-readable step); the LAST marker seen wins.
_IQTREE_STEPS = (
    ("Initial log-likelihood", "1/5 Estimating model parameters"),
    ("Current log-likelihood", "1/5 Estimating model parameters"),
    ("Computing ML distances", "2/5 Computing ML distances"),
    ("INITIALIZING CANDIDATE TREE SET", "3/5 Building candidate trees (parsimony)"),
    ("Do NNI search on", "4/5 NNI search on best initial trees"),
    ("OPTIMIZING CANDIDATE TREE SET", "5/5 Tree search + ultrafast bootstrap"),
    ("FINALIZING TREE SEARCH", "Finalizing tree"),
    ("Total wall-clock time used", "Finished"),
)


def iqtree_log_status(log_lines: list[str]) -> dict:
    """Summarize an IQ-TREE log: current step, latest log-likelihood, the
    best tree's score, and tree-search iteration / time left if reached.
    Phase 9 runs one long job and logs no X/Y line to pipeline.log, so this
    is the only live progress the dashboard can show for it."""
    status: dict = {"step": None, "lnl": None, "best_lnl": None, "iteration": None,
                    "elapsed": None, "left": None, "last_line": None,
                    "run_started": None, "logged_seconds": 0.0,
                    "nni_trees": None, "nni_started_seconds": None, "nni_done": 0}
    for line in log_lines:
        line = line.strip()
        if not line:
            continue
        status["last_line"] = line
        for marker, step in _IQTREE_STEPS:
            if marker in line:
                status["step"] = step
        if match := _IQTREE_RUN_START.match(line):
            # A resumed run appends a fresh header; only its own timings count.
            status["run_started"] = datetime.strptime(" ".join(match.group(1).split()), "%a %b %d %H:%M:%S %Y")
            status.update(logged_seconds=0.0, nni_trees=None, nni_started_seconds=None, nni_done=0)
            continue
        if match := _IQTREE_NNI_START.match(line):
            status["nni_trees"] = int(match.group(1))
            status["nni_started_seconds"] = status["logged_seconds"]
        for pattern in _IQTREE_DURATIONS:
            if match := pattern.match(line):
                status["logged_seconds"] += float(match.group(1))
        if match := _IQTREE_LNL.match(line):
            status["lnl"] = float(match.group(1))
        elif line.startswith("Optimal log-likelihood:"):
            status["lnl"] = float(line.split(":", 1)[1])
        elif match := _IQTREE_ITERATION.match(line):
            status["iteration"] = int(match.group(1))
            status["lnl"] = float(match.group(2))
            status["elapsed"], status["left"] = match.group(3), match.group(4)
            if match.group(4):
                status["step"] = "5/5 Tree search + ultrafast bootstrap"
        elif match := _IQTREE_BETTER.match(line):
            status["best_lnl"] = float(match.group(2))
        if status["nni_trees"] and (match := _IQTREE_ITERATION.match(line) or _IQTREE_BETTER.match(line)):
            status["nni_done"] = max(status["nni_done"], min(int(match.group(1)), status["nni_trees"]))
    return status


def _format_hours(seconds: float) -> str:
    hours, minutes = divmod(round(seconds / 60), 60)
    return f"{hours} h {minutes:02d} min" if hours else f"{minutes} min"


def iqtree_nni_progress(status: dict, now: datetime, log_modified: datetime) -> dict | None:
    """Estimated progress of the NNI step on the initial trees (step 4):
    trees done/total, seconds per tree and seconds left, or None without
    timing yet. Time per tree runs from when the step began (run start +
    logged step durations; the log has no clock) to the log's last write
    (the latest "BETTER TREE FOUND" line). Only improvements are logged, so
    the logged count is a lower bound and elapsed time extends it."""
    trees = status["nni_trees"]
    if not (trees and status["run_started"] and status["nni_started_seconds"] is not None and status["nni_done"]):
        return None
    nni_started = status["run_started"].timestamp() + status["nni_started_seconds"]
    per_tree = max(log_modified.timestamp() - nni_started, 1.0) / status["nni_done"]
    done = min(trees, max(status["nni_done"], int((now.timestamp() - nni_started) // per_tree)))
    return {"done": done, "trees": trees, "per_tree": per_tree, "left": (trees - done) * per_tree}


def iqtree_remaining_work(status: dict, now: datetime, log_modified: datetime) -> list[tuple[str, str]]:
    """(step, what is left) rows for the IQ-TREE steps not finished yet.
    IQ-TREE itself prints a time-left estimate only in the tree search
    (step 5); before that the pace comes from iqtree_nni_progress."""
    step = status["step"] or ""
    if step.startswith("Finished"):
        return []
    rows: list[tuple[str, str]] = []
    nni = iqtree_nni_progress(status, now, log_modified)
    per_tree = nni["per_tree"] if nni else None

    if step.startswith(("1/5", "2/5", "3/5")):
        rows.append((step, "running (IQ-TREE prints no estimate for this step)"))
    if not step.startswith(("5/5", "Finalizing")):
        if nni:
            rows.append(("4/5 NNI search on best initial trees",
                         f"~{nni['done']}/{nni['trees']} trees done, ~{_format_hours(nni['left'])} left "
                         f"(~{_format_hours(per_tree)} per tree)"))
        else:
            rows.append(("4/5 NNI search on best initial trees", f"{status['nni_trees'] or 20} trees; no timing yet"))
    if not step.startswith("Finalizing"):
        if status["left"]:
            search = f"IQ-TREE estimates {status['left']} left (if it stops at the earliest point)"
        elif per_tree:
            search = (f"at least {IQTREE_MIN_UNSUCCESSFUL_ITERATIONS} more iterations, "
                      f"roughly ≥ {_format_hours(IQTREE_MIN_UNSUCCESSFUL_ITERATIONS * per_tree)} at the current pace")
        else:
            search = f"at least {IQTREE_MIN_UNSUCCESSFUL_ITERATIONS} iterations; no timing yet"
        rows.append(("5/5 Tree search + ultrafast bootstrap",
                     f"{search}; stops after {IQTREE_MIN_UNSUCCESSFUL_ITERATIONS} iterations without a better tree "
                     f"and UFBoot convergence, at most {IQTREE_MAX_ITERATIONS}"))
    rows.append(("Finalizing tree", "final branch-length/model optimization, usually under an hour"))
    return rows


def service_memory(unit: str) -> dict | None:
    """Current/peak/limit memory (bytes) of a `systemd-run --user` unit, or
    None if the unit is unknown or not active."""
    try:
        output = subprocess.run(
            ["systemctl", "--user", "show", unit, "-p", "ActiveState",
             "-p", "MemoryCurrent", "-p", "MemoryPeak", "-p", "MemoryMax"],
            capture_output=True, text=True, timeout=5, env=user_systemd_env(),
        ).stdout
    except (OSError, subprocess.TimeoutExpired):
        return None
    fields = dict(line.split("=", 1) for line in output.splitlines() if "=" in line)
    if fields.get("ActiveState") != "active":
        return None
    def _bytes(key: str) -> int | None:
        value = fields.get(key, "")
        return int(value) if value.isdigit() else None
    return {"current": _bytes("MemoryCurrent"), "peak": _bytes("MemoryPeak"), "max": _bytes("MemoryMax")}


def _render_phylogeny_live(project_root: Path) -> None:
    log_path = project_root / "output" / "phylogeny" / "tree.log"
    if not log_path.is_file():
        st.info("IQ-TREE has not written tree.log yet.")
        return
    status = iqtree_log_status(log_path.read_text(encoding="utf-8", errors="replace").splitlines())
    now, log_modified = datetime.now(), datetime.fromtimestamp(log_path.stat().st_mtime)
    nni = iqtree_nni_progress(status, now, log_modified) if (status["step"] or "").startswith("4/5") else None
    st.subheader(f"IQ-TREE: {status['step'] or 'starting'}")
    cols = st.columns(3)
    cols[0].metric("Log-likelihood", f"{status['lnl']:,.1f}" if status["lnl"] is not None else "–")
    if nni:
        cols[1].metric("Initial trees (est.)", f"~{nni['done']}/{nni['trees']}")
        cols[2].metric("Step 4 time left (est.)", f"~{_format_hours(nni['left'])}",
                       help="Dashboard estimate; IQ-TREE prints its own only during the tree search (step 5).")
    else:
        cols[1].metric("Iteration", status["iteration"] if status["iteration"] is not None else "–")
        cols[2].metric("Time left (IQ-TREE est.)", status["left"] or "–")
    if status["best_lnl"] is not None:
        st.caption(f"Best tree so far: {status['best_lnl']:,.1f}")
    remaining = iqtree_remaining_work(status, now, log_modified)
    if remaining:
        st.markdown("**Remaining work**")
        st.table(pd.DataFrame(remaining, columns=["Step", "Left"]))

    unit = next((u for u in (PHYLOGENY_SERVICE, f"{PHASE_UNIT_PREFIX}s") if service_memory(u)), PHYLOGENY_SERVICE)
    memory = service_memory(unit)
    if memory and memory["current"] is not None and memory["max"]:
        gib = 1024 ** 3
        fraction = memory["current"] / memory["max"]
        peak = f", peak {memory['peak'] / gib:.1f}" if memory["peak"] else ""
        st.progress(min(fraction, 1.0), text=(
            f"Memory ({unit}): {memory['current'] / gib:.1f}{peak} "
            f"of {memory['max'] / gib:.0f} GiB limit"
        ))
        if memory["peak"] and memory["peak"] / memory["max"] > 0.95:
            st.warning("Peak memory came within 5% of the limit; the cgroup peak includes page cache, but an OOM kill is possible.")
    quiet_minutes = (now - log_modified).total_seconds() / 60
    st.caption(
        f"tree.log last written {quiet_minutes:.0f} min ago -- IQ-TREE only writes when an "
        f"iteration finishes (often 30+ min apart on this dataset), so a quiet log is normal "
        f"while the process is alive."
    )
    st.caption(f"Last IQ-TREE line: {status['last_line'] or '(empty)'}")


LIVE_LOG_LINES = 8


def _unit_anon_memory(unit: str) -> int | None:
    """Program memory (cgroup `anon`, i.e. without reclaimable file cache)
    of a `systemd-run --user` unit, read straight from cgroupfs."""
    uid = os.getuid()
    stat = Path(f"/sys/fs/cgroup/user.slice/user-{uid}.slice/user@{uid}.service/app.slice/{unit}.service/memory.stat")
    try:
        for line in stat.read_text().splitlines():
            key, _, value = line.partition(" ")
            if key == "anon":
                return int(value)
    except OSError:
        return None
    return None


def gwas_class_progress(project_root: Path) -> tuple[int, int] | None:
    """(finished, total) drug classes of a GWAS run, from the per-class
    markers pyseer_screen writes -- pyseer itself reports no progress and
    one class takes hours. The total counts only the classes pyseer runs:
    a class with fewer than MIN_CASES cases or controls is skipped and
    never gets a marker (H. pylori: 2 of 6). None before the phenotypes
    file exists."""
    gwas = project_root / "output" / "gwas"
    phenotypes = gwas / "phenotypes.tsv"
    if not phenotypes.is_file():
        return None
    with phenotypes.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")[1:]
        cases = [0] * len(header)
        controls = [0] * len(header)
        for line in handle:
            for index, value in enumerate(line.rstrip("\n").split("\t")[1:]):
                if index >= len(header):
                    break
                if value == "1":
                    cases[index] += 1
                elif value == "0":
                    controls[index] += 1
    total = sum(1 for index in range(len(header)) if min(cases[index], controls[index]) >= MIN_CASES)
    return len(list(gwas.glob(f"*{CLASS_DONE}"))), total


def _render_live_run(project_root: Path, phase_number: int, show_log: bool = True) -> None:
    """Memory, and for GWAS the finished drug classes, for a running
    single-job phase that logs no X/Y progress of its own."""
    gib = 1024 ** 3
    if phase_number == 15:
        progress = gwas_class_progress(project_root)
        if progress is not None and progress[1]:
            done, total = progress
            st.progress(done / total, text=f"GWAS: {done} of {total} drug class(es) finished")
    for unit in (f"{PHASE_UNIT_PREFIX}{phase_number}", f"{PHASE_UNIT_PREFIX}s"):
        memory = service_memory(unit)
        if memory and memory["current"] is not None and memory["max"]:
            anon = _unit_anon_memory(unit)
            used = anon if anon is not None else memory["current"]
            st.progress(min(used / memory["max"], 1.0), text=(
                f"Memory ({unit}): {used / gib:.1f} of {memory['max'] / gib:.0f} GiB limit"
                + (f" (program; {memory['current'] / gib:.1f} GiB incl. file cache)" if anon is not None else "")
            ))
            break
    log_path = project_root / "output" / "logs" / "pipeline.log"
    if show_log and log_path.is_file():
        with log_path.open("rb") as handle:
            handle.seek(max(0, log_path.stat().st_size - 20_000))
            tail = handle.read().decode("utf-8", errors="replace").splitlines()[-LIVE_LOG_LINES:]
        st.caption("Latest pipeline log lines")
        st.code("\n".join(tail) or "(empty)", language=None)


def _reference_file(project_root: Path) -> Path:
    return project_root / "selected_reference_genome_id.txt"


def _load_saved_reference(project_root: Path) -> str | None:
    path = _reference_file(project_root)
    return path.read_text(encoding="utf-8").strip() if path.is_file() else None


def _crash_log_path(project_name: str) -> Path:
    """Real bug found and fixed here: the subprocess launched below used to
    send stdout/stderr to DEVNULL, so an uncaught exception in the pipeline
    process (e.g. a resource-exhaustion OSError launching an annotation
    tool under real memory pressure) printed a traceback that went nowhere
    -- the run just silently vanished with no trace in pipeline.log (which
    is written by the process's own logger, never reached if the crash
    happens outside a try/except) and nothing anywhere else either. This
    file captures that traceback for real instead of discarding it."""
    return PROJECTS_ROOT / slugify_project_name(project_name) / "output" / "logs" / "pipeline_crash.log"


def _launch_pipeline(project_name: str, pipeline_args: list[str], unit: str) -> bool:
    """Capped, restartable, reboot-resumable launch -- see webapp/launcher.py."""
    return launch_pipeline(
        project_name, PROJECTS_ROOT / slugify_project_name(project_name), pipeline_args, unit,
        _crash_log_path(project_name),
    )


def _report_launch(capped: bool) -> None:
    if capped:
        st.success(f"Started (memory cap {PHASE_MEMORY_MAX}) -- see Working for live progress.")
    else:
        st.warning(
            "Started WITHOUT a memory cap or auto-resume (user systemd not reachable -- log in, or "
            "`sudo loginctl enable-linger $USER`); restarting the dashboard will stop this run."
        )


def _run_phase(project_name: str, phase_number: int, reference_genome_id: str | None) -> bool:
    args = ["--phase", str(phase_number)]
    if reference_genome_id:
        args.extend(["--reference", reference_genome_id])
    return _launch_pipeline(project_name, args, f"{PHASE_UNIT_PREFIX}{phase_number}")


def _run_phases(project_name: str, phase_numbers: list[int], reference_genome_id: str | None) -> bool:
    """Same as _run_phase, for a caller-checked SUBSET of phases (the
    home page's per-phase checkboxes) -- one subprocess runs all of
    them in order, so the user doesn't have to click Continue once per
    phase; modules.core.qc_cache keeps the shared QC re-validation
    pass fast for every phase after the first in the batch."""
    args = ["--phases", ",".join(str(n) for n in phase_numbers)]
    if reference_genome_id:
        args.extend(["--reference", reference_genome_id])
    return _launch_pipeline(project_name, args, f"{PHASE_UNIT_PREFIX}s")


def _icon_link(icon: str, label: str, view: str, warning: str | None = None) -> None:
    """A real <a href="?view=..."> styled to look like the old icon
    button -- unlike st.button() (a JS-triggered <button>, not a real
    link), this gives the browser's own right-click menu (Open link in
    new tab/window, copy link, etc.), and the URL is directly
    bookmarkable/shareable. Navigation is read back in main() via
    st.query_params. `warning`, when given, shows a small caption under
    the label -- used to flag a stage whose hard prerequisite (see
    PHASE_HARD_PREREQUISITES) has not completed yet, still clickable
    (running it anyway is allowed, just not useful), not disabled."""
    # Two real rendering gotchas fixed here, both found from real
    # screenshots:
    # 1. Built as ONE unindented line: Streamlit's markdown renderer
    #    treats a 4+-space-indented line as a Markdown code block
    #    before its raw-HTML pass ever sees it -- a multi-line, indented
    #    f-string made the closing </a> render as literal visible text.
    # 2. Uses <span>/<br> only, never <div>, inside the <a>: Streamlit's
    #    HTML sanitizer does not keep block-level elements (<div>, flow
    #    content) nested inside an inline element like <a> -- it lifted
    #    them out as separate sibling boxes instead (visible as the
    #    icon, its label, and an empty leftover box all rendering as
    #    three separate stacked elements rather than one real card).
    #    <span> and <br> are inline/phrasing content, which sanitizers
    #    reliably allow nested inside <a>.
    hint = label
    if view.startswith("phase_"):
        fa,desc,en = start.TEXT[int(view.split("_")[1])-1]
        hint = start.tr(en,desc)
    icon = workspace.icon(view, icon)
    parts = [f'<span class="gp-icon-glyph">{icon}</span>', "<br>", f'<span class="gp-icon-label">{label}</span>']
    if warning:
        parts.append("<br>")
        parts.append(f'<span class="gp-icon-warning">{warning}</span>')
    lang = start.tr("en", "fa")
    html = f'<a title="{hint}" href="?view={view}&amp;lang={lang}" target="_self" class="gp-icon-link">' + "".join(parts) + "</a>"
    st.markdown(html, unsafe_allow_html=True)


def _top_bar() -> None:
    """Rendered at the top of every page: a Home icon (returns to the
    icon grid from anywhere) and the app name at the same size
    everywhere, not just on the home page."""
    col_home, col_title = st.columns([1, 9])
    with col_home:
        _icon_link("🏠", "Home", "home")
    with col_title:
        st.markdown(
            "<h1 style='font-size:3.2rem; margin-bottom:0;'>🧬 GENOMEPIPE</h1>",
            unsafe_allow_html=True,
        )


def _read_tsv_robust(path: Path) -> pd.DataFrame:
    """Read a result TSV. Handles Bakta-style files whose first lines are
    '#...' comments and whose header line itself starts with '#'."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    if not lines or not lines[0].startswith("#"):
        return pd.read_csv(path, sep="\t")
    header = None
    rows = []
    for ln in lines:
        if ln.startswith("#"):
            if "\t" in ln:
                header = ln.lstrip("#").split("\t")
            continue
        if ln.strip():
            rows.append(ln.split("\t"))
    if header is None:
        return pd.read_csv(path, sep="\t", comment="#")
    width = len(header)
    rows = [(r + [""] * width)[:width] for r in rows]
    return pd.DataFrame(rows, columns=header)


def _render_results(output_root: Path, dirs: tuple[str, ...]) -> None:
    st.subheader("Results")
    tsv_files: list[Path] = []
    for d in dirs:
        folder = output_root / d
        if folder.is_dir():
            tsv_files.extend(sorted(folder.rglob("*.tsv")))

    if not tsv_files:
        st.info("No result files yet.")
        return

    labels = [str(f.relative_to(output_root)) for f in tsv_files]
    chosen_label = st.selectbox("Output file", labels)
    chosen_path = output_root / chosen_label

    try:
        df = _read_tsv_robust(chosen_path)
    except Exception as exc:  # noqa: BLE001 -- surfaced directly to the user, not swallowed
        st.error(f"Error reading file: {exc}")
        return

    st.dataframe(df, use_container_width=True)
    st.download_button(
        "⬇️ Download CSV",
        df.to_csv(index=False).encode("utf-8"),
        file_name=Path(chosen_label).name.replace(".tsv", ".csv"),
    )


def render_get_genomes(project_name: str) -> None:
    """Get real genome data for a project -- a local folder already on
    this server, or a real download from a public database. Wraps
    get_genomes.py, launched as a detached subprocess exactly like a
    pipeline stage, with its own real safety guard: refuses to touch a
    project's config while any pipeline run is active against it."""
    _top_bar()
    st.header(start.tr("New project · Get Genomes", "پروژهٔ جدید"))

    pipeline_pid = find_running_pipeline_pid()
    download_pid = find_running_download_pid()
    if pipeline_pid is not None:
        st.warning(
            f"A pipeline run is currently in progress (PID {pipeline_pid}). "
            f"Genome acquisition is blocked until it finishes -- changing input "
            f"data while a run might be reading it is a real risk."
        )
        return
    if download_pid is not None:
        st.info(f"A download is already in progress (PID {download_pid}). Check back shortly.")
        return

    mode = st.radio(start.tr("Source","منبع"), [start.tr("💻 Local folder (already on this server)","💻 پوشهٔ محلی"), start.tr("🌐 Download from a public database","🌐 دانلود از پایگاه عمومی")])

    new_project_name = st.text_input(start.tr("Project name","نام پروژه"), value=project_name)
    organism = st.text_input(start.tr("Organism","نام ارگانیسم"), placeholder='e.g. "Helicobacter pylori"')

    if mode.startswith("💻"):
        folder = start.browser("new_input_dir")
        path_text = str(folder) if folder and folder != Path.home() else ""
        if st.button(start.tr("🔍 Scan","🔍 بررسی پوشه")):
            if path_text and Path(path_text).is_dir():
                count = len(GenomeInputManager(Path(path_text)).discover())
                st.success(f"Found {count} real genome file(s) at that path.")
            else:
                st.error("Not a real directory on this server.")

        force = st.checkbox(start.tr("Allow repointing an existing project's input (overwrites its current data path)", "اجازهٔ تغییر مسیر ورودی پروژهٔ موجود (مسیر فعلی جایگزین می‌شود)"))

        if st.button(start.tr("▶ Use this folder","انتخاب این پوشه"), disabled=not (organism and path_text and new_project_name.strip())):
            command = [
                sys.executable, str(GET_GENOMES_SCRIPT),
                "--project", new_project_name, "--organism", organism,
                "local", "--path", path_text,
            ]
            if force:
                command.append("--force")
            log_path = PROJECTS_ROOT / slugify_project_name(new_project_name) / "output" / "logs" / "download.log"
            log_path.parent.mkdir(parents=True, exist_ok=True)
            with log_path.open("ab") as log_file:
                subprocess.Popen(
                    command, cwd=str(ROOT), stdout=log_file, stderr=subprocess.STDOUT, start_new_session=True,
                )
            st.success("Started -- reload this page shortly to see the result.")

    else:
        st.caption("Only real, working download sources are offered (DDBJ/IMG are not wired to automatic execution).")
        selected_sources: list[str] = []
        cols = st.columns(len(DOWNLOAD_SOURCE_ICONS))
        for col, (key, (icon, label)) in zip(cols, DOWNLOAD_SOURCE_ICONS.items()):
            with col:
                if st.checkbox(f"{icon} {label}", key=f"db_{key}"):
                    selected_sources.append(key)

        max_genomes = st.number_input("Maximum genomes to fetch", min_value=1, value=50, step=1)

        if st.button("⬇ Download", disabled=not (organism and selected_sources)):
            command = [
                sys.executable, str(GET_GENOMES_SCRIPT),
                "--project", new_project_name, "--organism", organism,
                "web", "--databases", ",".join(selected_sources), "--count", str(int(max_genomes)),
            ]
            log_path = PROJECTS_ROOT / slugify_project_name(new_project_name) / "output" / "logs" / "download.log"
            log_path.parent.mkdir(parents=True, exist_ok=True)
            with log_path.open("ab") as log_file:
                subprocess.Popen(
                    command, cwd=str(ROOT), stdout=log_file, stderr=subprocess.STDOUT, start_new_session=True,
                )
            st.success("Download started -- this can take a while; reload this page to check the log below.")

    log_path = PROJECTS_ROOT / slugify_project_name(new_project_name) / "output" / "logs" / "download.log" if new_project_name else None
    if log_path and log_path.is_file():
        st.divider()
        st.subheader("Download log (last 30 lines)")
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
        st.code("\n".join(lines[-30:]) or "(empty)", language=None)


def render_qc_validation(project_name: str, project_root: Path) -> None:
    """QC/standardization isn't one of the 19 phases -- it's a real,
    mandatory step that runs automatically as the first part of every
    phase call (modules.core.runner). This page is a real status view
    over its own output (the cache and the most recent full report),
    not an independent Run button -- there's no standalone "QC only"
    mode; checking a phase above and hitting Run Selected exercises it
    for real regardless of which phase(s) are checked."""
    st.header("🔎 QC Validation")
    st.caption(
        "Real genome validation + standardization -- always runs first, automatically, before any "
        "phase below. Cached after the first pass (modules.core.qc_cache): a genome already "
        "validated, with its real standardized output still on disk, is not re-parsed on later runs."
    )

    genome_dir = project_root / "input" / "genomes"
    discovered = GenomeInputManager(genome_dir).discover()
    st.metric("Genomes discovered", len(discovered))

    cache_file = qc_cache_path_for(project_root / "output")
    if cache_file.is_file():
        cache = load_qc_cache(cache_file)
        cached_pass = sum(1 for entry in cache.values() if entry.qc_record.status == "PASS")
        cached_fail = sum(1 for entry in cache.values() if entry.qc_record.status == "FAIL")
        col1, col2, col3 = st.columns(3)
        col1.metric("Cached (already validated)", len(cache))
        col2.metric("Cached PASS", cached_pass)
        col3.metric("Cached FAIL", cached_fail)
    else:
        st.info("No QC cache yet -- it's built automatically the first time any phase runs for this project.")

    qc_report_file = project_root / "output" / "qc" / "qc_report.tsv"
    if qc_report_file.is_file():
        st.subheader("Most recent full QC report")
        df = pd.read_csv(qc_report_file, sep="\t")
        st.dataframe(df, use_container_width=True)
        st.download_button(
            "⬇️ Download qc_report.tsv", qc_report_file.read_bytes(), file_name="qc_report.tsv",
        )
    else:
        st.info("No qc_report.tsv yet.")


_ICONS_PER_ROW = 7


def _render_icon_grid(items: list[tuple[str, str, str] | tuple[str, str, str, str]]) -> None:
    """items: list of (icon, label, view) or (icon, label, view, warning)
    -- wraps into rows of _ICONS_PER_ROW narrow columns."""
    for row_start in range(0, len(items), _ICONS_PER_ROW):
        row_items = items[row_start:row_start + _ICONS_PER_ROW]
        cols = st.columns(_ICONS_PER_ROW)
        for col, item in zip(cols, row_items):
            icon, label, view = item[0], item[1], item[2]
            warning = item[3] if len(item) > 3 else None
            with col:
                _icon_link(icon, label, view, warning)


IDLE_REFRESH_MS = 30_000


def _autorefresh_while_live(active: bool, key: str, interval_ms: int = 4000) -> None:
    """Soft-reruns the page every interval_ms while a stage is actively running,
    so progress numbers (e.g. 156/9480) update on their own instead of needing
    a manual browser refresh. While idle it still reruns, slower: a page
    opened during a gap (e.g. between a stop and a relaunch) otherwise kept
    saying "Nothing in progress" until F5."""
    st_autorefresh(interval=interval_ms if active else IDLE_REFRESH_MS, key=key)


def _render_project_and_status_row(candidates: list[tuple[str, Path, int]]) -> str:
    """New Project | Existing Projects | Running Status, ONE row, shown
    at the top of every page -- merges what used to be two separate
    rows (the project switcher, and a Home-only "Running Project"
    panel with its own redundant project-name box) into one, per
    explicit user request matching a sibling project's own reference
    layout on this machine. Continue/Stop live here too now, so
    managing an in-progress run doesn't require being on Home
    specifically. New Project links to Get Genomes (already this app's
    real project-creation flow); Existing Projects is a dropdown of
    every real project with real genomes, remembering the last one
    picked across reruns via session_state."""
    new_col, existing_col, status_col = st.columns(3)
    _label = '<div style="color:var(--text-color); font-size:1.05rem; margin-bottom:0.3rem;">{}</div>'

    with new_col:
        st.markdown(_label.format("New Project"), unsafe_allow_html=True)
        st.markdown(
            '<a href="?view=get_genomes" target="_self" class="gp-status-box-link">🆕 Create</a>',
            unsafe_allow_html=True,
        )

    with existing_col:
        st.markdown(_label.format("Existing Projects"), unsafe_allow_html=True)
        names = [c[0] for c in candidates]
        remembered = st.session_state.get("selected_project")
        default_index = names.index(remembered) if remembered in names else 0
        project_name = st.selectbox(
            "Existing Projects", names, index=default_index, label_visibility="collapsed",
        )
        st.session_state["selected_project"] = project_name

    project_root = next(c[1] for c in candidates if c[0] == project_name)
    progress = phase_progress(project_root)
    live_stage = next((n for n, info in progress.items() if info["live"]), None)
    interrupted_stage = next(
        (n for n, info in progress.items() if info["status"] == "running" and not info["live"]), None
    )

    # A real process can be alive and genuinely working for several real
    # minutes on NO phase at all: every resume re-validates every discovered
    # genome (QC, modules.core.qc_pipeline) before any of the 19 phases
    # gets to run/resume. That step used to log nothing at all, so this
    # multi-minute (for a real multi-thousand-genome project) window was
    # indistinguishable from a hang -- confirmed as the real cause of a
    # user reporting the run "keeps stopping with no progress" when a
    # process was actually alive and working the whole time. Detected the
    # same way live_stage is: a real process alive + the log's own latest
    # progress line says so.
    qc_progress: tuple[int, int] | None = None
    if live_stage is None:
        log_path = project_root / "output" / "logs" / "pipeline.log"
        if log_path.is_file() and find_running_pipeline_pid() is not None:
            latest = _latest_progress(log_path.read_text(encoding="utf-8", errors="replace").splitlines())
            if latest is not None and latest[0] == "QC":
                qc_progress = (latest[1], latest[2])

    _autorefresh_while_live(live_stage is not None or qc_progress is not None, key="home_autorefresh")

    with status_col:
        st.markdown(_label.format("Running Status"), unsafe_allow_html=True)
        if live_stage is not None:
            info = progress[live_stage]
            counts = f" — {info['current']}/{info['total']}" if info["current"] is not None else ""
            status_text = f"🟡 {PHASE_LABELS[live_stage]}{counts} (running now)"
        elif qc_progress is not None:
            current, total = qc_progress
            status_text = (
                f"🟡 Re-validating genomes before resuming (QC) — {current}/{total} (running now — "
                f"this can take several real minutes for a large project; it is not stuck)"
            )
        elif interrupted_stage is not None:
            info = progress[interrupted_stage]
            status_text = (
                f"⏸ {PHASE_LABELS[interrupted_stage]} — {info['current']}/{info['total']} "
                f"(interrupted — ready to continue)"
            )
        else:
            done_count = sum(1 for info in progress.values() if info["status"] == "done")
            status_text = f"{done_count}/{len(progress)} stages complete. Nothing currently in progress."
        st.markdown(f'<div class="gp-status-box">{status_text}</div>', unsafe_allow_html=True)

    if interrupted_stage is not None:
        saved_reference = _load_saved_reference(project_root) if interrupted_stage == 8 else None
        if st.button("▶ Project Continue", type="primary"):
            _report_launch(_run_phase(project_name, interrupted_stage, saved_reference))
            st.rerun()

    if live_stage is not None or qc_progress is not None:
        if st.session_state.get("confirm_stop"):
            st.warning(
                "This stops the currently-running stage right where it is. Already-completed "
                "genomes are safe (skip_existing_annotation-style resume) -- only the genome in "
                "progress right now is lost, and it will simply be redone on the next run."
            )
            confirm_col, cancel_col = st.columns(2)
            with confirm_col:
                if st.button("⏹ Confirm Stop", type="primary"):
                    # Before the kill: a deliberate stop must not be auto-resumed.
                    clear_record(project_root)
                    stopped, message = stop_running_pipeline()
                    st.session_state["confirm_stop"] = False
                    (st.success if stopped else st.error)(message)
                    st.rerun()
            with cancel_col:
                if st.button("Cancel"):
                    st.session_state["confirm_stop"] = False
                    st.rerun()
        else:
            if st.button("⏹ Stop"):
                st.session_state["confirm_stop"] = True
                st.rerun()

    return project_name


def _render_phase_selection_grid(statuses: dict[int, str]) -> list[int]:
    """Same tiles as the plain icon grid, with a checkbox before each
    name. Core phases start checked; optional screens start unchecked."""
    selected: list[int] = []
    items = list(PHASE_SHORT_LABELS.items())
    for row_start in range(0, len(items), _ICONS_PER_ROW):
        row_items = items[row_start:row_start + _ICONS_PER_ROW]
        cols = st.columns(_ICONS_PER_ROW)
        for col, (phase_number, label) in zip(cols, row_items):
            with col:
                if st.checkbox(
                    label,
                    value=phase_number not in OPTIONAL_PHASES,
                    key=f"select_phase_{phase_number}",
                ):
                    selected.append(phase_number)
                prereq_number = PHASE_HARD_PREREQUISITES.get(phase_number)
                warning = None
                if prereq_number is not None and statuses.get(prereq_number) != "done":
                    warning = f"⚠ needs {PHASE_SHORT_LABELS[prereq_number]}"
                _icon_link(PHASE_ICONS[phase_number], label, f"phase_{phase_number}", warning)
    return selected


def _current_selected_phases() -> list[int]:
    """Reads each phase checkbox's current value straight from
    st.session_state (by the same key _render_phase_selection_grid()
    registers), so Run Selected can be rendered above the checkbox grid
    itself -- Streamlit persists widget state across reruns by key, so
    this reflects the real current selection even before that grid's own
    st.checkbox() calls run later in the same script pass. The fallback
    preserves the default selection, leaving optional phases unchecked."""
    return [
        n for n in PHASE_SHORT_LABELS
        if st.session_state.get(f"select_phase_{n}", n not in OPTIONAL_PHASES)
    ]


def render_home(project_name: str, project_root: Path) -> None:
    selected_phases = _current_selected_phases()
    running_pid = find_running_pipeline_pid()
    if st.button(
        "▶ Run Selected", type="primary", disabled=not selected_phases or running_pid is not None,
    ):
        saved_reference = _load_saved_reference(project_root)
        # Variant Calling (8) is the one phase with an external prerequisite
        # (a reference genome picked in Settings) instead of just an
        # earlier phase -- rather than blocking every other checked phase
        # over this one missing piece, drop 8 from this run silently and
        # still run everything else that was selected.
        phases_to_run = [p for p in selected_phases if p != 8 or saved_reference]
        _report_launch(_run_phases(project_name, phases_to_run, saved_reference))
        st.rerun()
    if running_pid is not None:
        st.caption(f"Disabled -- another run is already in progress (PID {running_pid}).")

    _render_icon_grid([("📥", "Get Genomes", "get_genomes"), ("🔎", "QC Validation", "qc_validation")])

    st.divider()
    st.subheader("Run phases")
    st.caption(
        "Core phases are checked by default; optional screens are unchecked. Select the stages "
        "you want, then hit Run Selected above -- they run in order in one subprocess."
    )
    statuses = phase_statuses(project_root)
    _render_phase_selection_grid(statuses)

    st.divider()
    _render_icon_grid([("📄", "Report", "report"), ("🧠", "ML Prediction", "ml_prediction"),
                       ("📋", "Table Audit", "table_audit")])

    st.divider()
    _render_icon_grid([("⏳", "Working", "working"), ("⚙️", "Settings", "settings"), ("📖", "Help", "help")])


def _render_consumption_input(project_root: Path) -> None:
    """Optional input for Resistance Emergence's ecological link: per-country
    antibiotic consumption (e.g. WHO GLASS / ECDC, DDD per 1000 inhabitants
    per day), saved as input/antibiotic_consumption.tsv."""
    st.divider()
    st.subheader("Antibiotic consumption (optional)")
    target = project_root / "input" / CONSUMPTION_FILE
    template = project_root / "output" / "resistance_emergence" / "consumption_template.tsv"
    st.caption(
        "Tab-separated: country, drug_class, consumption[, unit] -- country names as in this "
        "project's metadata, drug classes as in the AMR output (e.g. MACROLIDE). Without it, "
        "the ecological link is skipped and a template listing your countries is written."
    )
    if target.is_file():
        st.success(f"Using {target.name} ({len(target.read_text(encoding='utf-8').splitlines()) - 1} rows).")
    if template.is_file():
        st.download_button("⬇ Template for this project", template.read_bytes(), file_name="antibiotic_consumption.tsv")
    uploaded = st.file_uploader("Upload consumption table (.tsv)", type=["tsv", "txt"], key="consumption_upload")
    if uploaded is not None:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(uploaded.getvalue())
        st.success(f"Saved to {target} -- used on the next run of this phase.")


def render_phase_page(phase_number: int, project_name: str, project_root: Path) -> None:
    st.markdown(
        f"<div style='font-size:3.4rem; line-height:1.2;'>{PHASE_ICONS[phase_number]}</div>",
        unsafe_allow_html=True,
    )
    st.header(PHASE_LABELS[phase_number])

    if phase_number == 19:
        st.info(
            "Optional in-silico Macrel screen. It predicts peptide candidates and hemolysis; "
            "it does not confirm antimicrobial activity. Requires the `macrel_env` conda environment."
        )

    info = phase_progress(project_root)[phase_number]
    _autorefresh_while_live(info["live"], key=f"phase_{phase_number}_autorefresh")
    status = info["status"]
    status_text = f"Status: {PHASE_STATUS_ICON[status]} **{status.capitalize()}**"
    if info["current"] is not None:
        status_text += f"  ({info['current']}/{info['total']})"
    st.write(status_text)

    running_pid = find_running_pipeline_pid()
    saved_reference = _load_saved_reference(project_root)
    needs_reference = phase_number == 8  # Variant Calling
    prereq_number = PHASE_HARD_PREREQUISITES.get(phase_number)
    prereq_met = prereq_number is None or phase_statuses(project_root).get(prereq_number) == "done"

    if info["live"]:
        st.info("This phase is currently running live. See Working for progress.")
        if phase_number == 9:
            _render_phylogeny_live(project_root)
        else:
            _render_live_run(project_root, phase_number)
    elif running_pid is not None:
        st.warning(f"Another phase is currently running (PID {running_pid}). Please wait.")
    elif needs_reference and not saved_reference:
        st.warning("Set a reference genome in Settings first -- required for this phase.")
    elif not prereq_met:
        st.warning(
            f"⚠ Requires {PHASE_LABELS[prereq_number]} to complete first -- running now would "
            f"produce an empty or skipped result, not a real error, but not useful output either."
        )
        if st.button(f"▶ Run anyway (not recommended)", key=f"force_run_{phase_number}"):
            _report_launch(_run_phase(project_name, phase_number, saved_reference))
            st.rerun()
    else:
        if status == "running":
            st.warning(f"This stage was interrupted at {info['current']}/{info['total']}. Resuming continues from there.")
            button_label = "▶ Resume"
        elif status == "done":
            st.success("This phase has already completed.")
            button_label = "▶ Run again"
        else:
            button_label = f"▶ Run {PHASE_LABELS[phase_number]}"
        if st.button(button_label):
            _report_launch(_run_phase(project_name, phase_number, saved_reference))
            st.rerun()

    if phase_number == 14:
        _render_consumption_input(project_root)

    st.divider()
    _render_results(project_root / "output", PHASE_OUTPUT_DIRS[phase_number])


def render_working(project_root: Path) -> None:
    st.header("⏳ Working")
    _autorefresh_while_live(find_running_pipeline_pid() is not None, key="working_autorefresh")

    if st.button("🔄 Refresh"):
        st.rerun()

    statuses = phase_statuses(project_root)
    workspace.progress(statuses, find_running_pipeline_pid())
    phase_items = list(PHASE_LABELS.items())
    for row_start in range(0, len(phase_items), _ICONS_PER_ROW):
        row_items = phase_items[row_start:row_start + _ICONS_PER_ROW]
        status_cols = st.columns(_ICONS_PER_ROW)
        for col, (phase_number, label) in zip(status_cols, row_items):
            with col:
                st.markdown(f"{PHASE_ICONS[phase_number]}\n\n{PHASE_STATUS_ICON[statuses[phase_number]]}")
                st.caption(PHASE_SHORT_LABELS[phase_number])

    st.divider()

    log_path = project_root / "output" / "logs" / "pipeline.log"
    if not log_path.is_file():
        st.info("No log file yet -- nothing has started.")
        return

    lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
    progress = _latest_progress(lines)

    phases = phase_progress(project_root)
    live = next((n for n, info in phases.items() if info["live"]), None)
    if live == 9:
        _render_phylogeny_live(project_root)
    elif live is not None and phases[live]["current"] is None:
        # Single-job phase (e.g. Panaroo): the log's last X/Y line belongs to
        # an earlier, finished phase -- don't present it as the current one.
        st.subheader(f"Current stage: {PHASE_LABELS[live]}")
        _render_live_run(project_root, live, show_log=False)
    elif progress:
        stage, current, total = progress
        st.subheader(f"Current stage: {stage}")
        st.progress(current / total, text=f"{current} of {total}  ({current / total * 100:.1f}%)")
    else:
        st.info("No stage with countable progress seen yet.")

    st.subheader("Last 30 log lines")
    st.code("\n".join(lines[-30:]) or "(empty)", language=None)


def render_settings(project_root: Path, full_ids: tuple[str, ...], complete_ids: tuple[str, ...]) -> None:
    st.header("⚙️ Settings")

    st.subheader("Input data (computed from disk)")
    col1, col2 = st.columns(2)
    col1.metric("Unique genomes (after GCA/GCF dedup)", len(full_ids))
    col2.metric("Complete Genome subset (phylogeny/pangenomics)", len(complete_ids))

    st.divider()
    saved_reference = _load_saved_reference(project_root)

    st.subheader("Reference genome (required for Variant Calling)")
    suggestions = _suggest_reference_candidates(project_root, complete_ids)
    default_index = suggestions.index(saved_reference) if saved_reference in suggestions else 0
    chosen = st.selectbox("Suggestions (NCBI-designated reference preferred)", suggestions, index=default_index)

    if st.button("💾 Save as this project's reference"):
        _reference_file(project_root).write_text(chosen, encoding="utf-8")
        st.success(f"Saved: {chosen}")
        st.rerun()

    if saved_reference:
        st.caption(f"Currently saved reference: {saved_reference}")
    else:
        st.caption("No reference saved yet -- required for Variant Calling.")

    st.divider()
    st.subheader("Annotation tool")
    current_mode = load_annotation_mode(project_root)
    mode_keys = list(ANNOTATION_MODES)
    chosen_mode = st.radio(
        "Used for genomes not yet annotated (already-annotated genomes are kept, not redone)",
        mode_keys,
        index=mode_keys.index(current_mode.key),
        format_func=lambda key: ANNOTATION_MODES[key].label,
        horizontal=True,
    )
    if chosen_mode != current_mode.key and st.button("💾 Save annotation tool"):
        save_annotation_mode(project_root, chosen_mode)
        st.success(f"Saved: {ANNOTATION_MODES[chosen_mode].label} -- takes effect on the next run.")
        st.rerun()
    mode_db = ANNOTATION_MODES[chosen_mode].database
    if mode_db is not None and not mode_db.is_dir():
        st.warning(f"Database not found at {mode_db} -- annotation will fail until it is installed.")


def render_report(project_name: str, project_root: Path, full_ids: tuple[str, ...]) -> None:
    """Consolidated project report: how many real genomes came from
    where, how many were real GCA/GCF duplicates, and a per-phase
    breakdown of what real output exists and where. All numbers are
    read directly from real files already on disk (the same ones
    Settings/the phase pages use) -- nothing here is estimated."""
    st.header("📄 Report")

    report_dir = project_root / "output" / "report"
    report_txt = report_dir / f"{project_root.name}_report.txt"
    report_docx = report_dir / f"{project_root.name}_report.docx"

    narrative_col, button_col = st.columns([4, 1])
    with narrative_col:
        st.subheader("Narrative report (bilingual Word doc)")
    with button_col:
        regen_label = "🔄 Regenerate" if report_txt.is_file() else "▶ Generate"
        if st.button(regen_label):
            with st.spinner("Rebuilding the report from real files on disk..."):
                data = collect_report_data(project_root)
                write_narrative_report(data, report_txt)
                write_docx_report(data, report_docx)
            st.rerun()

    if report_txt.is_file():
        st.caption(
            "Auto-rebuilt after every phase finishes, so this always reflects everything done so "
            "far -- the same file grows, nothing is lost. Hit Regenerate to refresh it manually."
        )
        st.code(report_txt.read_text(encoding="utf-8"), language=None)
        if report_docx.is_file():
            st.download_button(
                "⬇️ Download bilingual Word report (English + فارسی)",
                report_docx.read_bytes(),
                file_name=report_docx.name,
            )
    else:
        st.info("No report generated yet -- click 'Generate' above.")

    st.divider()
    st.subheader("Project")
    st.markdown(f'<div class="gp-status-box">{project_name}</div>', unsafe_allow_html=True)

    genome_dir = project_root / "input" / "genomes"
    discovered = GenomeInputManager(genome_dir).discover()
    duplicate_count = len(discovered) - len(full_ids)

    st.subheader("Genome acquisition")
    per_source = summarize_by_source(load_manifest(genome_dir))
    if per_source:
        st.table(pd.DataFrame(sorted(per_source.items()), columns=["Database", "Downloaded"]))
    else:
        st.caption(
            "No structured per-database download record for this project -- either its genomes "
            "were added via a local folder, or they were downloaded before this tracking existed."
        )

    col1, col2, col3 = st.columns(3)
    col1.metric("Total genome files discovered", len(discovered))
    col2.metric("Real GCA/GCF duplicates removed", duplicate_count)
    col3.metric("Remaining unique genomes", len(full_ids))

    st.subheader("Real collection date / geographic origin coverage")
    biosample_raw = load_biosample_metadata_as_epi_raw(genome_dir, discovered)
    with_date = sum(1 for fields in biosample_raw.values() if fields["collection_date"])
    with_geo = sum(1 for fields in biosample_raw.values() if fields["geo_location"])
    geo_col, date_col = st.columns(2)
    geo_col.metric("Genomes with a real geographic location", with_geo)
    date_col.metric("Genomes with a real collection date", with_date)
    if not biosample_raw:
        st.caption(
            "No BioSample metadata captured yet -- only genomes downloaded via NCBI/GTDB after "
            "this feature was added carry it automatically; real public records also frequently "
            "lack these fields entirely."
        )

    st.divider()
    st.subheader("Per-phase detail")
    statuses = phase_statuses(project_root)
    output_root = project_root / "output"
    for phase_number, label in PHASE_SHORT_LABELS.items():
        status = statuses[phase_number]
        header = f"{PHASE_ICONS[phase_number]} {label} — {PHASE_STATUS_ICON[status]} {status.capitalize()}"
        with st.expander(header):
            tsv_files: list[Path] = []
            for output_dir in PHASE_OUTPUT_DIRS[phase_number]:
                folder = output_root / output_dir
                if folder.is_dir():
                    tsv_files.extend(sorted(folder.rglob("*.tsv")))
            if not tsv_files:
                st.caption("No output files yet.")
                continue
            for tsv_file in tsv_files:
                try:
                    row_count = sum(1 for _ in tsv_file.open(encoding="utf-8", errors="replace")) - 1
                except OSError:
                    row_count = None
                count_text = f" — {row_count} row(s)" if row_count is not None and row_count >= 0 else ""
                st.markdown(f"- `{tsv_file.relative_to(project_root)}`{count_text}")


def _parse_labels_upload(uploaded_file) -> dict[str, str]:
    """uploaded_file is a Streamlit UploadedFile (file-like, bytes) --
    same genome_id/label TSV contract as run_phenotype_prediction.py's
    load_labels(), just reading from memory instead of a path."""
    text = uploaded_file.getvalue().decode("utf-8")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    if reader.fieldnames is None or "genome_id" not in reader.fieldnames or "label" not in reader.fieldnames:
        raise ValueError('Labels file must have a header line: "genome_id<TAB>label"')
    labels: dict[str, str] = {}
    for row in reader:
        genome_id = (row.get("genome_id") or "").strip()
        label = (row.get("label") or "").strip()
        if genome_id and label:
            labels[genome_id] = label
    return labels


def _ml_prediction_dir(project_root: Path) -> Path:
    return project_root / "output" / "ml_prediction"


def _render_ml_result(target_dir: Path) -> None:
    summary_file = target_dir / "summary.txt"
    if summary_file.is_file():
        st.text(summary_file.read_text(encoding="utf-8"))

    predictions_file = target_dir / "predictions.tsv"
    if predictions_file.is_file():
        st.markdown("**Per-genome cross-validated predictions**")
        st.dataframe(pd.read_csv(predictions_file, sep="\t"), use_container_width=True)

    importances_file = target_dir / "feature_importances.tsv"
    if importances_file.is_file():
        st.markdown("**Feature importances**")
        st.dataframe(pd.read_csv(importances_file, sep="\t"), use_container_width=True)


def render_ml_prediction(project_name: str, project_root: Path) -> None:
    """Genotype -> phenotype prediction (modules.ml_prediction), built on
    Phase 17's real integrated data. Real phenotype labels ALWAYS come
    from a file the user uploads here -- whatever "target" name is
    picked (AMR resistance, virulence potential, or anything else) is
    just a label for organizing results; this page cannot invent or
    guess real labels for you, same contract as run_phenotype_prediction.py."""
    st.header("🧠 ML Prediction")
    st.caption(
        "Beyond the audited roadmap. Trains a genotype→phenotype classifier on this project's "
        "real Phase 17 integrated data -- but only once you supply real phenotype labels below "
        "(drug susceptibility, virulence potential, outbreak risk, or anything else you have real "
        "records for). Nothing here fetches or invents labels."
    )

    integration_tsv = project_root / "output" / "integration" / "integrated_genome_data.tsv"
    rows = load_integrated_rows(integration_tsv)
    if not rows:
        st.warning("No real Integration output yet -- run the Integration phase first.")
        return
    st.caption(f"{len(rows)} real genome(s) available from {integration_tsv.relative_to(project_root)}")
    feature_matrix = build_feature_matrix(rows)

    ml_dir = _ml_prediction_dir(project_root)
    existing_targets = sorted(p.name for p in ml_dir.iterdir() if p.is_dir()) if ml_dir.is_dir() else []
    if existing_targets:
        st.subheader("Previous predictions")
        for target_slug in existing_targets:
            with st.expander(target_slug):
                _render_ml_result(ml_dir / target_slug)

    st.divider()
    st.subheader("Run a new prediction")
    target_name = st.text_input(
        "Prediction target", placeholder='e.g. "AMR resistance", "Virulence potential", or anything else'
    )
    model_type = st.selectbox("Model", sorted(MODEL_BUILDERS))
    labels_upload = st.file_uploader(
        "Real labels (TSV, two columns: genome_id, label)", type=["tsv", "txt"]
    )

    if st.button("▶ Run", disabled=not (target_name and labels_upload)):
        try:
            labels = _parse_labels_upload(labels_upload)
            if not labels:
                raise ValueError("No real (genome_id, label) rows parsed from that file.")
            result = train_and_evaluate(feature_matrix, labels, model_type=model_type)
        except ValueError as exc:
            st.error(str(exc))
        else:
            target_dir = ml_dir / slugify_project_name(target_name)
            write_predictions(result, target_dir / "predictions.tsv")
            write_feature_importances(result, target_dir / "feature_importances.tsv")
            write_summary(result, target_dir / "summary.txt", target=target_name)
            st.success(
                f"Done -- {len(result.genome_ids)} genome(s), "
                f"balanced accuracy {result.balanced_accuracy:.3f} ({result.cv_strategy})"
            )
            st.rerun()


def render_help() -> None:
    st.header("📖 Help")
    readme_path = ROOT / start.tr("README.md","README.fa.md")
    if readme_path.is_file():
        st.markdown(readme_path.read_text(encoding="utf-8"))
    else:
        st.warning("README.md not found.")


def _inject_page_css() -> None:
    st.markdown(
        """
        <style>
        .stApp {
            background: radial-gradient(ellipse at top right, #159b9112, transparent 55%), var(--background-color);
        }
        .gp-icon-link {
            display: flex;
            flex-direction: column;
            align-items: center;
            justify-content: center;
            text-decoration: none;
            text-align: center;
            border: 1px solid rgba(59, 130, 246, 0.4);
            border-radius: 10px;
            padding: 8px 4px;
            background: rgba(255, 255, 255, 0.03);
            transition: background 0.15s ease;
            height: 7.6rem;
            box-sizing: border-box;
        }
        .gp-icon-link:hover {
            background: rgba(59, 130, 246, 0.18);
            border-color: #3B82F6;
        }
        .gp-icon-glyph {
            font-size: 2.1rem;
            line-height: 1.2;
        }
        .gp-icon-label {
            font-size: 0.85rem;
            color: var(--text-color);
        }
        .gp-icon-warning {
            font-size: 0.68rem;
            color: #F59E0B;
        }
        .gp-app-description {
            font-size: 1.05rem;
            color: var(--text-color);
            line-height: 1.5;
            margin-bottom: 0.5rem;
        }
        .gp-status-box {
            background: rgba(59, 130, 246, 0.12);
            border-left: 4px solid #3B82F6;
            border-radius: 6px;
            padding: 0.9rem 1rem;
            color: var(--text-color);
            font-size: 0.95rem;
            display: flex;
            align-items: center;
            min-height: 3.4rem;
            box-sizing: border-box;
        }
        .gp-status-box-link {
            background: rgba(59, 130, 246, 0.12);
            border-left: 4px solid #3B82F6;
            border-radius: 6px;
            padding: 0.9rem 1rem;
            color: var(--text-color);
            font-size: 0.95rem;
            font-weight: 600;
            display: flex;
            align-items: center;
            min-height: 3.4rem;
            box-sizing: border-box;
            text-decoration: none;
            transition: background 0.15s ease;
        }
        .gp-status-box-link:hover {
            background: rgba(59, 130, 246, 0.22);
        }
        .gp-icon-link:focus-visible { outline: 3px solid #209d96; }
        .gp-icon-link { min-height: 108px; border-radius: 16px; border-color: #209d9655; }
        .gp-icon-link:hover { background: #209d9618; border-color: #209d96; }
        [data-testid="stSidebar"] button { border-radius: 10px; }
        </style>
        """,
        unsafe_allow_html=True,
    )


def _resolve_view() -> str:
    """The URL's own ?view=... query param is the source of truth on
    each page load (so a link opened in a new tab/window shows the
    right page immediately, not the home page) -- falls back to
    session_state for in-session navigation, then "home"."""
    query_view = st.query_params.get("view")
    if query_view:
        st.session_state["view"] = query_view
        return query_view
    return st.session_state.get("view", "home")


@st.cache_data(ttl=300, show_spinner="Scanning projects...")
def _cached_candidates():
    return _discover_project_candidates()


def main() -> None:
    st.set_page_config(page_title="Genomepipe", page_icon="🧬", layout="wide")
    _inject_page_css()

    if REQUIRE_LOGIN and not _login_gate():
        st.stop()

    start.language()
    workspace.navigation()
    candidates = [c for c in _cached_candidates() if c[2] > 0]
    view = _resolve_view()

    # Get Genomes creates/points a project at real data itself -- it does
    # not need an existing project selected first, so it must stay
    # reachable even before any project has real genomes yet.
    if view in ("open_project","import_project"):
        if "linked" in st.session_state:
            st.success(start.tr("Project linked: ", "پروژه متصل شد: ") + st.session_state.pop("linked"))
        start.choose(view, candidates, PROJECTS_ROOT, _cached_candidates.clear)
        return
    if view == "portfolio":
        workspace.portfolio(candidates)
        return
    if view == "storage":
        workspace.storage()
        return
    if view == "table_audit":
        from table_audit.panel import render
        _top_bar()
        render()
        return

    if view == "get_genomes":
        default_name = ""
        render_get_genomes(default_name)
        return

    if view == "help":
        render_help()
        return
    if not candidates:
        start.welcome(True, PHASE_ICONS, PHASE_SHORT_LABELS)
        return
    if view == "home":
        start.welcome(False, PHASE_ICONS, PHASE_SHORT_LABELS)

    _top_bar()
    st.markdown(f'<div class="gp-app-description">{APP_DESCRIPTION}</div>', unsafe_allow_html=True)
    project_name = _render_project_and_status_row(candidates)
    st.divider()
    project_root = next(c[1] for c in candidates if c[0] == project_name)

    full_ids, complete_ids = compute_or_load_genome_selection(project_root)

    if view == "home":
        render_home(project_name, project_root)
    elif view.startswith("phase_"):
        render_phase_page(int(view.split("_", 1)[1]), project_name, project_root)
    elif view == "working":
        render_working(project_root)
    elif view == "settings":
        render_settings(project_root, full_ids, complete_ids)
    elif view == "qc_validation":
        render_qc_validation(project_name, project_root)
    elif view == "report":
        render_report(project_name, project_root, full_ids)
    elif view == "ml_prediction":
        render_ml_prediction(project_name, project_root)
    elif view == "help":
        render_help()
    else:
        render_home(project_name, project_root)


if __name__ == "__main__":
    main()
