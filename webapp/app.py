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

    .venv/bin/streamlit run webapp/app.py

Then open the URL it prints (usually http://localhost:8501).
"""

from __future__ import annotations

import re
import secrets
import subprocess
import sys
from pathlib import Path

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from run_full_pipeline_phased import (  # noqa: E402
    PHASE_LABELS,
    _discover_project_candidates,
    _suggest_reference_candidates,
    compute_or_load_genome_selection,
    find_running_pipeline_pid,
)

PASSWORD_FILE = Path(__file__).resolve().parent / "password.txt"
PIPELINE_SCRIPT = ROOT / "run_full_pipeline_phased.py"

# Off by default per explicit request (single-user, local-only tool --
# the password prompt was pure friction with no one else to keep out).
# Set to True to bring the login page back; _login_gate() itself is
# untouched below, so re-enabling is exactly this one flag.
REQUIRE_LOGIN = False

APP_DESCRIPTION = (
    "Genomepipe is a modular, organism-agnostic pipeline for bacterial genomic analysis. "
    "It covers quality control, functional annotation, AMR and virulence screening, "
    "toxin-antitoxin and defense systems, mobile elements, variant calling, phylogenomics, "
    "pangenomics, in silico PFGE, and an integrated cross-layer report. "
    "Every analysis is driven by caller-supplied configuration, never hardcoded to one organism."
)

# A real log line this pipeline's own runner.py writes for every
# per-genome loop, across every stage (Annotation, AMR, Virulence,
# Toxin-Antitoxin, Defense, Mobile elements, Typing, Variant calling,
# PFGE) -- "<timestamp> | INFO | <Stage name> <done>/<total>: ...". One
# generic pattern covers all of them; no per-stage special-casing.
PROGRESS_LINE = re.compile(r"^\S+ [\d:,]+ \| INFO \| (.+?) (\d+)/(\d+):")

# Which of the 7 phases each real per-genome log stage belongs to --
# phases 4/5/7 (phylogeny, pangenomics, integration) are single-shot,
# not per-genome loops, so they never appear here (handled separately).
STAGE_TO_PHASE = {
    "Annotation": 1,
    "AMR": 2,
    "Virulence": 2,
    "Toxin-Antitoxin": 2,
    "Defense systems": 2,
    "Mobile elements": 2,
    "Typing": 2,
    "Variant calling": 3,
    "PFGE": 6,
}

# One real output file per phase whose existence means that phase's
# run_existing_project call actually completed -- checked directly on
# disk, not inferred from log text.
PHASE_OUTPUT_MARKERS = {
    1: "annotation/annotation_summary.tsv",
    2: "amr/amr_report.tsv",
    3: "variants/variant_summary.tsv",
    4: "phylogeny/lineage_assignments.tsv",
    5: "pangenomics/pangenome_stats.tsv",
    6: "pfge/pfge_fragments.tsv",
    7: "integration/integrated_genome_data.tsv",
}

# Every real output subfolder a phase can write to (phase 2 bundles
# several stages), used to scope the Results section on each phase page.
PHASE_OUTPUT_DIRS = {
    1: ("annotation",),
    2: ("amr", "virulence", "toxin_antitoxin", "defense", "mobile_elements", "typing", "plasmid_hgt"),
    3: ("variants",),
    4: ("phylogeny",),
    5: ("pangenomics",),
    6: ("pfge",),
    7: ("integration",),
}

# Short display names for the home page's icon grid -- PHASE_LABELS
# (imported from run_full_pipeline_phased) are full descriptions meant
# for a phase's own detail page header, too long for a narrow icon tile.
PHASE_SHORT_LABELS = {
    1: "Annotation",
    2: "AMR & Screening",
    3: "Variant Calling",
    4: "Phylogenomics",
    5: "Pangenomics",
    6: "PFGE",
    7: "Integration",
}

# One icon per phase, picked to match what the phase actually does.
PHASE_ICONS = {
    1: "🧬",  # Annotation -- the genome itself
    2: "🛡️",  # AMR / virulence / defense systems -- resistance & defense
    3: "🧪",  # Variant calling -- experimental/lab comparison
    4: "🌳",  # Phylogenomics -- a tree, literally
    5: "🧩",  # Pangenomics -- gene-family composition, pieces fitting together
    6: "⚡",  # PFGE -- Pulsed-Field Gel Electrophoresis, literally electric pulses
    7: "🔗",  # Integration -- linking every layer together
}

PHASE_STATUS_ICON = {"done": "✅", "running": "🟡", "pending": "⬜"}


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


def phase_statuses(project_root: Path) -> dict[int, str]:
    """One of "done" / "running" / "pending" per phase (1-7), determined
    from real state on disk -- an output marker file's existence for
    "done", and (only when a genomepipe process is actually alive) the
    log's own current-stage line for "running". Never guesses "running"
    for a phase from timing alone."""
    output_root = project_root / "output"
    log_path = output_root / "logs" / "pipeline.log"

    current_phase = None
    if find_running_pipeline_pid() is not None and log_path.is_file():
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
        progress = _latest_progress(lines)
        if progress:
            current_phase = STAGE_TO_PHASE.get(progress[0])

    statuses: dict[int, str] = {}
    for phase_number, marker in PHASE_OUTPUT_MARKERS.items():
        if (output_root / marker).is_file():
            statuses[phase_number] = "done"
        elif phase_number == current_phase:
            statuses[phase_number] = "running"
        else:
            statuses[phase_number] = "pending"
    return statuses


def _reference_file(project_root: Path) -> Path:
    return project_root / "selected_reference_genome_id.txt"


def _load_saved_reference(project_root: Path) -> str | None:
    path = _reference_file(project_root)
    return path.read_text(encoding="utf-8").strip() if path.is_file() else None


def _run_phase(project_name: str, phase_number: int, reference_genome_id: str | None) -> None:
    command = [
        sys.executable, str(PIPELINE_SCRIPT),
        "--project", project_name,
        "--phase", str(phase_number),
    ]
    if reference_genome_id:
        command.extend(["--reference", reference_genome_id])
    subprocess.Popen(
        command,
        cwd=str(ROOT),
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    )


def _icon_link(icon: str, label: str, view: str) -> None:
    """A real <a href="?view=..."> styled to look like the old icon
    button -- unlike st.button() (a JS-triggered <button>, not a real
    link), this gives the browser's own right-click menu (Open link in
    new tab/window, copy link, etc.), and the URL is directly
    bookmarkable/shareable. Navigation is read back in main() via
    st.query_params."""
    st.markdown(
        f"""<a href="?view={view}" target="_self" class="gp-icon-link">
                <div class="gp-icon-glyph">{icon}</div>
                <div class="gp-icon-label">{label}</div>
            </a>""",
        unsafe_allow_html=True,
    )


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
        df = pd.read_csv(chosen_path, sep="\t")
    except Exception as exc:  # noqa: BLE001 -- surfaced directly to the user, not swallowed
        st.error(f"Error reading file: {exc}")
        return

    st.dataframe(df, use_container_width=True)
    st.download_button(
        "⬇️ Download CSV",
        df.to_csv(index=False).encode("utf-8"),
        file_name=Path(chosen_label).name.replace(".tsv", ".csv"),
    )


def render_home() -> None:
    _top_bar()
    st.caption(APP_DESCRIPTION)
    st.write("")

    cols = st.columns(7)
    for index, (phase_number, label) in enumerate(PHASE_SHORT_LABELS.items()):
        with cols[index]:
            _icon_link(PHASE_ICONS[phase_number], label, f"phase_{phase_number}")

    st.divider()
    util_cols = st.columns(7)
    with util_cols[0]:
        _icon_link("⏳", "Working", "working")
    with util_cols[1]:
        _icon_link("⚙️", "Settings", "settings")
    with util_cols[2]:
        _icon_link("📖", "Help", "help")


def render_phase_page(phase_number: int, project_name: str, project_root: Path) -> None:
    _top_bar()
    st.markdown(
        f"<div style='font-size:3.4rem; line-height:1.2;'>{PHASE_ICONS[phase_number]}</div>",
        unsafe_allow_html=True,
    )
    st.header(PHASE_LABELS[phase_number])

    statuses = phase_statuses(project_root)
    status = statuses[phase_number]
    st.write(f"Status: {PHASE_STATUS_ICON[status]} **{status.capitalize()}**")

    running_pid = find_running_pipeline_pid()
    saved_reference = _load_saved_reference(project_root)
    needs_reference = phase_number == 3

    if running_pid is not None and status != "running":
        st.warning(f"Another phase is currently running (PID {running_pid}). Please wait.")
    elif needs_reference and not saved_reference:
        st.warning("Set a reference genome in Settings first -- required for this phase.")
    elif status == "running":
        st.info("This phase is currently running. See Working for live progress.")
    else:
        button_label = "▶ Run again" if status == "done" else f"▶ Run {PHASE_LABELS[phase_number]}"
        if status == "done":
            st.success("This phase has already completed.")
        if st.button(button_label):
            _run_phase(project_name, phase_number, saved_reference)
            st.success("Started -- see Working for live progress.")
            st.rerun()

    st.divider()
    _render_results(project_root / "output", PHASE_OUTPUT_DIRS[phase_number])


def render_working(project_root: Path) -> None:
    _top_bar()
    st.header("⏳ Working")

    if st.button("🔄 Refresh"):
        st.rerun()

    statuses = phase_statuses(project_root)
    status_cols = st.columns(7)
    for index, (phase_number, label) in enumerate(PHASE_LABELS.items()):
        with status_cols[index]:
            st.markdown(f"{PHASE_ICONS[phase_number]}\n\n{PHASE_STATUS_ICON[statuses[phase_number]]}")
            st.caption(label.split(":")[0])

    st.divider()

    log_path = project_root / "output" / "logs" / "pipeline.log"
    if not log_path.is_file():
        st.info("No log file yet -- nothing has started.")
        return

    lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
    progress = _latest_progress(lines)

    if progress:
        stage, current, total = progress
        st.subheader(f"Current stage: {stage}")
        st.progress(current / total, text=f"{current} of {total}  ({current / total * 100:.1f}%)")
    else:
        st.info("No stage with countable progress seen yet.")

    st.subheader("Last 30 log lines")
    st.code("\n".join(lines[-30:]) or "(empty)", language=None)


def render_settings(project_root: Path, full_ids: tuple[str, ...], complete_ids: tuple[str, ...]) -> None:
    _top_bar()
    st.header("⚙️ Settings")

    st.subheader("Input data (computed from disk)")
    col1, col2 = st.columns(2)
    col1.metric("Unique genomes (after GCA/GCF dedup)", len(full_ids))
    col2.metric("Complete Genome subset (phylogeny/pangenomics)", len(complete_ids))

    st.divider()
    saved_reference = _load_saved_reference(project_root)

    st.subheader("Reference genome (required for Phase 3: Variant Calling)")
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
        st.caption("No reference saved yet -- required for Phase 3.")


def render_help() -> None:
    _top_bar()
    st.header("📖 Help")
    readme_path = ROOT / "README.md"
    if readme_path.is_file():
        st.markdown(readme_path.read_text(encoding="utf-8"))
    else:
        st.warning("README.md not found.")


def _inject_page_css() -> None:
    # config.toml sets a flat backgroundColor (Streamlit's theme system
    # has no gradient option) -- this layers a multi-shade blue gradient
    # on top of it. Also styles .gp-icon-link (see _icon_link) so a real
    # <a href> looks like the old icon button, big glyph over a smaller
    # label -- real links, not JS-only buttons, so the browser's own
    # right-click menu (open in new tab/window, copy link, ...) works.
    st.markdown(
        """
        <style>
        .stApp {
            background: linear-gradient(160deg, #060B18 0%, #0B1B33 35%, #123258 70%, #163C66 100%);
        }
        .gp-icon-link {
            display: block;
            text-decoration: none;
            text-align: center;
            border: 1px solid rgba(59, 130, 246, 0.4);
            border-radius: 10px;
            padding: 14px 6px;
            background: rgba(255, 255, 255, 0.03);
            transition: background 0.15s ease;
        }
        .gp-icon-link:hover {
            background: rgba(59, 130, 246, 0.18);
            border-color: #3B82F6;
        }
        .gp-icon-glyph {
            font-size: 3.4rem;
            line-height: 1.2;
        }
        .gp-icon-label {
            font-size: 0.95rem;
            color: #FAFAFA;
            margin-top: 6px;
        }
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


def main() -> None:
    st.set_page_config(page_title="Genomepipe", page_icon="🧬", layout="wide")
    _inject_page_css()

    if REQUIRE_LOGIN and not _login_gate():
        st.stop()

    candidates = [c for c in _discover_project_candidates() if c[2] > 0]
    if not candidates:
        st.error(f"No real project found under {ROOT / 'projects'}.")
        st.stop()

    if len(candidates) == 1:
        project_name = candidates[0][0]
    else:
        project_name = st.selectbox("Project", [c[0] for c in candidates])
    project_root = next(c[1] for c in candidates if c[0] == project_name)

    full_ids, complete_ids = compute_or_load_genome_selection(project_root)

    view = _resolve_view()
    if view == "home":
        render_home()
    elif view.startswith("phase_"):
        render_phase_page(int(view.split("_", 1)[1]), project_name, project_root)
    elif view == "working":
        render_working(project_root)
    elif view == "settings":
        render_settings(project_root, full_ids, complete_ids)
    elif view == "help":
        render_help()
    else:
        render_home()


if __name__ == "__main__":
    main()
