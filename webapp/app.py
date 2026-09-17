"""Genomepipe local web dashboard (Stage 1 of 3 -- see webapp/README.md).

A single-user, local-only Streamlit app: a persistent sidebar showing all
7 phases' real status (done / running / pending, from real output files
on disk plus the live log), a tab to pick and launch any phase, a data/
reference-genome settings panel, and a browser for the real TSV outputs
each phase has already written.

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
# disk, not inferred from log text (which phase's own subprocess may not
# have flushed yet, or may be silent for single-shot phases).
PHASE_OUTPUT_MARKERS = {
    1: "annotation/annotation_summary.tsv",
    2: "amr/amr_report.tsv",
    3: "variants/variant_summary.tsv",
    4: "phylogeny/lineage_assignments.tsv",
    5: "pangenomics/pangenome_stats.tsv",
    6: "pfge/pfge_fragments.tsv",
    7: "integration/integrated_genome_data.tsv",
}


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


PHASE_STATUS_ICON = {"done": "✅", "running": "🟡", "pending": "⬜"}


def _render_phase_stepper(project_root: Path) -> None:
    statuses = phase_statuses(project_root)
    for phase_number, label in PHASE_LABELS.items():
        icon = PHASE_STATUS_ICON[statuses[phase_number]]
        st.sidebar.markdown(f"{icon} {label}")


def _get_or_create_password() -> str:
    if not PASSWORD_FILE.is_file():
        PASSWORD_FILE.write_text(secrets.token_hex(4), encoding="utf-8")
    return PASSWORD_FILE.read_text(encoding="utf-8").strip()


def _login_gate() -> bool:
    if st.session_state.get("authenticated"):
        return True

    st.title("🧬 Genomepipe")
    password = _get_or_create_password()
    entered = st.text_input("رمز عبور", type="password")
    if st.button("ورود"):
        if entered == password:
            st.session_state["authenticated"] = True
            st.rerun()
        else:
            st.error("رمز اشتباه است.")
    st.caption(f"رمز فعلی در فایل زیر ذخیره شده و قابل‌تغییره:\n{PASSWORD_FILE}")
    return False


def _latest_progress(log_lines: list[str]) -> tuple[str, int, int] | None:
    for line in reversed(log_lines):
        match = PROGRESS_LINE.match(line)
        if match:
            return match.group(1), int(match.group(2)), int(match.group(3))
    return None


def _render_status_tab(project_root: Path) -> None:
    log_path = project_root / "output" / "logs" / "pipeline.log"

    if st.button("🔄 تازه‌سازی"):
        st.rerun()

    if not log_path.is_file():
        st.warning("هنوز فایل لاگی برای این پروژه ساخته نشده -- اجرا هنوز شروع نشده.")
        return

    lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
    progress = _latest_progress(lines)

    if progress:
        stage, current, total = progress
        st.subheader(f"مرحلهٔ فعلی: {stage}")
        st.progress(current / total, text=f"{current} از {total}  ({current / total * 100:.1f}٪)")
    else:
        st.info("هنوز مرحله‌ای با پیشرفت قابل‌شمارش دیده نشده.")

    st.subheader("۳۰ خط آخر لاگ")
    st.code("\n".join(lines[-30:]) or "(خالی)", language=None)


def _reference_file(project_root: Path) -> Path:
    return project_root / "selected_reference_genome_id.txt"


def _load_saved_reference(project_root: Path) -> str | None:
    path = _reference_file(project_root)
    return path.read_text(encoding="utf-8").strip() if path.is_file() else None


def _render_data_tab(project_root: Path, full_ids: tuple[str, ...], complete_ids: tuple[str, ...]) -> None:
    st.subheader("داده‌های ورودی (فقط نمایش -- محاسبه‌شده از دیسک)")
    col1, col2 = st.columns(2)
    col1.metric("ژنوم‌های واقعی و یکتا (پس از حذف تکراری GCA/GCF)", len(full_ids))
    col2.metric("زیرمجموعهٔ Complete Genome (برای phylogeny/pangenomics)", len(complete_ids))

    st.divider()
    st.subheader("انتخاب reference genome (برای فاز ۳: variant calling)")
    suggestions = _suggest_reference_candidates(project_root, complete_ids)
    saved = _load_saved_reference(project_root)
    default_index = suggestions.index(saved) if saved in suggestions else 0
    chosen = st.selectbox("پیشنهادها (اولویت با reference رسمی NCBI)", suggestions, index=default_index)

    if st.button("💾 ذخیره به‌عنوان reference این پروژه"):
        _reference_file(project_root).write_text(chosen, encoding="utf-8")
        st.success(f"ذخیره شد: {chosen}")
        st.rerun()

    if saved:
        st.caption(f"reference فعلاً ذخیره‌شده: {saved}")
    else:
        st.caption("هنوز هیچ reference ذخیره نشده -- برای فاز ۳ لازمه.")


def _render_run_tab(project_name: str, project_root: Path) -> None:
    running_pid = find_running_pipeline_pid()

    if running_pid is not None:
        st.warning(
            f"یک اجرای دیگه از run_full_pipeline_phased.py همین الان در حال اجراست "
            f"(PID {running_pid}) -- تا وقتی تموم نشه، اجرای فاز جدید مسدوده تا "
            f"دو فاز هم‌زمان روی خروجی‌های هم ننویسن."
        )
        st.info("پیشرفتش رو توی تب «وضعیت زنده» ببینید.")
        return

    saved_reference = _load_saved_reference(project_root)
    statuses = phase_statuses(project_root)
    st.success("هیچ اجرای دیگه‌ای در حال حاضر فعال نیست -- می‌تونید هر فازی رو شروع کنید.")

    for phase_number, label in PHASE_LABELS.items():
        needs_reference = phase_number == 3
        already_done = statuses[phase_number] == "done"
        disabled = (needs_reference and not saved_reference) or already_done
        icon = PHASE_STATUS_ICON[statuses[phase_number]]
        button_label = f"{icon} ▶️ {label}"
        if already_done:
            button_label += "  (قبلاً تمام شده)"
        elif needs_reference and not saved_reference:
            button_label += "  (اول باید reference رو توی تب «داده» ذخیره کنید)"
        if st.button(button_label, key=f"run_phase_{phase_number}", disabled=disabled):
            command = [
                sys.executable, str(PIPELINE_SCRIPT),
                "--project", project_name,
                "--phase", str(phase_number),
            ]
            if saved_reference:
                command.extend(["--reference", saved_reference])
            subprocess.Popen(
                command,
                cwd=str(ROOT),
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                start_new_session=True,
            )
            st.success(f"{label} شروع شد -- برای دیدن پیشرفت به تب «وضعیت زنده» برید.")
            st.rerun()


def _render_results_tab(project_root: Path) -> None:
    output_root = project_root / "output"
    if not output_root.is_dir():
        st.info("هنوز پوشهٔ output ساخته نشده.")
        return

    tsv_files = sorted(output_root.rglob("*.tsv"))
    if not tsv_files:
        st.info("هنوز هیچ فایل نتیجهٔ TSV تولید نشده.")
        return

    labels = [str(f.relative_to(output_root)) for f in tsv_files]
    chosen_label = st.selectbox("فایل خروجی", labels)
    chosen_path = output_root / chosen_label

    try:
        df = pd.read_csv(chosen_path, sep="\t")
    except Exception as exc:  # noqa: BLE001 -- surfaced directly to the user, not swallowed
        st.error(f"خطا در خواندن فایل: {exc}")
        return

    st.dataframe(df, use_container_width=True)
    st.download_button(
        "⬇️ دانلود CSV",
        df.to_csv(index=False).encode("utf-8"),
        file_name=Path(chosen_label).name.replace(".tsv", ".csv"),
    )


def main() -> None:
    st.set_page_config(page_title="Genomepipe", page_icon="🧬", layout="wide")

    if REQUIRE_LOGIN and not _login_gate():
        st.stop()

    candidates = [c for c in _discover_project_candidates() if c[2] > 0]
    if not candidates:
        st.error(f"هیچ پروژهٔ واقعی‌ای زیر {ROOT / 'projects'} پیدا نشد.")
        st.stop()

    st.sidebar.title("🧬 Genomepipe")
    project_name = st.sidebar.selectbox("پروژه", [c[0] for c in candidates])
    project_root = next(c[1] for c in candidates if c[0] == project_name)
    genome_count = next(c[2] for c in candidates if c[0] == project_name)
    st.sidebar.caption(f"{genome_count} فایل ژنوم واقعی")

    if REQUIRE_LOGIN and st.sidebar.button("خروج"):
        st.session_state["authenticated"] = False
        st.rerun()

    st.sidebar.divider()
    st.sidebar.subheader("وضعیت فازها")
    _render_phase_stepper(project_root)
    if st.sidebar.button("🔄 تازه‌سازی وضعیت"):
        st.rerun()

    full_ids, complete_ids = compute_or_load_genome_selection(project_root)

    tab_status, tab_run, tab_data, tab_results = st.tabs(
        ["📊 وضعیت زنده", "▶️ اجرای فازها", "📥 داده و تنظیمات", "📁 نتایج"]
    )
    with tab_status:
        _render_status_tab(project_root)
    with tab_run:
        _render_run_tab(project_name, project_root)
    with tab_data:
        _render_data_tab(project_root, full_ids, complete_ids)
    with tab_results:
        _render_results_tab(project_root)


if __name__ == "__main__":
    main()
