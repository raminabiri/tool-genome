"""Genomepipe local web dashboard (Stage 1 of 3 -- see webapp/README.md).

A single-user, local-only Streamlit app: a password gate, a live view of
whichever project's run_full_pipeline_phased.py is currently running
(parses its real log file for progress, no separate tracking needed),
and a browser for the real TSV outputs each phase has already written.

This does NOT start or control pipeline runs itself -- it only reads
real state already on disk (the log file, output/*.tsv), so it cannot
interfere with a run already in progress. Run it in a second terminal,
independent of run_full_pipeline_phased.py:

    .venv/bin/streamlit run webapp/app.py

Then open the URL it prints (usually http://localhost:8501).
"""

from __future__ import annotations

import re
import secrets
import sys
from pathlib import Path

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from run_full_pipeline_phased import _discover_project_candidates  # noqa: E402

PASSWORD_FILE = Path(__file__).resolve().parent / "password.txt"

# A real log line this pipeline's own runner.py writes for every
# per-genome loop, across every stage (Annotation, AMR, Virulence,
# Toxin-Antitoxin, Defense, Mobile elements, Typing, Variant calling,
# PFGE) -- "<timestamp> | INFO | <Stage name> <done>/<total>: ...". One
# generic pattern covers all of them; no per-stage special-casing.
PROGRESS_LINE = re.compile(r"^\S+ [\d:,]+ \| INFO \| (.+?) (\d+)/(\d+):")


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

    if not _login_gate():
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

    if st.sidebar.button("خروج"):
        st.session_state["authenticated"] = False
        st.rerun()

    tab_status, tab_results = st.tabs(["📊 وضعیت زنده", "📁 نتایج"])
    with tab_status:
        _render_status_tab(project_root)
    with tab_results:
        _render_results_tab(project_root)


if __name__ == "__main__":
    main()
