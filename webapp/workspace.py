"""Presentation only. Reads existing run metadata and host counters."""
import base64
import shutil
import sqlite3
import time
from contextlib import closing
from pathlib import Path

import psutil
import streamlit as st

from maintenance.storage import ROOT, paths

GLYPHS = {
    "home": "M3 11 12 3 21 11V21H14V14H10V21H3Z",
    "table_audit": "M3 4H21V20H3Z M3 9H21 M9 9V20 M3 14H21",
    "working": "M2 12H7L10 4L14 20L17 12H22",
    "settings": "M3 7H21M3 17H21M8 4V10M16 14V20",
    "report": "M4 20V4M4 20H21M9 16V12M14 16V6M19 16V9",
    "help": "M9 8A3 3 0 1 1 14 10L12 12V14 M12 18V19 M12 2A10 10 0 1 0 12.01 2",
    "ml_prediction": "M3 18L9 11L13 14L21 5M15 5H21V11",
}


def icon(view, fallback):
    if view not in GLYPHS:
        return fallback
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" '
           f'stroke="#209d96" stroke-width="1.9" stroke-linecap="round" stroke-linejoin="round">'
           f'<path d="{GLYPHS[view]}"/></svg>')
    encoded = base64.b64encode(svg.encode()).decode()
    return f'<img alt="" width="30" height="30" src="data:image/svg+xml;base64,{encoded}">'


@st.fragment(run_every=5)
def meters():
    st.caption("HOST  /  5 s")
    for name, value in (("CPU", psutil.cpu_percent(interval=.08)),
                        ("Memory", psutil.virtual_memory().percent)):
        st.progress(value / 100, text=f"{name}   {value:.0f}%")
    folder = ROOT / "projects"
    try:
        usage = shutil.disk_usage(folder if folder.exists() else ROOT)
        st.progress(usage.used / usage.total, text=f"Disk   {usage.free/2**30:.1f} GiB free")
    except OSError:
        st.caption("Storage unavailable")


def navigation():
    with st.sidebar:
        st.title("Genomepipe")
        st.caption("WORKSPACE  /  " + (ROOT / "VERSION").read_text().strip())
        for view, label in [("home", "Overview"), ("portfolio", "Projects & history"),
                            ("review", "Project review"), ("plugins", "Plugin Manager"),
                            ("table_audit", "Table audit"), ("working", "Activity"),
                            ("storage", "Storage & updates"), ("settings", "Settings"), ("help","Help")]:
            if st.button(label, key="nav_"+view, width="stretch"):
                if view == "home":
                    st.query_params.clear()
                else:
                    st.query_params["view"] = view
                st.session_state["view"] = view
                st.rerun()
        st.divider()
        meters()
        st.caption("Light / dark mode · Settings → Theme")


def history(db):
    if not db.is_file():
        return []
    with closing(sqlite3.connect(db.resolve().as_uri()+"?mode=ro", uri=True, timeout=1)) as con:
        return con.execute("SELECT run_id, project, started_at FROM runs ORDER BY run_id DESC LIMIT 50").fetchall()


def portfolio(candidates):
    st.header("Projects & history")
    st.caption("Latest 50 stored runs per project. Counts reflect discovered inputs.")
    if not candidates:
        st.info("No projects detected. Check the projects directory under Storage & updates.")
    for name, folder, count in candidates:
        with st.expander(f"{name}  ·  {count:,} inputs"):
            st.code(str(folder), language=None)
            try:
                rows = history(folder / "output" / "genomepipe_runs.db")
                if rows:
                    st.dataframe([dict(run=i, project=p, started=t) for i,p,t in rows], hide_index=True)
                else:
                    st.caption("No stored runs")
            except sqlite3.Error:
                st.warning("Cannot read the run log. Check database permissions and schema.")


def progress(statuses, pid):
    done = list(statuses.values()).count("done")
    total = len(statuses)
    if total:
        st.progress(done/total, text=f"{done}/{total} stages complete · {done/total:.0%} of all stages")
    if pid:
        try:
            elapsed = int(time.time() - psutil.Process(pid).create_time())
            st.caption(f"Active pipeline on host · {elapsed//3600}h {elapsed//60%60}m {elapsed%60}s elapsed")
        except psutil.Error:
            st.caption("Process timing unavailable")


def storage():
    st.header("Storage & updates")
    for label, folder in {"software": str(ROOT), **paths()}.items():
        st.subheader(label.title())
        st.code(folder, language=None)
        if not Path(folder).is_dir():
            st.caption("Not configured or drive offline")
    st.info("Use a new installation to change storage. Existing folders are never replaced.")
    from maintenance.manage import check, health
    import subprocess
    if st.button("Check installation"):
        issues = health()
        if not issues:
            st.success("Dashboard files and Python module checks passed.")
        for issue in issues:
            st.warning(issue)
    if st.button("Check GitHub for updates"):
        try:
            result = check()
            st.info("Matches release channel." if result["same_revision"] else
                    "Different revision on GitHub. Review the changes before installing.")
            st.json(result)
        except (OSError, subprocess.SubprocessError):
            st.warning("Could not check GitHub. Check connectivity and the Git installation.")
    st.caption("For updates and rollback see maintenance/README.md. Stop the dashboard first.")
    st.subheader("Local dashboard")
    st.code("http://genomepipe.localhost:8513/",language=None)
    st.caption("Desktop shortcut · Genomepipe. If your browser does not resolve this name, use http://127.0.0.1:8513/.")
