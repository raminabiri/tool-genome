import csv
import hashlib
import json
import tempfile
from pathlib import Path

import streamlit as st

from table_audit.audit import audit, summarize


def render():
    st.header("📋 Table Audit")
    st.caption("Check a UTF-8 CSV or TSV on this dashboard server. No project files are changed.")
    file = st.file_uploader("Table", type=["csv", "tsv"])
    if file is None:
        return
    token = hashlib.sha256(file.getbuffer()).hexdigest()
    try:
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / ("input" + Path(file.name).suffix.lower())
            path.write_bytes(file.getbuffer())
            with path.open(encoding="utf-8-sig", newline="") as stream:
                sep = "\t" if path.suffix == ".tsv" else ","
                columns = [s.strip() for s in next(csv.reader(stream, delimiter=sep), [])]
            if not columns or not all(columns) or len(set(columns)) != len(columns):
                st.error("Expected unique, nonempty column names.")
                return
            key = st.selectbox("Optional record key", [None, *columns])
            fields = st.multiselect("Columns expected to agree for each key",
                                    [c for c in columns if c != key]) if key else []
            config = (token, file.name, key, tuple(fields))
            tag = hashlib.sha256(repr(config).encode()).hexdigest()
            approved = st.checkbox("Confirm table audit", key="approve_" + tag)
            if st.button("Run Table Audit", disabled=not approved):
                with st.spinner("Checking table…"):
                    result = audit(path, key, fields)
                    result["source"] = Path(file.name).name
                    st.session_state["table_report"] = (config, result)
    except (csv.Error, ValueError, OSError) as error:
        st.error(str(error))
        return
    previous, report = st.session_state.get("table_report", (None, None))
    if approved and previous == config:
        summary = summarize(report)
        st.markdown(summary)
        st.json(report)
        st.download_button("Download JSON", json.dumps(report, indent=2), "audit.json")
        st.download_button("Download summary", summary, "summary.md")
