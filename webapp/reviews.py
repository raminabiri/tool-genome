"""Local dashboard reports and table-only extensions."""
import csv
import json
import pandas as pd
import streamlit as st
from maintenance.project_review import (DEFAULTS, extension, html_report, inventory, package, table_files)


def project(candidates, key):
    if not candidates:
        st.info("Open a registered project first.")
        return None
    names = [c[0] for c in candidates]
    current = st.session_state.get("selected_project")
    choice = st.selectbox("Project",names,index=names.index(current) if current in names else 0,key=key)
    return candidates[names.index(choice)]


def render(candidates, manager=False):
    st.header("Plugin Manager" if manager else "Project review")
    item = project(candidates, "review_project")
    if not item:
        return
    name, root, inputs = item
    key = str(root.resolve())
    enabled = st.session_state.setdefault("sections_"+key,list(DEFAULTS))
    plugins = st.session_state.setdefault("extensions_"+key,[])
    if manager:
        st.caption("Report plugins only. Changes apply to this session. No executable code is loaded.")
        for label,info in DEFAULTS.items():
            on = st.toggle(label,value=label in enabled,help=info,key=key+"_"+label)
            if on and label not in enabled:
                enabled.append(label)
            if not on and label in enabled:
                enabled.remove(label)
        st.subheader("Table summary plugin")
        st.write("Adds row and column counts to Project review.")
        choice = st.selectbox("Project table",sorted(table_files(root)),index=None)
        label = st.text_input("Report title")
        if st.button("Add report",disabled=not (choice and label.strip())):
            try:
                spec = extension({"name":label.strip(),"table":choice})
                if spec not in plugins:
                    plugins.append(spec)
            except ValueError as exc:
                st.error(str(exc))
        for n,spec in enumerate(plugins):
            st.text(spec["name"] + " · " + spec["table"])
            if st.button("Remove",key=key+"_remove_"+str(n)):
                plugins.pop(n)
                st.rerun()
        if plugins:
            st.download_button("Export plugin definitions",json.dumps(plugins,indent=2),
                               "report-plugins.json","application/json")
        uploaded = st.file_uploader("Import report definitions",type=["json"])
        if uploaded and st.button("Import definitions"):
            try:
                specs = json.loads(uploaded.getvalue())
                if not isinstance(specs,list) or len(specs)>25 or not all(isinstance(x,dict) for x in specs):
                    raise ValueError("Expected up to 25 table summaries")
                specs = [extension(x) for x in specs]
                for spec in specs:
                    if spec not in plugins:
                        plugins.append(spec)
                st.rerun()
            except (TypeError,ValueError) as exc:
                st.error(str(exc))
        st.caption("Open Project review to inspect and export the enabled reports.")
        return
    st.caption("Checks saved output files. No pipeline stages run here.")
    if st.button("Refresh review"):
        st.session_state.pop("latest_review",None)
    token = (key,inputs,tuple(enabled),json.dumps(plugins))
    try:
        if st.session_state.get("latest_review",(None,))[0] != token:
            with st.spinner("Reading project summaries…"):
                st.session_state.latest_review = (token,inventory(root,inputs,enabled,plugins))
        report = st.session_state.latest_review[1]
        st.caption("Snapshot · "+report["Checked UTC"]+" · Refresh after a run.")
        counts = report.get("Coverage",{})
        if counts:
            cols = st.columns(4)
            for col,k in zip(cols,("Input files","Non-redundant IDs","QC pass","QC fail")):
                col.metric(k, counts[k] if counts[k] is not None else "Unknown")
            with st.expander("Coverage details"):
                st.json(counts)
        st.subheader("Completeness audit")
        flagged = [r for r in report["Stages"] if r["File"]!="Present" or r.get("Review","—")!="—"]
        st.caption(f"{len(flagged)} stages flagged for review. A header-only result may be valid. Timestamps alone do not prove an output is stale.")
        st.dataframe(flagged if st.checkbox("Show flagged stages only") else report["Stages"],hide_index=True,width="stretch")
        st.info(f"Optional ML summaries found: {report['ML summaries']}. These are separate from the 19 stage markers.")
        for section in ("Recorded tools","Database inventory","Report extensions","Stage usage"):
            if section not in report:
                continue
            st.subheader(section)
            rows = report[section]
            if not rows:
                st.caption("No records available.")
                continue
            st.dataframe(rows,hide_index=True,width="stretch")
            if section=="Stage usage":
                st.caption("Elapsed and CPU time in seconds. Memory is summed process-tree RSS sampled every two seconds. Only new runs are measured.")
                frame=pd.DataFrame(rows)
                good=frame[frame["Status"]=="Returned"]
                if not good.empty:
                    st.write("Median elapsed seconds by stage and release")
                    st.dataframe(good.pivot_table(index="Stage",columns="Release",values="Elapsed s",aggfunc="median"))
                    st.caption("Compare only equivalent inputs, hosts and settings. A returned call does not verify the results.")
        st.subheader("Publication package")
        st.download_button("Interactive HTML report",html_report(report),"review.html","text/html")
        draft = st.checkbox("Include available draft, review checklist, numbers and tool versions")
        st.caption("ZIP includes HTML, JSON and SHA-256 checksums. Review metadata and optional attachments for sensitive information before sharing.")
        if st.button("Prepare ZIP"):
            st.session_state.review_bundle=(token,draft,report["Checked UTC"],package(report,root.resolve(),draft))
        bundle = st.session_state.get("review_bundle")
        if bundle and bundle[:3]==(token,draft,report["Checked UTC"]):
            st.download_button("Download ZIP",bundle[3],"publication-review.zip","application/zip")
    except (OSError,ValueError,csv.Error) as exc:
        st.error(f"Review unavailable: {exc}")
