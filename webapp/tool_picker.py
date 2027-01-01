"""Project-specific dashboard choices. Selection never starts a job."""
import json
import os
import tempfile
from pathlib import Path
import streamlit as st

DRAFT = "tool_draft"
PREFS = "config/dashboard-tools.json"


def read_choices(root, labels):
    path = root / PREFS
    if not path.is_file():
        return None
    data = json.loads(path.read_text(encoding="utf8"))
    if not isinstance(data, list) or not all(type(k) is int for k in data):
        raise ValueError("Invalid dashboard preferences")
    return [n for n in labels if n in data]


def save_choices(root, selected):
    path = root / PREFS
    if path.parent.is_symlink() or path.is_symlink():
        raise ValueError("Cannot save settings through a linked config file or directory.")
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as temp:
        json.dump(selected, temp)
    try:
        os.replace(temp.name, path)
    finally:
        Path(temp.name).unlink(missing_ok=True)


def change(key, values):
    st.session_state[key] = values


def picker(root, labels, icons, descriptions, defaults, warnings=None):
    key = "selected_"+str(root) if root else DRAFT
    if key not in st.session_state:
        saved = None
        if root:
            try:
                saved = read_choices(root,labels)
            except (ValueError,OSError):
                st.warning("Could not load dashboard choices. Review the selection before starting.")
        draft = st.session_state.get(DRAFT)
        initial = draft if draft is not None else (defaults if root else [])
        st.session_state[key] = saved if saved is not None else list(initial)
    selected = [n for n in labels if n in st.session_state[key]]
    st.subheader(f"Analysis tools  ·  {len(selected)} of {len(labels)} selected")
    st.caption("Click a card to toggle it. Green cards are selected. No tasks start until you press Run Selected."
               if root else "Choose tools now. Your selection carries over to the first project you open in this session.")
    if root and DRAFT in st.session_state:
        draft = st.session_state.pop(DRAFT)
        if draft != selected:
            st.session_state["pending_draft_"+key] = draft
    if "pending_draft_"+key in st.session_state:
        st.button("Use selection from the start page",on_click=change,
                  args=(key,st.session_state["pending_draft_"+key]))
    actions = [("Select all",list(labels)),("Clear all",[]),("Default tools",list(defaults))]
    cols = st.columns(4 if root else 3)
    for col,(label,values) in zip(cols,actions):
        col.button(label,on_click=change,args=(key,values),width="stretch")
    if root and cols[3].button("Save selection",type="primary",width="stretch"):
        try:
            save_choices(root, selected)
            st.success("Saved for this project.")
        except (OSError,ValueError) as error:
            st.error(str(error))
    from maintenance.usage import report_last
    with st.container(key="toolgrid"):
        tiles = report_last(labels)
        if root and 18 in tiles:
            tiles.insert(tiles.index(18), None)
        for idx,n in enumerate(tiles):
            if idx % 4 == 0:
                row = st.columns(4,gap="small")
            if n is None:
                if row[idx%4].button("🧠 ML Prediction · optional", key="optional_ml", width="stretch",
                                    help="Separate page. Opening it does not run a model."):
                    st.session_state.view = "ml_prediction"
                    st.query_params["view"] = "ml_prediction"
                    st.rerun()
                continue
            on = n in selected
            updated = [m for m in labels if (m in selected) != (m == n)]
            note = (warnings or {}).get(n,"")
            title = f"{icons[n]}  {labels[n]}" + ("  ✓" if on else "")
            row[idx%4].button(title, key=f"tool_{n}", type="primary" if on else "secondary",
                              width="stretch",help=descriptions[n]+note,
                              on_click=change,args=(key,updated))
    return selected
