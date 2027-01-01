"""Workspace onboarding. Import registers a directory, never copies it."""
from html import escape
from pathlib import Path

import streamlit as st


TOOL_DESCRIPTIONS = {
    1: "Annotated features",
    2: "Resistance reports",
    3: "Virulence reports",
    4: "Toxin–antitoxin systems",
    5: "CRISPR and defense reports",
    6: "Mobile genetic elements",
    7: "Sequence types",
    8: "Sequence differences",
    9: "Trees and lineages",
    10: "Plasmid and transfer reports",
    11: "Core and accessory gene summaries",
    12: "Band patterns",
    13: "Combined results",
    14: "Resistance emergence reports",
    15: "Statistical associations",
    16: "Protein model report",
    17: "Recombination report",
    18: "Manuscript draft",
    19: "Peptide candidate report",
}


def styles():
    st.markdown("""<style>
    .block-container {padding-top:3.7rem;max-width:1320px}
    .gp-lead {border:1px solid #1a978c44;background:linear-gradient(108deg,#12847d14,#537bda0c);
       padding:1.15rem 1.45rem;border-radius:20px;margin:0 0 .3rem}
    .gp-lead strong {font-size:1.7rem;letter-spacing:-.02em}
    .gp-lead small {color:#16877d;font-weight:700;letter-spacing:.08em}
    .gp-tools {display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,180px),1fr));gap:10px}
    .gp-tile {background:#8194a512;border:1px solid #8194a540;border-radius:13px;
      display:flex;gap:9px;align-items:center;min-height:74px;padding:10px;font-size:.9rem;cursor:help}
    .gp-tile span {font-size:1.35rem;filter:grayscale(1)}
    .gp-tile small {display:block;opacity:.76}
    .gp-tile:focus,.gp-tile:hover {border-color:#13887c;outline-offset:2px}
    [data-testid="stButton"] button {min-height:2.7rem}
    </style>""", unsafe_allow_html=True)


def go(view):
    st.query_params["view"] = view
    st.session_state.view = view
    st.rerun()


def register(base, folder):
    folder = folder.resolve(strict=True)
    base = base.resolve()
    if (not folder.is_dir() or folder == base or folder in base.parents or
            not (folder / "config/project.yaml").is_file()):
        raise ValueError("Select the project root containing config/project.yaml")
    base.mkdir(parents=True, exist_ok=True)
    dest = base / folder.name
    if dest.exists() and dest.resolve() == folder:
        return dest
    dest.symlink_to(folder, target_is_directory=True)
    return dest


def browser(key):
    def set_dir(path):
        st.session_state[key] = str(path)
    if key not in st.session_state:
        st.session_state[key] = str(Path.home())
    st.text_input("Folder on this computer", key=key)
    value = st.session_state[key].strip()
    if not value:
        return None
    try:
        here = Path(value).expanduser().resolve(strict=True)
        if not here.is_dir():
            raise NotADirectoryError()
        with st.expander("Browse folders", expanded=True):
            roots = [Path.home(), Path("/media") / Path.home().name, Path("/mnt"), here.parent]
            cols = st.columns(4)
            for i,(root,label) in enumerate(zip(roots, ["Home","Drives","/mnt","↑ Up"])):
                cols[i].button(label, key=f"{key}_dir_{i}", disabled=not root.is_dir(),
                               on_click=set_dir,args=(root,),width="stretch")
            choices = sorted(p.name for p in here.iterdir() if not p.name.startswith(".") and p.is_dir())
            if choices:
                sub = st.selectbox("Subfolder",choices,index=None,
                    placeholder="Choose a folder…",key=key+"_sub_"+str(here))
                if sub:
                    st.button("Enter folder",on_click=set_dir,args=(here/sub,),key=key+"_enter")
            st.caption("Selected folder")
            st.code(str(here), language=None)
        return here
    except (OSError, RuntimeError, ValueError):
        st.warning("Folder unavailable. Edit the path above.")
        return None


def choose(view, candidates, base, refresh):
    if st.button("← Overview",key="back_start"):
        go("home")
    if view == "open_project":
        st.header("Open existing project")
        if st.button("Refresh project list"):
            refresh()
            st.rerun()
        if candidates:
            names = [c[0] for c in candidates]
            last = st.session_state.get("selected_project")
            name = st.selectbox("Registered projects", names,
                                index=names.index(last) if last in names else 0)
            if st.button("Open", type="primary"):
                st.session_state.selected_project = name
                go("home")
        else:
            st.info("No registered projects with inputs. Import a previous folder below.")
        if st.button("Import previous project"):
            go("import_project")
        return
    st.header("Import previous project")
    st.write("Choose the project folder containing config/project.yaml. A link keeps files in place.")
    folder = browser("import_dir")
    if folder is None:
        return
    if not (folder/"config/project.yaml").is_file():
        st.info("No config/project.yaml here. Choose the project root.")
        return
    from modules.core.config import build_context
    try:
        ctx = build_context(folder/"config/project.yaml")
        if not ctx.input_root.is_dir():
            st.warning("Configured input folder is missing.")
            return
    except Exception as error:
        st.error("Cannot read project configuration.")
        st.text(str(error))
        return
    st.warning("Only link trusted projects. Opening a project can write caches. Future changes affect the original folder.")
    ok = st.checkbox("I confirm this project folder",key="confirm_"+str(folder))
    if st.button("Link project",type="primary",disabled=not ok):
        try:
            dest = register(base,folder)
        except FileExistsError:
            st.error("Name already registered. Nothing replaced.")
            return
        except (ValueError,OSError,RuntimeError) as error:
            st.error(str(error))
            return
        refresh()
        st.session_state.selected_project = dest.name
        st.session_state.linked = dest.name
        go("open_project")


def welcome(empty, icons, labels):
    heading = "Choose a project" if empty else "Project workspace"
    msg = "Have a project on another drive? Choose Import previous project."
    st.markdown(f'<div class="gp-lead"><small>GENOMEPIPE</small><br><strong>{heading}</strong><br>{msg}</div>',unsafe_allow_html=True)
    actions = [("get_genomes","New project",":material/add:"),
               ("open_project","Open existing project",":material/folder_open:"),
               ("import_project","Import previous project",":material/drive_folder_upload:")]
    cols = st.columns(3)
    for col,(view,label,icon) in zip(cols,actions):
        if col.button(label,icon=icon,key="start_"+view,width="stretch",type="primary" if view=="import_project" else "secondary"):
            go(view)
    with st.expander("Step-by-step guide", expanded=False):
        st.write("1. New project opens the original setup form.\n2. Open lists registered projects.\n3. Import links a previous folder without copying. Select Drives, enter the project folder, check the path, then confirm.\n4. Select the registered project and open it. Hover over an icon for details.")
    if not empty:
        return
    if st.button("Table Audit · No project required",icon=":material/table_view:",key="start_audit"):
        go("table_audit")
    st.subheader("Available tools")
    reason = "Open a project with inputs to enable these tools."
    st.caption(reason)
    tiles = [(icons[n], label, TOOL_DESCRIPTIONS[n]) for n, label in labels.items()]
    tiles.extend([
        ("🔎", "QC Validation", "Review quality checks"),
        ("📄", "Report", "View project results"),
        ("🧠", "ML Prediction", "View prediction reports"),
        ("⏳", "Activity", "Track running tasks"),
        ("⚙️", "Settings", "Manage project settings"),
    ])
    html = "".join(
        f'<div class="gp-tile" aria-disabled="true" tabindex="0" title="{escape(description)} · {reason}">'
        f'<span>{icon}</span><div>{escape(title)}<small>{escape(description)}</small></div></div>'
        for icon, title, description in tiles
    )
    st.markdown('<div class="gp-tools">'+html+'</div>',unsafe_allow_html=True)
