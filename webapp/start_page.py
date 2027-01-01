"""Workspace onboarding. Import registers a directory, never copies it."""
from modules.core.pipeline_phases import OPTIONAL_PHASES
from webapp.tool_picker import picker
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
    :root {--gp-serif: "Times New Roman", "Liberation Serif", "Noto Serif", Georgia, serif}
    .stApp, [data-testid="stSidebar"], [data-baseweb="popover"],
    .stApp :is(h1,h2,h3,h4,h5,h6,p,li,label,button,input,textarea,select,small),
    [data-baseweb="select"], [role="listbox"], [role="tooltip"],
    .gp-icon-label,.gp-icon-warning,.gp-lead,.gp-app-description {
        font-family:var(--gp-serif);
    }
    .stApp :is(pre,code,kbd,samp),.stApp pre * {
        font-family:ui-monospace,"Liberation Mono",Consolas,monospace;
    }
    .stApp button p {font-size:1.06rem}
    .stApp [data-testid="stCaptionContainer"] p {font-size:.97rem}
    .gp-lead {font-size:1.1rem}
    .block-container {padding-top:3.7rem;max-width:1320px}
    .gp-lead {background:linear-gradient(116deg,#103b79,#1262ac 64%,#087c82);
       color:white;padding:1.1rem 1.5rem;border-radius:20px;margin-bottom:.4rem;line-height:1.65}
    .gp-lead strong {font-size:1.95rem;letter-spacing:-.01em}
    .gp-lead small {color:#aff4ee;font-weight:700;letter-spacing:.14em}
    [data-testid="stSidebar"] {background:linear-gradient(175deg,#2370db19,#12a7990e)}
    [data-testid="stButton"] button {min-height:2.7rem}
    .st-key-toolgrid button {min-height:76px;border-radius:14px;transition:background .16s}
    .st-key-toolgrid button[kind="secondary"] {background:#3182e614;border:1px solid #4086d861}
    .st-key-toolgrid button[kind="secondary"]:hover {background:#3182e627;border-color:#3585dc}
    .st-key-toolgrid button[kind="primary"] {background:#087758;color:white;border:1px solid #046046}
    .st-key-toolgrid button[kind="primary"]:hover {background:#09684e;color:white}
    .st-key-toolgrid button p {font-weight:600;line-height:1.25;font-size:1rem;white-space:normal!important;overflow-wrap:anywhere;display:block!important;overflow:visible!important;text-overflow:clip!important}
    .st-key-start_get_genomes button {background:#155cb0;color:white;border:1px solid #155cb0}
    .st-key-start_get_genomes button:hover {background:#114e93;color:white}
    .st-key-start_import_project button {background:#087758;border-color:#087758}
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
        st.info("No config/project.yaml here. Register downloaded files using New project.")
        if st.button("New project from this folder", disabled=folder == Path.home()):
            st.session_state.setup_folder = str(folder)
            go("get_genomes")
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
    msg = "Downloaded files? Choose New project. Have a project with settings? Choose Import previous project."
    st.markdown(f'<div class="gp-lead"><small>GENOMEPIPE</small><br><strong>{heading}</strong><br>{msg}</div>',unsafe_allow_html=True)
    actions = [("get_genomes","New project",":material/add:"),
               ("open_project","Open existing project",":material/folder_open:"),
               ("import_project","Import previous project",":material/drive_folder_upload:")]
    cols = st.columns(3)
    for col,(view,label,icon) in zip(cols,actions):
        if col.button(label,icon=icon,key="start_"+view,width="stretch",type="primary" if view=="import_project" else "secondary"):
            go(view)
    with st.expander("Step-by-step guide", expanded=False):
        st.write("1. New project finds folders without project.yaml. Enter the organism and click Create project.\n2. Open lists registered projects.\n3. Import links a previous folder without copying. Select Drives, enter the project folder, check the path, then confirm.\n4. Open the project. Toggle tool cards, then choose Save selection to remember your choices.")
    if not empty:
        return
    picker(None, labels, icons, TOOL_DESCRIPTIONS, [n for n in labels if n not in OPTIONAL_PHASES])
    st.subheader("Project shortcuts")
    st.caption("These pages open separately and are not batch tasks.")
    shortcuts = [("QC Validation","qc_validation"),("Report","report"),("ML Prediction","ml_prediction"),
                 ("Activity","working"),("Settings","settings"),("Table Audit","table_audit")]
    for i,(label,view) in enumerate(shortcuts):
        if i%3==0:
            cols = st.columns(3)
        if cols[i%3].button(label,key="shortcut_"+view,width="stretch"):
            if view == "table_audit":
                go(view)
            st.info(f"Open a project to access {label}.")
