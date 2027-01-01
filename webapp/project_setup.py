"""Register local input folders without editing an existing project."""
from pathlib import Path
import os
import tempfile
import yaml
import streamlit as st

from modules.core.cli import slugify_project_name
from modules.core.config import validate_config
from modules.qc.input_manager import SUPPORTED_GENOME_SUFFIXES

CONFIG = Path("config/project.yaml")


def loose_files(base):
    return sorted(p for p in base.iterdir() if p.suffix.lower() in SUPPORTED_GENOME_SUFFIXES
                  and p.is_file() and not p.is_symlink() and p.stat().st_size)


def pending(base):
    if not base.is_dir():
        return []
    folders = []
    linked = set()
    for folder in base.iterdir():
        if folder.name.startswith(".") or not folder.is_dir() or folder.is_symlink():
            continue
        config = folder / CONFIG
        if config.is_file():
            try:
                spec = yaml.safe_load(config.read_text(encoding="utf8"))
                source = spec["paths"]["input"]
                linked.add((folder / source).resolve())
            except (OSError, TypeError, KeyError, ValueError, RuntimeError, yaml.YAMLError):
                continue
        elif not config.is_symlink():
            folders.append(folder)
    return sorted((p for p in folders if p.resolve() not in linked),key=lambda p:p.name.casefold())


def register_loose(base, name, organism, files):
    """Link the listed top-level files only, never scan sibling projects."""
    base = base.resolve()
    if not files or not name.strip() or not organism.strip():
        raise ValueError("Provide a name, organism and at least one input.")
    root = base / slugify_project_name(name)
    if root.exists() or root.is_symlink():
        raise FileExistsError("Project name already taken.")
    spec = {"project":{"name":name.strip(),"organism":organism.strip()},
            "data_mode":"existing","paths":{"input":"input/genomes","output":"output"}}
    validate_config(spec)
    with tempfile.TemporaryDirectory(dir=base, prefix=".register-") as tmp:
        staging = Path(tmp)/"workspace"
        inputs = staging/"input/genomes"
        inputs.mkdir(parents=True)
        for item in files:
            if item.parent.resolve()!=base or item.is_symlink() or not item.is_file():
                raise ValueError("File list changed. Refresh the page.")
            (inputs/item.name).symlink_to(item.resolve())
        (staging/"config").mkdir()
        (staging/CONFIG).write_text(yaml.safe_dump(spec,sort_keys=False),encoding="utf8")
        if root.exists() or root.is_symlink():
            raise FileExistsError("Project already exists.")
        staging.rename(root)
    return root


def source_folder(folder):
    for part in ("input/genomes", "input", "genomes"):
        candidate = folder / part
        if candidate.is_dir() and contains_inputs(candidate):
            return candidate
    return folder


def contains_inputs(folder):
    for current, dirs, names in os.walk(folder):
        dirs[:] = [d for d in dirs if d not in {"output","config",".git"}]
        if any(Path(n).suffix.lower() in SUPPORTED_GENOME_SUFFIXES and (Path(current)/n).is_file()
               and (Path(current)/n).stat().st_size for n in names):
            return True
    return False


def create_config(base, folder, name, organism):
    base = base.resolve()
    folder = folder.resolve(strict=True)
    if not name.strip() or not organism.strip():
        raise ValueError("Enter a project name and organism.")
    if folder == base or folder in base.parents or not folder.is_dir():
        raise ValueError("Choose one input folder, not the entire workspace.")
    if (folder/CONFIG).exists():
        raise ValueError("This project already has settings. Use Open existing project or Import previous project.")
    source = source_folder(folder).resolve()
    if not contains_inputs(source):
        raise ValueError("No nonempty .fa, .fna or .fasta files found. Extract compressed files first.")
    # Keep outputs outside a flat input tree to prevent re-importing generated files.
    nested = folder.parent == base and folder in source.parents
    root = folder if nested else base / slugify_project_name(name)
    if not nested and root == folder:
        root = base / (slugify_project_name(name) + "_workspace")
    if root.is_symlink() or root == source or source in root.parents:
        raise ValueError("Choose a different project name to keep the input folder separate.")
    if not nested and root.exists():
        raise FileExistsError("Project name already taken. Choose a different name.")
    if (root/"config").is_symlink():
        raise ValueError("Choose a project without a linked config directory.")
    spec = {"project":{"name":name.strip(),"organism":organism.strip()},
            "data_mode":"existing",
            "paths":{"input":str(source.relative_to(root) if nested else source),"output":"output"}}
    validate_config(spec)
    data = yaml.safe_dump(spec, sort_keys=False, allow_unicode=True)
    if not nested:
        root.mkdir(parents=True, exist_ok=False)
    dest = root / CONFIG
    dest.parent.mkdir(exist_ok=True)
    with dest.open("x", encoding="utf-8") as stream:
        stream.write(data)
    return root


def form(base, folder, refresh, go, files=None):
    st.caption("Folder to register")
    st.code(str(folder), language=None)
    key = str(folder)
    if (folder/CONFIG).exists():
        st.info("This folder already has project settings. Nothing will be replaced.")
        return
    if files:
        st.warning(f"Link all {len(files)} loose files listed below as one project. Only continue if they belong together.")
        with st.expander("Review files"):
            st.text("\n".join(p.name for p in files))
    name = st.text_input("Project name", value="" if files else folder.name, key="setup_name_"+key)
    organism = st.text_input("Organism", placeholder="Enter the organism name", key="setup_org_"+key)
    st.caption("Creates config/project.yaml on confirmation. Flat input folders stay separate from outputs. No files are moved.")
    if st.button("Create project",key="setup_create",type="primary", disabled=not (name.strip() and organism.strip())):
        try:
            if files:
                root = register_loose(base,name,organism,files)
            else:
                root = create_config(base,folder,name,organism)
        except (ValueError, OSError) as exc:
            st.error(str(exc))
            return
        refresh()
        st.session_state.selected_project = root.name
        st.session_state.linked = root.name
        go("open_project")


def local_setup(base, refresh, go):
    st.caption("Projects directory")
    st.code(str(base.resolve()), language=None)
    if st.button("Refresh folders"):
        refresh()
    folders = pending(base)
    files = loose_files(base) if base.is_dir() else []
    if files:
        folders.insert(0,base)
    if not folders:
        st.info("No unconfigured folders here. Choose Local folder for files on another drive.")
        return
    choice = st.selectbox("Folders without project.yaml",folders,format_func=lambda p:"Loose files in projects directory" if p == base else p.name)
    form(base, choice, refresh, go, files if choice == base else None)
