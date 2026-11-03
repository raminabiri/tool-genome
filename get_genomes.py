"""Get real genome data for a Genomepipe project -- from a local folder
already on this machine, or by downloading from a real public database
(NCBI, ENA, GTDB, BV-BRC, SRA, UniProt). Wraps the same real, tested
functions the interactive wizard (modules.core.cli) uses, called
directly instead of through its interactive prompts -- same pattern as
run_full_pipeline_phased.py calling run_existing_project directly.

Usage:
    .venv/bin/python3 get_genomes.py --project NAME --organism "Genus species" \
        local --path /some/folder

    .venv/bin/python3 get_genomes.py --project NAME --organism "Genus species" \
        web --databases ncbi,ena --count 50

SAFETY: refuses to touch a project's config/project.yaml (which would
change what genomes the pipeline sees) while any run_full_pipeline_phased.py
process is running against it -- changing a project's input data mid-run
is a real risk, not a hypothetical one, and refuses to overwrite an
EXISTING project's already-set input path without --force (so this
can't silently repoint a project you already have real annotated output
for onto a different folder).
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from modules.core.cli import (  # noqa: E402
    EXECUTABLE_DOWNLOAD_SOURCES,
    describe_available_downloads,
    download_genomes,
    slugify_project_name,
    write_project_config,
)
from modules.qc.input_manager import GenomeInputManager  # noqa: E402
from run_full_pipeline_phased import find_running_pipeline_pid  # noqa: E402

PROJECTS_ROOT = ROOT / "projects"


def _refuse_if_pipeline_running(project_root: Path) -> None:
    pid = find_running_pipeline_pid()
    if pid is not None:
        raise SystemExit(
            f"A pipeline run is currently in progress (PID {pid}). Refusing to "
            f"change {project_root.name}'s input data while it might be reading it."
        )


def _project_root_for(project_name: str) -> Path:
    return PROJECTS_ROOT / slugify_project_name(project_name)


def _existing_config_input(project_root: Path) -> str | None:
    config_path = project_root / "config" / "project.yaml"
    if not config_path.is_file():
        return None
    import yaml

    config = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
    return config.get("paths", {}).get("input")


def run_local(project_name: str, organism: str, source_path: Path, force: bool) -> None:
    if not source_path.is_dir():
        raise SystemExit(f"Not a real directory: {source_path}")

    project_root = _project_root_for(project_name)
    _refuse_if_pipeline_running(project_root)

    genomes = GenomeInputManager(source_path).discover()
    print(f"Found {len(genomes)} real genome file(s) at {source_path}")
    if not genomes:
        print("Nothing usable found at that path -- config not changed.")
        return

    existing_input = _existing_config_input(project_root)
    if existing_input and Path(existing_input).resolve() != source_path.resolve() and not force:
        raise SystemExit(
            f"Project '{project_root.name}' already points at real input "
            f"'{existing_input}'. Refusing to repoint it to '{source_path}' "
            f"without --force (this would change what the pipeline sees for "
            f"an existing project)."
        )

    write_project_config(
        project_root, project_name, organism,
        input_root=source_path, output_root=project_root / "output",
    )
    print(f"Project '{project_root.name}' now points at {source_path} ({len(genomes)} real genome files).")


def run_web(project_name: str, organism: str, databases: tuple[str, ...], max_genomes: int) -> None:
    invalid = [d for d in databases if d not in EXECUTABLE_DOWNLOAD_SOURCES]
    if invalid:
        raise SystemExit(
            f"Not a real, working download source: {invalid}. "
            f"Working sources: {sorted(EXECUTABLE_DOWNLOAD_SOURCES)}"
        )

    project_root = _project_root_for(project_name)
    _refuse_if_pipeline_running(project_root)

    genome_dir = project_root / "input" / "genomes"
    config_path = project_root / "config" / "project.yaml"
    if not config_path.is_file():
        write_project_config(project_root, project_name, organism, input_root=genome_dir, output_root=project_root / "output")

    describe_available_downloads(organism, databases, genome_dir)
    download_genomes(organism, databases, max_genomes, genome_dir)
    print("Download finished.")


def find_running_download_pid() -> int | None:
    """Same real live-process-table scan as find_running_pipeline_pid,
    for get_genomes.py's own concurrent-download case (two downloads
    into the same folder at once is wasted duplicate work, not
    corruption like two Bakta runs, but still worth guarding)."""
    import os

    from run_full_pipeline_phased import pipeline_pid_from_pgrep

    try:
        output = subprocess.run(
            ["pgrep", "-af", "get_genomes.py"], capture_output=True, text=True, timeout=5,
        ).stdout
    except (subprocess.SubprocessError, FileNotFoundError):
        return None
    # -af plus the interpreter check, so the shell line that started this
    # download does not count as a second download.
    return pipeline_pid_from_pgrep(output, os.getpid(), "get_genomes.py")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--project", required=True, help="Project name (created if it doesn't exist yet)")
    parser.add_argument("--organism", required=True, help='e.g. "Helicobacter pylori"')
    subparsers = parser.add_subparsers(dest="mode", required=True)

    local_parser = subparsers.add_parser("local", help="Point the project at real genomes already on this machine")
    local_parser.add_argument("--path", required=True, help="Folder containing real .fna/.fasta/.fa files")
    local_parser.add_argument("--force", action="store_true", help="Allow repointing an existing project's input")

    web_parser = subparsers.add_parser("web", help="Download real genomes from a public database")
    web_parser.add_argument("--databases", required=True, help="Comma-separated: ncbi,ena,gtdb,bvbrc,sra,uniprot")
    web_parser.add_argument("--count", type=int, required=True, help="Maximum number of genomes to fetch")

    args = parser.parse_args()

    existing_download_pid = find_running_download_pid()
    if existing_download_pid is not None:
        raise SystemExit(f"Another get_genomes.py is already running (PID {existing_download_pid}).")

    if args.mode == "local":
        run_local(args.project, args.organism, Path(args.path), args.force)
    elif args.mode == "web":
        databases = tuple(d.strip().lower() for d in args.databases.split(",") if d.strip())
        run_web(args.project, args.organism, databases, args.count)


if __name__ == "__main__":
    main()
