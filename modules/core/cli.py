"""Interactive wizard for running Genomepipe: project setup, data
acquisition (existing vs. download), and analysis-stage selection.

Every ask_* function takes an injectable input_fn (defaults to the
builtin input), so the whole flow is testable end-to-end without a real
terminal -- feed it a queue of scripted answers instead.
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path
from typing import Callable

import yaml

from modules.amr.amrfinder_support import resolve_amrfinder_database, resolve_amrfinder_organism
from modules.amr.point_mutations import catalog_dir_for
from modules.annotation.modes import load_annotation_mode
from modules.download.bvbrc import BVBRC
from modules.download.config import DATABASES
from modules.download.ena import ENA
from modules.download.gtdb import GTDB
from modules.download.biosample_metadata import write_biosample_metadata
from modules.download.manifest import record_download
from modules.download.ncbi import NCBI
from modules.download.sra import SRA
from modules.download.uniprot import UniProt
from modules.qc.input_manager import GenomeInputManager
from modules.qc.assembly_classification import LEVEL_LABELS, LEVEL_ORDER, classify_genomes
from modules.pfge.enzyme_digest import COMMON_PFGE_ENZYMES, is_real_enzyme

from .pipeline_stages import PIPELINE_STAGES, merge_stage_kwargs
from .runner import PipelineRunResult, run_existing_project

ROOT = Path(__file__).resolve().parents[2]
PROJECTS_DIR = ROOT / "projects"

# Machine-specific default; move to a config file if/when this needs to
# run on more than this one machine.
TA_PFAM_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db" / "pfam.h3m"

# Only these are wired to real, working download execution today. DDBJ and
# IMG are not: DDBJ's getentry only fetches by exact INSDC nucleotide
# accession (no organism search endpoint), and IMG requires authenticated
# JGI access this codebase has no credentials for. Both still show up in
# the menu (their adapter classes exist), but selecting one prints an
# honest "not wired yet" notice instead of silently doing nothing.
EXECUTABLE_DOWNLOAD_SOURCES = {"ncbi", "ena", "gtdb", "bvbrc", "sra", "uniprot"}

InputFn = Callable[[str], str]


def ask(prompt: str, input_fn: InputFn = input) -> str:
    return input_fn(prompt).strip()


def slugify_project_name(name: str) -> str:
    """Normalize any project-name spelling to one canonical folder name,
    so "Helicobacter pylori", "helicobacter_pylori", and "HELICOBACTER
    PYLORI" all resolve to the same projects/ folder instead of each
    spawning a new one (which is exactly what happened before this
    existed)."""
    slug = re.sub(r"[^a-zA-Z0-9]+", "_", name.strip().lower()).strip("_")
    return slug or "project"


def ask_project_name(default: str, input_fn: InputFn = input) -> str:
    while True:
        raw = ask(f"Project name [{default}]: ", input_fn)
        name = raw or default
        if name:
            return slugify_project_name(name)
        print("Project name cannot be empty.")


def ask_organism(input_fn: InputFn = input) -> str:
    while True:
        organism = ask("Organism (e.g. 'Helicobacter pylori'): ", input_fn)
        if organism:
            return organism
        print("Organism cannot be empty.")


def ask_data_mode(input_fn: InputFn = input) -> str:
    while True:
        choice = ask("Use [1] existing data or [2] download new data? ", input_fn)
        if choice == "1":
            return "existing"
        if choice == "2":
            return "download"
        print("Please enter 1 or 2.")


def ask_databases(input_fn: InputFn = input) -> tuple[str, ...]:
    print("\nAvailable databases:")
    for i, db in enumerate(DATABASES, 1):
        note = "" if db in EXECUTABLE_DOWNLOAD_SOURCES else "  (not fully wired yet)"
        print(f"  {i}. {db.upper()}{note}")
    raw = ask("Select databases (comma-separated numbers, e.g. 1,2): ", input_fn)
    selected = []
    for token in raw.split(","):
        token = token.strip()
        if token.isdigit() and 0 <= int(token) - 1 < len(DATABASES):
            selected.append(DATABASES[int(token) - 1])
    return tuple(selected)


def ask_genome_count(input_fn: InputFn = input, prompt: str = "How many genomes? (a positive number, required): ") -> int:
    while True:
        raw = ask(prompt, input_fn)
        if raw.isdigit() and int(raw) > 0:
            return int(raw)
        print("Please enter a positive whole number.")


def ask_existing_input_root(default: Path, input_fn: InputFn = input) -> Path:
    raw = ask(f"Path to input folder, must contain a genomes/ subfolder [{default}]: ", input_fn)
    return Path(raw) if raw else default


def read_genome_list(path: Path) -> tuple[str, ...]:
    """Plain text, one accession/filename per line. Blank lines and
    "# comment" lines (whole-line or trailing) are ignored -- deliberately
    not Excel: no extra dependency, and a plain list is easy to version
    alongside a project or share with a collaborator."""
    ids = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            ids.append(line)
    return tuple(ids)


def ask_genome_selection(
    input_fn: InputFn = input,
    count_prompt: str = "How many genomes? (a positive number, required): ",
    classifications: tuple = (),
) -> tuple[int | None, tuple[str, ...] | None]:
    """Returns (count, genome_ids) -- exactly one of the two is set. Lets
    someone re-run a specific handful of genomes out of a much larger
    folder (or a much larger available-online count) by accession/filename,
    instead of only ever being able to say "the first N".

    `classifications` (modules.qc.assembly_classification.
    AssemblyClassification tuples, one per discovered genome) is optional
    -- when given and non-empty, a third option lets someone pick by real
    assembly level (Complete/Scaffold/Contig/...) instead, comma-separated
    to select several levels at once, the same interaction already used
    for analysis-stage selection."""
    present_levels = tuple(level for level in LEVEL_ORDER if any(c.level == level for c in classifications))

    print("\nHow should genomes be selected?")
    print("  1. By count (the first N found/available)")
    print("  2. By a list file (one accession/filename per line)")
    if present_levels:
        print("  3. By real assembly level (from each genome's own FASTA header):")
        for level in present_levels:
            count = sum(1 for c in classifications if c.level == level)
            print(f"       {level_index(present_levels, level)}. {LEVEL_LABELS[level]}: {count} genome(s)")

    while True:
        choice = ask("Choice [1]: ", input_fn) or "1"
        if choice == "1":
            return ask_genome_count(input_fn, count_prompt), None
        if choice == "2":
            while True:
                raw = ask("Path to genome list file: ", input_fn)
                path = Path(raw)
                if path.is_file():
                    return None, read_genome_list(path)
                print(f"File not found: {path}")
        if choice == "3" and present_levels:
            while True:
                raw = ask(
                    "Select level number(s), comma-separated (e.g. 1,2): ", input_fn
                )
                selected_levels = set()
                for token in raw.split(","):
                    token = token.strip()
                    if token.isdigit() and 1 <= int(token) <= len(present_levels):
                        selected_levels.add(present_levels[int(token) - 1])
                if selected_levels:
                    genome_ids = tuple(
                        c.genome_id for c in classifications if c.level in selected_levels
                    )
                    return None, genome_ids
                print("No valid level number(s) entered.")
        print("Please enter 1" + (", 2, or 3" if present_levels else " or 2") + ".")


def level_index(present_levels: tuple, level: str) -> int:
    return present_levels.index(level) + 1


# Menu numbering: 1 = QC (always runs, listed for visibility only -- there
# is no flag to disable it, every later stage depends on its output), then
# one number per real togglable stage from PIPELINE_STAGES, then a final
# "all" shortcut. Kept in sync with PIPELINE_STAGES automatically (no
# hardcoded count) so a later phase's stage just slots in before "all".
def ask_selected_stages(input_fn: InputFn = input) -> tuple[str, ...]:
    print("\nAnalysis stages (comma-separated numbers; Enter for the defaults marked [x]):")
    print("  [x] 1. QC and standardization (always runs)")
    for i, stage in enumerate(PIPELINE_STAGES, 2):
        marker = "x" if stage.enabled_by_default else " "
        print(f"  [{marker}] {i}. {stage.label}")
    all_choice = len(PIPELINE_STAGES) + 2
    print(f"  [ ] {all_choice}. All of the above")

    raw = ask("Select stages: ", input_fn)
    if not raw:
        return tuple(stage.key for stage in PIPELINE_STAGES if stage.enabled_by_default)

    tokens = {token.strip() for token in raw.split(",")}
    if str(all_choice) in tokens:
        return tuple(stage.key for stage in PIPELINE_STAGES)

    selected = []
    for token in tokens:
        if not token.isdigit():
            continue
        index = int(token)
        if index == 1:
            continue  # QC, always runs regardless of selection
        stage_index = index - 2
        if 0 <= stage_index < len(PIPELINE_STAGES):
            selected.append(PIPELINE_STAGES[stage_index].key)
    return tuple(selected)


def ask_pfge_enzymes(input_fn: InputFn = input) -> tuple[str, ...]:
    """Enzymes are ALWAYS caller-supplied, never all 1,088 real
    Bio.Restriction enzymes by default. COMMON_PFGE_ENZYMES is just a
    quick-pick shortlist of real, commonly-used-for-PFGE enzymes --
    typing any other real Bio.Restriction enzyme name works too."""
    print("\nWhich restriction enzyme(s) for PFGE simulation? (real enzymes, from Biopython's")
    print("Bio.Restriction database -- any of its 1,088 names works; these are just common")
    print("real PFGE-typing choices to pick from quickly.)")
    for i, name in enumerate(COMMON_PFGE_ENZYMES, 1):
        print(f"  {i}. {name}")
    raw = ask(
        "Enter number(s) and/or other real enzyme name(s), comma-separated: ", input_fn
    )
    enzymes = []
    for token in raw.split(","):
        token = token.strip()
        if not token:
            continue
        if token.isdigit() and 1 <= int(token) <= len(COMMON_PFGE_ENZYMES):
            enzymes.append(COMMON_PFGE_ENZYMES[int(token) - 1])
        elif is_real_enzyme(token):
            enzymes.append(token)
        else:
            print(f"  (skipping {token!r}: not a real Bio.Restriction enzyme name)")
    return tuple(enzymes)


def write_project_config(
    project_root: Path,
    project_name: str,
    organism: str,
    input_root: Path,
    output_root: Path,
) -> Path:
    config_dir = project_root / "config"
    config_dir.mkdir(parents=True, exist_ok=True)
    config_path = config_dir / "project.yaml"
    config = {
        "project": {"name": project_name, "organism": organism},
        # Data is local by the time run_existing_project runs, whether it
        # was already there or the wizard just downloaded it.
        "data_mode": "existing",
        "paths": {"input": str(input_root), "output": str(output_root)},
    }
    config_path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    return config_path


def describe_available_downloads(organism: str, databases: tuple[str, ...], genome_dir: Path) -> None:
    """Print how many real records exist for this organism, where that's
    cheap to check (ENA/SRA's own /count endpoint, or GTDB's taxonomy file
    which download_limited needs to fetch anyway). Skipped for NCBI: its
    only count-capable query (--report ids_only) took ~50s for a common
    species in real testing -- too slow to make everyone wait through
    before they've even said how many they want."""
    print("\nChecking how many records are available...")
    for database in databases:
        try:
            if database == "ena":
                count = ENA(organism, genome_dir).count()
                print(f"  ENA: {count} assembl{'y' if count == 1 else 'ies'} available")
            elif database == "sra":
                count = SRA(organism, genome_dir.parent / "reads").count_runs()
                print(f"  SRA (via ENA): {count} run(s) available")
            elif database == "gtdb":
                count = GTDB(organism, genome_dir).count_matches()
                print(f"  GTDB: {count} genome(s) available (species-exact match)")
            elif database == "ncbi":
                print("  NCBI: total not shown (checking can take up to ~1 minute for common species)")
        except Exception as exc:  # noqa: BLE001 -- this is a best-effort preview, never fatal
            print(f"  {database.upper()}: could not check available count ({exc})")


def download_genomes(organism: str, databases: tuple[str, ...], max_genomes: int, genome_dir: Path) -> None:
    genome_dir.mkdir(parents=True, exist_ok=True)
    for database in databases:
        if database == "ncbi":
            print(f"\nSearching NCBI for up to {max_genomes} '{organism}' genome(s)...")
            ncbi = NCBI(organism, genome_dir, conda_env="genomepipe_tools")
            accessions = ncbi.download_limited(max_genomes, execute=True)
            print(f"Downloaded {len(accessions)} genome(s) from NCBI: {', '.join(accessions)}")
            record_download(genome_dir, database, organism, len(accessions))
            if accessions:
                try:
                    biosample = ncbi.fetch_biosample_metadata(accessions)
                    write_biosample_metadata(genome_dir, biosample)
                except (RuntimeError, OSError) as exc:  # noqa: BLE001 -- best-effort, never fails the download
                    print(f"  (could not fetch real BioSample metadata: {exc})")

        elif database == "ena":
            print(f"\nSearching ENA for '{organism}' genomes...")
            ena = ENA(organism, genome_dir)
            selected = ena.search().head(max_genomes)
            ena.download(selected["accession"])
            # ENA writes into <input>/ena/genomes/; copy into the canonical
            # <input>/genomes/ folder GenomeInputManager actually scans.
            copied = 0
            for fasta_file in ena.genome_output.glob("*.fasta"):
                shutil.copy2(fasta_file, genome_dir / fasta_file.name)
                copied += 1
            record_download(genome_dir, database, organism, copied)

        elif database == "gtdb":
            print(f"\nSearching GTDB taxonomy for up to {max_genomes} '{organism}' genome(s)...")
            gtdb = GTDB(organism, genome_dir, ncbi_conda_env="genomepipe_tools")
            accessions = gtdb.download_limited(max_genomes, execute=True)
            print(f"Downloaded {len(accessions)} genome(s) via GTDB-selected NCBI accessions: {', '.join(accessions)}")
            record_download(genome_dir, database, organism, len(accessions))
            if accessions:
                try:
                    biosample = NCBI(organism, genome_dir, conda_env="genomepipe_tools").fetch_biosample_metadata(accessions)
                    write_biosample_metadata(genome_dir, biosample)
                except (RuntimeError, OSError) as exc:  # noqa: BLE001 -- best-effort, never fails the download
                    print(f"  (could not fetch real BioSample metadata: {exc})")

        elif database == "bvbrc":
            print(f"\nSearching BV-BRC for up to {max_genomes} '{organism}' genome(s)...")
            bvbrc = BVBRC(organism, genome_dir)
            outputs = bvbrc.download(execute=True, max_genomes=max_genomes)
            print(f"Downloaded {len(outputs)} genome(s) from BV-BRC.")
            record_download(genome_dir, database, organism, len(outputs))

        elif database == "sra":
            # Raw reads, not assembled genomes -- keep them out of
            # genome_dir so GenomeInputManager (which only looks for
            # .fa/.fasta/.fna) doesn't need to care, and so they aren't
            # mistaken for assemblies.
            reads_dir = genome_dir.parent / "reads"
            print(f"\nSearching SRA/ENA for up to {max_genomes} '{organism}' run(s)...")
            sra = SRA(organism, reads_dir, conda_env="genomepipe_tools")
            accessions = sra.download_limited(max_genomes, execute=True)
            print(f"Downloaded {len(accessions)} SRA run(s) into {reads_dir}: {', '.join(accessions)}")

        elif database == "uniprot":
            # Protein sequences, not assembled genomes -- same reasoning
            # as SRA above.
            proteins_dir = genome_dir.parent / "proteins"
            print(f"\nSearching UniProt for '{organism}' proteins...")
            uniprot = UniProt(organism, proteins_dir)
            output = uniprot.download(execute=True, max_results=max_genomes)
            print(f"Downloaded proteins into {output}.")

        else:
            print(f"\n'{database}' is not fully wired for automatic download yet -- skipping.")


def run_wizard(input_fn: InputFn = input) -> PipelineRunResult:
    organism = ask_organism(input_fn)
    # Suggest the organism's own slug as the project name, so by default
    # one organism == one folder. The user can still override it (e.g. two
    # separate projects on the same organism), but the common path no
    # longer depends on everyone typing the exact same spelling.
    project_name = ask_project_name(slugify_project_name(organism), input_fn)
    project_root = PROJECTS_DIR / project_name
    project_root.mkdir(parents=True, exist_ok=True)

    data_mode = ask_data_mode(input_fn)
    genome_ids: tuple[str, ...] | None = None

    if data_mode == "download":
        databases = ask_databases(input_fn)
        input_root = project_root / "input"
        describe_available_downloads(organism, databases, input_root / "genomes")
        genome_limit = ask_genome_count(input_fn)
        download_genomes(organism, databases, genome_limit, input_root / "genomes")
    else:
        input_root = ask_existing_input_root(project_root / "input", input_fn)
        found = GenomeInputManager(input_root / "genomes").discover()
        print(f"\n{len(found)} genome file(s) found in {input_root / 'genomes'}")
        # Real assembly-level breakdown from each file's own FASTA header
        # (see modules.qc.assembly_classification) -- reading only the
        # first header line per file, so this stays fast even for a real
        # 13,000+-genome folder.
        classifications = classify_genomes(found)
        level_summary = {level: 0 for level in LEVEL_ORDER}
        for c in classifications:
            level_summary[c.level] += 1
        for level in LEVEL_ORDER:
            if level_summary[level]:
                print(f"  - {LEVEL_LABELS[level]}: {level_summary[level]}")
        # Required, no "all" option -- a real existing-data folder on this
        # machine has 13,207 genomes; defaulting to "process everything
        # found" would silently try to annotate/screen all of them.
        genome_limit, genome_ids = ask_genome_selection(
            input_fn,
            count_prompt="How many of the found genomes should be processed? (a positive number, required): ",
            classifications=classifications,
        )

    output_root = project_root / "output"
    config_path = write_project_config(project_root, project_name, organism, input_root, output_root)

    stages = ask_selected_stages(input_fn)
    stage_kwargs = merge_stage_kwargs(stages)

    if "amr" in stages:
        # Only a name AMRFinderPlus itself supports (else amrfinder exits
        # with an error); database from Bakta's bundle when not installed.
        amr_database = resolve_amrfinder_database()
        stage_kwargs.setdefault("amr_database", amr_database)
        stage_kwargs.setdefault("amr_organism", resolve_amrfinder_organism(organism, amr_database))
        stage_kwargs.setdefault("amr_mutation_catalog", catalog_dir_for(organism))
    if "annotation_tool" in stage_kwargs:
        # Same per-project choice the webapp's Settings page saves.
        mode = load_annotation_mode(project_root)
        stage_kwargs["annotation_tool"] = mode.tool
        if mode.database is not None:
            stage_kwargs.setdefault("annotation_database", mode.database)
    if "toxin_antitoxin" in stages:
        # The Pfam-HMM layer only actually runs per genome if annotation
        # also produced a protein FASTA for it (see runner.py) -- safe to
        # always offer the path here even if "annotation" wasn't selected.
        stage_kwargs.setdefault("ta_pfam_db", TA_PFAM_DB_PATH)
    if "defense" in stages:
        # Same reasoning: the Cas/R-M Pfam layer needs annotation's
        # protein output, minced (CRISPR arrays) does not.
        stage_kwargs.setdefault("defense_pfam_db", TA_PFAM_DB_PATH)
    if "mobile_elements" in stages:
        # Same reasoning again: the IS/prophage Pfam layer needs
        # annotation's protein output, PlasmidFinder does not.
        stage_kwargs.setdefault("mge_pfam_db", TA_PFAM_DB_PATH)
    if "pfge" in stages:
        enzymes = ask_pfge_enzymes(input_fn)
        if enzymes:
            stage_kwargs["pfge_enzymes"] = enzymes
        else:
            print("No valid enzyme(s) selected -- PFGE simulation will be skipped.")
            stage_kwargs["execute_pfge"] = False

    print("\nRunning pipeline...\n")
    result = run_existing_project(config_path, limit=genome_limit, genome_ids=genome_ids, **stage_kwargs)

    print("\n=== Pipeline finished ===")
    print(result)
    print(f"\nOutputs: {output_root}")
    return result
