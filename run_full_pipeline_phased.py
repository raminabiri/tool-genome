"""Phase-by-phase full pipeline run over a real, already-populated
project under projects/<name>/ -- names no project itself; it asks which
one to use.

Unlike run.py (one blocking call), this runs one phase per
run_existing_project call, prints that phase's real result, and asks
before starting the next phase -- so you can watch each phase's output
before committing more compute to the next, and stop/resume across
sessions without losing anything already computed.

Run from the repository root, inside tmux/screen (this can span many
sessions over hours-to-days -- an interactive y/N prompt will not
survive a plain `nohup ... &` disconnect):

    tmux new -s genomepipe
    .venv/bin/python3 run_full_pipeline_phased.py

Watch progress in another pane while a phase is running:

    tail -f projects/<name>/output/logs/pipeline.log

STARTUP FLOW: the script scans projects/ for real candidates (a
config/project.yaml plus at least one real genome file), lists them, and
asks which to run -- nothing about the project is hardcoded. It then
computes (or loads a prior real run's cached) genome selection and a
suggested reference genome, prints everything it resolved, and asks for
one final confirmation before Phase 1 starts.

REAL GENOME SELECTION (computed once per project, cached to two plain
text files inside that project's own folder -- inspect them directly if
you want to see exactly which genome_ids are in each set):

1. Deduplication: NCBI-deposited collections can contain the SAME
   underlying assembly under both a GenBank (GCA_) and a RefSeq (GCF_)
   accession -- two different genome_ids, so the pipeline's own exact-ID
   duplicate check does not catch them, but they are the same real
   genome. modules.qc.duplicates finds these real pairs and keeps one
   representative per pair (GCF/RefSeq preferred, it carries NCBI's
   extra curation). Left in, each pair is also a spurious near-zero-
   distance leaf pair in any tree built downstream, not just wasted
   annotation time. (Verified on this project's own real ~13,200-genome
   H. pylori collection: 3,726 such pairs -- 9,481 truly unique genomes,
   not 13,207.)
2. Complete-Genome subset: of the deduplicated set, genomes at a real,
   fully-closed `Complete Genome` assembly level (modules.qc.
   assembly_classification, the same real header-based classifier the
   interactive wizard uses) are further isolated. Phases 4 (phylogeny,
   IQ-TREE) and 5 (pangenomics, Panaroo) are scoped to just this subset:
   a core-genome alignment / pangenome is a single joint computation
   over however many genomes/taxa it is given -- unlike the per-genome
   phases, batching or more CPU threads do not help there. This is also
   not a pure compute-saving compromise: fragmented draft assemblies
   genuinely degrade core-alignment/gene-family-clustering accuracy on
   their own, independent of runtime.

Phases 1, 2, 3 (per-genome parts), 6, and 7 run over the full
deduplicated genome set -- nothing about those is restricted.

Phase 5 (Panaroo) in particular has never been run against a real
collection this size on this machine; even at the Complete-Genome
subset's size on 30GB RAM this is a genuine open question, not a
guaranteed-to-finish case -- the prompt before it says so again.

Phases NOT included here (documented, not silently dropped): Phase 16
(comparative/comparison_groups) and the epidemiology stage both need
several other stages' in-memory matrices/tree in the SAME
run_existing_project call as a real comparison_groups/epi_metadata
argument -- see manuscripts/case_study/run_case_study.py for how those
are computed from this project's real NCBI metadata and wired in for a
curated subset. Doing that honestly for a full deduplicated collection
needs its own decision about what grouping/metadata to use and is left
as a follow-up, not folded in here silently.
"""

from __future__ import annotations

import argparse
import ast
import csv
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from modules.core.runner import run_existing_project  # noqa: E402
from modules.qc.assembly_classification import (  # noqa: E402
    LEVEL_COMPLETE,
    classify_genomes,
    genome_ids_by_level,
    summarize_by_level,
)
from modules.qc.duplicates import select_non_redundant_genome_ids  # noqa: E402
from modules.qc.input_manager import GenomeInputManager  # noqa: E402

PROJECTS_ROOT = ROOT / "projects"
BAKTA_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db"
TA_PFAM_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db" / "pfam.h3m"

GENOMEPIPE_TOOLS_ENV = "genomepipe_tools"
# 14 real cores on this machine (Intel Core Ultra 5 245K) -- leave a
# couple free for the OS and whatever else is running.
CPUS = 12


# -------------------------------------------------
# Startup: project + reference-genome selection
# -------------------------------------------------

def _discover_project_candidates() -> list[tuple[str, Path, int]]:
    """Real projects under projects/<name>/ that have a real
    config/project.yaml and at least one real genome file --
    (project_name, project_root, real_genome_file_count)."""
    candidates: list[tuple[str, Path, int]] = []
    if not PROJECTS_ROOT.is_dir():
        return candidates
    for project_dir in sorted(p for p in PROJECTS_ROOT.iterdir() if p.is_dir()):
        config_path = project_dir / "config" / "project.yaml"
        if not config_path.is_file():
            continue
        genome_count = len(GenomeInputManager(project_dir / "input" / "genomes").discover())
        candidates.append((project_dir.name, project_dir, genome_count))
    return candidates


def select_project() -> Path:
    candidates = [c for c in _discover_project_candidates() if c[2] > 0]
    if not candidates:
        raise SystemExit(f"No project under {PROJECTS_ROOT} has any real genome files yet.")

    print("Real projects found:")
    for index, (name, _, count) in enumerate(candidates, 1):
        print(f"  {index}. {name}  ({count} real genome files)")

    if len(candidates) == 1:
        name, project_root, count = candidates[0]
        if _confirm(f"Only one real project found: {name} ({count} genomes). Use it?"):
            return project_root
        raise SystemExit("No project selected.")

    while True:
        choice = input(f"Pick a project [1-{len(candidates)}]: ").strip()
        if choice.isdigit() and 1 <= int(choice) <= len(candidates):
            return candidates[int(choice) - 1][1]
        print("Invalid choice, try again.")


def _suggest_reference_candidates(project_root: Path, complete_ids: tuple[str, ...]) -> list[str]:
    """Real NCBI-designated reference/representative genomes (this
    project's own real metadata CSV, when one exists, via its
    refseq_category field) restricted to genome_ids actually in the
    Complete-Genome subset -- falls back to the first few Complete-
    Genome ids if no metadata file exists or nothing is tagged, rather
    than guessing at a "best" genome from sequence content alone."""
    metadata_csv = project_root / "input" / "metadata" / "metadata_all.csv"
    tagged: list[str] = []
    if metadata_csv.is_file():
        with metadata_csv.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                try:
                    info = ast.literal_eval(row.get("assembly_info", "{}"))
                except (ValueError, SyntaxError):
                    continue
                if not isinstance(info, dict):
                    continue
                if info.get("refseq_category") not in ("reference genome", "representative genome"):
                    continue
                accession = row.get("accession", "")
                tagged.extend(gid for gid in complete_ids if gid.startswith(f"{accession}_"))
    if tagged:
        return tagged
    return list(complete_ids[:10])


def select_reference_genome(project_root: Path, complete_ids: tuple[str, ...]) -> str:
    suggestions = _suggest_reference_candidates(project_root, complete_ids)
    print("Reference genome suggestions (used for variant calling / phylogeny):")
    for index, genome_id in enumerate(suggestions, 1):
        print(f"  {index}. {genome_id}")

    while True:
        choice = input(
            f"Pick a reference [1-{len(suggestions)}], or type a genome_id directly: "
        ).strip()
        if choice.isdigit() and 1 <= int(choice) <= len(suggestions):
            return suggestions[int(choice) - 1]
        if choice in complete_ids:
            return choice
        print("Invalid choice, try again.")


def compute_or_load_genome_selection(project_root: Path) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Returns (non_redundant_ids, complete_genome_ids); the second is
    always a subset of the first. Cached to disk (inside the chosen
    project's own folder) after the first real computation -- re-running
    this script does not redo the real file scan/classification."""
    non_redundant_file = project_root / "non_redundant_genome_ids.txt"
    complete_ids_file = project_root / "complete_genome_ids.txt"

    if non_redundant_file.is_file() and complete_ids_file.is_file():
        return _load_ids(non_redundant_file), _load_ids(complete_ids_file)

    print("Computing real genome selection (GCA/GCF dedup + assembly-level classification)...")
    genomes = GenomeInputManager(project_root / "input" / "genomes").discover()
    print(f"  discovered: {len(genomes)} real genome files")

    non_redundant_ids = select_non_redundant_genome_ids(genomes)
    print(
        f"  after real GCA/GCF dedup: {len(non_redundant_ids)} unique genomes "
        f"({len(genomes) - len(non_redundant_ids)} redundant-pair files excluded)"
    )

    non_redundant_set = set(non_redundant_ids)
    non_redundant_genomes = tuple(g for g in genomes if g.genome_id in non_redundant_set)
    classifications = classify_genomes(non_redundant_genomes)
    print("  assembly-level breakdown (post-dedup):", summarize_by_level(classifications))
    complete_ids = genome_ids_by_level(classifications, LEVEL_COMPLETE)
    print(f"  Complete Genome subset: {len(complete_ids)} genomes")

    non_redundant_file.write_text("\n".join(sorted(non_redundant_ids)) + "\n", encoding="utf-8")
    complete_ids_file.write_text("\n".join(sorted(complete_ids)) + "\n", encoding="utf-8")
    return non_redundant_ids, complete_ids


def _load_ids(path: Path) -> tuple[str, ...]:
    return tuple(line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip())


def _confirm(prompt: str) -> bool:
    answer = input(f"{prompt} [y/N]: ").strip().lower()
    return answer in ("y", "yes", "بله", "اره", "آره")


def _print_result(label: str, result) -> None:
    print(f"\n=== {label}: done ===")
    print(result)
    print()


# -------------------------------------------------
# Phases
# -------------------------------------------------

def phase_1_annotation(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- Phase 1/7: Annotation (Bakta) -- {len(full_ids)} real deduplicated genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        execute_annotation=True,
        # This phase alone can genuinely take weeks over a large
        # collection -- if the run is interrupted (machine restart,
        # closed terminal) and this script is simply re-run, only
        # genomes that don't already have valid real output get
        # (re-)annotated; already-done ones are skipped, not redone.
        skip_existing_annotation=True,
        annotation_tool="bakta",
        annotation_conda_env=GENOMEPIPE_TOOLS_ENV,
        annotation_database=BAKTA_DB_PATH,
    )
    _print_result("Phase 1 (annotation)", result)


def phase_2_fast_screens(config: Path, full_ids: tuple[str, ...]) -> None:
    print(
        f"--- Phase 2/7: AMR + virulence + toxin-antitoxin + defense + mobile-elements "
        f"+ typing + plasmid/HGT -- {len(full_ids)} genomes ---"
    )
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        reuse_existing_annotation=True,
        annotation_tool="bakta",
        execute_amr=True,
        amr_conda_env=GENOMEPIPE_TOOLS_ENV,
        amr_extra_abricate_databases=("card",),
        execute_virulence=True,
        virulence_conda_env=GENOMEPIPE_TOOLS_ENV,
        islandpath_conda_env="islandpath_env",
        execute_toxin_antitoxin=True,
        ta_conda_env=GENOMEPIPE_TOOLS_ENV,
        ta_pfam_db=TA_PFAM_DB_PATH,
        execute_defense=True,
        defense_conda_env=GENOMEPIPE_TOOLS_ENV,
        defense_pfam_db=TA_PFAM_DB_PATH,
        execute_mobile_elements=True,
        mge_conda_env=GENOMEPIPE_TOOLS_ENV,
        mge_pfam_db=TA_PFAM_DB_PATH,
        execute_typing=True,
        mlst_conda_env="mlst_env",
        execute_plasmid_hgt=True,
    )
    _print_result("Phase 2 (fast per-genome screens + plasmid/HGT)", result)


def phase_3_variants(
    config: Path, full_ids: tuple[str, ...], complete_ids: tuple[str, ...], reference_genome_id: str
) -> None:
    print(
        f"--- Phase 3/7: SNP / indel / core-genome variant calling (Snippy) -- "
        f"per-genome calls over {len(full_ids)} genomes, core-genome merge scoped "
        f"to the {len(complete_ids)}-genome Complete-Genome subset (reference: {reference_genome_id}) ---"
    )
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        reuse_existing_annotation=True,
        annotation_tool="bakta",
        execute_variants=True,
        variants_conda_env="snippy_env",
        reference_genome_id=reference_genome_id,
        variants_core_genome_ids=complete_ids,
    )
    _print_result("Phase 3 (variants)", result)


def phase_4_phylogeny(config: Path, complete_ids: tuple[str, ...]) -> None:
    print(
        f"--- Phase 4/7: Phylogenomics (IQ-TREE) on the {len(complete_ids)}-genome "
        "Complete-Genome subset, via a SNP-only alignment (snp-sites). Still real, "
        "heavy work -- never run at this scale on this machine before. ---"
    )
    result = run_existing_project(
        config,
        genome_ids=complete_ids,
        reuse_existing_variants=True,
        execute_phylogeny=True,
        phylogeny_use_snp_sites=True,
        phylogeny_conda_env="iqtree_env",
        phylogeny_threads=CPUS,
        # No lineage_distance_threshold / cluster_distance_threshold default
        # exists across bacteria (see README) -- set explicitly if wanted.
    )
    _print_result("Phase 4 (phylogeny)", result)


def phase_5_pangenomics(config: Path, complete_ids: tuple[str, ...]) -> None:
    print(
        f"--- Phase 5/7: Pangenomics (Panaroo) on the {len(complete_ids)}-genome "
        "Complete-Genome subset -- UNVERIFIED AT THIS SCALE on this machine's 30GB "
        "RAM. Consider a smaller genome_ids subset instead before answering yes. ---"
    )
    result = run_existing_project(
        config,
        genome_ids=complete_ids,
        reuse_existing_annotation=True,
        annotation_tool="bakta",
        execute_pangenomics=True,
        pangenomics_conda_env="panaroo_env",
        cpus=CPUS,
    )
    _print_result("Phase 5 (pangenomics)", result)


def phase_6_pfge(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- Phase 6/7: In silico PFGE simulation -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        execute_pfge=True,
        pfge_enzymes=("NotI", "XbaI"),
    )
    _print_result("Phase 6 (PFGE)", result)


def phase_7_integration(config: Path, full_ids: tuple[str, ...]) -> None:
    print(
        "--- Phase 7/7: Integrated multi-layer analysis -- a real, decoupled join "
        "over every earlier phase's own output files already on disk. ---"
    )
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        execute_integration=True,
    )
    _print_result("Phase 7 (integration)", result)


PHASE_LABELS = {
    1: "Phase 1: Annotation (Bakta)",
    2: "Phase 2: AMR/virulence/TA/defense/mobile-elements/typing/plasmid-HGT",
    3: "Phase 3: Variant calling (Snippy)",
    4: "Phase 4: Phylogenomics (IQ-TREE)",
    5: "Phase 5: Pangenomics (Panaroo)",
    6: "Phase 6: PFGE simulation",
    7: "Phase 7: Integrated multi-layer analysis",
}


def _build_phase_functions(
    config: Path, full_ids: tuple[str, ...], complete_ids: tuple[str, ...], reference_genome_id: str | None
) -> dict[int, "callable[[], None]"]:
    return {
        1: lambda: phase_1_annotation(config, full_ids),
        2: lambda: phase_2_fast_screens(config, full_ids),
        3: lambda: phase_3_variants(config, full_ids, complete_ids, reference_genome_id),
        4: lambda: phase_4_phylogeny(config, complete_ids),
        5: lambda: phase_5_pangenomics(config, complete_ids),
        6: lambda: phase_6_pfge(config, full_ids),
        7: lambda: phase_7_integration(config, full_ids),
    }


def find_running_pipeline_pid() -> int | None:
    """A real, currently-running run_full_pipeline_phased.py process --
    scanned directly from the live process table (not a lock file),
    since the very first such process (started from a terminal before
    any lock-file mechanism existed) never wrote one. Used both by this
    script's own non-interactive --phase mode and by webapp/app.py
    before offering to launch a phase, so a run started either way is
    always visible to the other."""
    try:
        output = subprocess.run(
            ["pgrep", "-f", "run_full_pipeline_phased.py"],
            capture_output=True, text=True, timeout=5,
        ).stdout
    except (subprocess.SubprocessError, FileNotFoundError):
        return None
    current_pid = os.getpid()
    other_pids = [int(p) for p in output.split() if p.strip().isdigit() and int(p) != current_pid]
    return other_pids[0] if other_pids else None


def run_single_phase_noninteractive(
    project_name: str, phase: int, reference_genome_id: str | None
) -> None:
    """Entry point for --project/--phase: runs exactly one phase with no
    prompts, for webapp/app.py (or any other caller) to launch as a
    detached subprocess. Refuses to start if another instance of this
    script is already running anywhere -- two phases writing into the
    same project's output/ at once is real data corruption risk, not a
    hypothetical one."""
    project_root = PROJECTS_ROOT / project_name
    if not project_root.is_dir():
        raise SystemExit(f"No such project directory: {project_root}")
    config = project_root / "config" / "project.yaml"
    if not config.is_file():
        raise SystemExit(f"No config found at: {config}")

    if phase == 3 and not reference_genome_id:
        raise SystemExit("Phase 3 (variants) requires a reference genome_id.")

    existing_pid = find_running_pipeline_pid()
    if existing_pid is not None:
        raise SystemExit(
            f"Another run_full_pipeline_phased.py process is already running "
            f"(PID {existing_pid}) -- refusing to start a second one."
        )

    full_ids, complete_ids = compute_or_load_genome_selection(project_root)
    phase_functions = _build_phase_functions(config, full_ids, complete_ids, reference_genome_id)
    print(f"Project: {project_root.name} | {PHASE_LABELS[phase]}")
    phase_functions[phase]()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--project", help="Project name under projects/ -- runs non-interactively with --phase")
    parser.add_argument("--reference", help="Reference genome_id -- only required for --phase 3")
    parser.add_argument(
        "--phase", type=int, choices=sorted(PHASE_LABELS), help="Run exactly this phase, non-interactively, then exit"
    )
    args = parser.parse_args()

    if args.phase is not None:
        if not args.project:
            parser.error("--phase requires --project")
        run_single_phase_noninteractive(args.project, args.phase, args.reference)
        return

    # Interactive flow (default): asks project, reference, and confirms
    # before each phase in order.
    project_root = select_project()
    config = project_root / "config" / "project.yaml"
    print(f"\nProject: {project_root.name}  (config: {config})\n")

    full_ids, complete_ids = compute_or_load_genome_selection(project_root)
    reference_genome_id = select_reference_genome(project_root, complete_ids)

    print("\nResolved settings:")
    print(f"  Project:                {project_root.name}")
    print(f"  Non-redundant genomes:  {len(full_ids)}")
    print(f"  Complete-Genome subset: {len(complete_ids)}")
    print(f"  Reference genome:       {reference_genome_id}")
    if not _confirm("\nStart Phase 1 with these settings?"):
        print("Stopped before starting.")
        return

    phase_functions = _build_phase_functions(config, full_ids, complete_ids, reference_genome_id)
    print(f"\n{len(phase_functions)} phases total. You will be asked before each one starts.\n")

    for index in sorted(phase_functions):
        if index > 1:
            if not _confirm(f"ادامه بده {PHASE_LABELS[index]}؟ / Continue to {PHASE_LABELS[index]}?"):
                print("Stopped by user. Re-run this script later to pick up from here.")
                return
        phase_functions[index]()

    print("All 7 phases complete.")


if __name__ == "__main__":
    main()
