"""Phase-by-phase full pipeline run for the consolidated H. pylori project
(input/genomes/: 13,207 real downloaded genome files).

Unlike run.py (one blocking call), this runs one phase per
run_existing_project call, prints that phase's real result, and asks
before starting the next phase -- so you can watch each phase's output
before committing more compute to the next, and stop/resume across
sessions without losing anything already computed.

Run from the repository root, inside tmux/screen (this can span many
sessions over hours-to-days -- an interactive y/N prompt will not
survive a plain `nohup ... &` disconnect):

    tmux new -s genomepipe
    .venv/bin/python3 projects/helicobacter_pylori/run_full_pipeline_phased.py

Watch progress in another pane while a phase is running:

    tail -f projects/helicobacter_pylori/output/logs/pipeline.log

REAL GENOME SELECTION (computed once, cached to two plain text files next
to this script -- inspect them directly if you want to see exactly which
genome_ids are in each set):

1. Deduplication: 3,726 of the 13,207 real downloaded files turned out to
   be the SAME underlying NCBI assembly deposited under both a GenBank
   (GCA_) and a RefSeq (GCF_) accession -- two different genome_ids, so
   the pipeline's own exact-ID duplicate check does not catch them, but
   they are the same real genome. modules.qc.duplicates finds these real
   pairs and keeps one representative per pair (GCF/RefSeq preferred, it
   carries NCBI's extra curation) -> 9,481 truly unique real genomes.
   Left in, each pair is also a spurious near-zero-distance leaf pair in
   any tree built downstream, not just wasted annotation time.
2. Complete-Genome subset: of those 9,481, 1,526 are real, fully-closed
   `Complete Genome`-level assemblies (modules.qc.assembly_classification,
   the same real header-based classifier the interactive wizard uses).
   Phases 4 (phylogeny, IQ-TREE) and 5 (pangenomics, Panaroo) are scoped
   to just this subset: a core-genome alignment / pangenome is a single
   joint computation over however many genomes it is given -- unlike the
   per-genome phases, batching or more CPU threads do not help there, and
   this machine has 30GB RAM with no path to more. This is also not a
   pure compute-saving compromise: fragmented draft assemblies genuinely
   degrade core-alignment and gene-family-clustering accuracy on their
   own, independent of runtime.

Phases 1, 2, 3 (per-genome parts), 6, and 7 run over the full 9,481
deduplicated genomes -- nothing about those is restricted.

Phase 5 (Panaroo) in particular has never been run against a real
collection this size on this machine; even at 1,526 genomes on 30GB RAM
this is a genuine open question, not a guaranteed-to-finish case -- the
prompt before it says so again.

Phases NOT included here (documented, not silently dropped): Phase 16
(comparative/comparison_groups) and the epidemiology stage both need
several other stages' in-memory matrices/tree in the SAME
run_existing_project call as a real comparison_groups/epi_metadata
argument -- see manuscripts/case_study/run_case_study.py for how those
are computed from this project's real NCBI metadata and wired in for a
curated subset. Doing that honestly for the full deduplicated collection
needs its own decision about what grouping/metadata to use and is left
as a follow-up, not folded in here silently.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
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

PROJECT_ROOT = ROOT / "projects" / "helicobacter_pylori"
CONFIG = PROJECT_ROOT / "config" / "project.yaml"
GENOMES_ROOT = PROJECT_ROOT / "input" / "genomes"
BAKTA_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db"
TA_PFAM_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db" / "pfam.h3m"

NON_REDUNDANT_IDS_FILE = PROJECT_ROOT / "non_redundant_genome_ids.txt"
COMPLETE_GENOME_IDS_FILE = PROJECT_ROOT / "complete_genome_ids.txt"

GENOMEPIPE_TOOLS_ENV = "genomepipe_tools"
# 14 real cores on this machine (Intel Core Ultra 5 245K) -- leave a
# couple free for the OS and whatever else is running.
CPUS = 12

# H. pylori 26695, the classic, extremely well-characterized type-strain
# genome -- present in this project's own real collection, survives
# dedup as its GCF/RefSeq copy. A real, principled reference choice for
# variant calling rather than an arbitrary "first discovered" genome.
REFERENCE_GENOME_ID = "GCF_000008525.1_ASM852v1_genomic"


def _load_ids(path: Path) -> tuple[str, ...]:
    return tuple(line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip())


def compute_or_load_genome_selection() -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Returns (non_redundant_ids, complete_genome_ids); the second is
    always a subset of the first. Cached to disk after the first real
    computation -- re-running this script does not redo the real file
    scan/classification every time."""
    if NON_REDUNDANT_IDS_FILE.is_file() and COMPLETE_GENOME_IDS_FILE.is_file():
        return _load_ids(NON_REDUNDANT_IDS_FILE), _load_ids(COMPLETE_GENOME_IDS_FILE)

    print("Computing real genome selection (GCA/GCF dedup + assembly-level classification)...")
    genomes = GenomeInputManager(GENOMES_ROOT).discover()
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

    NON_REDUNDANT_IDS_FILE.write_text("\n".join(sorted(non_redundant_ids)) + "\n", encoding="utf-8")
    COMPLETE_GENOME_IDS_FILE.write_text("\n".join(sorted(complete_ids)) + "\n", encoding="utf-8")
    return non_redundant_ids, complete_ids


def _confirm(prompt: str) -> bool:
    answer = input(f"{prompt} [y/N]: ").strip().lower()
    return answer in ("y", "yes", "بله", "اره", "آره")


def _print_result(label: str, result) -> None:
    print(f"\n=== {label}: done ===")
    print(result)
    print()


def phase_1_annotation(full_ids: tuple[str, ...]) -> None:
    print(f"--- Phase 1/7: Annotation (Bakta) -- {len(full_ids)} real deduplicated genomes ---")
    result = run_existing_project(
        CONFIG,
        genome_ids=full_ids,
        cpus=CPUS,
        execute_annotation=True,
        annotation_tool="bakta",
        annotation_conda_env=GENOMEPIPE_TOOLS_ENV,
        annotation_database=BAKTA_DB_PATH,
    )
    _print_result("Phase 1 (annotation)", result)


def phase_2_fast_screens(full_ids: tuple[str, ...]) -> None:
    print(
        f"--- Phase 2/7: AMR + virulence + toxin-antitoxin + defense + mobile-elements "
        f"+ typing + plasmid/HGT -- {len(full_ids)} genomes ---"
    )
    result = run_existing_project(
        CONFIG,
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


def phase_3_variants(full_ids: tuple[str, ...], complete_ids: tuple[str, ...]) -> None:
    print(
        f"--- Phase 3/7: SNP / indel / core-genome variant calling (Snippy) -- "
        f"per-genome calls over {len(full_ids)} genomes, core-genome merge scoped "
        f"to the {len(complete_ids)} Complete-Genome subset (reference: {REFERENCE_GENOME_ID}) ---"
    )
    result = run_existing_project(
        CONFIG,
        genome_ids=full_ids,
        reuse_existing_annotation=True,
        annotation_tool="bakta",
        execute_variants=True,
        variants_conda_env="snippy_env",
        reference_genome_id=REFERENCE_GENOME_ID,
        variants_core_genome_ids=complete_ids,
    )
    _print_result("Phase 3 (variants)", result)


def phase_4_phylogeny(complete_ids: tuple[str, ...]) -> None:
    print(
        f"--- Phase 4/7: Phylogenomics (IQ-TREE) on the {len(complete_ids)}-genome "
        "Complete-Genome subset, via a SNP-only alignment (snp-sites). Still real, "
        "heavy work -- never run at this scale on this machine before. ---"
    )
    result = run_existing_project(
        CONFIG,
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


def phase_5_pangenomics(complete_ids: tuple[str, ...]) -> None:
    print(
        f"--- Phase 5/7: Pangenomics (Panaroo) on the {len(complete_ids)}-genome "
        "Complete-Genome subset -- UNVERIFIED AT THIS SCALE on this machine's 30GB "
        "RAM. Consider a smaller genome_ids subset instead before answering yes. ---"
    )
    result = run_existing_project(
        CONFIG,
        genome_ids=complete_ids,
        reuse_existing_annotation=True,
        annotation_tool="bakta",
        execute_pangenomics=True,
        pangenomics_conda_env="panaroo_env",
        cpus=CPUS,
    )
    _print_result("Phase 5 (pangenomics)", result)


def phase_6_pfge(full_ids: tuple[str, ...]) -> None:
    print(f"--- Phase 6/7: In silico PFGE simulation -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        CONFIG,
        genome_ids=full_ids,
        execute_pfge=True,
        pfge_enzymes=("NotI", "XbaI"),
    )
    _print_result("Phase 6 (PFGE)", result)


def phase_7_integration(full_ids: tuple[str, ...]) -> None:
    print(
        "--- Phase 7/7: Integrated multi-layer analysis -- a real, decoupled join "
        "over every earlier phase's own output files already on disk. ---"
    )
    result = run_existing_project(
        CONFIG,
        genome_ids=full_ids,
        execute_integration=True,
    )
    _print_result("Phase 7 (integration)", result)


def main() -> None:
    print(f"Project: {CONFIG}")
    full_ids, complete_ids = compute_or_load_genome_selection()
    print(f"Non-redundant genome set: {len(full_ids)} | Complete-Genome subset: {len(complete_ids)}\n")

    phases = (
        ("Phase 1: Annotation (Bakta)", lambda: phase_1_annotation(full_ids)),
        (
            "Phase 2: AMR/virulence/TA/defense/mobile-elements/typing/plasmid-HGT",
            lambda: phase_2_fast_screens(full_ids),
        ),
        ("Phase 3: Variant calling (Snippy)", lambda: phase_3_variants(full_ids, complete_ids)),
        ("Phase 4: Phylogenomics (IQ-TREE)", lambda: phase_4_phylogeny(complete_ids)),
        ("Phase 5: Pangenomics (Panaroo)", lambda: phase_5_pangenomics(complete_ids)),
        ("Phase 6: PFGE simulation", lambda: phase_6_pfge(full_ids)),
        ("Phase 7: Integrated multi-layer analysis", lambda: phase_7_integration(full_ids)),
    )

    print(f"{len(phases)} phases total. You will be asked before each one starts.\n")

    for index, (label, phase_fn) in enumerate(phases, 1):
        if index > 1:
            if not _confirm(f"ادامه بده {label}؟ / Continue to {label}?"):
                print("Stopped by user. Re-run this script later to pick up from here.")
                return
        phase_fn()

    print("All 7 phases complete.")


if __name__ == "__main__":
    main()
