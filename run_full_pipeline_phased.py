"""Stage-by-stage full pipeline run over a real, already-populated
project under projects/<name>/ -- names no project itself; it asks which
one to use.

Unlike run.py (one blocking call), this runs one real pipeline stage per
run_existing_project call -- 18 ordered analysis phases plus optional
Macrel AMP screening -- and prints that stage's real result before asking
to continue. You can watch each stage's output before committing more
compute to the next, and stop/resume across sessions without losing
anything already computed.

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
   interactive wizard uses) are further isolated. Phylogenomics
   (IQ-TREE) and Pangenomics (Panaroo) are scoped to just this subset:
   a core-genome alignment / pangenome is a single joint computation
   over however many genomes/taxa it is given -- unlike the per-genome
   stages, batching or more CPU threads do not help there. This is also
   not a pure compute-saving compromise: fragmented draft assemblies
   genuinely degrade core-alignment/gene-family-clustering accuracy on
   their own, independent of runtime.

Every other stage runs over the full deduplicated genome set -- nothing
about those is restricted.

Pangenomics (Panaroo) in particular has never been run against a real
collection this size on this machine; even at the Complete-Genome
subset's size on 30GB RAM this is a genuine open question, not a
guaranteed-to-finish case -- the prompt before it says so again.

Macrel AMP screening is an opt-in, independent phase. It runs on
standardized contigs, does not require annotation, and reports
computational candidates rather than experimentally validated activity.
"""

from __future__ import annotations

import argparse
import ast
import csv
import os
import signal
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from maintenance.usage import measure, report_last
from modules.core.config import ConfigError, build_context  # noqa: E402
from modules.core.runner import run_existing_project  # noqa: E402
from modules.docx_report import write_docx_report  # noqa: E402
from modules.project_report import collect_report_data, write_narrative_report  # noqa: E402
from modules.qc.assembly_classification import (  # noqa: E402
    LEVEL_COMPLETE,
    classify_genomes,
    genome_ids_by_level,
    summarize_by_level,
)
from modules.qc.duplicates import select_non_redundant_genome_ids  # noqa: E402
from modules.qc.input_manager import GenomeInputManager  # noqa: E402
from modules.annotation.modes import AnnotationMode, load_annotation_mode  # noqa: E402
# conda and the genomepipe_tools env must be on PATH (a run started from the app icon has no conda)
import os as _os
_extra = ["/home/ubuntu/miniforge3/bin", "/home/ubuntu/miniforge3/envs/genomepipe_tools/bin"]
_parts = _os.environ.get("PATH", "").split(":")
_os.environ["PATH"] = ":".join(_parts + [x for x in _extra if x not in _parts])
from modules.amr.amrfinder_support import resolve_amrfinder_database, resolve_amrfinder_organism  # noqa: E402
from modules.amr.point_mutations import catalog_dir_for, load_catalog  # noqa: E402
from modules.epidemiology.resistance_trends import run_resistance_trends  # noqa: E402
from modules.epidemiology.phylogeography import run_phylogeography  # noqa: E402
from modules.epidemiology.root_to_tip import run_temporal_signal
from modules.phylogenomics.population_structure import run_population_structure
from modules.phylogenomics.recombination import run_recombination_analysis  # noqa: E402
from modules.epidemiology.resistance_emergence import run_resistance_emergence  # noqa: E402
from modules.gwas.annotate_hits import run_hit_analysis  # noqa: E402
from modules.gwas.pyseer_screen import run_pyseer_gwas  # noqa: E402
from modules.manuscript.draft import run_manuscript_draft
from modules.manuscript.review_packet import build_packet  # noqa: E402
from modules.manuscript.figures import run_figures  # noqa: E402
from modules.ml_prediction.lof_validation import run_lof_validation
from modules.ml_prediction.protein_lm import run_protein_lm  # noqa: E402
from modules.epidemiology.sample_metadata import write_project_epi_metadata  # noqa: E402

PROJECTS_ROOT = ROOT / "projects"
TA_PFAM_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db" / "pfam.h3m"

GENOMEPIPE_TOOLS_ENV = "genomepipe_tools"
# Pilots on this machine (H. pylori, strict, 12 threads): 200 genomes 26 min,
# 400 genomes 81 min / 9.7 GiB anon peak (near the end) -- time ~n^1.66,
# memory ~n^0.9, so 1,525 genomes in one run would need ~32 GiB (> 22G cap).
# Two batches (~763, est. 17.5-20 GiB, ~4 h each) + panaroo-merge: one merge
# keeps the result closest to a single run (user choice 2026-10-30; a merge
# of 2 x 100 already lost ~10% of rare genes vs one run of the same 200).
PANAROO_BATCH_SIZE = 765
# panaroo-merge of 2 x 763 at -t 12 was OOM-killed at 27G + 4.9G swap
# (2026-10-31); each merge worker holds its own graph copy.
PANAROO_MERGE_THREADS = 4
# ...and it still OOM'd at 27G + 20G swap (2026-11-01): Panaroo cannot build
# ~1,500 genomes here, batched or not. PPanGGOLiN: 100 genomes 37 s / 0.95 GB.
PANGENOME_TOOL = "ppanggolin"
# Countries whose consumption figure is doubtful: phase 14 redoes the
# consumption association without each and reports it on its own. China:
# 0.52 macrolide DDD/1000/day in Klein et al. 2024 (IQVIA, likely hospital
# panel only) -- below Sweden -- with 1,304 genomes (user decision 2026-11-01).
CONSUMPTION_SENSITIVITY_EXCLUDE = ("China",)
# 14 real cores on this machine (Intel Core Ultra 5 245K) -- leave a
# couple free for the OS and whatever else is running.
CPUS = 12


# -------------------------------------------------
# Startup: project + reference-genome selection
# -------------------------------------------------

def _discover_project_candidates() -> list[tuple[str, Path, int]]:
    """Real projects under projects/<name>/ that have a real
    config/project.yaml and at least one real genome file --
    (project_name, project_root, real_genome_file_count). Counts genomes
    at the project's own real configured input path (build_context,
    the same resolution run_existing_project itself uses -- an absolute
    path outside the project folder is honored, not just the
    conventional input/genomes/ layout), not a hardcoded location."""
    candidates: list[tuple[str, Path, int]] = []
    if not PROJECTS_ROOT.is_dir():
        return candidates
    for project_dir in sorted(p for p in PROJECTS_ROOT.iterdir() if p.is_dir()):
        config_path = project_dir / "config" / "project.yaml"
        if not config_path.is_file():
            continue
        try:
            input_root = build_context(config_path).input_root
        except ConfigError:
            input_root = project_dir / "input" / "genomes"
        genome_count = len(GenomeInputManager(input_root).discover())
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
    genomes = GenomeInputManager(build_context(project_root / "config" / "project.yaml").input_root).discover()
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
# Stages -- one per real pipeline analysis module, in the same order as
# the pipeline's own roadmap. Split from the earlier 7 batched "phases"
# per explicit request: each stage is its own separately-launchable,
# separately-tracked unit, not grouped for engineering convenience.
#
# Every stage except Plasmid & HGT needs at most reuse_existing_annotation
# (already real, disk-based, no re-running Bakta) to run independently.
# Plasmid & HGT genuinely needs Mobile Elements' real hits in the SAME
# call (runner.py has no disk-based reuse for that yet) -- rather than
# building a fourth reuse mechanism right now, it re-runs the real,
# fast Mobile Elements screen internally too. That is real, correct,
# duplicate compute (seconds-to-low-minutes per genome, unlike Bakta),
# not a shortcut that skips or fakes anything.
# -------------------------------------------------

def _annotation_mode(config: Path) -> AnnotationMode:
    """The project's chosen annotator + database (webapp Settings);
    config is <project>/config/project.yaml."""
    return load_annotation_mode(config.parents[1])


def stage_annotation(config: Path, full_ids: tuple[str, ...]) -> None:
    mode = _annotation_mode(config)
    print(f"--- Annotation ({mode.label}) -- {len(full_ids)} real deduplicated genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        execute_annotation=True,
        # This stage alone can genuinely take weeks over a large
        # collection -- if the run is interrupted (machine restart,
        # closed terminal) and this script is simply re-run, only
        # genomes that don't already have valid real output get
        # (re-)annotated; already-done ones are skipped, not redone.
        skip_existing_annotation=True,
        annotation_tool=mode.tool,
        annotation_conda_env=GENOMEPIPE_TOOLS_ENV,
        annotation_database=mode.database,
    )
    _print_result("Annotation", result)


def _project_organism(config: Path) -> str:
    return build_context(config).organism


def refresh_epi_metadata(config: Path, full_ids: tuple[str, ...]) -> None:
    """Collection year + country from the project's own metadata files,
    joined onto genome_ids (output/epidemiology/epi_metadata.tsv) -- cheap,
    so refreshed before AMR trends and before integration."""
    rows = write_project_epi_metadata(config.parents[1], full_ids)
    dated = sum(1 for r in rows if r.decimal_year is not None)
    placed = sum(1 for r in rows if r.country)
    print(f"Sample metadata: {len(rows)}/{len(full_ids)} genomes have year or country "
          f"(year: {dated}, country: {placed}).")


def stage_amr(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- AMR Genomics -- {len(full_ids)} genomes ---")
    organism = _project_organism(config)
    database = resolve_amrfinder_database()
    amrfinder_organism = resolve_amrfinder_organism(organism, database)
    catalog = catalog_dir_for(organism)
    print(f"AMRFinderPlus database: {database or 'NOT FOUND (set GENOMEPIPE_AMRFINDER_DB)'}; "
          f"--organism: {amrfinder_organism or 'none (not in AMRFinderPlus list)'}; "
          f"mutation catalog: {catalog.name if catalog else 'none for this organism'}")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        reuse_existing_annotation=True,
        annotation_tool=_annotation_mode(config).tool,
        execute_amr=True,
        amr_conda_env=GENOMEPIPE_TOOLS_ENV,
        amr_organism=amrfinder_organism,
        amr_database=database,
        amr_extra_abricate_databases=("card",),
        amr_mutation_catalog=catalog,
        # Resumable: genomes whose per-genome AMR output already exists are
        # not re-screened after an interruption.
        reuse_existing_amr=True,
    )
    _print_result("AMR", result)
    stage_resistance_trends(config, full_ids)


def stage_resistance_trends(config: Path, full_ids: tuple[str, ...]) -> None:
    """Prevalence by drug class x country x year + trend/projection, from
    AMR output already on disk (see modules/epidemiology/resistance_trends.py)."""
    refresh_epi_metadata(config, full_ids)
    summary = run_resistance_trends(config.parents[1] / "output")
    print(f"Resistance trends: {summary.genomes_with_time_and_place}/{summary.genomes_screened} screened genomes "
          f"have year + country; drug classes: {', '.join(summary.drug_classes) or 'none'}; "
          f"projection year {summary.projection_year}; output: {summary.output_dir}")


def stage_virulence(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- Virulence & Pathogenicity -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        reuse_existing_annotation=True,
        annotation_tool=_annotation_mode(config).tool,
        reuse_existing_outputs=True,
        execute_virulence=True,
        virulence_conda_env=GENOMEPIPE_TOOLS_ENV,
        islandpath_conda_env="islandpath_env",
    )
    _print_result("Virulence", result)


def stage_toxin_antitoxin(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- Toxin-Antitoxin Systems -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        reuse_existing_annotation=True,
        annotation_tool=_annotation_mode(config).tool,
        reuse_existing_outputs=True,
        execute_toxin_antitoxin=True,
        ta_conda_env=GENOMEPIPE_TOOLS_ENV,
        ta_pfam_db=TA_PFAM_DB_PATH,
    )
    _print_result("Toxin-Antitoxin", result)


def stage_defense(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- CRISPR-Cas, Restriction-Modification & Defense Systems -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        reuse_existing_annotation=True,
        annotation_tool=_annotation_mode(config).tool,
        reuse_existing_outputs=True,
        execute_defense=True,
        defense_conda_env=GENOMEPIPE_TOOLS_ENV,
        defense_pfam_db=TA_PFAM_DB_PATH,
    )
    _print_result("Defense (CRISPR-Cas/R-M)", result)


def stage_mobile_elements(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- Mobile Genetic Elements -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        reuse_existing_annotation=True,
        annotation_tool=_annotation_mode(config).tool,
        reuse_existing_outputs=True,
        execute_mobile_elements=True,
        mge_conda_env=GENOMEPIPE_TOOLS_ENV,
        mge_pfam_db=TA_PFAM_DB_PATH,
    )
    _print_result("Mobile Elements", result)


def stage_typing(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- MLST Genotyping -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        reuse_existing_outputs=True,
        execute_typing=True,
        mlst_conda_env="mlst_env",
    )
    _print_result("Typing (MLST)", result)


def stage_variants(
    config: Path, full_ids: tuple[str, ...], complete_ids: tuple[str, ...], reference_genome_id: str
) -> None:
    print(
        f"--- SNP / Indel / Core-genome Variant Calling (Snippy) -- "
        f"per-genome calls over {len(full_ids)} genomes, core-genome merge scoped "
        f"to the {len(complete_ids)}-genome Complete-Genome subset (reference: {reference_genome_id}) ---"
    )
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        reuse_existing_annotation=True,
        annotation_tool=_annotation_mode(config).tool,
        execute_variants=True,
        variants_conda_env="snippy_env",
        reference_genome_id=reference_genome_id,
        variants_core_genome_ids=complete_ids,
        reuse_existing_outputs=True,
    )
    _print_result("Variants", result)


def stage_phylogeny(config: Path, complete_ids: tuple[str, ...]) -> None:
    print(
        f"--- Phylogenomics & Lineage Analysis (IQ-TREE) on the {len(complete_ids)}-genome "
        "Complete-Genome subset, via a SNP-only alignment (snp-sites). Still real, "
        "heavy work -- never run at this scale on this machine before. ---"
    )
    result = run_existing_project(
        config,
        genome_ids=complete_ids,
        reuse_existing_variants=True,
        execute_phylogeny=True,
        phylogeny_use_snp_sites=True,
        # snp-sites lives only in snippy_env; runner builds SnpSitesConfig from this.
        variants_conda_env="snippy_env",
        phylogeny_conda_env="iqtree_env",
        # ~1,500 genomes x ~300k SNP sites needs ~49 GB unrestricted (OOM on
        # 30 GB). ModelFinder's fast tree ignores -mem, so the model is fixed;
        # -mem 12G with 12 threads still passed 22 GB, hence 6G and 4 threads.
        phylogeny_model="GTR+G4",
        phylogeny_memory_limit="6G",
        phylogeny_threads=4,
        # No lineage_distance_threshold / cluster_distance_threshold default
        # exists across bacteria (see README) -- set explicitly if wanted.
    )
    _print_result("Phylogenomics", result)


def stage_plasmid_hgt(config: Path, full_ids: tuple[str, ...]) -> None:
    print(
        f"--- Plasmid & Horizontal Gene Transfer Analysis -- {len(full_ids)} genomes "
        "(re-screens Mobile Elements internally -- see module docstring above) ---"
    )
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        reuse_existing_annotation=True,
        annotation_tool=_annotation_mode(config).tool,
        reuse_existing_outputs=True,
        execute_mobile_elements=True,
        mge_conda_env=GENOMEPIPE_TOOLS_ENV,
        mge_pfam_db=TA_PFAM_DB_PATH,
        execute_plasmid_hgt=True,
    )
    _print_result("Plasmid & HGT", result)


def stage_pangenomics(config: Path, complete_ids: tuple[str, ...]) -> None:
    print(
        f"--- Pangenomics ({PANGENOME_TOOL}) on the {len(complete_ids)}-genome Complete-Genome subset ---"
    )
    result = run_existing_project(
        config,
        genome_ids=complete_ids,
        reuse_existing_annotation=True,
        annotation_tool=_annotation_mode(config).tool,
        execute_pangenomics=True,
        pangenomics_conda_env="panaroo_env",
        pangenomics_batch_size=PANAROO_BATCH_SIZE,
        pangenomics_merge_threads=PANAROO_MERGE_THREADS,
        pangenomics_tool=PANGENOME_TOOL,
        cpus=CPUS,
    )
    _print_result("Pangenomics", result)


def stage_pfge(config: Path, full_ids: tuple[str, ...]) -> None:
    print(f"--- In Silico PFGE Simulation -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        execute_pfge=True,
        pfge_enzymes=("NotI", "XbaI"),
    )
    _print_result("PFGE", result)


def stage_integration(config: Path, full_ids: tuple[str, ...]) -> None:
    print(
        "--- Integrated Multi-layer Analysis -- a real, decoupled join "
        "over every earlier stage's own output files already on disk. ---"
    )
    refresh_epi_metadata(config, full_ids)
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        execute_integration=True,
    )
    _print_result("Integration", result)


# Order matches the pipeline's own real roadmap order. Epidemiology and
# Comparative Association are deliberately not included -- both need a
# real comparison_groups/epi_metadata argument computed from this
# project's own metadata in the SAME call as several other stages'
# in-memory matrices (see manuscripts/case_study/run_case_study.py for
# how that's done for a curated subset); doing that honestly for the
# full collection needs its own decision about what grouping/metadata
# to use, left as a documented follow-up rather than folded in silently.
PHASE_LABELS = {
    1: "Annotation",
    2: "AMR Genomics",
    3: "Virulence & Pathogenicity",
    4: "Toxin-Antitoxin Systems",
    5: "CRISPR-Cas & Defense Systems",
    6: "Mobile Genetic Elements",
    7: "MLST Genotyping",
    8: "Variant Calling (Snippy)",
    9: "Phylogenomics (IQ-TREE)",
    10: "Plasmid & HGT Analysis",
    11: "Pangenomics (Panaroo)",
    12: "PFGE Simulation",
    13: "Integrated Multi-layer Analysis",
    14: "Resistance Emergence & Spread",
    15: "Population-aware GWAS (pyseer)",
    16: "Protein Language Model (ESM-2)",
    17: "Recombination (Gubbins)",
    18: "Manuscript Draft",
    19: "Antimicrobial Peptide Candidates (Macrel)",
}


def stage_resistance_emergence(config: Path, full_ids: tuple[str, ...]) -> None:
    """Independent origins vs clonal spread of each resistance determinant
    on the tree, plus the optional country-level antibiotic-consumption link
    (modules/epidemiology/resistance_emergence.py). Reads output on disk.

    Population structure runs FIRST and here rather than in the phylogeny
    phase, for two reasons: it needs the sampling metadata this stage has
    just refreshed in order to test its groups against geography, and every
    geographic claim the phases below make has to be read against the
    sampling bias it reports."""
    refresh_epi_metadata(config, full_ids)
    structure_summary = run_population_structure(config.parents[1])
    if structure_summary is not None:
        lineage = structure_summary.lineage
        print(f"Population structure: {structure_summary.tips} genome(s) in the tree -- "
              + (f"{lineage.groups} lineage(s), silhouette {lineage.silhouette:.3f}, "
                 f"largest holds {lineage.largest_group}" if lineage else
                 "no defensible grouping found")
              + f"; {structure_summary.chaining}")
        for row in structure_summary.concordance:
            print(f"  {row.level}: adjusted Rand vs continent {row.adjusted_rand:.3f}, "
                  f"purity {row.purity:.3f} -- {row.verdict}")
        print(f"  sampling bias: {structure_summary.countries_dropped} of "
              f"{structure_summary.countries_total} countries are absent from the tree "
              f"entirely -- see {structure_summary.output_dir / 'sampling_bias.tsv'}")
    summary = run_resistance_emergence(config.parents[1], sensitivity_exclude=CONSUMPTION_SENSITIVITY_EXCLUDE)
    print(f"Resistance emergence: {summary.determinants} determinant(s) on the tree -- "
          f"{summary.clonal} clonal spread, {summary.repeated} repeated emergence; "
          f"consumption association rows: {summary.consumption_classes}; output: {summary.output_dir}")
    signal = run_temporal_signal(config.parents[1])
    if signal is not None:
        print(f"Temporal signal: {signal.dated_tips} dated genome(s) over "
              f"{signal.sampling_span_years} years, slope {signal.slope_per_year:.2e}/year, "
              f"R2 {signal.r_squared:.3f} -- {signal.verdict}")
    geography = run_phylogeography(config.parents[1])
    structure = geography.structure
    print(f"Phylogeography: {geography.determinants} determinant(s) -- {geography.local} local emergence, "
          f"{geography.cross_border} cross-border spread"
          + (f"; the tree needs {structure.country_changes} country changes against "
             f"{structure.expected_changes_random} when countries are shuffled "
             f"(ratio {structure.changes_ratio}, p {structure.p_structured})" if structure else "")
          + f"; output: {geography.output_dir}")


def stage_gwas(config: Path) -> None:
    """pyseer LMM: unitigs (or pangenome genes) x genotypic resistance per
    drug class, corrected with the tree (modules/gwas/pyseer_screen.py),
    then where the hits land and whether each arose once or repeatedly
    (modules/gwas/annotate_hits.py)."""
    log = lambda message: print(message, flush=True)  # noqa: E731
    project_root = config.parents[1]
    summary = run_pyseer_gwas(project_root, conda_env="pyseer_env", cpus=CPUS, log=log)
    print(f"GWAS: {summary.phenotypes} phenotype(s) tested, {summary.hits} significant gene(s); "
          f"output: {summary.output_dir}")
    catalog_dir = catalog_dir_for(_project_organism(config))
    if catalog_dir is None:
        print("GWAS annotation: no mutation catalog for this organism -- hits left unannotated.")
        return
    annotation = run_hit_analysis(project_root, load_catalog(catalog_dir), cpus=CPUS,
                                  conda_env=GENOMEPIPE_TOOLS_ENV, log=log)
    print(f"GWAS annotation: {annotation.hits} hit(s), {annotation.known_site_hits} on a catalogued site; "
          f"lineage test on {annotation.lineage_tested} top hit(s), {annotation.clonal} clonal; "
          f"output: {annotation.output_dir}")


def stage_protein_lm(config: Path, full_ids: tuple[str, ...]) -> None:
    """ESM-2 scores for missense changes in the mutation catalog's
    loss-of-function genes (modules/ml_prediction/protein_lm.py)."""
    catalog_dir = catalog_dir_for(_project_organism(config))
    if catalog_dir is None:
        print("Protein LM: no mutation catalog for this organism -- nothing to score.")
        return
    summary = run_protein_lm(config.parents[1], load_catalog(catalog_dir), full_ids,
                             blast_conda_env=GENOMEPIPE_TOOLS_ENV, esm_conda_env="esm_env")
    print(f"Protein LM: {summary.genomes} genome(s), genes {', '.join(summary.genes)}; "
          f"{summary.missense_lof} damaging-missense call(s); output: {summary.output_dir}")
    # The scores mean nothing on their own; where measured phenotypes exist,
    # hold the calls against them rather than asserting them.
    validation = run_lof_validation(config.parents[1])
    if validation is None:
        print("  no measured phenotype for this class -- calls left unvalidated")
    else:
        best = max(validation.rows, key=lambda r: r.ppv)
        print(f"  validated against {validation.genomes} measured {validation.drug_class} "
              f"phenotype(s): best predictor '{best.predictor}' reaches PPV {best.ppv:.2f}, "
              f"specificity {best.specificity:.2f} (p {best.p_value:.2g})")


def stage_recombination(config: Path) -> None:
    """Gubbins on the whole-genome core alignment, then the independent-origins
    test re-run on the recombination-filtered tree
    (modules/phylogenomics/recombination.py).

    Its own phase, and deliberately late, because it is the most expensive
    step in the pipeline: Gubbins rebuilds the tree on every iteration, so on
    a collection of this size it runs for many hours. Everything before it
    stands on its own; this phase says whether the tree-based claims survive
    recombination, which for a recombining species is the first question a
    reviewer asks."""
    print("--- Recombination (Gubbins) -- this phase runs for hours to days on a large alignment ---")
    result = run_recombination_analysis(config.parents[1], threads=CPUS,
                                        log=lambda m: print(m, flush=True))
    if result.summary is None:
        print("Recombination: no Gubbins output to summarise -- see output/recombination/gubbins.log")
        return
    s = result.summary
    print(f"Recombination: {s.blocks} imported block(s) over {s.branches} branch(es); "
          f"r/m {s.r_over_m}; {s.recombinant_sites} of {s.alignment_sites} sites "
          f"({s.recombinant_fraction:.1%}) called recombinant -- {s.verdict}")
    if result.comparison:
        print(f"  independent origins re-tested on the filtered tree: "
              f"{result.survived} determinant(s) survive the correction, {result.changed} change")


def stage_manuscript(config: Path) -> None:
    """The paper itself, as far as the data decides it: Methods, Results and
    Limitations from the other stages' real output, with a review mark
    (1-3) on every passage a human must settle
    (modules/manuscript/draft.py)."""
    figures = run_figures(config.parents[1])
    print(f"Manuscript figures: {len(figures.written)} drawn"
          + (f", {len(figures.skipped)} skipped for missing input" if figures.skipped else "")
          + f"; output: {figures.output_dir}")
    summary = run_manuscript_draft(config.parents[1])
    marks = summary.marks_by_level
    print(f"Manuscript: {summary.headings} section heading(s), {summary.numbers} number(s) with sources, "
          f"review marks: {marks[3]} critical, {marks[2]} methodological, {marks[1]} to verify; "
          f"output: {summary.output_dir}")
    print("  by kind: " + ", ".join(f"{kind} {count}" for kind, count in summary.marks_by_kind.items()
                                    if count))
    # Assembled by run_manuscript_draft itself, so it is never a run behind.
    packet = build_packet(config.parents[1])
    if packet is not None:
        if packet.missing and packet.missing[0].startswith("packet held"):
            print(f"  review packet: {packet.missing[0]} -- clear "
                  f"{packet.packet_dir / 'review_findings.tsv'} to rebuild it")
        else:
            print(f"  review packet: {packet.evidence_files} evidence file(s) for draft "
                  f"{packet.fingerprint}; read {packet.packet_dir / 'README.md'} to review it")


def stage_antimicrobial_peptides(config: Path, full_ids: tuple[str, ...]) -> None:
    """Predict AMP candidates directly from the standardized genome contigs."""
    print(f"--- Antimicrobial Peptide Candidates (Macrel) -- {len(full_ids)} genomes ---")
    result = run_existing_project(
        config,
        genome_ids=full_ids,
        cpus=CPUS,
        execute_antimicrobial_peptides=True,
        amp_conda_env="macrel_env",
        reuse_existing_outputs=True,
    )
    print(
        f"AMP screening: {result.antimicrobial_peptides_screened} genome(s), "
        f"{result.antimicrobial_peptide_candidates_found} candidate(s), "
        f"{result.antimicrobial_peptides_failed} failure(s); "
        f"output: {config.parents[1] / 'output' / 'antimicrobial_peptides'}"
    )


def _build_phase_functions(
    config: Path, full_ids: tuple[str, ...], complete_ids: tuple[str, ...], reference_genome_id: str | None
) -> dict[int, "callable[[], None]"]:
    return {
        1: lambda: stage_annotation(config, full_ids),
        2: lambda: stage_amr(config, full_ids),
        3: lambda: stage_virulence(config, full_ids),
        4: lambda: stage_toxin_antitoxin(config, full_ids),
        5: lambda: stage_defense(config, full_ids),
        6: lambda: stage_mobile_elements(config, full_ids),
        7: lambda: stage_typing(config, full_ids),
        8: lambda: stage_variants(config, full_ids, complete_ids, reference_genome_id),
        9: lambda: stage_phylogeny(config, complete_ids),
        10: lambda: stage_plasmid_hgt(config, full_ids),
        11: lambda: stage_pangenomics(config, complete_ids),
        12: lambda: stage_pfge(config, full_ids),
        13: lambda: stage_integration(config, full_ids),
        14: lambda: stage_resistance_emergence(config, full_ids),
        15: lambda: stage_gwas(config),
        16: lambda: stage_protein_lm(config, full_ids),
        17: lambda: stage_recombination(config),
        18: lambda: stage_manuscript(config),
        19: lambda: stage_antimicrobial_peptides(config, full_ids),
    }


def regenerate_project_report(project_root: Path) -> None:
    """Rebuilds this project's narrative txt + bilingual docx report from
    whatever real output actually exists on disk right now -- called
    right after each real phase completes (both the non-interactive
    --phase path the webapp uses, and the interactive multi-phase loop
    below), so the SAME report file grows to cover more phases as they
    finish rather than a new file being created per run. Best-effort:
    a report-writing problem must never take down a real phase run that
    already succeeded."""
    try:
        data = collect_report_data(project_root)
        report_dir = project_root / "output" / "report"
        write_narrative_report(data, report_dir / f"{project_root.name}_report.txt")
        write_docx_report(data, report_dir / f"{project_root.name}_report.docx")
    except Exception as exc:  # noqa: BLE001 -- best-effort, never fails an already-successful phase
        print(f"(could not regenerate the project report: {exc})")


def pipeline_pid_from_argv(
    pid: int, argv: list[str], current_pid: int, script: str = "run_full_pipeline_phased.py"
) -> int | None:
    """Return a real Python process running ``script``, not a shell mentioning it."""
    if pid == current_pid or not argv or not Path(argv[0]).name.startswith("python"):
        return None
    script_name = Path(script).name
    if any(Path(argument).name == script_name for argument in argv[1:]):
        return pid
    return None


def pipeline_pid_from_pgrep(output: str, current_pid: int,
                            script: str = "run_full_pipeline_phased.py") -> int | None:
    """Find a matching process from ``pgrep -af`` output using its real argv.

    pgrep joins argv with spaces, which is ambiguous when the interpreter or
    script path itself contains spaces. Read each candidate's NUL-delimited
    /proc cmdline instead of splitting that display string.
    """
    for line in output.splitlines():
        pid_text, _, _ = line.strip().partition(" ")
        if not pid_text.isdigit() or int(pid_text) == current_pid:
            continue
        pid = int(pid_text)
        try:
            raw_argv = Path(f"/proc/{pid}/cmdline").read_bytes().split(b"\0")
        except OSError:
            continue
        argv = [os.fsdecode(argument) for argument in raw_argv if argument]
        found = pipeline_pid_from_argv(pid, argv, current_pid, script)
        if found is not None:
            return found
    return None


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
            ["pgrep", "-af", "run_full_pipeline_phased.py"],
            capture_output=True, text=True, timeout=5,
        ).stdout
    except (subprocess.SubprocessError, FileNotFoundError):
        return None
    return pipeline_pid_from_pgrep(output, os.getpid())


def running_pipeline_phase(pid: int) -> int | None:
    """The phase a running --phase/--phases process is working on, read from
    its real command line. Single-job phases (9 IQ-TREE, 11 Panaroo, ...) log
    no per-genome X/Y progress lines, so the log alone cannot tell the
    dashboard which phase is live. For --phases, returns the first listed one
    (best effort -- the log still wins once a later phase logs progress)."""
    try:
        argv = Path(f"/proc/{pid}/cmdline").read_bytes().decode(errors="replace").split("\0")
    except OSError:
        return None
    for flag in ("--phase", "--phases"):
        if flag in argv and argv.index(flag) + 1 < len(argv):
            first = argv[argv.index(flag) + 1].split(",")[0].strip()
            return int(first) if first.isdigit() else None
    return None


def stop_running_pipeline() -> tuple[bool, str]:
    """Stops the real, currently-running run_full_pipeline_phased.py
    process AND its real child process (e.g. Bakta) -- execute_plan()
    runs the external tool via a blocking subprocess.run(), so killing
    only the Python parent would orphan an expensive real tool run,
    leaving it going invisibly in the background rather than actually
    stopping.

    Uses a real process-group kill only when the target genuinely is its
    own group leader (true for a run the web UI itself launched, via
    start_new_session=True) -- for a run started directly in a user's
    own terminal (part of that shell's process group), a group kill
    would risk taking down the shell too, so it instead finds and kills
    the target's real child processes individually, then the target
    itself."""
    pid = find_running_pipeline_pid()
    if pid is None:
        return False, "Nothing is currently running."

    try:
        is_own_group_leader = os.getpgid(pid) == pid
    except ProcessLookupError:
        return False, "That process is already gone."

    try:
        if is_own_group_leader:
            os.killpg(pid, signal.SIGTERM)
        else:
            child_output = subprocess.run(
                ["pgrep", "-P", str(pid)], capture_output=True, text=True, timeout=5,
            ).stdout
            for child_pid in (int(p) for p in child_output.split() if p.strip().isdigit()):
                try:
                    os.kill(child_pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
            os.kill(pid, signal.SIGTERM)
    except ProcessLookupError:
        return False, "That process is already gone."

    return True, f"Sent a stop signal to PID {pid} (and its real child process, if any)."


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

    if phase == 8 and not reference_genome_id:
        raise SystemExit("Variant Calling requires a reference genome_id.")

    existing_pid = find_running_pipeline_pid()
    if existing_pid is not None:
        raise SystemExit(
            f"Another run_full_pipeline_phased.py process is already running "
            f"(PID {existing_pid}) -- refusing to start a second one."
        )

    full_ids, complete_ids = compute_or_load_genome_selection(project_root)
    phase_functions = _build_phase_functions(config, full_ids, complete_ids, reference_genome_id)
    print(f"Project: {project_root.name} | {PHASE_LABELS[phase]}")
    with measure(project_root, PHASE_LABELS[phase]):
        phase_functions[phase]()
    regenerate_project_report(project_root)


def run_selected_phases_noninteractive(
    project_name: str, phases: list[int], reference_genome_id: str | None
) -> None:
    """Entry point for --project/--phases (plural): runs exactly the
    given phases, with the manuscript last, in ONE process -- for the webapp's
    per-phase checkboxes (default: every phase checked; unchecking one
    excludes it from this run). Each phase still gets its own real
    run_existing_project call underneath (unchanged from --phase), so
    each is independently resumable/interruptible exactly like today --
    the only difference from launching them one at a time is not having
    to click Continue N times, and (since modules.core.qc_cache) QC
    re-validation is only ever slow for the FIRST phase in the batch;
    every phase after that reuses the same now-warm cache."""
    project_root = PROJECTS_ROOT / project_name
    if not project_root.is_dir():
        raise SystemExit(f"No such project directory: {project_root}")
    config = project_root / "config" / "project.yaml"
    if not config.is_file():
        raise SystemExit(f"No config found at: {config}")

    if not phases:
        raise SystemExit("No phases selected.")
    unknown = [p for p in phases if p not in PHASE_LABELS]
    if unknown:
        raise SystemExit(f"Unknown phase number(s): {unknown}")
    if 8 in phases and not reference_genome_id:
        raise SystemExit("Variant Calling requires a reference genome_id.")

    existing_pid = find_running_pipeline_pid()
    if existing_pid is not None:
        raise SystemExit(
            f"Another run_full_pipeline_phased.py process is already running "
            f"(PID {existing_pid}) -- refusing to start a second one."
        )

    full_ids, complete_ids = compute_or_load_genome_selection(project_root)
    phase_functions = _build_phase_functions(config, full_ids, complete_ids, reference_genome_id)
    print(f"Project: {project_root.name} | {len(phases)} selected phase(s): "
          f"{', '.join(PHASE_LABELS[p] for p in report_last(phases))}")
    for phase in report_last(phases):
        print(f"--- {PHASE_LABELS[phase]} ---")
        with measure(project_root, PHASE_LABELS[phase]):
            phase_functions[phase]()
        regenerate_project_report(project_root)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--project", help="Project name under projects/ -- runs non-interactively with --phase")
    parser.add_argument("--reference", help="Reference genome_id -- only required for --phase 8 (Variant Calling)")
    parser.add_argument(
        "--phase", type=int, choices=sorted(PHASE_LABELS), help="Run exactly this phase, non-interactively, then exit"
    )
    parser.add_argument(
        "--phases", help='Comma-separated phase numbers to run in order, e.g. "1,2,5" -- non-interactively, then exit'
    )
    args = parser.parse_args()

    if args.phase is not None:
        if not args.project:
            parser.error("--phase requires --project")
        run_single_phase_noninteractive(args.project, args.phase, args.reference)
        return

    if args.phases is not None:
        if not args.project:
            parser.error("--phases requires --project")
        try:
            phases = [int(p) for p in args.phases.split(",") if p.strip()]
        except ValueError:
            parser.error(f"--phases must be comma-separated integers, got: {args.phases!r}")
        run_selected_phases_noninteractive(args.project, phases, args.reference)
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
    if not _confirm("\nStart with these settings?"):
        print("Stopped before starting.")
        return

    phase_functions = _build_phase_functions(config, full_ids, complete_ids, reference_genome_id)
    print(f"\n{len(phase_functions)} phases total. You will be asked before each one starts.\n")

    for index in report_last(phase_functions):
        if index > 1:
            if not _confirm(f"ادامه بده {PHASE_LABELS[index]}؟ / Continue to {PHASE_LABELS[index]}?"):
                print("Stopped by user. Re-run this script later to pick up from here.")
                return
        with measure(project_root, PHASE_LABELS[index]):
            phase_functions[index]()
        regenerate_project_report(project_root)

    print(f"All {len(phase_functions)} stages complete.")


if __name__ == "__main__":
    main()
