from __future__ import annotations

import csv
from dataclasses import dataclass
import time
from datetime import datetime, timezone
from pathlib import Path

from .config import build_context
from .data_mode import require_existing_input
from .logging import configure_logging, get_logger
from .qc_cache import QCCacheEntry, append_qc_cache_entry, cache_path as qc_cache_path_for, load_qc_cache
from .qc_pipeline import QCPipeline, QCPipelineResult

from modules.qc.input_manager import GenomeInputManager, select_genomes_by_ids
from modules.qc.qc_report import GenomeQCRecord, write_qc_report
from modules.validation.benchmarking import StageTiming, write_benchmark_report
from modules.validation.run_store import record_run
from modules.annotation.engine import (
    AnnotationEngine,
    AnnotationEngineConfig,
)
from modules.annotation.executor import AnnotationRunResult, execute_plan
from modules.annotation.manifest import (
    create_annotation_manifest,
    save_annotation_manifest,
)
from modules.annotation.output_summary import (
    build_summary_row,
    merge_annotation_summary,
    write_annotation_summary,
)
from modules.annotation.output_validator import validate_annotation_output
from modules.annotation.annotation_qc import (
    AnnotationQCCriteria,
    assess_annotation_quality,
)
from modules.annotation.gene_catalog import build_gene_catalog, write_gene_catalog, parse_gff_genes
from modules.annotation.streaming import stream_annotation_outputs
from modules.annotation.functional_annotation import (
    build_functional_annotations,
    write_functional_annotations,
)
from modules.annotation.functional_category import (
    build_functional_category_summaries,
    write_functional_category_summary,
)
from modules.amr.screen import AMRScreenConfig, execute_amr_screen, plan_amr_screen
from modules.amr.point_mutations import calls_to_hits, load_catalog, screen_genome, write_all_site_calls
from modules.amr.hits import (
    build_amr_genotype_matrix,
    build_amr_report,
    parse_amrfinder_tsv,
    write_amr_genotype_matrix,
    write_amr_hits,
    write_amr_report,
)
from modules.amr.association import assess_amr_phenotype_association, write_amr_association
from modules.amr.abricate_screen import (
    AbricateScreenConfig,
    execute_abricate_screen,
    parse_abricate_tsv,
    plan_abricate_screen,
)
from modules.amr.mechanism_keywords import (
    screen_gene_catalog_for_mechanisms,
    write_mechanism_hits,
)
from modules.antimicrobial_peptides.hits import parse_amp_predictions, write_amp_candidates
from modules.antimicrobial_peptides.screen import (
    AMPScreenConfig,
    execute_amp_screen,
    plan_amp_screen,
)
from modules.virulence.hits import (
    build_virulence_gene_matrix,
    build_virulence_report,
    parse_vfdb_tsv,
    write_virulence_gene_matrix,
    write_virulence_hits,
    write_virulence_report,
)
from modules.virulence.pathogenicity_islands import (
    IslandPathConfig,
    execute_islandpath,
    parse_islandpath_output,
    plan_islandpath,
    write_pathogenicity_islands,
)
from modules.virulence.profile_comparison import (
    compare_virulence_groups,
    compute_pairwise_similarity,
    write_pairwise_similarity,
    write_virulence_group_association,
)
from modules.toxin_antitoxin.database import TADatabaseConfig, prepare_reference_database
from modules.toxin_antitoxin.screen import TAScreenConfig, execute_ta_screen, plan_ta_screen
from modules.toxin_antitoxin.hits import parse_ta_blast_tsv, write_ta_hits
from modules.toxin_antitoxin.pfam_screen import (
    PfamTAScreenConfig,
    execute_pfam_ta_screen,
    extract_ta_hmm_subset,
    parse_pfam_ta_domtblout,
    plan_pfam_ta_screen,
    resolve_pfam_hits_to_ta_hits,
)
from modules.toxin_antitoxin.pairing import (
    build_ta_matrix,
    build_ta_report,
    pair_toxin_antitoxin,
    write_ta_matrix,
    write_ta_pairs,
    write_ta_report,
)
from modules.utils.profile_comparison import (
    compare_groups as compare_ta_groups,
    write_group_association as write_ta_group_association,
)
from modules.utils.step_reuse import StepReuse
from modules.utils.pfam_hmm import (
    HmmScanConfig,
    execute_hmmscan,
    extract_hmm_subset,
    parse_domtblout,
    plan_hmmscan,
)
from modules.defense.cas_domains import CAS_PFAM_DOMAINS
from modules.defense.rm_domains import RM_PFAM_DOMAINS
from modules.defense.crispr_screen import (
    MincedConfig,
    execute_minced,
    parse_minced_gff,
    plan_minced,
    write_crispr_arrays,
)
from modules.defense.profile import (
    build_defense_matrix,
    build_defense_profile,
    write_defense_matrix,
    write_defense_report,
)
from modules.utils.profile_comparison import (
    compare_groups as compare_defense_groups,
    write_group_association as write_defense_group_association,
)
from modules.mobile_elements.is_domains import IS_PFAM_DOMAINS
from modules.mobile_elements.prophage_domains import PROPHAGE_PFAM_DOMAINS
from modules.mobile_elements.plasmid_screen import (
    parse_plasmidfinder_tsv,
    write_plasmid_hits,
)
from modules.mobile_elements.profile import (
    build_mobile_element_matrix,
    build_mobile_element_profile,
    write_mobile_element_matrix,
    write_mobile_element_report,
)
from modules.utils.profile_comparison import (
    compare_groups as compare_mge_groups,
    write_group_association as write_mge_group_association,
)
from modules.typing.mlst_screen import (
    MLSTConfig,
    execute_mlst,
    parse_mlst_tsv,
    plan_mlst,
    write_mlst_calls,
)
from modules.typing.mlst_qc import assess_mlst_quality
from modules.genome_comparison.snippy_screen import (
    SnippyConfig,
    SnippyResult,
    execute_snippy,
    parse_snps_txt,
    plan_snippy,
    prune_snippy_output,
    unpacked_core_inputs,
    write_variant_summary,
)
from modules.genome_comparison.snippy_core import (
    SnippyCoreConfig,
    execute_snippy_core,
    parse_core_txt,
    plan_snippy_core,
    write_core_genome_stats,
)
from modules.genome_comparison.variant_qc import VariantQCCriteria, assess_variant_quality
from modules.genome_comparison.snp_sites import (
    SnpSitesConfig,
    execute_snp_sites,
    parse_constant_sites,
    plan_snp_sites,
)
from modules.phylogenomics.iqtree_screen import (
    IQTreeConfig,
    execute_iqtree,
    parse_best_fit_model,
    plan_iqtree,
)
from modules.phylogenomics.tree_analysis import (
    build_lineage_assignments,
    load_tree,
    write_lineage_assignments,
)
from modules.phylogenomics.phylogeny_qc import PhylogenyQCCriteria, assess_phylogeny_quality
from modules.plasmid_hgt.plasmid_classification import (
    build_plasmid_classification,
    build_plasmid_network,
    write_plasmid_classification,
    write_plasmid_network,
)
from modules.plasmid_hgt.gene_association import (
    associate_amr_hits_with_plasmids,
    associate_genes_with_plasmids,
    associate_virulence_hits_with_plasmids,
    identify_plasmid_contigs,
    write_plasmid_associations,
)
from modules.plasmid_hgt.hgt_detection import (
    detect_hgt_candidates,
    load_contig_sequences,
    write_hgt_candidates,
)
from modules.epidemiology.metadata import build_epi_metadata, write_epi_metadata
from modules.epidemiology.outbreak_cluster import build_cluster_epi_summary, write_cluster_epi_summary
from modules.epidemiology.transmission_analysis import (
    find_transmission_candidates,
    write_transmission_candidates,
)
from modules.epidemiology.root_to_tip import (
    build_root_to_tip_points,
    compute_root_to_tip_distances,
    fit_root_to_tip_regression,
    write_root_to_tip_points,
)
from modules.epidemiology.epidemiology_report import build_epidemiology_report, write_epidemiology_report
from modules.pangenomics.panaroo_screen import PanarooConfig, execute_panaroo, execute_panaroo_batched, plan_panaroo
from modules.pangenomics.ppanggolin_screen import PpanggolinConfig, execute_ppanggolin
from modules.pangenomics.pangenome_stats import (
    parse_summary_statistics,
    render_pangenome_stats_svg,
    write_pangenome_stats,
)
from modules.pangenomics.gene_presence_absence import (
    classify_pangenome_genes,
    find_unique_genes,
    parse_presence_absence_rtab,
    write_gene_classifications,
    write_unique_genes,
)
from modules.qc.assembly_classification import LEVEL_COMPLETE, classify_assembly
from modules.pfge.enzyme_digest import digest_genome, write_fragment_results
from modules.pfge.gel_diagram import render_gel_batches
from modules.pfge.pattern_comparison import group_by_pattern, write_pattern_groups
from modules.utils.profile_comparison import compare_groups, write_group_association
from modules.comparative.multiple_testing import correct_p_values, write_corrected_p_values
from modules.comparative.stratified_analysis import (
    build_strata,
    mantel_haenszel_test,
    write_mantel_haenszel_results,
)
from modules.integration.data_model import build_integrated_rows, write_integrated_rows
from modules.integration.cross_layer_association import (
    cross_layer_associations,
    write_cross_layer_associations,
)
from modules.integration.interpretation_report import (
    build_interpretation_report,
    write_interpretation_report,
)


@dataclass(frozen=True)
class PipelineRunResult:
    project: str
    discovered: int
    valid: int
    qc_pass: int
    qc_fail: int
    filtered_pass: int = 0
    standardized: int = 0
    annotation_plans: int = 0
    annotation_success: int = 0
    annotation_failed: int = 0
    annotation_qc_pass: int = 0
    annotation_qc_fail: int = 0
    gene_catalog_entries: int = 0
    functional_annotation_entries: int = 0
    functional_category_genomes: int = 0
    amr_screened: int = 0
    amr_genes_found: int = 0
    amr_extended_hits_found: int = 0
    amr_failed: int = 0
    point_mutation_hits_found: int = 0
    mechanism_hits_found: int = 0
    antimicrobial_peptides_screened: int = 0
    antimicrobial_peptide_candidates_found: int = 0
    antimicrobial_peptides_failed: int = 0
    virulence_screened: int = 0
    virulence_genes_found: int = 0
    pathogenicity_islands_found: int = 0
    ta_screened: int = 0
    ta_pairs_found: int = 0
    crispr_arrays_found: int = 0
    cas_genomes_with_hits: int = 0
    rm_genomes_with_hits: int = 0
    plasmid_genomes_found: int = 0
    is_genomes_with_hits: int = 0
    prophage_genomes_with_hits: int = 0
    typing_screened: int = 0
    mlst_calls_found: int = 0
    typing_qc_pass: int = 0
    typing_qc_fail: int = 0
    variants_screened: int = 0
    variants_found: int = 0
    core_genome_genomes: int = 0
    variant_qc_pass: int = 0
    variant_qc_fail: int = 0
    phylogeny_built: bool = False
    phylogeny_taxa: int = 0
    lineages_assigned: int = 0
    clusters_assigned: int = 0
    phylogeny_qc_passed: bool | None = None
    plasmid_classified_genomes: int = 0
    plasmid_borne_genes_found: int = 0
    plasmid_borne_amr_found: int = 0
    plasmid_borne_virulence_found: int = 0
    hgt_candidates_found: int = 0
    plasmid_network_edges: int = 0
    epi_genomes_dated: int = 0
    epi_clusters_summarized: int = 0
    transmission_candidates_found: int = 0
    root_to_tip_r_squared: float | None = None
    pangenome_genomes: int = 0
    core_genes_found: int = 0
    soft_core_genes_found: int = 0
    shell_genes_found: int = 0
    cloud_genes_found: int = 0
    unique_genes_found: int = 0
    pfge_genomes_digested: int = 0
    pfge_fragments_found: int = 0
    pfge_pattern_groups_found: int = 0
    pfge_gel_images_written: int = 0
    comparative_associations_found: int = 0
    comparative_significant_after_correction: int = 0
    stratified_associations_found: int = 0
    integrated_genomes: int = 0
    cross_layer_associations_tested: int = 0
    provenance: int = 0


def run_existing_project(
    config_path: Path,
    limit: int | None = None,
    genome_ids: tuple[str, ...] | None = None,
    annotation_tool: str = "bakta",
    cpus: int = 1,
    annotation_conda_env: str | None = None,
    annotation_database: Path | None = None,
    execute_annotation: bool = False,
    # A real annotation run over a large collection can genuinely span
    # days and be interrupted (machine restart, terminal closed). Without
    # this, re-running execute_annotation=True over the same genome_ids
    # would re-invoke Bakta/Prokka on genomes already successfully
    # annotated -- which errors (they refuse to overwrite an --outdir
    # they already own) -- redoing nothing useful and blocking the
    # genomes that still need to run. When True, each genome's real
    # existing output is checked first (the same execution-free
    # validation reuse_existing_annotation uses); already-valid genomes
    # are skipped (not re-run, original manifest left untouched), and
    # only the remaining genomes are actually annotated.
    skip_existing_annotation: bool = False,
    # For a phase-by-phase, multi-call run over the same project (annotate
    # in one call, pause, then screen AMR/virulence/etc. in later calls
    # without re-annotating): set this True on those later calls instead
    # of execute_annotation, so annotation-derived layers below (AMR
    # mechanism screening, virulence's IslandPath, the TA/defense/mobile-
    # element Pfam layers, pangenomics, the variants-stage GenBank
    # reference) still get real, already-computed data rather than
    # silently running empty. Ignored if execute_annotation is also True.
    reuse_existing_annotation: bool = False,
    annotation_qc_criteria: AnnotationQCCriteria | None = None,
    gene_catalog_feature_types: tuple[str, ...] = ("CDS",),
    execute_amr: bool = False,
    amr_conda_env: str | None = None,
    amr_organism: str | None = None,
    amr_database: Path | None = None,
    amr_phenotypes: dict[str, bool] | None = None,
    amr_extra_abricate_databases: tuple[str, ...] = (),
    amr_mutation_catalog: Path | None = None,
    reuse_existing_amr: bool = False,
    execute_antimicrobial_peptides: bool = False,
    amp_conda_env: str | None = None,
    # Phases 3-7 (virulence, TA, defense, mobile elements, MLST): skip a
    # genome's tool run when an earlier run already completed it (see
    # modules/utils/step_reuse.py), so a crash/reboot resumes the phase.
    reuse_existing_outputs: bool = False,
    execute_virulence: bool = False,
    virulence_conda_env: str | None = None,
    virulence_database: str = "vfdb",
    virulence_groups: dict[str, bool] | None = None,
    islandpath_conda_env: str | None = None,
    islandpath_executable: str = "islandpath",
    execute_toxin_antitoxin: bool = False,
    ta_conda_env: str | None = None,
    ta_types: tuple[str, ...] = ("type_II",),
    ta_min_identity: float = 50.0,
    ta_max_pair_distance: int = 300,
    ta_groups: dict[str, bool] | None = None,
    # Complementary HMM-based layer (more sensitive to divergent/novel TA
    # systems than the literal-sequence BLAST above). Opt-in via a real
    # Pfam-A HMM database path (e.g. the one already bundled for Bakta
    # annotation); skipped entirely if not given. Also needs annotation to
    # have produced a protein FASTA + gene catalog for the genome.
    ta_pfam_db: Path | None = None,
    ta_pfam_max_evalue: float = 1e-5,
    execute_defense: bool = False,
    defense_conda_env: str | None = None,
    defense_pfam_db: Path | None = None,
    # Stricter than the TA Pfam layer's 1e-5: real-data testing (a genuine
    # Streptococcus pyogenes Cas9, verified at ~1e-69) also surfaced 3
    # unrelated genes weakly cross-matching the small "Cas3-like_C_2"
    # domain fragment at ~1e-9, each on a different locus -- enough to
    # falsely call "Type I present" alongside the real Type II. 1e-10
    # keeps the real Cas9 hit (many orders of magnitude stronger) while
    # excluding that class of borderline cross-reactivity.
    cas_max_evalue: float = 1e-10,
    rm_max_evalue: float = 1e-10,
    defense_groups: dict[str, bool] | None = None,
    execute_mobile_elements: bool = False,
    mge_conda_env: str | None = None,
    mge_pfam_db: Path | None = None,
    is_max_evalue: float = 1e-10,
    prophage_max_evalue: float = 1e-10,
    mge_groups: dict[str, bool] | None = None,
    execute_typing: bool = False,
    mlst_conda_env: str | None = None,
    mlst_scheme: str | None = None,
    execute_variants: bool = False,
    variants_conda_env: str | None = None,
    # The reference genome for SNP/indel calling is always one of the
    # caller's own accepted input genomes, never a hardcoded species
    # reference -- defaults to the first accepted genome if not given.
    reference_genome_id: str | None = None,
    # Real per-genome variant calling (each accepted genome vs the
    # reference) is embarrassingly parallel and scales fine to a large
    # collection. snippy-core's merge into ONE core-genome alignment does
    # not -- it is a single joint operation over however many genome
    # directories it is given, same class of cost as pangenome/phylogeny
    # construction. When set, only genomes in this set feed that merge
    # (still must have a successful per-genome snippy run), letting the
    # per-genome step run over everything while the alignment (and
    # anything built from it, like phylogeny) stays scoped to a smaller,
    # deliberately chosen subset. None (default) keeps prior behavior:
    # every successful genome feeds the merge.
    variants_core_genome_ids: tuple[str, ...] | None = None,
    variants_mincov: int = 10,
    variants_minfrac: float = 0.0,
    variants_minqual: float = 100.0,
    variants_mapqual: int = 60,
    variants_basequal: int = 13,
    variant_qc_criteria: VariantQCCriteria | None = None,
    # Same phase-by-phase pattern as reuse_existing_annotation: a prior
    # call already ran variant calling for real and wrote snippy-core's
    # core.aln to disk -- set this True on a later call that only wants
    # phylogeny, instead of re-running snippy over every genome again.
    reuse_existing_variants: bool = False,
    execute_phylogeny: bool = False,
    # Real snippy-core alignments include every core position, invariant
    # sites included -- for a large genome collection this alignment
    # (and IQ-TREE's memory/time to process it) grows accordingly. When
    # True, the alignment is first reduced to its real variable columns
    # via snp-sites (bundled with snippy, no new install), and IQ-TREE
    # is given the exact real invariant-site counts via -fconst so the
    # resulting tree accounts for them without loading them. False
    # (default) uses the full alignment, unchanged from prior behavior.
    phylogeny_use_snp_sites: bool = False,
    phylogeny_conda_env: str | None = None,
    phylogeny_bootstrap_replicates: int | None = 1000,
    phylogeny_threads: int = 2,
    phylogeny_memory_limit: str | None = None,
    phylogeny_model: str | None = None,
    # UFBoot convergence (-bcor). 0.95 instead of IQ-TREE's 0.99: support
    # values move by a few percent at most, and the last 0.95 -> 0.99 can
    # take days on large datasets. Set 0.99 for a strict final analysis.
    phylogeny_bootstrap_convergence: float | None = 0.95,
    phylogeny_max_iterations: int | None = None,
    # Lineage/cluster grouping thresholds are patristic tree-distance
    # cutoffs -- there is no universal "correct" number across bacteria,
    # so both are opt-in and caller-supplied; leaving either unset skips
    # that grouping rather than guessing a threshold.
    lineage_distance_threshold: float | None = None,
    cluster_distance_threshold: float | None = None,
    phylogeny_metadata: dict[str, dict[str, str]] | None = None,
    phylogeny_qc_criteria: PhylogenyQCCriteria | None = None,
    execute_plasmid_hgt: bool = False,
    # A real, non-organism-specific statistical convention (|z| >= 2,
    # ~95% two-tailed under a normal approximation over the genome's own
    # per-gene GC distribution) -- not a tuned/invented cutoff. Set to
    # None to report every gene's GC z-score with no filtering.
    hgt_min_abs_zscore: float | None = 2.0,
    execute_epidemiology: bool = False,
    # Collection date / geographic location per genome -- ALWAYS caller-
    # supplied (e.g. {"G001": {"collection_date": "2015-06", "geo_location":
    # "Iran: Tehran"}}), never fetched or invented; real public assembly
    # records frequently lack this entirely (see README).
    epi_metadata: dict[str, dict[str, str]] | None = None,
    # Transmission-candidate thresholds: both optional, no built-in
    # default -- what counts as "close" genomically/temporally is
    # organism- and outbreak-specific.
    transmission_max_patristic_distance: float | None = None,
    transmission_max_time_difference_years: float | None = None,
    execute_pangenomics: bool = False,
    pangenomics_conda_env: str | None = None,
    # Panaroo's own real CLI option; "strict" is Panaroo's own
    # recommended default for well-assembled genomes, not invented here.
    pangenomics_clean_mode: str = "strict",
    # Genomes per independent Panaroo run, merged with panaroo-merge; None
    # runs every genome in one Panaroo call (see execute_panaroo_batched).
    pangenomics_batch_size: int | None = None,
    # Threads for panaroo-merge only; None uses cpus.
    pangenomics_merge_threads: int | None = None,
    # "panaroo" or "ppanggolin" (large sets; see ppanggolin_screen). The
    # conda env, clean mode and batch options above apply to Panaroo only.
    pangenomics_tool: str = "panaroo",
    ppanggolin_conda_env: str | None = "ppanggolin_env",
    execute_pfge: bool = False,
    # ALWAYS caller-supplied -- never all 1,088 real Bio.Restriction
    # enzymes by default, never guessed. E.g. ("NotI", "XbaI").
    pfge_enzymes: tuple[str, ...] = (),
    # Real molecular-epidemiology convention (Dice/band-matching-style
    # tolerance, e.g. BioNumerics; see modules.pfge.pattern_comparison):
    # genomes whose real fragment pattern matches within this relative
    # tolerance are treated as the same pulsotype and collapsed to one
    # representative lane before rendering, rather than drawing a
    # separate lane per genome regardless of how many share a pattern.
    pfge_pattern_tolerance_percent: float = 1.0,
    # A real gel has a physical lane-count limit (commonly ~20-26
    # wells) -- distinct pulsotypes beyond this are split across
    # multiple gel images rather than drawn onto one unrealistically
    # wide image.
    pfge_lanes_per_gel: int = 20,
    # Unified multi-group comparison (Phase 16.1): group_name ->
    # {genome_id: present_in_group}. Tested against every real feature
    # matrix already built by earlier phases -- reuses the exact same
    # Fisher's-exact machinery those phases use for their own single-
    # group association (amr_phenotypes, virulence_groups, ta_groups,
    # defense_groups, mge_groups), which still work independently.
    comparison_groups: dict[str, dict[str, bool]] | None = None,
    # Optional: genome_id -> stratum name (e.g. a Phase 12 lineage/
    # cluster id) -- when given, also runs a real Mantel-Haenszel
    # stratified test per (group, layer, feature) alongside the plain
    # (unstratified) association above.
    stratify_by: dict[str, str] | None = None,
    # A real, standard, non-organism-specific statistical convention
    # (BH-FDR < 0.05), used only to COUNT how many associations survive
    # correction -- every corrected p-value is written regardless.
    comparative_significance_threshold: float = 0.05,
    # Phase 17: reads the pipeline's own real per-genome output files
    # already written by every earlier phase (a real, decoupled join --
    # see modules.integration.data_model) rather than needing every
    # earlier phase's intermediate objects threaded through this
    # function; runs regardless of which of those phases were enabled,
    # skipping any that weren't.
    execute_integration: bool = False,
) -> PipelineRunResult:

    # -------------------------------------------------
    # 1. Build project context
    # -------------------------------------------------

    pipeline_start_time = time.perf_counter()
    pipeline_started_at = datetime.now(timezone.utc).isoformat()

    context = build_context(config_path)

    input_root = require_existing_input(context)

    # -------------------------------------------------
    # 2. Logging
    # -------------------------------------------------

    log_file = context.output_root / "logs" / "pipeline.log"

    configure_logging(log_file)

    logger = get_logger("runner")

    # -------------------------------------------------
    # 3. Discover genomes
    # -------------------------------------------------

    genome_root = input_root / "genomes"

    manager = GenomeInputManager(genome_root)

    genomes = manager.discover()

    if genome_ids is not None:
        selection = select_genomes_by_ids(genomes, genome_ids)
        genomes = selection.selected
        if selection.missing:
            logger.warning(
                "Requested genome id(s) not found: %s",
                ", ".join(selection.missing),
            )
    elif limit is not None:
        genomes = genomes[:limit]

    logger.info(
        "Discovered %d local genome files",
        len(genomes),
    )

    # Two files with the same stem under different subdirectories (the
    # discovery walk is recursive) would otherwise get the same genome_id
    # and silently overwrite each other's standardized output on disk
    # with no warning. Flag every genome sharing a duplicate ID as failed
    # up front rather than processing them and losing one silently.
    id_counts: dict[str, int] = {}
    for genome in genomes:
        id_counts[genome.genome_id] = id_counts.get(genome.genome_id, 0) + 1
    duplicate_ids = {genome_id for genome_id, count in id_counts.items() if count > 1}

    duplicate_results = tuple(
        QCPipelineResult(
            genome_id=genome.genome_id,
            status="FAIL",
            steps=("input_validation",),
            metadata={"input_path": str(genome.path)},
            validation_errors=(f"Duplicate genome ID: {genome.genome_id} ({genome.path})",),
        )
        for genome in genomes
        if genome.genome_id in duplicate_ids
    )

    if duplicate_ids:
        logger.warning(
            "Skipping %d genome(s) sharing a duplicate genome ID: %s",
            len(duplicate_results),
            ", ".join(sorted(duplicate_ids)),
        )

    unique_genomes = tuple(genome for genome in genomes if genome.genome_id not in duplicate_ids)

    # -------------------------------------------------
    # 4. QC Pipeline
    #
    # Real, measured cost worth avoiding on every resume: re-parsing and
    # re-hashing every genome file here (not the cheap in-memory
    # duplicate-ID check above) took ~37ms/genome on this project's own
    # real ~9,500-genome collection -- several real minutes, every
    # single restart, before Annotation (or any other phase) could even
    # resume, and was the real, confirmed cause of a live run looking
    # "stuck" right after every restart. A cached PASS is only ever
    # trusted when its real standardized output file is STILL actually
    # on disk (verified here, never just assumed) -- the same "trust the
    # real file, not a claim" resume-safety pattern the Annotation stage
    # already uses. A cached FAIL is trusted unconditionally: the same
    # immutable input file re-parsed the same way always fails the same
    # way, so redoing it buys nothing.
    # -------------------------------------------------

    pipeline = QCPipeline(genome_root)
    qc_cache_file = qc_cache_path_for(context.output_root)
    qc_cache = load_qc_cache(qc_cache_file)
    standardized_root_for_cache_check = context.output_root / "standardized"

    genomes_to_process: list[GenomeInput] = []
    cached_results: list[QCPipelineResult] = []
    for genome in unique_genomes:
        cached_entry = qc_cache.get(genome.genome_id)
        if cached_entry is None:
            genomes_to_process.append(genome)
            continue
        if cached_entry.qc_record.status == "PASS":
            standardized_fasta = standardized_root_for_cache_check / f"{cached_entry.qc_record.genome_id}.fna"
            if not standardized_fasta.is_file():
                genomes_to_process.append(genome)
                continue
        cached_results.append(QCPipeline.result_from_cache(genome.genome_id, cached_entry))

    if cached_results:
        logger.info(
            "QC cache: reusing %d already-validated genome(s), re-validating %d",
            len(cached_results), len(genomes_to_process),
        )

    fresh_results = pipeline.run(tuple(genomes_to_process))
    for fresh_result in fresh_results:
        if fresh_result.qc_record is not None and fresh_result.checksum_sha256 is not None:
            append_qc_cache_entry(qc_cache_file, QCCacheEntry(
                original_genome_id=fresh_result.metadata["original_genome_id"],
                qc_record=fresh_result.qc_record,
                checksum_sha256=fresh_result.checksum_sha256,
            ))

    results = fresh_results + tuple(cached_results) + duplicate_results

    # -------------------------------------------------
    # 5. Keep results with QC records
    # -------------------------------------------------

    # Genomes with a real qc_record: made it far enough through QC to have
    # actual computed sequence stats (sequence count, N50, GC%). A genome
    # that fails GenomeInputManager's own input validation (empty file,
    # duplicate genome ID) never reaches qc_genome(), so it has no
    # qc_record even though it IS one of the "results" -- it must not be
    # silently dropped from the report/summary/counts below just because
    # it lacks real stats to show.
    valid_results = tuple(
        result
        for result in results
        if result.qc_record is not None
    )

    qc_passed = tuple(
        result
        for result in results
        if result.status == "PASS"
    )

    qc_failed = tuple(
        result
        for result in results
        if result.status == "FAIL"
    )

    logger.info(
        "QC complete: %d passed, %d failed",
        len(qc_passed),
        len(qc_failed),
    )

    # -------------------------------------------------
    # 6. Legacy QC report
    #
    # Keep qc_report.tsv for backward compatibility. Every discovered
    # genome gets a row, even one that failed input validation before a
    # real qc_record could be computed -- a placeholder record carries
    # its real validation error instead of vanishing from the report.
    # -------------------------------------------------

    qc_records = tuple(
        result.qc_record
        if result.qc_record is not None
        else GenomeQCRecord(
            genome_id=result.genome_id,
            path=Path(result.metadata.get("input_path", "")),
            status=result.status,
            sequence_count=0,
            total_bases=0,
            n50=0,
            gc_percent=0.0,
            invalid_bases=0,
            errors=result.validation_errors,
        )
        for result in results
    )

    write_qc_report(
        qc_records,
        context.output_root / "qc" / "qc_report.tsv",
    )

    # -------------------------------------------------
    # 7. Genome filtering
    #
    # filter_genome (via QCPipeline.filter_results) already handles a
    # missing qc_record explicitly (rejects with reason
    # "qc_result_missing") -- feed it every result, not just the ones
    # with real QC stats, so an input-validation failure is rejected
    # visibly rather than being excluded before it ever reaches this
    # step.
    # -------------------------------------------------

    filter_results = pipeline.filter_results(
        results
    )

    accepted = tuple(
        result
        for result, decision in zip(
            results,
            filter_results,
        )
        if decision.accepted
    )

    logger.info(
        "Filtering complete: %d/%d genomes accepted",
        len(accepted),
        len(results),
    )

    # -------------------------------------------------
    # 8. Integrated pipeline summary
    # -------------------------------------------------

    output_root = context.output_root

    pipeline.write_summary(
        results,
        output_root / "qc" / "pipeline_summary.tsv",
        filter_results,
    )

    # -------------------------------------------------
    # 9. Standardization
    # -------------------------------------------------

    standardized_root = (
        output_root / "standardized"
    )

    provenance_root = (
        output_root / "provenance"
    )

    standardized_count = 0
    provenance_count = 0

    genome_by_id = {
        genome.genome_id: genome
        for genome in genomes
    }

    for result in accepted:

        original_id = result.metadata[
            "original_genome_id"
        ]

        genome = genome_by_id.get(original_id)

        if genome is None:
            raise RuntimeError(
                f"Genome not found for result: "
                f"{original_id}"
            )

        normalized_id = result.genome_id

        fasta_output = (
            standardized_root
            / f"{normalized_id}.fna"
        )

        mapping_output = (
            standardized_root
            / f"{normalized_id}.headers.tsv"
        )

        # Real I/O this skips on a resume: rewriting a (potentially
        # several-MB) standardized FASTA copy that's already correct and
        # already on disk from an earlier run -- normalize_fasta_headers
        # is a pure function of the same immutable input file, so an
        # existing output here is always still valid, never stale.
        if not (fasta_output.is_file() and mapping_output.is_file()):
            pipeline.standardize_fasta(
                genome,
                fasta_output,
                mapping_output,
            )

        standardized_count += 1

        # -------------------------------------------------
        # 10. Provenance
        # -------------------------------------------------

        pipeline.write_provenance(
            result,
            provenance_root,
        )

        provenance_count += 1

    logger.info(
        "Standardization complete: %d genome(s) standardized",
        standardized_count,
    )

    # -------------------------------------------------
    # 11. Annotation planning
    #
    # Deterministic command plans are always generated here.
    # Actually invoking the annotation tool only happens below,
    # and only when execute_annotation=True.
    # -------------------------------------------------

    annotation_root = (
        output_root / "annotation"
    )

    annotation_engine = AnnotationEngine(
        AnnotationEngineConfig(
            tool=annotation_tool,
            output_root=annotation_root,
            cpus=cpus,
            organism=context.organism,
            conda_env=annotation_conda_env,
            database=annotation_database,
        )
    )

    annotation_plans = []

    for result in accepted:

        fasta = (
            standardized_root
            / f"{result.genome_id}.fna"
        )

        plan = annotation_engine.plan(
            genome_id=result.genome_id,
            fasta=fasta,
            qc_passed=result.status == "PASS",
        )

        annotation_plans.append(plan)

    # -------------------------------------------------
    # 12. Save annotation plans
    # -------------------------------------------------

    plan_root = (
        output_root / "annotation_plans"
    )

    plan_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    for plan in annotation_plans:

        plan_file = (
            plan_root
            / f"{plan.genome_id}.txt"
        )

        plan_file.write_text(
            "\n".join(plan.command),
            encoding="utf-8",
        )

    # -------------------------------------------------
    # 13. Annotation execution (opt-in), or reuse of a prior real run
    #
    # execute_annotation actually invokes the annotation tool for each
    # plan and records a manifest + validation result next to its own
    # output files. reuse_existing_annotation is the alternative for a
    # phase-by-phase, multi-call run over the same project (see
    # run_existing_project's docstring): it rebuilds the same in-memory
    # summary this call would have produced, from real output a prior
    # call already wrote to disk, instead of either re-invoking the tool
    # (which errors -- Bakta/Prokka own their --outdir and refuse to
    # overwrite it) or silently leaving every annotation-derived layer
    # below empty just because this particular call didn't annotate.
    # -------------------------------------------------

    annotation_success = 0
    annotation_failed = 0
    annotation_qc_pass = 0
    annotation_qc_fail = 0
    gene_catalog_entries = 0
    functional_annotation_entries = 0
    functional_category_genomes = 0
    gene_catalog: tuple = ()
    summary_rows = []

    if execute_annotation:
        qc_criteria = annotation_qc_criteria or AnnotationQCCriteria()
        total_annotation = len(annotation_plans)

        for index, plan in enumerate(annotation_plans, 1):
            skip_validation = None
            if skip_existing_annotation:
                skip_validation = validate_annotation_output(
                    plan.genome_id, plan.output_dir, plan.tool.core_outputs
                )

            if skip_validation is not None and skip_validation.valid:
                logger.info(
                    "Annotation %d/%d: %s already has valid output on disk -- "
                    "skipping (resume).",
                    index, total_annotation, plan.genome_id,
                )
                run_result = AnnotationRunResult(
                    genome_id=plan.genome_id, executed=False, returncode=0,
                    stderr="", validation=skip_validation,
                )
            else:
                logger.info(
                    "Annotation %d/%d: %s (%s) starting...",
                    index, total_annotation, plan.genome_id, annotation_tool,
                )
                try:
                    run_result = execute_plan(plan)
                except Exception:
                    # Real bug found and fixed here: an uncaught exception
                    # (e.g. OSError from fork() failing under real memory
                    # pressure while launching the annotation tool) used to
                    # propagate all the way up and kill the entire run --
                    # every remaining genome lost, and completely silent to
                    # boot, since the webapp's launcher discarded stderr.
                    # One genome's tool-launch failure should not cost the
                    # other thousands; log it for real and keep going.
                    logger.exception(
                        "Annotation %d/%d: %s (%s) raised an unexpected "
                        "error -- treating as failed and continuing with "
                        "the next genome.",
                        index, total_annotation, plan.genome_id, annotation_tool,
                    )
                    run_result = AnnotationRunResult(
                        genome_id=plan.genome_id, executed=False,
                        returncode=None, stderr="", validation=None,
                    )

            summary_row = build_summary_row(plan, run_result)
            summary_rows.append(summary_row)

            if (run_result.executed or run_result.returncode == 0) and (
                run_result.validation is not None and run_result.validation.valid
            ):
                annotation_success += 1
            else:
                annotation_failed += 1

            logger.info(
                "Annotation %d/%d: %s finished (executed=%s, returncode=%s, valid=%s)",
                index, total_annotation, plan.genome_id,
                run_result.executed, run_result.returncode,
                run_result.validation.valid if run_result.validation is not None else None,
            )

            qc_result = assess_annotation_quality(summary_row, qc_criteria)

            if qc_result.passed:
                annotation_qc_pass += 1
            else:
                annotation_qc_fail += 1

            # Skipped genomes keep their original, authentic manifest from
            # whichever earlier call actually ran the tool -- writing a new
            # one here (executed=False) would overwrite real history with
            # a less informative record.
            if run_result.executed:
                manifest = create_annotation_manifest(
                    genome_id=plan.genome_id,
                    input_file=plan.fasta,
                    tool=plan.tool.name,
                    tool_version="",
                    parameters={
                        "command": list(plan.command),
                        "executed": run_result.executed,
                        "returncode": run_result.returncode,
                        "validation_valid": (
                            run_result.validation.valid
                            if run_result.validation is not None
                            else None
                        ),
                        "missing_files": (
                            list(run_result.validation.missing_files)
                            if run_result.validation is not None
                            else []
                        ),
                        "stderr_tail": run_result.stderr,
                        "annotation_qc_passed": qc_result.passed,
                        "annotation_qc_reasons": list(qc_result.reasons),
                    },
                )

                save_annotation_manifest(
                    manifest,
                    plan.output_dir / "manifest.json",
                )

    elif reuse_existing_annotation:
        qc_criteria = annotation_qc_criteria or AnnotationQCCriteria()
        total_annotation = len(annotation_plans)

        for index, plan in enumerate(annotation_plans, 1):
            validation = validate_annotation_output(
                plan.genome_id, plan.output_dir, plan.tool.core_outputs
            )
            run_result = AnnotationRunResult(
                genome_id=plan.genome_id,
                executed=False,
                returncode=0 if validation.valid else None,
                stderr="",
                validation=validation,
            )
            summary_row = build_summary_row(plan, run_result)
            summary_rows.append(summary_row)

            if validation.valid:
                annotation_success += 1
            else:
                annotation_failed += 1
                logger.warning(
                    "Annotation reuse %d/%d: %s has no valid existing output (missing: %s) "
                    "-- run with execute_annotation=True first.",
                    index, total_annotation, plan.genome_id,
                    ", ".join(validation.missing_files),
                )

            qc_result = assess_annotation_quality(summary_row, qc_criteria)

            if qc_result.passed:
                annotation_qc_pass += 1
            else:
                annotation_qc_fail += 1

        logger.info(
            "Annotation reuse: %d/%d genome(s) had valid existing output",
            annotation_success, total_annotation,
        )

    if summary_rows:
        # Merged, not overwritten: a phase that annotates a subset must not
        # shrink the project-wide summary to that subset (see
        # merge_annotation_summary's docstring).
        summary_file = annotation_root / "annotation_summary.tsv"
        write_annotation_summary(
            merge_annotation_summary(summary_file, tuple(summary_rows)),
            summary_file,
        )

        if execute_plasmid_hgt:
            # Plasmid/HGT needs the whole catalog in memory (high RAM on large projects).
            gene_catalog = build_gene_catalog(
                tuple(summary_rows),
                gene_catalog_feature_types,
            )
            gene_catalog_entries = len(gene_catalog)

            write_gene_catalog(
                gene_catalog,
                annotation_root / "gene_catalog.tsv",
            )

            functional_annotations = build_functional_annotations(
                tuple(summary_rows),
                gene_catalog_feature_types,
            )
            functional_annotation_entries = len(functional_annotations)

            write_functional_annotations(
                functional_annotations,
                annotation_root / "functional_annotation.tsv",
            )

            functional_category_summaries = build_functional_category_summaries(
                functional_annotations
            )
            functional_category_genomes = len(functional_category_summaries)

            write_functional_category_summary(
                functional_category_summaries,
                annotation_root / "functional_category_summary.tsv",
            )
        else:
            (
                gene_catalog_entries,
                functional_annotation_entries,
                functional_category_genomes,
            ) = stream_annotation_outputs(
                tuple(summary_rows), gene_catalog_feature_types, annotation_root
            )

    # -------------------------------------------------
    # 14. AMR screening (opt-in)
    #
    # Runs directly against the standardized genome FASTA -- AMRFinderPlus
    # does its own gene-calling, so this does not depend on annotation
    # having run.
    # -------------------------------------------------

    amr_screened = 0
    amr_genes_found = 0
    amr_extended_hits_found = 0
    amr_failed = 0
    point_mutation_hits_found = 0
    mechanism_hits_found = 0
    all_hits: list = []
    amr_matrix: dict = {}

    if execute_amr:
        amr_root = output_root / "amr"
        amr_screen_config = AMRScreenConfig(
            output_root=amr_root,
            conda_env=amr_conda_env,
            organism=amr_organism,
            database=amr_database,
            threads=cpus,
        )

        amr_genome_ids = tuple(result.genome_id for result in accepted)
        total_amr = len(accepted)
        mutation_catalog = load_catalog(amr_mutation_catalog) if amr_mutation_catalog else None
        all_site_calls: list = []
        logger.info(
            "AMR setup: AMRFinderPlus organism=%s database=%s; mutation catalog=%s",
            amr_organism or "(none)", amr_database or "(tool default)",
            f"{mutation_catalog.organism} ({len(mutation_catalog.entries)} sites)" if mutation_catalog else "(none)",
        )

        for index, result in enumerate(accepted, 1):
            logger.info(
                "AMR %d/%d: %s starting (AMRFinderPlus%s)...",
                index, total_amr, result.genome_id,
                f" + {', '.join(amr_extra_abricate_databases)}" if amr_extra_abricate_databases else "",
            )
            fasta = standardized_root / f"{result.genome_id}.fna"
            plan = plan_amr_screen(result.genome_id, fasta, amr_screen_config)
            if reuse_existing_amr and plan.output_file.is_file() and plan.output_file.stat().st_size > 0:
                returncode = 0
            else:
                amr_run_result = execute_amr_screen(plan)
                returncode = amr_run_result.returncode
                if returncode != 0:
                    # Never again silently "0 genes": a failing AMRFinderPlus
                    # (e.g. missing database) must be visible in the log.
                    amr_failed += 1
                    logger.warning(
                        "AMR %d/%d: %s AMRFinderPlus FAILED (exit %s): %s",
                        index, total_amr, result.genome_id, returncode,
                        amr_run_result.stderr.strip().splitlines()[-1:] or "",
                    )
            amr_screened += 1

            tsv_path = plan.output_file if returncode == 0 else None
            hits = parse_amrfinder_tsv(result.genome_id, tsv_path)
            amr_genes_found += len(hits)
            all_hits.extend(hits)

            # Extended coverage (Phase 4, broadened): AMRFinderPlus's core
            # panel is tuned to acquired resistance genes; abricate's CARD
            # (and any other configured database) adds curated intrinsic
            # mechanisms -- efflux pumps, porins -- that AMRFinderPlus alone
            # misses for organisms whose resistance is mostly chromosomal.
            for database in amr_extra_abricate_databases:
                abricate_config = AbricateScreenConfig(
                    output_root=amr_root / "abricate",
                    database=database,
                    conda_env=amr_conda_env,
                )
                abricate_plan = plan_abricate_screen(result.genome_id, fasta, abricate_config)
                if reuse_existing_amr and abricate_plan.output_file.is_file() and abricate_plan.output_file.stat().st_size > 0:
                    abricate_ok = True
                else:
                    abricate_ok = execute_abricate_screen(abricate_plan).returncode == 0

                abricate_tsv = abricate_plan.output_file if abricate_ok else None
                abricate_hits = parse_abricate_tsv(result.genome_id, abricate_tsv, database)
                amr_extended_hits_found += len(abricate_hits)
                all_hits.extend(abricate_hits)

            if mutation_catalog is not None:
                mutation_result = screen_genome(
                    result.genome_id, fasta, mutation_catalog, amr_root / "point_mutations",
                    conda_env=amr_conda_env, reuse_existing=reuse_existing_amr,
                )
                if mutation_result.error:
                    logger.warning(
                        "AMR %d/%d: %s mutation screen FAILED: %s",
                        index, total_amr, result.genome_id, mutation_result.error.strip()[-300:],
                    )
                all_site_calls.extend(mutation_result.calls)
                mutation_hits = calls_to_hits(mutation_result.calls)
                point_mutation_hits_found += len(mutation_hits)
                all_hits.extend(mutation_hits)

            logger.info(
                "AMR %d/%d: %s finished (%d gene(s) found so far)",
                index, total_amr, result.genome_id,
                amr_genes_found + amr_extended_hits_found + point_mutation_hits_found,
            )

        all_hits = tuple(all_hits)

        if mutation_catalog is not None:
            write_all_site_calls(tuple(all_site_calls), amr_root / "point_mutation_calls.tsv")
        if amr_failed:
            logger.warning("AMR: AMRFinderPlus failed for %d/%d genome(s) -- see warnings above", amr_failed, total_amr)

        write_amr_hits(all_hits, amr_root / "amr_hits.tsv")

        amr_matrix = build_amr_genotype_matrix(all_hits)
        write_amr_genotype_matrix(amr_matrix, amr_genome_ids, amr_root / "amr_genotype_matrix.tsv")

        amr_genome_report = build_amr_report(all_hits, amr_genome_ids)
        write_amr_report(amr_genome_report, amr_root / "amr_report.tsv")

        if amr_phenotypes:
            amr_association = assess_amr_phenotype_association(amr_matrix, amr_phenotypes)
            write_amr_association(amr_association, amr_root / "amr_phenotype_association.tsv")

        # Keyword-based mechanism screening over the gene/protein catalog
        # (Phase 4, broadened): catches genes annotated with a recognizable
        # resistance-mechanism product description even when no curated
        # database flags them. Needs annotation to have run.
        if gene_catalog:
            mechanism_hits = screen_gene_catalog_for_mechanisms(gene_catalog)
        else:
            mechanism_hits = tuple(
                hit
                for row in summary_rows
                for hit in screen_gene_catalog_for_mechanisms(
                    parse_gff_genes(row.genome_id, row.gff_path, gene_catalog_feature_types)
                )
            )
        mechanism_hits_found = len(mechanism_hits)
        write_mechanism_hits(mechanism_hits, amr_root / "mechanism_hits.tsv")

    # -------------------------------------------------
    # Antimicrobial peptide candidate prediction (opt-in)
    #
    # Macrel predicts small ORFs directly from standardized nucleotide
    # contigs; predictions are computational candidates, not validated
    # antimicrobial activity.
    # -------------------------------------------------

    step_reuse = StepReuse(reuse_existing_outputs)
    antimicrobial_peptides_screened = 0
    antimicrobial_peptide_candidates_found = 0
    antimicrobial_peptides_failed = 0

    if execute_antimicrobial_peptides:
        amp_root = output_root / "antimicrobial_peptides"
        amp_config = AMPScreenConfig(
            output_root=amp_root / "macrel",
            conda_env=amp_conda_env,
        )
        all_amp_candidates = []
        amp_summary = []

        for index, result in enumerate(accepted, 1):
            logger.info(
                "Antimicrobial peptide prediction %d/%d: %s starting...",
                index,
                len(accepted),
                result.genome_id,
            )
            plan = plan_amp_screen(
                result.genome_id,
                standardized_root / f"{result.genome_id}.fna",
                amp_config,
            )
            execution_results = []

            def execute():
                amp_result = execute_amp_screen(plan)
                execution_results.append(amp_result)
                return amp_result

            returncode = step_reuse.run(plan.output_file, execute)
            antimicrobial_peptides_screened += 1

            if returncode != 0:
                antimicrobial_peptides_failed += 1
                logger.warning(
                    "Antimicrobial peptide prediction %d/%d: %s FAILED (exit %s): %s",
                    index,
                    len(accepted),
                    result.genome_id,
                    returncode,
                    execution_results[-1].stderr.strip().splitlines()[-1:] if execution_results else "",
                )
                amp_summary.append((result.genome_id, 0, ""))
                continue

            candidates = parse_amp_predictions(result.genome_id, plan.output_file)
            all_amp_candidates.extend(candidates)
            amp_summary.append((result.genome_id, len(candidates), str(plan.output_file)))
            logger.info(
                "Antimicrobial peptide prediction %d/%d: %s finished (%d candidate(s))",
                index,
                len(accepted),
                result.genome_id,
                len(candidates),
            )

        all_amp_candidates = tuple(all_amp_candidates)
        antimicrobial_peptide_candidates_found = len(all_amp_candidates)
        write_amp_candidates(all_amp_candidates, amp_root / "amp_candidates.tsv")
        with (amp_root / "amp_summary.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("genome_id", "candidate_count", "macrel_prediction_file"))
            writer.writerows(amp_summary)

    # -------------------------------------------------
    # 15. Virulence & pathogenicity screening (opt-in)
    #
    # VFDB screening runs directly against the standardized genome FASTA
    # (abricate does its own gene-calling, like AMRFinderPlus/CARD above).
    # Pathogenicity-island detection needs a GenBank file from annotation
    # (Phase 3.3), so it only runs for genomes where one exists.
    # -------------------------------------------------

    virulence_screened = 0
    virulence_genes_found = 0
    pathogenicity_islands_found = 0
    all_islands: tuple = ()
    all_virulence_hits: tuple = ()
    virulence_matrix: dict = {}

    if execute_virulence:
        virulence_root = output_root / "virulence"
        genbank_by_genome = {row.genome_id: row.genbank_path for row in summary_rows}

        virulence_genome_ids = tuple(result.genome_id for result in accepted)
        all_virulence_hits = []
        all_islands = []
        total_virulence = len(accepted)

        for index, result in enumerate(accepted, 1):
            logger.info(
                "Virulence %d/%d: %s starting (%s)...",
                index, total_virulence, result.genome_id, virulence_database,
            )
            fasta = standardized_root / f"{result.genome_id}.fna"

            vf_config = AbricateScreenConfig(
                output_root=virulence_root / "abricate",
                database=virulence_database,
                conda_env=virulence_conda_env,
            )
            vf_plan = plan_abricate_screen(result.genome_id, fasta, vf_config)
            vf_returncode = step_reuse.run(vf_plan.output_file, lambda: execute_abricate_screen(vf_plan))
            virulence_screened += 1

            vf_tsv = vf_plan.output_file if vf_returncode == 0 else None
            vf_hits = parse_vfdb_tsv(result.genome_id, vf_tsv, virulence_database)
            virulence_genes_found += len(vf_hits)
            all_virulence_hits.extend(vf_hits)

            genbank_file = genbank_by_genome.get(result.genome_id)
            if genbank_file is not None and genbank_file.is_file():
                island_config = IslandPathConfig(
                    output_root=virulence_root / "islandpath",
                    conda_env=islandpath_conda_env,
                    executable=islandpath_executable,
                )
                island_plan = plan_islandpath(result.genome_id, genbank_file, island_config)
                island_returncode = step_reuse.run(island_plan.output_file, lambda: execute_islandpath(island_plan))

                island_output = island_plan.output_file if island_returncode == 0 else None
                islands = parse_islandpath_output(result.genome_id, island_output)
                pathogenicity_islands_found += len(islands)
                all_islands.extend(islands)

            logger.info(
                "Virulence %d/%d: %s finished (%d gene(s), %d island(s) so far)",
                index, total_virulence, result.genome_id,
                virulence_genes_found, pathogenicity_islands_found,
            )

        all_virulence_hits = tuple(all_virulence_hits)
        all_islands = tuple(all_islands)

        write_virulence_hits(all_virulence_hits, virulence_root / "virulence_hits.tsv")

        virulence_matrix = build_virulence_gene_matrix(all_virulence_hits)
        write_virulence_gene_matrix(
            virulence_matrix, virulence_genome_ids, virulence_root / "virulence_gene_matrix.tsv"
        )

        virulence_genome_report = build_virulence_report(all_virulence_hits, virulence_genome_ids)
        write_virulence_report(virulence_genome_report, virulence_root / "virulence_report.tsv")

        write_pathogenicity_islands(all_islands, virulence_root / "pathogenicity_islands.tsv")

        similarity = compute_pairwise_similarity(virulence_matrix)
        write_pairwise_similarity(similarity, virulence_root / "virulence_pairwise_similarity.tsv")

        if virulence_groups:
            group_association = compare_virulence_groups(virulence_matrix, virulence_groups)
            write_virulence_group_association(
                group_association, virulence_root / "virulence_group_association.tsv"
            )

    # -------------------------------------------------
    # 16. Toxin-Antitoxin screening (opt-in)
    #
    # Builds the TADB reference database once per run (download +
    # makeblastdb is relatively expensive), then blastn-screens each
    # genome's standardized FASTA against it and pairs toxin/antitoxin
    # hits by genomic proximity. Pairing runs per genome (not on the
    # combined hit list) since two different draft assemblies can easily
    # share a generic contig name like "contig1".
    # -------------------------------------------------

    ta_screened = 0
    ta_pairs_found = 0
    ta_matrix: dict = {}

    if execute_toxin_antitoxin:
        ta_root = output_root / "toxin_antitoxin"

        ta_db_config = TADatabaseConfig(
            output_root=ta_root / "reference",
            ta_types=ta_types,
            conda_env=ta_conda_env,
        )
        ta_blast_db = prepare_reference_database(ta_db_config)

        ta_screen_config = TAScreenConfig(
            output_root=ta_root / "screen",
            blast_db=ta_blast_db,
            conda_env=ta_conda_env,
            min_identity=ta_min_identity,
        )

        protein_path_by_genome = {row.genome_id: row.protein_path for row in summary_rows}
        gff_path_by_genome = {row.genome_id: row.gff_path for row in summary_rows}
        any_protein_available = any(
            protein_path_by_genome.get(result.genome_id) is not None
            and protein_path_by_genome[result.genome_id].is_file()
            for result in accepted
        )

        pfam_hmm_db = None
        if ta_pfam_db is not None and any_protein_available:
            pfam_hmm_db = extract_ta_hmm_subset(
                ta_pfam_db, ta_root / "pfam_reference", conda_env=ta_conda_env
            )
            pfam_screen_config = PfamTAScreenConfig(
                output_root=ta_root / "pfam_screen",
                hmm_db=pfam_hmm_db,
                conda_env=ta_conda_env,
                evalue=ta_pfam_max_evalue,
            )

        ta_genome_ids = tuple(result.genome_id for result in accepted)
        total_ta = len(accepted)
        all_ta_hits = []

        for index, result in enumerate(accepted, 1):
            logger.info(
                "Toxin-Antitoxin %d/%d: %s starting...",
                index, total_ta, result.genome_id,
            )
            fasta = standardized_root / f"{result.genome_id}.fna"
            plan = plan_ta_screen(result.genome_id, fasta, ta_screen_config)
            ta_returncode = step_reuse.run(plan.output_file, lambda: execute_ta_screen(plan))
            ta_screened += 1

            ta_tsv = plan.output_file if ta_returncode == 0 else None
            hits = parse_ta_blast_tsv(result.genome_id, ta_tsv, ta_min_identity)
            all_ta_hits.extend(hits)

            pfam_hit_count = 0
            protein_fasta = protein_path_by_genome.get(result.genome_id)
            if pfam_hmm_db is not None and protein_fasta is not None and protein_fasta.is_file():
                pfam_plan = plan_pfam_ta_screen(result.genome_id, protein_fasta, pfam_screen_config)
                pfam_returncode = step_reuse.run(pfam_plan.output_file, lambda: execute_pfam_ta_screen(pfam_plan))
                pfam_domtblout = pfam_plan.output_file if pfam_returncode == 0 else None
                pfam_hits = parse_pfam_ta_domtblout(result.genome_id, pfam_domtblout, ta_pfam_max_evalue)
                pfam_ta_hits = resolve_pfam_hits_to_ta_hits(
                    pfam_hits,
                    gene_catalog or parse_gff_genes(
                        result.genome_id, gff_path_by_genome.get(result.genome_id), gene_catalog_feature_types
                    ),
                )
                all_ta_hits.extend(pfam_ta_hits)
                pfam_hit_count = len(pfam_ta_hits)

            logger.info(
                "Toxin-Antitoxin %d/%d: %s finished (%d BLAST hit(s), %d Pfam-HMM hit(s))",
                index, total_ta, result.genome_id, len(hits), pfam_hit_count,
            )

        all_ta_hits = tuple(all_ta_hits)
        write_ta_hits(all_ta_hits, ta_root / "ta_hits.tsv")

        all_pairs = []
        for genome_id in ta_genome_ids:
            genome_hits = tuple(hit for hit in all_ta_hits if hit.genome_id == genome_id)
            all_pairs.extend(pair_toxin_antitoxin(genome_hits, ta_max_pair_distance))
        all_pairs = tuple(all_pairs)
        ta_pairs_found = len(all_pairs)

        write_ta_pairs(all_pairs, ta_root / "ta_pairs.tsv")

        ta_matrix = build_ta_matrix(all_pairs)
        write_ta_matrix(ta_matrix, ta_genome_ids, ta_root / "ta_matrix.tsv")

        ta_genome_report = build_ta_report(all_pairs, ta_genome_ids)
        write_ta_report(ta_genome_report, ta_root / "ta_report.tsv")

        if ta_groups:
            ta_group_association = compare_ta_groups(ta_matrix, ta_groups)
            write_ta_group_association(ta_group_association, ta_root / "ta_group_association.tsv")

    # -------------------------------------------------
    # 17. CRISPR-Cas, Restriction-Modification & Defense Systems (opt-in)
    #
    # CRISPR array detection (minced) works directly on genome nucleotide
    # sequence, like the TADB/BLAST TA layer. Cas gene and R-M system
    # detection reuse the same curated-Pfam-subset HMM approach as the TA
    # Pfam layer (modules.utils.pfam_hmm), and so need annotation's
    # protein output the same way.
    # -------------------------------------------------

    crispr_arrays_found = 0
    cas_genomes_with_hits = 0
    rm_genomes_with_hits = 0
    defense_matrix: dict = {}

    if execute_defense:
        defense_root = output_root / "defense"

        protein_path_by_genome = {row.genome_id: row.protein_path for row in summary_rows}
        any_protein_available = any(
            protein_path_by_genome.get(result.genome_id) is not None
            and protein_path_by_genome[result.genome_id].is_file()
            for result in accepted
        )

        cas_hmm_db = None
        rm_hmm_db = None
        if defense_pfam_db is not None and any_protein_available:
            cas_hmm_db = extract_hmm_subset(
                defense_pfam_db, CAS_PFAM_DOMAINS, defense_root / "cas_reference", "cas_pfam", defense_conda_env
            )
            rm_hmm_db = extract_hmm_subset(
                defense_pfam_db, RM_PFAM_DOMAINS, defense_root / "rm_reference", "rm_pfam", defense_conda_env
            )

        defense_genome_ids = tuple(result.genome_id for result in accepted)
        total_defense = len(accepted)
        all_arrays = []
        profiles = []

        for index, result in enumerate(accepted, 1):
            logger.info(
                "Defense systems %d/%d: %s starting...",
                index, total_defense, result.genome_id,
            )
            fasta = standardized_root / f"{result.genome_id}.fna"

            minced_config = MincedConfig(output_root=defense_root / "crispr", conda_env=defense_conda_env)
            minced_plan = plan_minced(result.genome_id, fasta, minced_config)
            minced_returncode = step_reuse.run(minced_plan.gff_output, lambda: execute_minced(minced_plan))
            arrays = (
                parse_minced_gff(result.genome_id, minced_plan.gff_output)
                if minced_returncode == 0
                else ()
            )
            all_arrays.extend(arrays)
            crispr_arrays_found += len(arrays)

            cas_hits: tuple = ()
            rm_hits: tuple = ()
            protein_fasta = protein_path_by_genome.get(result.genome_id)
            if cas_hmm_db is not None and protein_fasta is not None and protein_fasta.is_file():
                cas_config = HmmScanConfig(
                    output_root=defense_root / "cas_screen", hmm_db=cas_hmm_db,
                    conda_env=defense_conda_env, evalue=cas_max_evalue,
                )
                cas_plan = plan_hmmscan(result.genome_id, protein_fasta, cas_config, suffix="cas")
                cas_returncode = step_reuse.run(cas_plan.output_file, lambda: execute_hmmscan(cas_plan))
                cas_domtblout = cas_plan.output_file if cas_returncode == 0 else None
                cas_hits = parse_domtblout(
                    result.genome_id, cas_domtblout, cas_max_evalue,
                    keep_domain=lambda name: name in CAS_PFAM_DOMAINS,
                )

                rm_config = HmmScanConfig(
                    output_root=defense_root / "rm_screen", hmm_db=rm_hmm_db,
                    conda_env=defense_conda_env, evalue=rm_max_evalue,
                )
                rm_plan = plan_hmmscan(result.genome_id, protein_fasta, rm_config, suffix="rm")
                rm_returncode = step_reuse.run(rm_plan.output_file, lambda: execute_hmmscan(rm_plan))
                rm_domtblout = rm_plan.output_file if rm_returncode == 0 else None
                rm_hits = parse_domtblout(
                    result.genome_id, rm_domtblout, rm_max_evalue,
                    keep_domain=lambda name: name in RM_PFAM_DOMAINS,
                )

            if cas_hits:
                cas_genomes_with_hits += 1
            if rm_hits:
                rm_genomes_with_hits += 1

            profiles.append(build_defense_profile(result.genome_id, len(arrays), cas_hits, rm_hits))

            logger.info(
                "Defense systems %d/%d: %s finished (%d CRISPR array(s), %d Cas hit(s), %d R-M hit(s))",
                index, total_defense, result.genome_id, len(arrays), len(cas_hits), len(rm_hits),
            )

        write_crispr_arrays(tuple(all_arrays), defense_root / "crispr_arrays.tsv")

        profiles = tuple(profiles)
        defense_matrix = build_defense_matrix(profiles)
        write_defense_matrix(defense_matrix, defense_genome_ids, defense_root / "defense_matrix.tsv")
        write_defense_report(profiles, defense_root / "defense_report.tsv")

        if defense_groups:
            defense_association = compare_defense_groups(defense_matrix, defense_groups)
            write_defense_group_association(
                defense_association, defense_root / "defense_group_association.tsv"
            )

    # -------------------------------------------------
    # 18. Mobile Genetic Elements (opt-in)
    #
    # Plasmid replicon typing (PlasmidFinder via abricate) works directly
    # on genome nucleotide sequence, like VFDB/CARD above. IS element and
    # prophage-hallmark detection reuse the same curated-Pfam-subset HMM
    # approach as Phases 6/7 (modules.utils.pfam_hmm), so need annotation's
    # protein output. Genomic island count is reused from Phase 5's
    # IslandPath-DIMOB run (all_islands) rather than re-detected -- that
    # tool's method has nothing organism- or virulence-specific about it.
    # -------------------------------------------------

    plasmid_genomes_found = 0
    is_genomes_with_hits = 0
    prophage_genomes_with_hits = 0
    all_plasmid_hits: tuple = ()
    mge_matrix: dict = {}

    if execute_mobile_elements:
        mge_root = output_root / "mobile_elements"

        islands_by_genome: dict[str, int] = {}
        for island in all_islands:
            islands_by_genome[island.genome_id] = islands_by_genome.get(island.genome_id, 0) + 1

        protein_path_by_genome = {row.genome_id: row.protein_path for row in summary_rows}
        any_protein_available = any(
            protein_path_by_genome.get(result.genome_id) is not None
            and protein_path_by_genome[result.genome_id].is_file()
            for result in accepted
        )

        is_hmm_db = None
        prophage_hmm_db = None
        if mge_pfam_db is not None and any_protein_available:
            is_hmm_db = extract_hmm_subset(
                mge_pfam_db, IS_PFAM_DOMAINS, mge_root / "is_reference", "is_pfam", mge_conda_env
            )
            prophage_hmm_db = extract_hmm_subset(
                mge_pfam_db, PROPHAGE_PFAM_DOMAINS, mge_root / "prophage_reference", "prophage_pfam", mge_conda_env
            )

        mge_genome_ids = tuple(result.genome_id for result in accepted)
        total_mge = len(accepted)
        all_plasmid_hits = []
        mge_profiles = []

        for index, result in enumerate(accepted, 1):
            logger.info(
                "Mobile elements %d/%d: %s starting...",
                index, total_mge, result.genome_id,
            )
            fasta = standardized_root / f"{result.genome_id}.fna"

            plasmid_config = AbricateScreenConfig(
                output_root=mge_root / "plasmid_screen", database="plasmidfinder", conda_env=mge_conda_env,
            )
            plasmid_plan = plan_abricate_screen(result.genome_id, fasta, plasmid_config)
            plasmid_returncode = step_reuse.run(plasmid_plan.output_file, lambda: execute_abricate_screen(plasmid_plan))
            plasmid_tsv = plasmid_plan.output_file if plasmid_returncode == 0 else None
            plasmid_hits = parse_plasmidfinder_tsv(result.genome_id, plasmid_tsv)
            all_plasmid_hits.extend(plasmid_hits)
            if plasmid_hits:
                plasmid_genomes_found += 1

            is_hits: tuple = ()
            prophage_hits: tuple = ()
            protein_fasta = protein_path_by_genome.get(result.genome_id)
            if is_hmm_db is not None and protein_fasta is not None and protein_fasta.is_file():
                is_config = HmmScanConfig(
                    output_root=mge_root / "is_screen", hmm_db=is_hmm_db,
                    conda_env=mge_conda_env, evalue=is_max_evalue,
                )
                is_plan = plan_hmmscan(result.genome_id, protein_fasta, is_config, suffix="is")
                is_returncode = step_reuse.run(is_plan.output_file, lambda: execute_hmmscan(is_plan))
                is_domtblout = is_plan.output_file if is_returncode == 0 else None
                is_hits = parse_domtblout(
                    result.genome_id, is_domtblout, is_max_evalue,
                    keep_domain=lambda name: name in IS_PFAM_DOMAINS,
                )

                prophage_config = HmmScanConfig(
                    output_root=mge_root / "prophage_screen", hmm_db=prophage_hmm_db,
                    conda_env=mge_conda_env, evalue=prophage_max_evalue,
                )
                prophage_plan = plan_hmmscan(result.genome_id, protein_fasta, prophage_config, suffix="prophage")
                prophage_returncode = step_reuse.run(prophage_plan.output_file, lambda: execute_hmmscan(prophage_plan))
                prophage_domtblout = prophage_plan.output_file if prophage_returncode == 0 else None
                prophage_hits = parse_domtblout(
                    result.genome_id, prophage_domtblout, prophage_max_evalue,
                    keep_domain=lambda name: name in PROPHAGE_PFAM_DOMAINS,
                )

            if is_hits:
                is_genomes_with_hits += 1
            if prophage_hits:
                prophage_genomes_with_hits += 1

            mge_profiles.append(
                build_mobile_element_profile(
                    result.genome_id, plasmid_hits, is_hits, prophage_hits,
                    islands_by_genome.get(result.genome_id, 0),
                )
            )

            logger.info(
                "Mobile elements %d/%d: %s finished (%d plasmid replicon(s), %d IS hit(s), %d prophage hallmark(s))",
                index, total_mge, result.genome_id, len(plasmid_hits), len(is_hits), len(prophage_hits),
            )

        write_plasmid_hits(tuple(all_plasmid_hits), mge_root / "plasmid_hits.tsv")

        mge_profiles = tuple(mge_profiles)
        mge_matrix = build_mobile_element_matrix(mge_profiles)
        write_mobile_element_matrix(mge_matrix, mge_genome_ids, mge_root / "mobile_element_matrix.tsv")
        write_mobile_element_report(mge_profiles, mge_root / "mobile_element_report.tsv")

        if mge_groups:
            mge_association = compare_mge_groups(mge_matrix, mge_groups)
            write_mge_group_association(mge_association, mge_root / "mobile_element_group_association.tsv")

    # -------------------------------------------------
    # 19. MLST / Genotyping (opt-in)
    #
    # `mlst` auto-detects the matching PubMLST scheme itself (BLASTs
    # against every scheme it bundles) -- no organism-to-scheme mapping
    # needed here. Works directly on genome nucleotide sequence, like
    # the TADB/VFDB/CARD/PlasmidFinder screens above.
    #
    # cgMLST (chewBBACA) is NOT included: three separate real conda
    # install attempts (default version, an older 3.3.9 pin, and a
    # 580s-timeout retry) all failed/timed out in this environment --
    # the same class of dependency-resolution friction as
    # CRISPRCasTyper, MOB-suite, and Phigaro. Even where it installs
    # cleanly, chewBBACA also needs a pre-built, species-specific allele
    # -calling schema (not just "run it on any genome" like mlst) --
    # a real, separate piece of follow-up work, documented rather than
    # silently dropped.
    # -------------------------------------------------

    typing_screened = 0
    mlst_calls_found = 0
    typing_qc_pass = 0
    typing_qc_fail = 0

    if execute_typing:
        typing_root = output_root / "typing"
        mlst_config = MLSTConfig(
            output_root=typing_root / "mlst_screen", conda_env=mlst_conda_env, scheme=mlst_scheme,
        )

        total_typing = len(accepted)
        all_calls = []

        for index, result in enumerate(accepted, 1):
            logger.info(
                "Typing %d/%d: %s starting...",
                index, total_typing, result.genome_id,
            )
            fasta = standardized_root / f"{result.genome_id}.fna"
            mlst_plan = plan_mlst(result.genome_id, fasta, mlst_config)
            mlst_returncode = step_reuse.run(mlst_plan.output_file, lambda: execute_mlst(mlst_plan))
            typing_screened += 1

            mlst_tsv = mlst_plan.output_file if mlst_returncode == 0 else None
            call = parse_mlst_tsv(result.genome_id, mlst_tsv)
            if call is not None:
                all_calls.append(call)
                if call.scheme not in ("", "-"):
                    mlst_calls_found += 1

            qc_result = assess_mlst_quality(result.genome_id, call)
            if qc_result.passed:
                typing_qc_pass += 1
            else:
                typing_qc_fail += 1

            logger.info(
                "Typing %d/%d: %s finished (scheme=%s, ST=%s, qc_passed=%s)",
                index, total_typing, result.genome_id,
                call.scheme if call else None, call.sequence_type if call else None,
                qc_result.passed,
            )

        write_mlst_calls(tuple(all_calls), typing_root / "mlst_calls.tsv")

    if step_reuse.reused:
        logger.info("Resume: reused %d per-genome result(s) from earlier runs (phases 3-7)", step_reuse.reused)

    # -------------------------------------------------
    # 20. SNP / Indel / Core-genome Analysis (opt-in)
    #
    # `snippy` compares each non-reference accepted genome's assembly
    # against ONE reference genome drawn from the accepted set itself
    # (reference_genome_id, defaulting to the first accepted genome) --
    # never a hardcoded species reference. Assemblies, not raw reads, are
    # what this pipeline works with, so snippy runs in its --ctgs
    # (contigs) mode -- confirmed via a real run to produce the same
    # snps.tab/snps.vcf/snps.txt shape as its usual read-mapping mode.
    #
    # Mutation annotation (roadmap subphase 11.5, "SnpEff") needs no
    # separate wrapper: when the reference is a GenBank file with real
    # gene annotations (this project's own annotation output, if
    # execute_annotation ran for the chosen reference genome), snippy's
    # own bundled SnpEff automatically fills in snps.tab's EFFECT/GENE/
    # PRODUCT/AA_POS columns -- verified via a real run using this
    # project's own Bakta GenBank output as reference. Falls back to the
    # reference's plain standardized FASTA (those columns come back
    # empty) if annotation wasn't run -- an honest partial result, not a
    # crash, logged as a warning below.
    #
    # Core-genome SNP matrix (11.3) is `snippy-core`, a real tool already
    # bundled with snippy -- no separate installation.
    # -------------------------------------------------

    variants_screened = 0
    variants_found = 0
    core_genome_genomes = 0
    variant_qc_pass = 0
    variant_qc_fail = 0
    core_alignment_path: Path | None = None

    if execute_variants and len(accepted) < 2:
        logger.info(
            "Variant calling skipped: %d accepted genome(s) -- need a reference plus at least one query.",
            len(accepted),
        )
    elif execute_variants:
        variants_root = output_root / "variants"

        reference_result = accepted[0]
        if reference_genome_id is not None:
            matched = next((r for r in accepted if r.genome_id == reference_genome_id), None)
            if matched is not None:
                reference_result = matched
            else:
                logger.warning(
                    "Variant calling: reference_genome_id %r not among accepted genomes -- "
                    "falling back to %s.",
                    reference_genome_id, reference_result.genome_id,
                )

        reference_summary_row = next(
            (row for row in summary_rows if row.genome_id == reference_result.genome_id), None
        )
        if reference_summary_row is not None and reference_summary_row.genbank_path is not None:
            reference_file = reference_summary_row.genbank_path
        else:
            reference_file = standardized_root / f"{reference_result.genome_id}.fna"
            logger.warning(
                "Variant calling: no annotated GenBank output for reference genome %s -- "
                "using raw FASTA; mutation-effect columns (GENE/PRODUCT/EFFECT) will be empty.",
                reference_result.genome_id,
            )

        snippy_config = SnippyConfig(
            output_root=variants_root / "snippy", conda_env=variants_conda_env,
            mincov=variants_mincov, minfrac=variants_minfrac, minqual=variants_minqual,
            mapqual=variants_mapqual, basequal=variants_basequal,
        )

        query_results = tuple(r for r in accepted if r.genome_id != reference_result.genome_id)
        total_variants = len(query_results)
        per_genome_results = []
        summaries = []
        successful_dirs: list[tuple[str, Path]] = []

        for index, result in enumerate(query_results, 1):
            logger.info(
                "Variant calling %d/%d: %s starting...",
                index, total_variants, result.genome_id,
            )
            query_fasta = standardized_root / f"{result.genome_id}.fna"
            snippy_plan = plan_snippy(result.genome_id, reference_file, query_fasta, snippy_config)
            executed: list[SnippyResult] = []

            def run_and_prune(plan=snippy_plan, executed=executed) -> SnippyResult:
                outcome = execute_snippy(plan)
                if outcome.returncode == 0:
                    prune_snippy_output(plan.output_dir)
                executed.append(outcome)
                return outcome

            # One ledger in snippy/ (entries GENOME/snps.txt); a genome is
            # listed only after snippy succeeded AND was pruned, so a kill
            # mid-genome just redoes that genome (snippy runs with --force).
            step_reuse.run(
                snippy_plan.output_dir / "snps.txt", run_and_prune, ledger_dir=snippy_config.output_root,
            )
            snippy_result = executed[0] if executed else SnippyResult(
                genome_id=result.genome_id, executed=True, returncode=0, stderr="reused from an earlier run",
            )
            variants_screened += 1

            summary = None
            if snippy_result.returncode == 0:
                successful_dirs.append((result.genome_id, snippy_plan.output_dir))
                summary = parse_snps_txt(result.genome_id, snippy_plan.output_dir / "snps.txt")
                if summary is not None:
                    summaries.append(summary)
                    variants_found += summary.total

            per_genome_results.append((result.genome_id, snippy_result, summary))

            logger.info(
                "Variant calling %d/%d: %s finished (returncode=%s, variants=%s)",
                index, total_variants, result.genome_id,
                snippy_result.returncode, summary.total if summary else None,
            )

        if step_reuse.reused:
            logger.info("Resume: reused %d variant-calling result(s) from earlier runs", step_reuse.reused)
        write_variant_summary(tuple(summaries), variants_root / "variant_summary.tsv")

        core_input_dirs = successful_dirs
        if variants_core_genome_ids is not None:
            allowed_core_ids = set(variants_core_genome_ids)
            core_input_dirs = [
                (genome_id, directory) for genome_id, directory in successful_dirs
                if genome_id in allowed_core_ids
            ]
            logger.info(
                "Core-genome merge scoped to %d/%d successfully-called genome(s) via variants_core_genome_ids.",
                len(core_input_dirs), len(successful_dirs),
            )

        core_stats_by_id: dict[str, object] = {}
        if core_input_dirs:
            core_config = SnippyCoreConfig(output_root=variants_root / "core", conda_env=variants_conda_env)
            core_plan = plan_snippy_core(
                reference_file, tuple(directory for _, directory in core_input_dirs), core_config
            )
            with unpacked_core_inputs(tuple(directory for _, directory in core_input_dirs)):
                core_result = execute_snippy_core(core_plan)
            if core_result.returncode != 0:
                logger.error(
                    "snippy-core failed (returncode=%s): %s", core_result.returncode, core_result.stderr[-1500:],
                )
            if core_result.returncode == 0:
                core_stats = parse_core_txt(core_plan.output_dir / "core.txt")
                core_genome_genomes = len(core_stats)
                core_stats_by_id = {stat.genome_id: stat for stat in core_stats}
                write_core_genome_stats(core_stats, variants_root / "core_genome_stats.tsv")
                core_aln_candidate = core_plan.output_dir / f"{core_config.prefix}.aln"
                if core_aln_candidate.is_file():
                    core_alignment_path = core_aln_candidate

        qc_criteria = variant_qc_criteria or VariantQCCriteria()
        for genome_id, snippy_result, summary in per_genome_results:
            qc_result = assess_variant_quality(
                genome_id, snippy_result, summary, core_stats_by_id.get(genome_id), qc_criteria,
            )
            if qc_result.passed:
                variant_qc_pass += 1
            else:
                variant_qc_fail += 1

    if core_alignment_path is None and reuse_existing_variants:
        reused_core_aln = output_root / "variants" / "core" / "core.aln"
        if reused_core_aln.is_file():
            core_alignment_path = reused_core_aln
            logger.info("Variant calling reuse: found existing core-genome alignment at %s", reused_core_aln)
        else:
            logger.warning(
                "Variant calling reuse requested but no existing core-genome alignment found at %s "
                "-- run with execute_variants=True first.",
                reused_core_aln,
            )

    constant_site_pattern: str | None = None

    if execute_phylogeny and phylogeny_use_snp_sites and core_alignment_path is not None:
        snp_sites_config = SnpSitesConfig(output_root=core_alignment_path.parent, conda_env=variants_conda_env)
        # snippy-core's core.aln already holds only variable sites, so snp-sites
        # on it reports 0 invariant sites. The whole-genome core.full.aln next to
        # it carries the real invariant sites that -fconst needs.
        full_alignment_path = core_alignment_path.with_name(f"{core_alignment_path.stem}.full.aln")
        if full_alignment_path.is_file():
            snp_sites_input = full_alignment_path
        else:
            snp_sites_input = core_alignment_path
            logger.warning(
                "Phylogeny: %s not found -- snp-sites runs on %s, so invariant-site counts "
                "for -fconst will likely be 0 and branch lengths inflated.",
                full_alignment_path, core_alignment_path,
            )
        logger.info("Phylogeny: reducing %s to variable sites with snp-sites...", snp_sites_input.name)
        snp_sites_plan = plan_snp_sites(snp_sites_input, snp_sites_config)
        snp_sites_result = execute_snp_sites(snp_sites_plan)
        if snp_sites_result.snp_returncode == 0 and snp_sites_plan.snp_alignment_file.is_file():
            core_alignment_path = snp_sites_plan.snp_alignment_file
            constant_site_pattern = parse_constant_sites(snp_sites_plan.constant_sites_file)
            logger.info(
                "Phylogeny: using SNP-only alignment %s (constant sites: %s)",
                core_alignment_path, constant_site_pattern,
            )
        else:
            logger.warning(
                "snp-sites failed (returncode=%s) -- falling back to the full core-genome alignment.",
                snp_sites_result.snp_returncode,
            )

    # -------------------------------------------------
    # 21. Phylogenomics & Lineage Analysis (opt-in)
    #
    # Builds directly on Phase 20's core-genome alignment (snippy-core's
    # core.aln) -- no separate multiple-sequence-alignment step, and no
    # dependency on Phase 10 (Pangenomics, not yet implemented; roadmap
    # order deliberately changed by the maintainer -- see README). Model
    # selection (ModelFinder) always runs; nothing about the
    # substitution model is organism-specific.
    #
    # Lineage assignment and cluster detection (roadmap 12.4/12.5) are
    # the SAME generic method (single-linkage grouping of leaves by
    # patristic tree distance) at two independently caller-supplied
    # thresholds -- neither has a built-in default, since there is no
    # universal "correct" distance cutoff across bacteria. Leaving a
    # threshold unset skips that grouping rather than guessing one.
    # -------------------------------------------------

    phylogeny_built = False
    phylogeny_taxa = 0
    lineages_assigned = 0
    clusters_assigned = 0
    phylogeny_qc_passed: bool | None = None
    tree = None
    assignments: tuple = ()

    if execute_phylogeny and core_alignment_path is None:
        logger.info(
            "Phylogeny skipped: no core-genome alignment available "
            "(requires execute_variants=True with a successful snippy-core run, "
            "or reuse_existing_variants=True against a prior such run)."
        )
    elif execute_phylogeny:
        phylogeny_root = output_root / "phylogeny"
        iqtree_config = IQTreeConfig(
            output_root=phylogeny_root, conda_env=phylogeny_conda_env,
            bootstrap_replicates=phylogeny_bootstrap_replicates, threads=phylogeny_threads,
            constant_site_pattern=constant_site_pattern, memory_limit=phylogeny_memory_limit,
            model=phylogeny_model, bootstrap_convergence=phylogeny_bootstrap_convergence,
            max_iterations=phylogeny_max_iterations,
        )
        logger.info("Phylogeny: building core-genome tree with IQ-TREE...")
        iqtree_plan = plan_iqtree(core_alignment_path, iqtree_config)
        iqtree_result = execute_iqtree(iqtree_plan)

        best_fit_model = None
        if iqtree_result.returncode == 0:
            treefile = phylogeny_root / f"{iqtree_config.prefix}.treefile"
            report = phylogeny_root / f"{iqtree_config.prefix}.iqtree"
            best_fit_model = parse_best_fit_model(report)
            if treefile.is_file():
                tree = load_tree(treefile)
                phylogeny_built = True
                phylogeny_taxa = tree.count_terminals()
        else:
            logger.error(
                "IQ-TREE failed (returncode=%s), see %s: %s",
                iqtree_result.returncode, phylogeny_root / f"{iqtree_config.prefix}.log",
                iqtree_result.stderr[-1500:],
            )

        logger.info(
            "Phylogeny: finished (returncode=%s, model=%s, taxa=%s)",
            iqtree_result.returncode, best_fit_model, phylogeny_taxa,
        )

        if tree is not None:
            assignments = build_lineage_assignments(
                tree, lineage_distance_threshold, cluster_distance_threshold,
            )
            lineages_assigned = sum(1 for a in assignments if a.lineage_id is not None)
            clusters_assigned = sum(1 for a in assignments if a.cluster_id is not None)
            write_lineage_assignments(
                assignments, phylogeny_root / "lineage_assignments.tsv", phylogeny_metadata,
            )

        qc_criteria = phylogeny_qc_criteria or PhylogenyQCCriteria()
        phylogeny_qc_passed = assess_phylogeny_quality(
            iqtree_result, best_fit_model, tree, qc_criteria,
        ).passed

    # -------------------------------------------------
    # 22. Plasmid & Horizontal Gene Transfer Analysis (opt-in)
    #
    # Reuses Phase 18's real PlasmidFinder hits (all_plasmid_hits) rather
    # than re-screening -- needs execute_mobile_elements=True to have
    # produced at least one real hit. Plasmid-gene/AMR/virulence
    # association additionally uses the gene catalog (Phase 3) and the
    # AMR/virulence hit lists (Phases 4/5); any of those being empty
    # (their stage wasn't run) just means an empty association table for
    # that category, not an error.
    #
    # HGT candidate detection (13.4) uses GC-content compositional-
    # anomaly scoring (a real, standard, independent method), NOT the
    # pangenome-accessory-gene method -- Phase 10 (Pangenomics) is
    # deliberately deferred (see README's roadmap-reorder note).
    # -------------------------------------------------

    plasmid_classified_genomes = 0
    plasmid_borne_genes_found = 0
    plasmid_borne_amr_found = 0
    plasmid_borne_virulence_found = 0
    hgt_candidates_found = 0
    plasmid_network_edges = 0

    if execute_plasmid_hgt and not all_plasmid_hits:
        logger.info(
            "Plasmid/HGT analysis skipped: no plasmid replicon hits available "
            "(requires execute_mobile_elements=True with at least one real hit)."
        )
    elif execute_plasmid_hgt:
        plasmid_hgt_root = output_root / "plasmid_hgt"
        plasmid_hits_tuple = tuple(all_plasmid_hits)

        classifications = build_plasmid_classification(plasmid_hits_tuple)
        plasmid_classified_genomes = len(classifications)
        write_plasmid_classification(classifications, plasmid_hgt_root / "plasmid_classification.tsv")

        network_edges = build_plasmid_network(plasmid_hits_tuple)
        plasmid_network_edges = len(network_edges)
        write_plasmid_network(network_edges, plasmid_hgt_root / "plasmid_network.tsv")

        plasmid_contigs = identify_plasmid_contigs(plasmid_hits_tuple)

        gene_associations = associate_genes_with_plasmids(gene_catalog, plasmid_contigs)
        plasmid_borne_genes_found = sum(1 for a in gene_associations if a.plasmid_borne)

        amr_associations = associate_amr_hits_with_plasmids(tuple(all_hits), plasmid_contigs)
        plasmid_borne_amr_found = sum(1 for a in amr_associations if a.plasmid_borne)

        virulence_associations = associate_virulence_hits_with_plasmids(
            tuple(all_virulence_hits), plasmid_contigs,
        )
        plasmid_borne_virulence_found = sum(1 for a in virulence_associations if a.plasmid_borne)

        write_plasmid_associations(
            gene_associations + amr_associations + virulence_associations,
            plasmid_hgt_root / "plasmid_gene_association.tsv",
        )

        contig_sequences_by_genome: dict[str, dict[str, str]] = {}
        for result in accepted:
            fasta = standardized_root / f"{result.genome_id}.fna"
            if fasta.is_file():
                contig_sequences_by_genome[result.genome_id] = load_contig_sequences(fasta)

        hgt_candidates = detect_hgt_candidates(
            gene_catalog, contig_sequences_by_genome, min_abs_zscore=hgt_min_abs_zscore,
        )
        hgt_candidates_found = len(hgt_candidates)
        write_hgt_candidates(hgt_candidates, plasmid_hgt_root / "hgt_candidates.tsv")

        logger.info(
            "Plasmid/HGT analysis: %d genome(s) classified, %d network edge(s), %d plasmid-borne "
            "gene(s), %d plasmid-borne AMR hit(s), %d plasmid-borne virulence hit(s), %d HGT candidate(s)",
            plasmid_classified_genomes, plasmid_network_edges, plasmid_borne_genes_found,
            plasmid_borne_amr_found, plasmid_borne_virulence_found, hgt_candidates_found,
        )

    # -------------------------------------------------
    # 23. Genomic Epidemiology (opt-in)
    #
    # Reuses Phase 21's real tree and cluster assignments -- needs
    # execute_phylogeny=True to have produced them. Collection date and
    # geographic location are ALWAYS caller-supplied (epi_metadata) --
    # never fetched or invented; real public assembly records frequently
    # lack this entirely (see README's honest example: none of this
    # project's 5 real H. pylori genomes have a real collection_date).
    # -------------------------------------------------

    epi_genomes_dated = 0
    epi_clusters_summarized = 0
    transmission_candidates_found = 0
    root_to_tip_r_squared: float | None = None

    if execute_epidemiology and tree is None:
        logger.info(
            "Genomic epidemiology skipped: no phylogeny tree available "
            "(requires execute_phylogeny=True with a successful IQ-TREE run)."
        )
    elif execute_epidemiology:
        epi_root = output_root / "epidemiology"
        epi_rows = build_epi_metadata(epi_metadata or {})
        epi_genomes_dated = sum(1 for row in epi_rows if row.decimal_year is not None)
        write_epi_metadata(epi_rows, epi_root / "epi_metadata.tsv")

        cluster_summaries = build_cluster_epi_summary(assignments, epi_rows)
        epi_clusters_summarized = len(cluster_summaries)
        write_cluster_epi_summary(cluster_summaries, epi_root / "cluster_epi_summary.tsv")

        transmission_candidates = find_transmission_candidates(
            tree, epi_rows, transmission_max_patristic_distance, transmission_max_time_difference_years,
        )
        transmission_candidates_found = len(transmission_candidates)
        write_transmission_candidates(transmission_candidates, epi_root / "transmission_candidates.tsv")

        root_to_tip_points = build_root_to_tip_points(tree, epi_rows)
        write_root_to_tip_points(root_to_tip_points, epi_root / "root_to_tip.tsv")
        regression = fit_root_to_tip_regression(root_to_tip_points)
        if regression is not None:
            root_to_tip_r_squared = regression.r_squared

        root_to_tip_distances = compute_root_to_tip_distances(tree)
        epidemiology_report_rows = build_epidemiology_report(assignments, epi_rows, root_to_tip_distances)
        write_epidemiology_report(epidemiology_report_rows, epi_root / "epidemiology_report.tsv")

        logger.info(
            "Genomic epidemiology: %d genome(s) dated, %d cluster(s) summarized, "
            "%d transmission candidate(s), root-to-tip R²=%s",
            epi_genomes_dated, epi_clusters_summarized, transmission_candidates_found, root_to_tip_r_squared,
        )

    # -------------------------------------------------
    # 24. Pangenomics (opt-in)
    #
    # Needs real annotated GFF3 files from Phase 2 (Prokka/Bakta, with
    # embedded ##FASTA) for at least 2 accepted genomes -- Panaroo's own
    # real input requirement. Deliberately implemented LAST among phases
    # 10-15 per the user's explicit reordering (phases 11-14 don't need
    # a pangenome; see README's roadmap-reorder note). Core/soft-core/
    # shell/cloud percentage bands are Panaroo's own real convention
    # (shared with Roary), not invented here.
    # -------------------------------------------------

    pangenome_genomes = 0
    core_genes_found = 0
    soft_core_genes_found = 0
    shell_genes_found = 0
    cloud_genes_found = 0
    unique_genes_found = 0
    pangenome_presence_matrix = None

    pangenomics_gff_paths = tuple(
        row.gff_path for row in summary_rows
        if row.gff_path is not None and row.gff_path.is_file()
    )
    # Panaroo names its matrix columns after each input GFF3 file's stem
    # -- for this pipeline's own annotation output, that's always
    # "genome_<genome_id>" (Phase 3's real filename convention), not our
    # own genome_id. Build the real mapping to normalize it back.
    pangenomics_genome_id_by_column = {
        row.gff_path.stem: row.genome_id for row in summary_rows
        if row.gff_path is not None and row.gff_path.is_file()
    }

    if execute_pangenomics and len(pangenomics_gff_paths) < 2:
        logger.info(
            "Pangenomics skipped: %d annotated genome(s) with a real GFF3 file -- "
            "need execute_annotation=True with at least 2 successfully annotated genomes.",
            len(pangenomics_gff_paths),
        )
    elif execute_pangenomics:
        pangenomics_root = output_root / "pangenomics"
        panaroo_config = PanarooConfig(
            output_root=pangenomics_root, conda_env=pangenomics_conda_env,
            clean_mode=pangenomics_clean_mode, threads=cpus,
            merge_threads=pangenomics_merge_threads,
        )
        if pangenomics_tool == "ppanggolin":
            logger.info("Pangenomics: building pangenome with PPanGGOLiN (%d genomes)...", len(pangenomics_gff_paths))
            panaroo_result = execute_ppanggolin(pangenomics_gff_paths, PpanggolinConfig(
                output_root=pangenomics_root, conda_env=ppanggolin_conda_env, threads=cpus,
            ))
        elif pangenomics_batch_size:
            logger.info("Pangenomics: building pangenome with Panaroo (%d genomes)...", len(pangenomics_gff_paths))
            panaroo_result = execute_panaroo_batched(
                pangenomics_gff_paths, panaroo_config, pangenomics_batch_size, log=logger.info,
            )
        else:
            logger.info("Pangenomics: building pangenome with Panaroo (%d genomes)...", len(pangenomics_gff_paths))
            panaroo_result = execute_panaroo(plan_panaroo(pangenomics_gff_paths, panaroo_config))

        if panaroo_result.returncode == 0:
            stats = parse_summary_statistics(pangenomics_root / "summary_statistics.txt")
            if stats is not None:
                pangenome_genomes = len(pangenomics_gff_paths)
                core_genes_found = stats.core_genes
                soft_core_genes_found = stats.soft_core_genes
                shell_genes_found = stats.shell_genes
                cloud_genes_found = stats.cloud_genes
                write_pangenome_stats(stats, pangenomics_root / "pangenome_stats.tsv")
                render_pangenome_stats_svg(stats, pangenomics_root / "pangenome_stats.svg")

            matrix = parse_presence_absence_rtab(
                pangenomics_root / "gene_presence_absence.Rtab", pangenomics_genome_id_by_column,
            )
            pangenome_presence_matrix = matrix
            if matrix is not None:
                classifications = classify_pangenome_genes(matrix)
                write_gene_classifications(classifications, pangenomics_root / "gene_classifications.tsv")

                unique_genes = find_unique_genes(matrix)
                unique_genes_found = len(unique_genes)
                write_unique_genes(unique_genes, pangenomics_root / "unique_genes.tsv")

        if panaroo_result.returncode != 0:
            # 137 = SIGKILL, almost always the kernel OOM killer.
            logger.error(
                "Pangenomics FAILED (returncode=%s%s): %s", panaroo_result.returncode,
                ", likely out of memory" if panaroo_result.returncode in (137, -9) else "",
                panaroo_result.stderr.strip()[-300:],
            )
        logger.info(
            "Pangenomics: finished (returncode=%s, core=%d, soft_core=%d, shell=%d, cloud=%d, unique=%d)",
            panaroo_result.returncode, core_genes_found, soft_core_genes_found,
            shell_genes_found, cloud_genes_found, unique_genes_found,
        )

    # -------------------------------------------------
    # 25. PFGE Simulation (opt-in)
    #
    # In silico restriction digestion via Biopython's real
    # Bio.Restriction database (1,088 real enzymes derived from REBASE)
    # -- a well-established real bioinformatics technique (the same idea
    # behind EMBOSS restrict/remap, NEBcutter, SnapGene/ApE), not
    # something invented here. Enzymes are ALWAYS caller-supplied
    # (pfge_enzymes) -- never all 1,088 by default, never guessed.
    #
    # Circularity is decided per genome from its real assembly-level
    # classification (modules.qc.assembly_classification, reading the
    # RAW input file's own real header text, not the standardized one --
    # standardization replaces headers with "genome_id|contig_NNNNNN",
    # losing the real "complete genome"/"whole genome shotgun sequence"
    # wording): "complete" assemblies are treated as circular (real
    # bacterial replicons are circular molecules); draft/scaffold/
    # contig-level assemblies are treated as linear, since a fragmented
    # assembly's true contig order relative to the real circular
    # molecule is unknown -- treating each of its contigs as its own
    # circle would invent a fictitious extra junction fragment at an
    # arbitrary, wrong point.
    # -------------------------------------------------

    pfge_genomes_digested = 0
    pfge_fragments_found = 0
    pfge_pattern_groups_found = 0
    pfge_gel_images_written = 0

    if execute_pfge and not pfge_enzymes:
        logger.info("PFGE simulation skipped: no enzyme(s) specified (pfge_enzymes is empty).")
    elif execute_pfge:
        pfge_root = output_root / "pfge"
        all_results = []
        results_by_enzyme: dict[str, list] = {enzyme: [] for enzyme in pfge_enzymes}

        for index, result in enumerate(accepted, 1):
            genome_input = genome_by_id.get(result.genome_id)
            circular = True
            if genome_input is not None:
                classification = classify_assembly(result.genome_id, genome_input.path)
                circular = classification.level == LEVEL_COMPLETE

            fasta = standardized_root / f"{result.genome_id}.fna"
            for enzyme_name in pfge_enzymes:
                digest = digest_genome(result.genome_id, fasta, enzyme_name, circular=circular)
                if digest is not None:
                    all_results.append(digest)
                    pfge_fragments_found += digest.fragment_count
                    results_by_enzyme[enzyme_name].append(digest)

            pfge_genomes_digested += 1
            logger.info(
                "PFGE %d/%d: %s digested (circular=%s)",
                index, len(accepted), result.genome_id, circular,
            )

        write_fragment_results(tuple(all_results), pfge_root / "pfge_fragments.tsv")

        # Real genomes sharing the same real fragment pattern (within a
        # real molecular-epidemiology tolerance -- see
        # modules.pfge.pattern_comparison) are collapsed to one
        # representative lane before rendering, and the resulting
        # representative set is split across multiple gel images at
        # most pfge_lanes_per_gel lanes each -- mirroring a real gel's
        # physical lane-count limit rather than drawing every genome
        # onto one unrealistically wide image.
        for enzyme_name, enzyme_results in results_by_enzyme.items():
            if not enzyme_results:
                continue

            groups = group_by_pattern(tuple(enzyme_results), pfge_pattern_tolerance_percent)
            pfge_pattern_groups_found += len(groups)
            write_pattern_groups(groups, pfge_root / f"pattern_groups_{enzyme_name}.tsv")

            representative_lanes = {
                group.representative.genome_id: group.representative.fragment_lengths
                for group in groups
            }
            written = render_gel_batches(
                representative_lanes, enzyme_name, pfge_root, pfge_lanes_per_gel,
            )
            pfge_gel_images_written += len(written)

        logger.info(
            "PFGE simulation: %d genome(s) digested with %d enzyme(s), %d total fragment(s), "
            "%d pattern group(s), %d gel image(s) written",
            pfge_genomes_digested, len(pfge_enzymes), pfge_fragments_found,
            pfge_pattern_groups_found, pfge_gel_images_written,
        )

    # -------------------------------------------------
    # 26. Comparative & Association Analysis (opt-in via comparison_groups)
    #
    # A single caller-supplied multi-group definition (comparison_groups)
    # is tested against every real feature matrix already built by
    # earlier phases (AMR/virulence/TA/defense/mobile-element/pangenome)
    # -- reusing the SAME real Fisher's-exact machinery those phases
    # already use for their own single-group association
    # (amr_phenotypes/virulence_groups/ta_groups/defense_groups/
    # mge_groups, which still work independently of this), instead of
    # specifying the same grouping separately for each layer. Every
    # resulting p-value across every (group, layer, feature) combination
    # gets a real multiple-testing correction (Bonferroni + Benjamini-
    # Hochberg FDR) in one place. Optional stratify_by additionally runs
    # a real Mantel-Haenszel stratified test per (group, layer, feature).
    # -------------------------------------------------

    comparative_associations_found = 0
    comparative_significant_after_correction = 0
    stratified_associations_found = 0

    if comparison_groups:
        comparative_root = output_root / "comparative"
        layer_matrices: dict[str, dict] = {}
        if amr_matrix:
            layer_matrices["amr"] = amr_matrix
        if virulence_matrix:
            layer_matrices["virulence"] = virulence_matrix
        if ta_matrix:
            layer_matrices["toxin_antitoxin"] = ta_matrix
        if defense_matrix:
            layer_matrices["defense"] = defense_matrix
        if mge_matrix:
            layer_matrices["mobile_elements"] = mge_matrix
        if pangenome_presence_matrix is not None:
            # Same genome_id -> {gene: bool} shape every other layer's
            # matrix already has -- feeds into the SAME loop below for
            # both plain and stratified association, rather than a
            # separate pangenome-only code path.
            layer_matrices["pangenome"] = {
                genome_id: {
                    gene: presence.get(genome_id, False)
                    for gene, presence in pangenome_presence_matrix.genes.items()
                }
                for genome_id in pangenome_presence_matrix.genome_ids
            }

        all_p_values: list[tuple[str, float]] = []
        all_mh_results = []

        for group_name, group_membership in comparison_groups.items():
            for layer_name, layer_matrix in layer_matrices.items():
                assoc_results = compare_groups(layer_matrix, group_membership)
                for r in assoc_results:
                    all_p_values.append((f"{group_name}|{layer_name}|{r.feature}", r.p_value))
                write_group_association(
                    assoc_results, comparative_root / f"{group_name}__{layer_name}_association.tsv",
                )
                comparative_associations_found += len(assoc_results)

            if stratify_by:
                for layer_name, layer_matrix in layer_matrices.items():
                    features = sorted({feature for row in layer_matrix.values() for feature in row})
                    layer_mh_results = []
                    for feature in features:
                        strata = build_strata(layer_matrix, feature, group_membership, stratify_by)
                        mh_result = mantel_haenszel_test(feature, strata)
                        if mh_result is not None:
                            layer_mh_results.append(mh_result)
                    if layer_mh_results:
                        write_mantel_haenszel_results(
                            tuple(layer_mh_results),
                            comparative_root / f"{group_name}__{layer_name}_stratified.tsv",
                        )
                        all_mh_results.extend(layer_mh_results)

        stratified_associations_found = len(all_mh_results)

        if all_p_values:
            corrected = correct_p_values(tuple(all_p_values))
            write_corrected_p_values(corrected, comparative_root / "multiple_testing_correction.tsv")
            comparative_significant_after_correction = sum(
                1 for c in corrected if c.benjamini_hochberg < comparative_significance_threshold
            )

        logger.info(
            "Comparative analysis: %d group(s), %d association(s) tested, %d significant after "
            "BH-FDR correction, %d stratified test(s)",
            len(comparison_groups), comparative_associations_found,
            comparative_significant_after_correction, stratified_associations_found,
        )

    # -------------------------------------------------
    # 27. Integrated Multi-layer Analysis (opt-in)
    #
    # Reads the pipeline's own real per-genome output files already
    # written by every earlier phase (a real, decoupled join -- see
    # modules.integration.data_model) rather than needing every earlier
    # phase's intermediate objects threaded through this already-large
    # function; works regardless of which of those phases were actually
    # enabled for this run, skipping any that weren't. Cross-layer
    # association (17.5) reuses the SAME real Fisher's-exact test as
    # every other association in this pipeline; the interpretation
    # report (17.6) is a templated summary of real numbers, not a
    # generated narrative.
    # -------------------------------------------------

    integrated_genomes = 0
    cross_layer_associations_tested = 0

    if execute_integration:
        integration_root = output_root / "integration"
        accepted_genome_ids = tuple(result.genome_id for result in accepted)

        integrated_rows = build_integrated_rows(output_root, accepted_genome_ids)
        integrated_genomes = len(integrated_rows)
        write_integrated_rows(integrated_rows, integration_root / "integrated_genome_data.tsv")

        cross_layer_results = cross_layer_associations(integrated_rows)
        cross_layer_associations_tested = len(cross_layer_results)
        write_cross_layer_associations(cross_layer_results, integration_root / "cross_layer_associations.tsv")

        interpretation_text = build_interpretation_report(
            integrated_rows, cross_layer_results, comparative_significance_threshold,
        )
        write_interpretation_report(interpretation_text, integration_root / "interpretation_report.txt")

        logger.info(
            "Integrated analysis: %d genome(s), %d cross-layer association(s) tested",
            integrated_genomes, cross_layer_associations_tested,
        )

    # -------------------------------------------------
    # 28. Final result
    # -------------------------------------------------

    result = PipelineRunResult(
        project=context.project_name,
        discovered=len(genomes),
        valid=len(valid_results),
        qc_pass=len(qc_passed),
        qc_fail=len(qc_failed),
        filtered_pass=len(accepted),
        standardized=standardized_count,
        annotation_plans=len(annotation_plans),
        annotation_success=annotation_success,
        annotation_failed=annotation_failed,
        annotation_qc_pass=annotation_qc_pass,
        annotation_qc_fail=annotation_qc_fail,
        gene_catalog_entries=gene_catalog_entries,
        functional_annotation_entries=functional_annotation_entries,
        functional_category_genomes=functional_category_genomes,
        amr_screened=amr_screened,
        amr_genes_found=amr_genes_found,
        amr_extended_hits_found=amr_extended_hits_found,
        amr_failed=amr_failed,
        point_mutation_hits_found=point_mutation_hits_found,
        mechanism_hits_found=mechanism_hits_found,
        antimicrobial_peptides_screened=antimicrobial_peptides_screened,
        antimicrobial_peptide_candidates_found=antimicrobial_peptide_candidates_found,
        antimicrobial_peptides_failed=antimicrobial_peptides_failed,
        virulence_screened=virulence_screened,
        virulence_genes_found=virulence_genes_found,
        pathogenicity_islands_found=pathogenicity_islands_found,
        ta_screened=ta_screened,
        ta_pairs_found=ta_pairs_found,
        crispr_arrays_found=crispr_arrays_found,
        cas_genomes_with_hits=cas_genomes_with_hits,
        rm_genomes_with_hits=rm_genomes_with_hits,
        plasmid_genomes_found=plasmid_genomes_found,
        is_genomes_with_hits=is_genomes_with_hits,
        prophage_genomes_with_hits=prophage_genomes_with_hits,
        typing_screened=typing_screened,
        mlst_calls_found=mlst_calls_found,
        typing_qc_pass=typing_qc_pass,
        typing_qc_fail=typing_qc_fail,
        variants_screened=variants_screened,
        variants_found=variants_found,
        core_genome_genomes=core_genome_genomes,
        variant_qc_pass=variant_qc_pass,
        variant_qc_fail=variant_qc_fail,
        phylogeny_built=phylogeny_built,
        phylogeny_taxa=phylogeny_taxa,
        lineages_assigned=lineages_assigned,
        clusters_assigned=clusters_assigned,
        phylogeny_qc_passed=phylogeny_qc_passed,
        plasmid_classified_genomes=plasmid_classified_genomes,
        plasmid_borne_genes_found=plasmid_borne_genes_found,
        plasmid_borne_amr_found=plasmid_borne_amr_found,
        plasmid_borne_virulence_found=plasmid_borne_virulence_found,
        hgt_candidates_found=hgt_candidates_found,
        plasmid_network_edges=plasmid_network_edges,
        epi_genomes_dated=epi_genomes_dated,
        epi_clusters_summarized=epi_clusters_summarized,
        transmission_candidates_found=transmission_candidates_found,
        root_to_tip_r_squared=root_to_tip_r_squared,
        pangenome_genomes=pangenome_genomes,
        core_genes_found=core_genes_found,
        soft_core_genes_found=soft_core_genes_found,
        shell_genes_found=shell_genes_found,
        cloud_genes_found=cloud_genes_found,
        unique_genes_found=unique_genes_found,
        pfge_genomes_digested=pfge_genomes_digested,
        pfge_fragments_found=pfge_fragments_found,
        pfge_pattern_groups_found=pfge_pattern_groups_found,
        pfge_gel_images_written=pfge_gel_images_written,
        comparative_associations_found=comparative_associations_found,
        comparative_significant_after_correction=comparative_significant_after_correction,
        stratified_associations_found=stratified_associations_found,
        integrated_genomes=integrated_genomes,
        cross_layer_associations_tested=cross_layer_associations_tested,
        provenance=provenance_count,
    )

    logger.info(
        "Integrated pipeline completed: %s",
        result,
    )

    # -------------------------------------------------
    # Phase 18.7: real wall-clock timing for this run, written using only
    # time.perf_counter() (no profiling dependency added).
    # -------------------------------------------------

    total_elapsed = time.perf_counter() - pipeline_start_time
    write_benchmark_report(
        (StageTiming(stage="total_pipeline", elapsed_seconds=total_elapsed, item_count=len(genomes)),),
        output_root / "benchmark" / "stage_timings.tsv",
    )

    # -------------------------------------------------
    # Phase 18.9: real structured run-history storage (SQLite, stdlib
    # only) -- every completed run is recorded so results can be compared
    # across runs/machines later.
    # -------------------------------------------------

    record_run(
        output_root / "genomepipe_runs.db",
        context.project_name,
        config_path,
        pipeline_started_at,
        result,
    )

    return result