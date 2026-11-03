"""Pure, static data describing Genomepipe's 17 real pipeline stages --
shared by the webapp (live status/progress display) and the narrative
project-report generator (modules.project_report), so both describe the
same 17 stages from exactly one place rather than two drifting copies.

Deliberately contains no process-liveness or log-parsing logic (that
stays in webapp/app.py, which is the only caller that needs "is a
process running right now" -- a final/narrative report only ever asks
"did this stage's real output land on disk," not "what's the live
percentage").
"""

from __future__ import annotations

# One real output file per stage whose existence means that stage's
# run_existing_project call actually completed -- checked directly on
# disk, not inferred from log text.
PHASE_OUTPUT_MARKERS = {
    1: "annotation/annotation_summary.tsv",
    2: "amr/amr_report.tsv",
    3: "virulence/virulence_report.tsv",
    4: "toxin_antitoxin/ta_report.tsv",
    5: "defense/defense_report.tsv",
    6: "mobile_elements/mobile_element_report.tsv",
    7: "typing/mlst_calls.tsv",
    8: "variants/variant_summary.tsv",
    9: "phylogeny/lineage_assignments.tsv",
    10: "plasmid_hgt/plasmid_classification.tsv",
    11: "pangenomics/pangenome_stats.tsv",
    12: "pfge/pfge_fragments.tsv",
    13: "integration/integrated_genome_data.tsv",
    14: "resistance_emergence/determinant_origins.tsv",
    15: "gwas/gwas_summary.tsv",
    16: "protein_lm/gene_summary.tsv",
    17: "manuscript/manuscript.md",
}

# Real output subfolder each stage's own Results section reads from.
# Plasmid & HGT re-screens mobile elements internally but its Results
# page shows only its own real plasmid_hgt/ output -- mobile_elements/
# already has its own dedicated stage page.
PHASE_OUTPUT_DIRS = {
    1: ("annotation",),
    2: ("amr",),
    3: ("virulence",),
    4: ("toxin_antitoxin",),
    5: ("defense",),
    6: ("mobile_elements",),
    7: ("typing",),
    8: ("variants",),
    9: ("phylogeny",),
    10: ("plasmid_hgt",),
    11: ("pangenomics",),
    12: ("pfge",),
    13: ("integration",),
    14: ("resistance_emergence",),
    15: ("gwas",),
    16: ("protein_lm",),
    17: ("manuscript",),
}

# Short display names for the webapp's icon grid -- PHASE_LABELS
# (run_full_pipeline_phased.py) are full descriptions meant for a
# stage's own detail page header, too long for a narrow icon tile.
PHASE_SHORT_LABELS = {
    1: "Annotation",
    2: "AMR",
    3: "Virulence",
    4: "Toxin-Antitoxin",
    5: "CRISPR-Cas & Defense",
    6: "Mobile Elements",
    7: "MLST",
    8: "Variant Calling",
    9: "Phylogenomics",
    10: "Plasmid & HGT",
    11: "Pangenomics",
    12: "PFGE",
    13: "Integration",
    14: "Resistance Emergence",
    15: "GWAS",
    16: "Protein LM",
    17: "Manuscript",
}

# One icon per stage, picked to match what it actually does.
PHASE_ICONS = {
    1: "🧬",  # Annotation -- the genome itself
    2: "🛡️",  # AMR -- resistance
    3: "☣️",  # Virulence -- pathogenicity factors
    4: "⚔️",  # Toxin-Antitoxin -- opposing gene pair
    5: "✂️",  # CRISPR-Cas & Defense -- CRISPR's own cutting/editing imagery
    6: "🔀",  # Mobile Elements -- transposition/movement within the genome
    7: "🏷️",  # MLST -- typing/classification tag
    8: "🧪",  # Variant Calling -- experimental/lab comparison
    9: "🌳",  # Phylogenomics -- a tree, literally
    10: "🔌",  # Plasmid & HGT -- transfer/connection between genomes
    11: "🧩",  # Pangenomics -- gene-family composition, pieces fitting together
    12: "⚡",  # PFGE -- Pulsed-Field Gel Electrophoresis, literally electric pulses
    13: "🔗",  # Integration -- linking every layer together
    14: "🔁",  # Resistance emergence -- repeated (convergent) origins on the tree
    15: "🎯",  # GWAS -- pinpointing associated genes
    16: "🤖",  # Protein language model -- AI scoring of mutations
    17: "📝",  # Manuscript -- the draft written from the other stages' output
}

PHASE_STATUS_ICON = {"done": "✅", "running": "🟡", "pending": "⬜"}

# Stages that produce an empty or skipped result -- not a crash, just
# nothing real to show -- without a specific earlier stage's real output
# already on disk. Most stages only *benefit* from Annotation having run
# (e.g. AMR's core AMRFinderPlus/CARD screening works standalone; only
# its extra mechanism-keyword layer needs the gene catalog) rather than
# strictly requiring it, so only the two genuinely hard, all-or-nothing
# dependencies are listed: Phylogenomics needs Variant Calling's real
# core-genome alignment, and Pangenomics needs 2+ real annotated genomes.
PHASE_HARD_PREREQUISITES = {
    9: 8,   # Phylogenomics <- Variant Calling
    11: 1,  # Pangenomics <- Annotation
    14: 9,  # Resistance emergence <- Phylogenomics (tree)
    15: 9,  # GWAS <- Phylogenomics (tree); unitigs come from the assemblies
    16: 2,  # Protein LM <- AMR Genomics (mutation catalog genes)
    # The draft needs at least one stage's real numbers to describe; AMR is
    # the earliest stage whose output every section of it reads.
    17: 2,  # Manuscript <- AMR Genomics
}
