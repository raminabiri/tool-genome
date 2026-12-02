"""Registry of optional analysis stages offered by the interactive wizard
(modules.core.cli) and any future CLI on top of run_existing_project.

Adding a later phase's stage (Phase 6+) is a matter of adding one entry
here -- the wizard itself reads this list generically and never needs to
change.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any


@dataclass(frozen=True)
class PipelineStage:
    key: str
    label: str
    enabled_by_default: bool
    kwargs: dict[str, Any] = field(default_factory=dict)


PIPELINE_STAGES: tuple[PipelineStage, ...] = (
    PipelineStage(
        key="annotation",
        label="Annotation (Bakta)",
        enabled_by_default=True,
        kwargs={
            "execute_annotation": True,
            "annotation_tool": "bakta",
            "annotation_conda_env": "genomepipe_tools",
        },
    ),
    PipelineStage(
        key="amr",
        label="AMR Genomics (AMRFinderPlus + CARD)",
        enabled_by_default=True,
        kwargs={
            "execute_amr": True,
            "amr_conda_env": "genomepipe_tools",
            "amr_extra_abricate_databases": ("card",),
        },
    ),
    PipelineStage(
        key="antimicrobial_peptides",
        label="Antimicrobial Peptide Candidates (Macrel)",
        # Off by default: requires Macrel in its own environment and
        # reports in-silico candidates, not experimentally validated activity.
        enabled_by_default=False,
        kwargs={
            "execute_antimicrobial_peptides": True,
            "amp_conda_env": "macrel_env",
        },
    ),
    PipelineStage(
        key="virulence",
        label="Virulence & Pathogenicity (VFDB + IslandPath)",
        enabled_by_default=True,
        kwargs={
            "execute_virulence": True,
            "virulence_conda_env": "genomepipe_tools",
            "islandpath_conda_env": "islandpath_env",
        },
    ),
    PipelineStage(
        key="toxin_antitoxin",
        label="Toxin-Antitoxin Systems (TADB/BLAST + Pfam-HMM)",
        # Off by default (unlike the three above): its first run per
        # project downloads + builds a BLAST database, extra latency/
        # network dependency the other three don't have.
        enabled_by_default=False,
        kwargs={
            "execute_toxin_antitoxin": True,
            "ta_conda_env": "genomepipe_tools",
        },
    ),
    PipelineStage(
        key="defense",
        label="CRISPR-Cas, Restriction-Modification & Defense Systems (minced + Pfam-HMM)",
        # Off by default, same reasoning as toxin_antitoxin: the Cas/R-M
        # layer builds its own HMM subset on first use.
        enabled_by_default=False,
        kwargs={
            "execute_defense": True,
            "defense_conda_env": "genomepipe_tools",
        },
    ),
    PipelineStage(
        key="mobile_elements",
        label="Mobile Genetic Elements (PlasmidFinder + Pfam-HMM)",
        enabled_by_default=False,
        kwargs={
            "execute_mobile_elements": True,
            "mge_conda_env": "genomepipe_tools",
        },
    ),
    PipelineStage(
        key="typing",
        label="MLST Genotyping (mlst, auto-detected PubMLST scheme)",
        # Off by default: needs its own dedicated conda env (mlst_env) due
        # to a Perl-version conflict with genomepipe_tools. cgMLST
        # (chewBBACA) is not offered here -- repeated real install
        # attempts failed on this machine (see README limitations).
        enabled_by_default=False,
        kwargs={
            "execute_typing": True,
            "mlst_conda_env": "mlst_env",
        },
    ),
    PipelineStage(
        key="variants",
        label="SNP / Indel / Core-genome Analysis (Snippy + Snippy-core)",
        # Off by default: needs its own dedicated conda env (snippy_env),
        # and only does something useful with 2+ accepted genomes (one
        # becomes the reference, the rest are compared against it).
        enabled_by_default=False,
        kwargs={
            "execute_variants": True,
            "variants_conda_env": "snippy_env",
        },
    ),
    PipelineStage(
        key="phylogeny",
        label="Phylogenomics & Lineage Analysis (IQ-TREE, needs the variants stage)",
        # Off by default: needs its own dedicated conda env (iqtree_env)
        # AND the variants stage's core-genome alignment as input -- the
        # wizard should offer this together with "variants", not alone.
        enabled_by_default=False,
        kwargs={
            "execute_phylogeny": True,
            "phylogeny_conda_env": "iqtree_env",
        },
    ),
    PipelineStage(
        key="plasmid_hgt",
        label="Plasmid & Horizontal Gene Transfer Analysis (needs the mobile_elements stage)",
        # Off by default: needs mobile_elements's real PlasmidFinder hits
        # as input -- the wizard should offer this together with
        # "mobile_elements", not alone. No new conda env of its own (pure
        # analysis over already-produced outputs, no external tool).
        enabled_by_default=False,
        kwargs={
            "execute_plasmid_hgt": True,
        },
    ),
    PipelineStage(
        key="epidemiology",
        label="Genomic Epidemiology (needs the phylogeny stage + caller-supplied dates/locations)",
        # Off by default: needs the phylogeny stage's real tree as input
        # -- the wizard should offer this together with "phylogeny", not
        # alone. Collection date/location are always caller-supplied
        # (epi_metadata); this stage does nothing meaningful without them
        # even when enabled. No new conda env (pure analysis).
        enabled_by_default=False,
        kwargs={
            "execute_epidemiology": True,
        },
    ),
    PipelineStage(
        key="pangenomics",
        label="Pangenomics (Panaroo, needs the annotation stage + 2+ genomes)",
        # Off by default: needs its own dedicated conda env (panaroo_env,
        # a heavy Perl+Python dependency mix) AND at least 2 genomes'
        # real annotation GFF3 output as input.
        enabled_by_default=False,
        kwargs={
            "execute_pangenomics": True,
            "pangenomics_conda_env": "panaroo_env",
        },
    ),
    PipelineStage(
        key="pfge",
        label="PFGE Simulation (in silico restriction digest, real enzyme(s) required)",
        # Off by default: pfge_enzymes must be explicitly supplied by the
        # wizard caller (never all 1,088 real Bio.Restriction enzymes by
        # default) -- selecting this stage alone runs nothing useful
        # without also setting pfge_enzymes.
        enabled_by_default=False,
        kwargs={
            "execute_pfge": True,
        },
    ),
)


def merge_stage_kwargs(selected_keys: tuple[str, ...]) -> dict[str, Any]:
    merged: dict[str, Any] = {}
    for stage in PIPELINE_STAGES:
        if stage.key in selected_keys:
            merged.update(stage.kwargs)
    return merged
