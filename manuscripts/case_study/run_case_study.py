"""Genomepipe manuscript case study (Briefings in Bioinformatics draft, Section 4).

Runs the FULL real pipeline (annotation -> integrated multi-layer analysis)
over 50 real H. pylori genomes, randomly sampled (seed=42, reproducible)
from this machine's already-downloaded ~13,200-genome real collection
(projects/helicobacter_pylori/input/genomes/), restricted to genomes
carrying BOTH a real collection_date and a real geo_loc_name BioSample
attribute (93% of the full collection has both) so the epidemiology and
comparative-association phases have real, non-invented data to work with,
not placeholders.

All output goes to: projects/helicobacter_pylori/manuscript/case_study/output/
-- nested under the single consolidated helicobacter_pylori project
folder (not a separate top-level projects/helicobacter_pylori_case_study/
folder) so there is exactly one project root for this organism.

Usage:
    .venv/bin/python3 manuscripts/case_study/run_case_study.py

This is a REAL, heavy run (real Bakta annotation + AMR/virulence/TA/
defense/mobile-element screening + real Snippy variant calling + real
IQ-TREE phylogeny + real Panaroo pangenome analysis, all x50 genomes) --
expect it to take on the order of a few hours on this machine (14 cores,
30GB RAM). Run it in the background so it survives a disconnected
terminal, e.g.:

    nohup .venv/bin/python3 manuscripts/case_study/run_case_study.py \
        > manuscripts/case_study/case_study_run.log 2>&1 &

Then watch progress with:
    tail -f projects/helicobacter_pylori/manuscript/case_study/output/logs/pipeline.log

The script is idempotent: re-running it will not re-select/re-copy
genomes if 50 are already present, and run_existing_project itself is
deterministic (Phase 18.5) -- a repeat run reproduces the same output.
"""

from __future__ import annotations

import ast
import csv
import json
import random
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

SOURCE_GENOMES_DIR = (
    ROOT / "projects" / "helicobacter_pylori" / "input" / "genomes" / "ncbi_dataset" / "data"
)
METADATA_CSV = ROOT / "projects" / "helicobacter_pylori" / "input" / "metadata" / "metadata_all.csv"

CASE_STUDY_ROOT = ROOT / "projects" / "helicobacter_pylori" / "manuscript" / "case_study"
CONFIG_PATH = CASE_STUDY_ROOT / "config" / "project.yaml"
GENOMES_DIR = CASE_STUDY_ROOT / "input" / "genomes"
MANIFEST_PATH = CASE_STUDY_ROOT / "selection_manifest.tsv"
EPI_METADATA_PATH = CASE_STUDY_ROOT / "epi_metadata.json"
COMPARISON_GROUPS_PATH = CASE_STUDY_ROOT / "comparison_groups.json"

N_GENOMES = 50
SEED = 42

BAKTA_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db"
TA_PFAM_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db" / "pfam.h3m"


# Real NCBI BioSample placeholder strings that mean "no real value was
# ever recorded" -- these are non-empty but NOT real data, and were
# found (via a direct check of this project's own downloaded metadata)
# to affect ~2,800 collection_date and ~470 geo_loc_name records. A
# naive "is this field non-empty" check would silently treat them as
# real dates/locations.
_PLACEHOLDER_VALUES = {
    "missing", "not applicable", "not collected", "unknown", "na", "n/a",
    "not available", "restricted access", "missing: lab stock",
}


def _is_real_value(value: str | None) -> bool:
    return bool(value) and value.strip().lower() not in _PLACEHOLDER_VALUES


def _load_metadata() -> dict[str, dict[str, str]]:
    """Real BioSample collection_date/geo_loc_name/assembly_level per
    accession, parsed from the real NCBI datasets metadata CSV already
    downloaded for this project. Only accessions with BOTH a real
    (non-placeholder) date and a real location are kept."""
    metadata: dict[str, dict[str, str]] = {}
    with METADATA_CSV.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            accession = row["accession"]
            try:
                info = ast.literal_eval(row["assembly_info"])
            except (ValueError, SyntaxError):
                continue
            if not isinstance(info, dict):
                continue
            biosample = info.get("biosample", {}) or {}
            date = biosample.get("collection_date")
            geo = biosample.get("geo_loc_name")
            level = info.get("assembly_level", "")
            if _is_real_value(date) and _is_real_value(geo):
                metadata[accession] = {
                    "collection_date": date,
                    "geo_location": geo,
                    "assembly_level": level,
                }
    return metadata


def _country_of(geo_location: str) -> str:
    return geo_location.split(":")[0].strip()


def _select_genomes() -> None:
    metadata = _load_metadata()
    candidates = sorted(
        d.name for d in SOURCE_GENOMES_DIR.iterdir() if d.is_dir() and d.name in metadata
    )
    rng = random.Random(SEED)
    rng.shuffle(candidates)
    selected_accessions = candidates[:N_GENOMES]

    GENOMES_DIR.mkdir(parents=True, exist_ok=True)
    manifest_rows = [("genome_id", "accession", "collection_date", "geo_location", "assembly_level")]
    epi_metadata: dict[str, dict[str, str]] = {}

    for accession in selected_accessions:
        accession_dir = SOURCE_GENOMES_DIR / accession
        fasta_files = list(accession_dir.glob("*.fna"))
        if not fasta_files:
            continue
        fasta = fasta_files[0]
        dest = GENOMES_DIR / fasta.name
        if not dest.exists():
            shutil.copy2(fasta, dest)
        genome_id = dest.stem
        meta = metadata[accession]
        manifest_rows.append(
            (genome_id, accession, meta["collection_date"], meta["geo_location"], meta["assembly_level"])
        )
        epi_metadata[genome_id] = {
            "collection_date": meta["collection_date"],
            "geo_location": meta["geo_location"],
        }

    with MANIFEST_PATH.open("w", encoding="utf-8") as handle:
        for row in manifest_rows:
            handle.write("\t".join(row) + "\n")

    EPI_METADATA_PATH.write_text(json.dumps(epi_metadata, indent=2, ensure_ascii=False), encoding="utf-8")

    # Real, non-invented comparison group: whichever country of origin is
    # actually most common IN THIS SAMPLE vs. every other genome -- decided
    # from the sample itself after selection, not chosen ahead of time to
    # force a particular result. Documented as exploratory, not
    # hypothesis-driven, in the manuscript.
    counts: dict[str, int] = {}
    for meta in epi_metadata.values():
        country = _country_of(meta["geo_location"])
        counts[country] = counts.get(country, 0) + 1
    comparison_groups: dict[str, dict[str, bool]] = {}
    if counts:
        top_country = max(counts.items(), key=lambda kv: kv[1])[0]
        group_name = f"origin_{top_country.replace(' ', '_').replace(':', '_')}"
        comparison_groups[group_name] = {
            genome_id: _country_of(meta["geo_location"]) == top_country
            for genome_id, meta in epi_metadata.items()
        }
    COMPARISON_GROUPS_PATH.write_text(
        json.dumps(comparison_groups, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    print(f"Selected {len(epi_metadata)} real genomes -> {GENOMES_DIR}")
    print(f"Manifest: {MANIFEST_PATH}")
    print(f"Country distribution in sample: {counts}")


def _ensure_config() -> None:
    CONFIG_PATH.parent.mkdir(parents=True, exist_ok=True)
    if CONFIG_PATH.exists():
        return
    CONFIG_PATH.write_text(
        "project:\n"
        "  name: helicobacter_pylori_manuscript_case_study\n"
        "  organism: Helicobacter pylori\n"
        "data_mode: existing\n"
        "paths:\n"
        "  input: input\n"
        "  output: output\n",
        encoding="utf-8",
    )


def main() -> None:
    existing = list(GENOMES_DIR.glob("*.fna")) if GENOMES_DIR.exists() else []
    if len(existing) < N_GENOMES:
        print(f"Selecting {N_GENOMES} real H. pylori genomes (seed={SEED})...")
        _select_genomes()
    else:
        print(f"Genome selection already done ({len(existing)} genomes in {GENOMES_DIR}).")

    _ensure_config()

    epi_metadata = (
        json.loads(EPI_METADATA_PATH.read_text(encoding="utf-8")) if EPI_METADATA_PATH.exists() else {}
    )
    comparison_groups = (
        json.loads(COMPARISON_GROUPS_PATH.read_text(encoding="utf-8"))
        if COMPARISON_GROUPS_PATH.exists()
        else {}
    )

    from modules.core.runner import run_existing_project

    print("Starting full pipeline run over the case-study genome set (this will take a while)...")
    result = run_existing_project(
        CONFIG_PATH,
        cpus=8,
        execute_annotation=True,
        annotation_tool="bakta",
        annotation_conda_env="genomepipe_tools",
        annotation_database=BAKTA_DB_PATH,
        execute_amr=True,
        amr_conda_env="genomepipe_tools",
        amr_extra_abricate_databases=("card",),
        execute_virulence=True,
        virulence_conda_env="genomepipe_tools",
        islandpath_conda_env="islandpath_env",
        execute_toxin_antitoxin=True,
        ta_conda_env="genomepipe_tools",
        ta_pfam_db=TA_PFAM_DB_PATH,
        execute_defense=True,
        defense_conda_env="genomepipe_tools",
        defense_pfam_db=TA_PFAM_DB_PATH,
        execute_mobile_elements=True,
        mge_conda_env="genomepipe_tools",
        mge_pfam_db=TA_PFAM_DB_PATH,
        execute_typing=True,
        mlst_conda_env="mlst_env",
        execute_variants=True,
        variants_conda_env="snippy_env",
        execute_phylogeny=True,
        phylogeny_conda_env="iqtree_env",
        phylogeny_threads=4,
        execute_plasmid_hgt=True,
        execute_epidemiology=True,
        epi_metadata=epi_metadata,
        execute_pangenomics=True,
        pangenomics_conda_env="panaroo_env",
        execute_pfge=True,
        pfge_enzymes=("NotI", "XbaI"),
        comparison_groups=comparison_groups,
        execute_integration=True,
    )

    print("Done.")
    print(result)


if __name__ == "__main__":
    main()
