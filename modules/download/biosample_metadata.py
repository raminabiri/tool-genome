"""Persists real NCBI BioSample collection_date/geo_loc_name fetched at
download time (see NCBI.fetch_biosample_metadata) to a plain TSV inside
the project's own input/metadata/ folder, and turns that TSV back into
the raw dict shape modules.epidemiology.metadata.build_epi_metadata
expects -- generalizes what manuscripts/case_study/run_case_study.py
previously did by hand, one-off, for a single curated subset.

Never fetched/invented for sources other than NCBI/GTDB (GTDB resolves
to real NCBI accessions internally, so the same fetch call applies) --
ENA/BV-BRC/SRA/UniProt genomes simply have no row here, same honest
"not wired yet" pattern as DDBJ/IMG in modules.download.config.
"""

from __future__ import annotations

import csv
from pathlib import Path

from modules.qc.input_manager import GenomeInput

_PLACEHOLDER_VALUES = {"missing", "not applicable", "not collected", "not provided", "n/a", ""}


def is_real_value(value: str | None) -> bool:
    return bool(value) and value.strip().lower() not in _PLACEHOLDER_VALUES


def metadata_path(genome_dir: Path) -> Path:
    """genome_dir is always <project>/input/genomes -- this lives beside
    it, in <project>/input/metadata/, matching this project's existing
    metadata_all.csv convention."""
    return genome_dir.parent / "metadata" / "biosample_metadata.tsv"


def write_biosample_metadata(genome_dir: Path, biosample_by_accession: dict[str, dict[str, str | None]]) -> Path:
    path = metadata_path(genome_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    is_new = not path.is_file()
    with path.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        if is_new:
            writer.writerow(["accession", "collection_date", "geo_loc_name"])
        for accession, fields in biosample_by_accession.items():
            writer.writerow([
                accession,
                fields.get("collection_date") or "",
                fields.get("geo_loc_name") or "",
            ])
    return path


def load_biosample_metadata_as_epi_raw(
    genome_dir: Path, genomes: tuple[GenomeInput, ...]
) -> dict[str, dict[str, str]]:
    """Maps each recorded accession onto every real genome_id on disk
    that is that accession's own assembly (genome_id always starts with
    "<accession>_" for NCBI/GTDB-sourced files -- the same convention
    modules.qc.duplicates relies on) and only keeps rows with a real,
    non-placeholder value for at least one field. Returns the
    {genome_id: {"collection_date":..., "geo_location":...}} shape
    build_epi_metadata expects -- an empty dict (not an error) when no
    biosample_metadata.tsv exists yet for this project."""
    path = metadata_path(genome_dir)
    if not path.is_file():
        return {}

    raw: dict[str, dict[str, str]] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            accession = row.get("accession", "")
            collection_date = row.get("collection_date", "")
            geo_loc_name = row.get("geo_loc_name", "")
            if not (is_real_value(collection_date) or is_real_value(geo_loc_name)):
                continue
            prefix = f"{accession}_"
            for genome in genomes:
                if genome.genome_id.startswith(prefix):
                    raw[genome.genome_id] = {
                        "collection_date": collection_date if is_real_value(collection_date) else "",
                        "geo_location": geo_loc_name if is_real_value(geo_loc_name) else "",
                    }
    return raw
