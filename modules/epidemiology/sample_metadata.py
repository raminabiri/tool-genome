"""Project sample metadata (collection year + country) for ANY organism,
joined onto the project's own genome_ids -- so AMR, integration and the
resistance-trend analysis all see the same time/place for each genome
without waiting for the phylogeny-dependent epidemiology stage.

Sources, in priority order (later ones never overwrite earlier ones):
    1. input/metadata/sample_metadata.tsv -- the user's own lab /
       surveillance records: columns genome_id, collection_date,
       geo_location (or country). Optional.
    2. input/metadata/biosample_metadata.tsv -- NCBI BioSample values
       fetched by run_biosample_backfill.py / the downloader.

Normalisation (conservative -- a wrong date is worse than a missing one):
    * "2015", "2015-06", "2015-06-03" kept as is;
    * "1996/1997"-style ranges become the midpoint year only if the span
      is <= MAX_RANGE_YEARS, otherwise dropped;
    * years before MIN_PLAUSIBLE_YEAR (NCBI's "1900" placeholder) dropped;
    * country = part of geo_loc_name before ":" ("China: Hunan" -> "China").
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

from modules.download.biosample_metadata import accession_from_genome_id, is_real_value
from modules.epidemiology.metadata import EpiMetadataRow, build_epi_metadata, write_epi_metadata

MIN_PLAUSIBLE_YEAR = 1950
MAX_RANGE_YEARS = 3

_ISO_RE = re.compile(r"^(\d{4})(-\d{2}(-\d{2})?)?$")
_RANGE_RE = re.compile(r"^(\d{4})(?:-\d{2}(?:-\d{2})?)?\s*/\s*(\d{4})(?:-\d{2}(?:-\d{2})?)?$")
_ISO_TIME_RE = re.compile(r"^(\d{4}-\d{2}-\d{2})T")


def normalize_collection_date(value: str | None) -> str:
    if not is_real_value(value):
        return ""
    value = value.strip()
    time_match = _ISO_TIME_RE.match(value)
    if time_match:
        value = time_match.group(1)
    if _ISO_RE.match(value):
        return value if int(value[:4]) >= MIN_PLAUSIBLE_YEAR else ""
    range_match = _RANGE_RE.match(value)
    if range_match:
        start, end = int(range_match.group(1)), int(range_match.group(2))
        if start >= MIN_PLAUSIBLE_YEAR and 0 <= end - start <= MAX_RANGE_YEARS:
            return str((start + end) // 2)
    return ""


def country_from_geo(value: str | None) -> str:
    if not is_real_value(value):
        return ""
    country = value.split(":", 1)[0].strip()
    return country if is_real_value(country) else ""


def _swap_assembly_prefix(accession: str) -> str:
    if accession.startswith("GCA_"):
        return "GCF_" + accession[4:]
    if accession.startswith("GCF_"):
        return "GCA_" + accession[4:]
    return accession


def _read_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def collect_sample_metadata(project_root: Path, genome_ids: tuple[str, ...]) -> dict[str, dict[str, str]]:
    """{genome_id: {"collection_date", "geo_location", "country"}} for every
    genome with at least one usable value."""
    metadata_dir = project_root / "input" / "metadata"
    wanted = set(genome_ids)
    by_accession: dict[str, list[str]] = {}
    for genome_id in genome_ids:
        accession = accession_from_genome_id(genome_id)
        if accession:
            by_accession.setdefault(accession, []).append(genome_id)
            by_accession.setdefault(_swap_assembly_prefix(accession), []).append(genome_id)

    result: dict[str, dict[str, str]] = {}

    def add(genome_id: str, date: str, geo: str) -> None:
        current = result.setdefault(genome_id, {"collection_date": "", "geo_location": "", "country": ""})
        if not current["collection_date"] and date:
            current["collection_date"] = date
        if not current["geo_location"] and is_real_value(geo):
            current["geo_location"] = geo.strip()
            current["country"] = country_from_geo(geo)

    for row in _read_rows(metadata_dir / "sample_metadata.tsv"):
        genome_id = row.get("genome_id", "")
        if genome_id in wanted:
            add(genome_id, normalize_collection_date(row.get("collection_date")),
                row.get("geo_location") or row.get("country") or "")

    # Exact accession matches first, then the GCA<->GCF twin, so a
    # genome's own record always wins over its twin's.
    biosample = _read_rows(metadata_dir / "biosample_metadata.tsv")
    for twin in (False, True):
        for row in biosample:
            accession = row.get("accession", "")
            key = _swap_assembly_prefix(accession) if twin else accession
            for genome_id in by_accession.get(key, ()):
                if accession_from_genome_id(genome_id) == accession or twin:
                    add(genome_id, normalize_collection_date(row.get("collection_date")), row.get("geo_loc_name", ""))

    return {g: v for g, v in result.items() if v["collection_date"] or v["country"]}


def write_project_epi_metadata(project_root: Path, genome_ids: tuple[str, ...]) -> tuple[EpiMetadataRow, ...]:
    """Writes output/epidemiology/epi_metadata.tsv (read by integration and
    the resistance-trend analysis) and returns its rows."""
    raw = collect_sample_metadata(project_root, genome_ids)
    rows = build_epi_metadata(raw)
    write_epi_metadata(rows, project_root / "output" / "epidemiology" / "epi_metadata.tsv")
    return rows
