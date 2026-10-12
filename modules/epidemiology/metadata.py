"""Temporal/geographic metadata integration, Genomepipe Phase 14.1/14.2.

Collection date and geographic location are ALWAYS caller-supplied here
-- never fetched or invented by this pipeline. Real public assembly
records frequently lack them entirely: none of the 5 real H. pylori
BioSamples used to develop/test this pipeline have a "collection_date"
attribute, and only one (GCA_000020245.1, BioSample SAMN02604319) has a
real "geo_loc_name" ("Peru: Shimaa (Amazonian region)") -- these fields
only became standard practice in more recent genomic-surveillance
submissions. A real study doing outbreak work will have this in its own
lab/surveillance records even when the public deposit doesn't carry it.

Dates support ISO-8601 partial precision (year-only, year-month, or full
date) -- real epidemiological metadata is often only precise to the
month or year -- converted to a decimal year for time-difference and
regression calculations (the same precision-handling convention used by
tools like TempEst/BEAST).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

_YEAR_RE = re.compile(r"^(\d{4})$")
_YEAR_MONTH_RE = re.compile(r"^(\d{4})-(\d{2})$")
_YEAR_MONTH_DAY_RE = re.compile(r"^(\d{4})-(\d{2})-(\d{2})$")

_DAYS_IN_MONTH = (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)


def _is_leap(year: int) -> bool:
    return year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)


def _day_of_year(year: int, month: int, day: int) -> int:
    days = sum(_DAYS_IN_MONTH[: month - 1])
    if month > 2 and _is_leap(year):
        days += 1
    return days + day


def to_decimal_year(value: str | None) -> float | None:
    if not value:
        return None
    value = value.strip()

    match = _YEAR_MONTH_DAY_RE.match(value)
    if match:
        year, month, day = (int(part) for part in match.groups())
        total_days = 366 if _is_leap(year) else 365
        return year + (_day_of_year(year, month, day) - 0.5) / total_days

    match = _YEAR_MONTH_RE.match(value)
    if match:
        year, month = (int(part) for part in match.groups())
        return year + (month - 0.5) / 12

    match = _YEAR_RE.match(value)
    if match:
        return float(match.group(1)) + 0.5

    return None


@dataclass(frozen=True)
class EpiMetadataRow:
    genome_id: str
    collection_date: str
    decimal_year: float | None
    geo_location: str
    country: str = ""


def build_epi_metadata(raw: dict[str, dict[str, str]]) -> tuple[EpiMetadataRow, ...]:
    rows = []
    for genome_id, fields in raw.items():
        collection_date = fields.get("collection_date", "")
        rows.append(EpiMetadataRow(
            genome_id=genome_id,
            collection_date=collection_date,
            decimal_year=to_decimal_year(collection_date),
            geo_location=fields.get("geo_location", ""),
            country=fields.get("country") or fields.get("geo_location", "").split(":", 1)[0].strip(),
        ))
    return tuple(rows)


def write_epi_metadata(rows: tuple[EpiMetadataRow, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "collection_date", "decimal_year", "geo_location", "country"]
    lines = ["\t".join(header)]
    for row in rows:
        lines.append("\t".join([
            row.genome_id, row.collection_date,
            "" if row.decimal_year is None else f"{row.decimal_year:.4f}",
            row.geo_location, row.country,
        ]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
