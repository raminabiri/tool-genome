"""Parsing and reporting Macrel's predicted antimicrobial peptide candidates."""

from __future__ import annotations

import csv
import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO


@dataclass(frozen=True)
class AMPCandidate:
    genome_id: str
    access: str
    sequence: str
    amp_family: str
    amp_probability: float
    hemolytic: str
    hemolytic_probability: float


REQUIRED_COLUMNS = (
    "Access",
    "Sequence",
    "AMP_family",
    "AMP_probability",
    "Hemolytic",
    "Hemolytic_probability",
)


def _prediction_rows(handle: TextIO) -> csv.DictReader:
    rows = (line for line in handle if line.strip() and not line.startswith("#"))
    reader = csv.DictReader(rows, delimiter="\t")
    if reader.fieldnames is None or any(column not in reader.fieldnames for column in REQUIRED_COLUMNS):
        raise ValueError(f"Macrel prediction table is missing required columns: {', '.join(REQUIRED_COLUMNS)}")
    return reader


def parse_amp_predictions(genome_id: str, prediction_file: Path) -> tuple[AMPCandidate, ...]:
    if not prediction_file.is_file():
        raise FileNotFoundError(f"Macrel prediction file not found: {prediction_file}")

    with gzip.open(prediction_file, "rt", encoding="utf-8", newline="") as handle:
        reader = _prediction_rows(handle)
        return tuple(
            AMPCandidate(
                genome_id=genome_id,
                access=row["Access"],
                sequence=row["Sequence"],
                amp_family=row["AMP_family"],
                amp_probability=float(row["AMP_probability"]),
                hemolytic=row["Hemolytic"],
                hemolytic_probability=float(row["Hemolytic_probability"]),
            )
            for row in reader
        )


def write_amp_candidates(candidates: tuple[AMPCandidate, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "genome_id",
                "access",
                "peptide_sequence",
                "amp_family",
                "amp_probability",
                "hemolytic_prediction",
                "hemolytic_probability",
            )
        )
        for candidate in candidates:
            writer.writerow(
                (
                    candidate.genome_id,
                    candidate.access,
                    candidate.sequence,
                    candidate.amp_family,
                    candidate.amp_probability,
                    candidate.hemolytic,
                    candidate.hemolytic_probability,
                )
            )
