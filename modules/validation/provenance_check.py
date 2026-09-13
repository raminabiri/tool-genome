"""Real provenance record validation, Genomepipe Phase 18.6.

Checks a real, already-written provenance JSON file (see
modules.provenance.record) for structural completeness AND, when the
referenced input file still exists on disk, re-computes its real SHA-256
and confirms it still matches the checksum recorded at the time -- catching
a genuinely changed/corrupted input file, not just a malformed record.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

from modules.qc.checksums import sha256_file

REQUIRED_FIELDS = ("genome_id", "input_file", "checksum", "stage", "created_at")


@dataclass(frozen=True)
class ProvenanceValidationResult:
    path: Path
    valid: bool
    errors: tuple[str, ...] = ()


def validate_provenance_record(path: Path) -> ProvenanceValidationResult:
    if not path.is_file():
        return ProvenanceValidationResult(path=path, valid=False, errors=(f"Provenance file not found: {path}",))

    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        return ProvenanceValidationResult(path=path, valid=False, errors=(f"Invalid JSON: {exc}",))

    if not isinstance(record, dict):
        return ProvenanceValidationResult(path=path, valid=False, errors=("Provenance record is not a JSON object",))

    errors: list[str] = []

    for field_name in REQUIRED_FIELDS:
        if not record.get(field_name):
            errors.append(f"Missing or empty required field: {field_name}")

    created_at = record.get("created_at")
    if created_at:
        try:
            datetime.fromisoformat(created_at)
        except ValueError:
            errors.append(f"created_at is not a valid ISO 8601 timestamp: {created_at}")

    input_file = record.get("input_file")
    checksum = record.get("checksum")
    if input_file and checksum:
        input_path = Path(input_file)
        if input_path.is_file():
            actual_checksum = sha256_file(input_path)
            if actual_checksum != checksum:
                errors.append(
                    f"Checksum mismatch for {input_path}: recorded {checksum}, actual {actual_checksum}"
                )

    return ProvenanceValidationResult(path=path, valid=not errors, errors=tuple(errors))


def validate_provenance_directory(provenance_root: Path) -> tuple[ProvenanceValidationResult, ...]:
    if not provenance_root.is_dir():
        return ()
    return tuple(
        validate_provenance_record(path)
        for path in sorted(provenance_root.glob("*.provenance.json"))
    )
