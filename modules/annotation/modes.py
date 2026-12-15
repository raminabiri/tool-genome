"""Per-project annotation mode: which annotator + which database.

Three real choices, picked once per project (webapp Settings) and read by
every stage that runs or reuses annotation output:

- ``bakta_full``  -- Bakta with the full database (~84 GB). Most detailed,
  but its 46 GB PSC diamond DB does not fit in page cache on a typical
  workstation, so each genome re-reads it from disk (~5 min/genome).
- ``bakta_light`` -- Bakta with the light database (~1.4 GB compressed).
  Same gene calling and ncRNA/CRISPR/oriC detection, functional names
  from cluster-level (PSCC) hits only. The default.
- ``prokka``      -- Prokka. Fastest, no large database, older/smaller
  reference set.
"""

import os
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

BAKTA_FULL_DB_PATH = ROOT / "tools" / "bakta_db" / "extracted" / "db"
# The light DB lives outside the repo by default; override per machine.
BAKTA_LIGHT_DB_PATH = Path(
    os.environ.get("GENOMEPIPE_BAKTA_LIGHT_DB", ROOT.parent / "databases" / "bakta_db_light" / "db-light")
)

DEFAULT_MODE = "bakta_light"
MODE_FILE_NAME = "selected_annotation_mode.txt"


@dataclass(frozen=True)
class AnnotationMode:
    key: str
    label: str
    tool: str
    database: Path | None


ANNOTATION_MODES: dict[str, AnnotationMode] = {
    "bakta_full": AnnotationMode("bakta_full", "Bakta (full database)", "bakta", BAKTA_FULL_DB_PATH),
    "bakta_light": AnnotationMode("bakta_light", "Bakta (light database)", "bakta", BAKTA_LIGHT_DB_PATH),
    "prokka": AnnotationMode("prokka", "Prokka", "prokka", None),
}


def mode_file(project_root: Path) -> Path:
    return project_root / MODE_FILE_NAME


def load_annotation_mode(project_root: Path) -> AnnotationMode:
    path = mode_file(project_root)
    key = path.read_text(encoding="utf-8").strip() if path.is_file() else DEFAULT_MODE
    if key not in ANNOTATION_MODES:
        raise ValueError(f"Unknown annotation mode in {path}: {key!r}")
    return ANNOTATION_MODES[key]


def save_annotation_mode(project_root: Path, key: str) -> None:
    if key not in ANNOTATION_MODES:
        raise ValueError(f"Unknown annotation mode: {key!r}")
    mode_file(project_root).write_text(key, encoding="utf-8")
