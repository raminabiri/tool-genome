"""Structured run-history storage, Genomepipe Phase 18.9.

A real, lightweight versioning backend for pipeline runs using Python's
stdlib `sqlite3` -- no new dependency added (deliberately not Parquet,
which would need pyarrow). Every completed `run_existing_project` call is
recorded as one row: project name, config path, start time, and its full
PipelineRunResult serialized as JSON (so every field survives without a
schema migration each time PipelineRunResult grows a new phase's counters).
"""

from __future__ import annotations

import json
import sqlite3
from dataclasses import asdict, is_dataclass
from pathlib import Path
from typing import Any

_SCHEMA = """
CREATE TABLE IF NOT EXISTS runs (
    run_id INTEGER PRIMARY KEY AUTOINCREMENT,
    project TEXT NOT NULL,
    config_path TEXT NOT NULL,
    started_at TEXT NOT NULL,
    result_json TEXT NOT NULL
);
"""


def _connect(db_path: Path) -> sqlite3.Connection:
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(db_path)
    conn.execute(_SCHEMA)
    conn.commit()
    return conn


def record_run(db_path: Path, project: str, config_path: Path, started_at: str, result: Any) -> int:
    result_dict = asdict(result) if is_dataclass(result) else dict(result)
    conn = _connect(db_path)
    try:
        cursor = conn.execute(
            "INSERT INTO runs (project, config_path, started_at, result_json) VALUES (?, ?, ?, ?)",
            (project, str(config_path), started_at, json.dumps(result_dict)),
        )
        conn.commit()
        return cursor.lastrowid
    finally:
        conn.close()


def fetch_run(db_path: Path, run_id: int) -> dict[str, Any] | None:
    if not db_path.is_file():
        return None
    conn = _connect(db_path)
    try:
        row = conn.execute(
            "SELECT run_id, project, config_path, started_at, result_json FROM runs WHERE run_id = ?",
            (run_id,),
        ).fetchone()
    finally:
        conn.close()
    if row is None:
        return None
    return _row_to_dict(row)


def list_runs(db_path: Path, project: str | None = None) -> tuple[dict[str, Any], ...]:
    if not db_path.is_file():
        return ()
    conn = _connect(db_path)
    try:
        if project is not None:
            rows = conn.execute(
                "SELECT run_id, project, config_path, started_at, result_json FROM runs "
                "WHERE project = ? ORDER BY started_at DESC",
                (project,),
            ).fetchall()
        else:
            rows = conn.execute(
                "SELECT run_id, project, config_path, started_at, result_json FROM runs "
                "ORDER BY started_at DESC",
            ).fetchall()
    finally:
        conn.close()
    return tuple(_row_to_dict(row) for row in rows)


def _row_to_dict(row: tuple) -> dict[str, Any]:
    run_id, project, config_path, started_at, result_json = row
    return {
        "run_id": run_id,
        "project": project,
        "config_path": config_path,
        "started_at": started_at,
        "result": json.loads(result_json),
    }
