from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from modules.core.runner import run_existing_project
from modules.validation.run_store import fetch_run, list_runs, record_run


@dataclass(frozen=True)
class _FakeResult:
    discovered: int
    qc_pass: int


def test_record_and_fetch_run(tmp_path: Path):
    db_path = tmp_path / "genomepipe.db"
    result = _FakeResult(discovered=5, qc_pass=4)
    run_id = record_run(db_path, "demo_project", tmp_path / "config" / "project.yaml", "2026-09-13T00:00:00", result)

    fetched = fetch_run(db_path, run_id)
    assert fetched is not None
    assert fetched["project"] == "demo_project"
    assert fetched["result"]["discovered"] == 5
    assert fetched["result"]["qc_pass"] == 4


def test_fetch_run_missing_db_returns_none(tmp_path: Path):
    assert fetch_run(tmp_path / "no_such.db", 1) is None


def test_fetch_run_missing_id_returns_none(tmp_path: Path):
    db_path = tmp_path / "genomepipe.db"
    record_run(db_path, "p", tmp_path / "c.yaml", "2026-09-13T00:00:00", _FakeResult(1, 1))
    assert fetch_run(db_path, 999) is None


def test_list_runs_orders_newest_first(tmp_path: Path):
    db_path = tmp_path / "genomepipe.db"
    record_run(db_path, "p", tmp_path / "c.yaml", "2026-09-13T00:00:00", _FakeResult(1, 1))
    record_run(db_path, "p", tmp_path / "c.yaml", "2026-09-13T01:00:00", _FakeResult(2, 2))

    runs = list_runs(db_path, project="p")
    assert len(runs) == 2
    assert runs[0]["started_at"] == "2026-09-13T01:00:00"
    assert runs[1]["started_at"] == "2026-09-13T00:00:00"


def test_list_runs_filters_by_project(tmp_path: Path):
    db_path = tmp_path / "genomepipe.db"
    record_run(db_path, "project_a", tmp_path / "c.yaml", "2026-09-13T00:00:00", _FakeResult(1, 1))
    record_run(db_path, "project_b", tmp_path / "c.yaml", "2026-09-13T00:00:00", _FakeResult(2, 2))

    runs = list_runs(db_path, project="project_a")
    assert len(runs) == 1
    assert runs[0]["project"] == "project_a"


def test_list_runs_missing_db_returns_empty(tmp_path: Path):
    assert list_runs(tmp_path / "no_such.db") == ()


def test_run_existing_project_records_real_run_history(tmp_path: Path):
    project = tmp_path / "demo"
    config = project / "config" / "project.yaml"
    genomes = project / "input" / "genomes"
    genomes.mkdir(parents=True)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(
        "project:\n  name: history_demo\n  organism: Helicobacter pylori\n"
        "data_mode: existing\npaths:\n  input: input\n  output: output\n",
        encoding="utf-8",
    )
    (genomes / "g1.fasta").write_text(">g1\nATGCGCATGCGCATGC\n", encoding="utf-8")

    result = run_existing_project(config)

    db_path = project / "output" / "genomepipe_runs.db"
    assert db_path.is_file()

    runs = list_runs(db_path, project="history_demo")
    assert len(runs) == 1
    assert runs[0]["result"]["discovered"] == result.discovered
    assert runs[0]["result"]["qc_pass"] == result.qc_pass

    run_existing_project(config)
    runs_after_second = list_runs(db_path, project="history_demo")
    assert len(runs_after_second) == 2
