"""Tool versions must come off disk, name the environment that did the work,
and say so plainly when a tool is not there at all."""

from __future__ import annotations

import json
from pathlib import Path

from modules.manuscript.tool_versions import (
    ToolSpec,
    collect_versions,
    conda_packages,
    env_root,
    normalise,
    pip_packages,
    run_tool_versions,
    write_versions,
)
import modules.manuscript.tool_versions as tool_versions


def _conda_pkg(env: Path, name: str, version: str) -> None:
    meta = env / "conda-meta"
    meta.mkdir(parents=True, exist_ok=True)
    (meta / f"{name}-{version}-h0.json").write_text(
        json.dumps({"name": name, "version": version, "build": "h0"}), encoding="utf-8")


def _pip_pkg(env: Path, name: str, version: str) -> None:
    site = env / "lib" / "python3.12" / "site-packages" / f"{name}-{version}.dist-info"
    site.mkdir(parents=True, exist_ok=True)
    (site / "METADATA").write_text(f"Name: {name}\nVersion: {version}\n", encoding="utf-8")


def test_pep503_normalisation_matches_pip_and_conda_spellings():
    """pip writes scikit_learn, conda writes scikit-learn, and comparing the
    raw strings reports an installed package as missing."""
    assert normalise("scikit_learn") == normalise("scikit-learn") == "scikit-learn"
    assert normalise("Fair-ESM") == normalise("fair_esm") == "fair-esm"


def test_conda_metadata_is_read_without_running_conda(tmp_path: Path):
    _conda_pkg(tmp_path, "iqtree", "3.1.3")
    assert conda_packages(tmp_path) == {"iqtree": "3.1.3"}
    assert conda_packages(tmp_path / "nowhere") == {}


def test_pip_metadata_is_read_from_the_same_prefix(tmp_path: Path):
    _pip_pkg(tmp_path, "fair_esm", "2.0.0")
    assert pip_packages(tmp_path) == {"fair-esm": "2.0.0"}


def test_the_environment_of_record_wins_and_the_others_are_a_discrepancy(tmp_path, monkeypatch):
    """Two environments can hold the same tool at different versions. The
    Methods must name the one that ran the step and still show the other."""
    root = tmp_path / "envs"
    (root / "env_a").mkdir(parents=True)
    (root / "env_b").mkdir(parents=True)
    _conda_pkg(root / "env_a", "blast", "2.17.0")
    _conda_pkg(root / "env_b", "blast", "2.16.0")
    monkeypatch.setattr(tool_versions, "TOOLS",
                        (ToolSpec("blast", "sequence search", "env_a"),))
    rows = collect_versions(("env_a", "env_b"), root=root)
    assert len(rows) == 1
    assert rows[0].version == "2.17.0"
    assert rows[0].environment == "env_a"
    assert rows[0].other_versions == "env_b=2.16.0"


def test_the_same_version_elsewhere_is_not_a_discrepancy(tmp_path, monkeypatch):
    root = tmp_path / "envs"
    for env in ("env_a", "env_b"):
        (root / env).mkdir(parents=True)
        _conda_pkg(root / env, "hmmer", "3.4")
    monkeypatch.setattr(tool_versions, "TOOLS", (ToolSpec("hmmer", "HMM search", "env_a"),))
    assert collect_versions(("env_a", "env_b"), root=root)[0].other_versions == ""


def test_a_missing_tool_is_reported_not_borrowed_from_another_env(tmp_path, monkeypatch):
    """Filling a blank from a neighbouring environment would put a version in
    the Methods that did not do the work."""
    root = tmp_path / "envs"
    (root / "env_a").mkdir(parents=True)
    (root / "env_b").mkdir(parents=True)
    _conda_pkg(root / "env_b", "panaroo", "1.8.0")
    monkeypatch.setattr(tool_versions, "TOOLS", (ToolSpec("panaroo", "pangenome", "env_a"),))
    row = collect_versions(("env_a", "env_b"), root=root)[0]
    assert row.version == ""
    assert row.source == "not found"
    assert row.other_versions == "env_b=1.8.0"


def test_conda_wins_over_pip_in_the_same_prefix(tmp_path, monkeypatch):
    root = tmp_path / "envs"
    (root / "env_a").mkdir(parents=True)
    _conda_pkg(root / "env_a", "biopython", "1.88")
    _pip_pkg(root / "env_a", "biopython", "1.80")
    monkeypatch.setattr(tool_versions, "TOOLS", (ToolSpec("biopython", "sequences", "env_a"),))
    row = collect_versions(("env_a",), root=root)[0]
    assert (row.version, row.source) == ("1.88", "conda")


def test_no_environment_root_gives_every_tool_as_not_found(tmp_path, monkeypatch):
    monkeypatch.setattr(tool_versions, "TOOLS", (ToolSpec("iqtree", "phylogeny", "env_a"),))
    rows = collect_versions(("env_a",), root=tmp_path / "missing")
    assert [row.source for row in rows] == ["not found"]


def test_env_root_refuses_a_path_that_is_not_there(tmp_path):
    assert env_root(tmp_path / "nope") is None
    assert env_root(tmp_path) == tmp_path


def test_written_table_round_trips(tmp_path: Path):
    rows = collect_versions((), root=tmp_path / "missing")
    out = tmp_path / "versions.tsv"
    write_versions(rows, out)
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["tool", "role", "version", "environment", "source",
                                    "other_versions"]
    assert len(lines) == len(rows) + 1


def test_run_writes_into_the_project(tmp_path: Path):
    summary = run_tool_versions(tmp_path, envs=(), root=tmp_path / "missing", venv=None)
    assert summary.output.is_file()
    assert summary.resolved == 0
    assert summary.missing  # every registry tool, named
