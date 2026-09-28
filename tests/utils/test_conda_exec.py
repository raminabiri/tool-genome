from pathlib import Path

import pytest

from modules.utils import conda_exec


def test_resolve_conda_executable_prefers_path(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(conda_exec.shutil, "which", lambda name: "/usr/bin/conda")
    assert conda_exec.resolve_conda_executable() == "/usr/bin/conda"


def test_resolve_conda_executable_falls_back_to_conda_exe_env_var(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    fake_conda = tmp_path / "conda"
    fake_conda.write_text("#!/bin/sh\n")
    monkeypatch.setattr(conda_exec.shutil, "which", lambda name: None)
    monkeypatch.setenv("CONDA_EXE", str(fake_conda))

    assert conda_exec.resolve_conda_executable() == str(fake_conda)


def test_resolve_conda_executable_falls_back_to_known_install_locations(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    fake_home = tmp_path / "home"
    fake_conda = fake_home / "miniforge3" / "bin" / "conda"
    fake_conda.parent.mkdir(parents=True)
    fake_conda.write_text("#!/bin/sh\n")

    monkeypatch.setattr(conda_exec.shutil, "which", lambda name: None)
    monkeypatch.delenv("CONDA_EXE", raising=False)
    monkeypatch.setattr(conda_exec.Path, "home", staticmethod(lambda: fake_home))

    assert conda_exec.resolve_conda_executable() == str(fake_conda)


def test_resolve_conda_executable_last_resort_is_bare_conda(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(conda_exec.shutil, "which", lambda name: None)
    monkeypatch.delenv("CONDA_EXE", raising=False)
    monkeypatch.setattr(conda_exec.Path, "home", staticmethod(lambda: tmp_path / "nothing_here"))

    assert conda_exec.resolve_conda_executable() == "conda"
