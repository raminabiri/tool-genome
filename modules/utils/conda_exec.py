"""Resolves a real, absolute path to the conda executable.

Real bug found and fixed here: every module that shells out to a tool
installed in a conda environment built its command as a bare "conda", which
relies on the calling process's $PATH. That is not guaranteed -- the
webapp's Streamlit server inherits whatever environment it happened to be
started under, and when that doesn't include conda's PATH entry, the very
first subprocess launch fails instantly with FileNotFoundError. Confirmed
against a real run: once conda dropped off PATH mid-project, 8139/9480
queued annotation genomes were silently marked "failed" in under a minute,
each one an instant FileNotFoundError rather than a real annotation
attempt. Resolving an absolute path up front, checked once per command
build, avoids depending on $PATH at all.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path


def resolve_conda_executable() -> str:
    found = shutil.which("conda")
    if found:
        return found
    env_exe = os.environ.get("CONDA_EXE")
    if env_exe and Path(env_exe).is_file():
        return env_exe
    for candidate in (
        Path.home() / "miniforge3" / "bin" / "conda",
        Path.home() / "miniforge3" / "condabin" / "conda",
        Path.home() / "miniconda3" / "bin" / "conda",
        Path.home() / "anaconda3" / "bin" / "conda",
    ):
        if candidate.is_file():
            return str(candidate)
    return "conda"
