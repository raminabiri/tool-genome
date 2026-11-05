"""What actually ran, read off the environments that ran it.

A Methods section that says "IQ-TREE" without a version is not reproducible,
and a version typed in by hand is a version that drifts from the one on disk.
This reads both package managers' own metadata instead:

    conda-meta/*.json                   every conda package in an environment
    site-packages/*.dist-info           every pip package in the same prefix

Nothing is executed. No tool is run with --version, no environment is
activated, and a missing tool is reported as missing rather than guessed --
an absent version in the table is a fact about this machine, which is exactly
what a reader needs to know.

The registry below names only the tools whose version belongs in a Methods
section, each with the role it plays, so the table reads as prose rather than
as a dependency dump. A tool found in more than one environment is reported
once per environment, because two environments really can disagree and a
reader chasing a discrepancy needs to see which one did the work.
"""

from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass
from pathlib import Path

VERSIONS_FILE = "tool_versions.tsv"

# `venv=None` has to mean "no virtualenv", so "find the pipeline's own" needs
# a value of its own -- otherwise a caller cannot opt out of the scan.
FIND_VENV = Path("<the pipeline's own virtualenv>")

# The environments the pipeline declares, in the order the pipeline uses them.
PIPELINE_ENVS = (
    "genomepipe_tools", "snippy_env", "iqtree_env", "panaroo_env",
    "ppanggolin_env", "mlst_env", "pyseer_env", "unitig_env", "esm_env",
    "islandpath_env",
)
VENV_NAME = ".venv"   # the pipeline's own interpreter, which runs its own code


@dataclass(frozen=True)
class ToolSpec:
    package: str
    role: str
    environment: str
    """The environment that actually does this work. Several environments can
    hold the same tool at different versions -- conda resolves each one
    separately -- so the Methods has to name the one of record, and a
    different version sitting in another environment is a conflict worth
    seeing, not a second answer."""


# Only tools a reader would need to reproduce the analysis. Ordered the way
# the Methods narrates them, not alphabetically.
TOOLS = (
    ToolSpec("bakta", "genome annotation", "genomepipe_tools"),
    ToolSpec("prokka", "genome annotation (fallback)", "genomepipe_tools"),
    ToolSpec("barrnap", "rRNA gene prediction", "genomepipe_tools"),
    ToolSpec("aragorn", "tRNA gene prediction", "genomepipe_tools"),
    ToolSpec("abricate", "AMR and virulence gene screening", "genomepipe_tools"),
    ToolSpec("blast", "sequence search for determinant and allele calling", "genomepipe_tools"),
    ToolSpec("hmmer", "profile HMM search", "genomepipe_tools"),
    ToolSpec("mlst", "multi-locus sequence typing", "mlst_env"),
    ToolSpec("snippy", "reference-based variant calling", "snippy_env"),
    ToolSpec("snp-sites", "core-genome SNP alignment", "snippy_env"),
    ToolSpec("bwa", "read alignment inside the variant caller", "snippy_env"),
    ToolSpec("samtools", "alignment handling", "snippy_env"),
    ToolSpec("bcftools", "variant handling", "snippy_env"),
    ToolSpec("freebayes", "variant calling inside the variant caller", "snippy_env"),
    ToolSpec("iqtree", "maximum-likelihood phylogeny", "iqtree_env"),
    ToolSpec("panaroo", "pangenome inference", "panaroo_env"),
    ToolSpec("cd-hit", "sequence clustering within the pangenome", "panaroo_env"),
    ToolSpec("mash", "genome distance estimation", "panaroo_env"),
    ToolSpec("ppanggolin", "pangenome inference (alternative)", "ppanggolin_env"),
    ToolSpec("unitig-caller", "unitig calling for the association study", "unitig_env"),
    ToolSpec("bifrost", "compacted de Bruijn graph behind the unitigs", "unitig_env"),
    ToolSpec("pyseer", "linear mixed-model association study", "pyseer_env"),
    ToolSpec("dendropy", "tree handling inside the association study", "pyseer_env"),
    ToolSpec("islandpath", "genomic island prediction", "islandpath_env"),
    ToolSpec("fair_esm", "ESM-2 protein language model", "esm_env"),
    ToolSpec("torch", "tensor backend for the protein language model", "esm_env"),
    ToolSpec("biopython", "sequence and tree handling", VENV_NAME),
    ToolSpec("numpy", "numerical routines", VENV_NAME),
    ToolSpec("scipy", "hierarchical clustering and statistics", VENV_NAME),
    ToolSpec("scikit-learn", "silhouette scoring", VENV_NAME),
)

_ALIASES = {"fair_esm": ("fair-esm", "fair_esm", "esm"),
            "scikit-learn": ("scikit-learn", "sklearn")}


def normalise(name: str) -> str:
    """PEP 503 name normalisation. pip writes `scikit_learn-1.9.1.dist-info`
    while conda calls the same package `scikit-learn`, so comparing the raw
    strings reports an installed package as missing."""
    return re.sub(r"[-_.]+", "-", name).lower()


@dataclass(frozen=True)
class ToolVersion:
    tool: str
    role: str
    version: str
    environment: str
    source: str
    other_versions: str = ""
    """Any DIFFERENT version of the same tool found in another declared
    environment, as `env=version` pairs. Empty when the environments agree."""


def conda_packages(env_dir: Path) -> dict[str, str]:
    """{package: version} from conda's own metadata, without running conda."""
    meta = env_dir / "conda-meta"
    if not meta.is_dir():
        return {}
    out: dict[str, str] = {}
    for path in meta.glob("*.json"):
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        name, version = record.get("name"), record.get("version")
        if name and version:
            out[normalise(name)] = version
    return out


_DIST = re.compile(r"^(?P<name>.+?)-(?P<version>\d[^-]*)\.dist-info$")


def pip_packages(env_dir: Path) -> dict[str, str]:
    """{package: version} from pip's own metadata in the same prefix."""
    out: dict[str, str] = {}
    for lib in env_dir.glob("lib/python3*/site-packages"):
        for path in lib.glob("*.dist-info"):
            match = _DIST.match(path.name)
            if match:
                out[normalise(match.group("name"))] = match.group("version")
    return out


def env_root(explicit: Path | None = None) -> Path | None:
    """Where the conda environments live, discovered rather than hardcoded."""
    if explicit is not None:
        return explicit if explicit.is_dir() else None
    for candidate in (os.environ.get("CONDA_ENVS_PATH"), os.environ.get("CONDA_PREFIX")):
        if not candidate:
            continue
        path = Path(candidate)
        for option in (path / "envs", path.parent if path.name == "envs" else path):
            if option.is_dir():
                return option
    for fallback in (Path.home() / "miniforge3" / "envs", Path.home() / "miniconda3" / "envs",
                     Path.home() / "anaconda3" / "envs"):
        if fallback.is_dir():
            return fallback
    return None


def collect_versions(envs: tuple[str, ...] = PIPELINE_ENVS,
                     root: Path | None = None,
                     venv: Path | None = None) -> list[ToolVersion]:
    """One row per registry tool: the version in the environment of record,
    plus any different version found elsewhere, plus an empty row for a tool
    this machine does not have at all."""
    base = env_root(root)

    installed: dict[str, dict[str, tuple[str, str]]] = {}   # env -> package -> (version, source)
    if base is not None:
        for env in envs:
            directory = base / env
            if not directory.is_dir():
                continue
            found: dict[str, tuple[str, str]] = {}
            for name, version in pip_packages(directory).items():
                found[name] = (version, "pip")
            for name, version in conda_packages(directory).items():
                found[name] = (version, "conda")     # conda wins: it owns the prefix
            installed[env] = found
    if venv is not None and venv.is_dir():
        installed[VENV_NAME] = {name: (version, "pip")
                                for name, version in pip_packages(venv).items()}

    def lookup(env: str, spec: ToolSpec) -> tuple[str, str] | None:
        for name in _ALIASES.get(spec.package, (spec.package,)):
            hit = installed.get(env, {}).get(normalise(name))
            if hit:
                return hit
        return None

    rows = []
    for spec in TOOLS:
        of_record = lookup(spec.environment, spec)
        elsewhere = {env: hit[0] for env in installed
                     if env != spec.environment and (hit := lookup(env, spec))
                     and (of_record is None or hit[0] != of_record[0])}
        others = ", ".join(f"{env}={version}" for env, version in sorted(elsewhere.items()))
        if of_record is None:
            # Said out loud rather than filled in from a neighbouring
            # environment: the Methods must not name a version that did not
            # do the work.
            rows.append(ToolVersion(spec.package, spec.role, "", spec.environment,
                                    "not found", others))
        else:
            rows.append(ToolVersion(spec.package, spec.role, of_record[0],
                                    spec.environment, of_record[1], others))
    return rows


def write_versions(rows: list[ToolVersion], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    lines = ["tool\trole\tversion\tenvironment\tsource\tother_versions"]
    for row in rows:
        lines.append(f"{row.tool}\t{row.role}\t{row.version}\t{row.environment}\t"
                     f"{row.source}\t{row.other_versions}")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class VersionSummary:
    output: Path
    resolved: int
    missing: tuple[str, ...]
    conflicts: tuple[str, ...]


def run_tool_versions(project_root: Path, envs: tuple[str, ...] = PIPELINE_ENVS,
                      root: Path | None = None, venv: Path | None = FIND_VENV) -> VersionSummary:
    if venv is FIND_VENV:
        candidate = Path(__file__).resolve().parent.parent.parent / ".venv"
        venv = candidate if candidate.is_dir() else None
    rows = collect_versions(envs, root, venv)
    output = project_root / "output" / "manuscript" / VERSIONS_FILE
    write_versions(rows, output)
    missing = tuple(sorted(row.tool for row in rows if row.source == "not found"))
    conflicts = tuple(sorted(row.tool for row in rows if row.other_versions))
    return VersionSummary(output, len(rows) - len(missing), missing, conflicts)
