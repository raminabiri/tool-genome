"""Annotation engine design and job planning for Genomepipe Phase 3.1.

This layer is deliberately execution-free. It validates inputs, applies the
QC gate, resolves a tool profile, defines deterministic output locations, and
produces an executable command plan for Phase 3.2 wrappers.
"""

from dataclasses import dataclass
from pathlib import Path

from modules.utils.conda_exec import resolve_conda_executable

from .qc_gate import AnnotationGateResult, qc_annotation_gate
from .tool_profiles import AnnotationToolProfile, get_tool_profile


@dataclass(frozen=True)
class AnnotationEngineConfig:
    tool: str
    output_root: Path
    cpus: int = 1
    organism: str | None = None
    prefix: str = "genome"
    conda_env: str | None = None
    database: Path | None = None
    # Prokka enforces a <=37-char GenBank-compliant contig ID limit; with
    # --compliant it renames contigs itself (Prokka's own recommended fix)
    # instead of failing on any genome_id long enough to cross that limit --
    # which real accession-derived genome_ids often do (e.g.
    # "GCA_000011725.1_ASM1172v1_genomic" + a contig suffix).
    compliant: bool = True
    # Bakta renames contigs to its own scheme (e.g. "contig_1") by default,
    # discarding the original header -- which then no longer matches the
    # same contig's name as used by every other screen that runs directly
    # against the standardized FASTA (BLAST-based TA/AMR/virulence), a real
    # mismatch that silently breaks anything cross-referencing "contig" by
    # string between annotation output and those. --keep-contig-headers
    # keeps one consistent contig identity across the whole pipeline.
    keep_contig_headers: bool = True

    def __post_init__(self) -> None:
        if self.cpus < 1:
            raise ValueError("cpus must be >= 1")
        if not self.prefix.strip():
            raise ValueError("prefix must not be empty")


@dataclass(frozen=True)
class AnnotationJobPlan:
    genome_id: str
    fasta: Path
    tool: AnnotationToolProfile
    output_dir: Path
    command: tuple[str, ...]
    gate: AnnotationGateResult


class AnnotationEngine:
    """Create deterministic annotation plans without invoking external tools."""

    VERSION = "3.1.0"

    def __init__(self, config: AnnotationEngineConfig):
        self.config = config
        self.profile = get_tool_profile(config.tool)

    def output_dir(self, genome_id: str) -> Path:
        return self.config.output_root / genome_id

    def plan(
        self,
        genome_id: str,
        fasta: Path,
        qc_passed: bool,
    ) -> AnnotationJobPlan:
        gate = qc_annotation_gate(genome_id, qc_passed)
        output_dir = self.output_dir(genome_id)
        command = self._build_command(genome_id, fasta, output_dir)
        return AnnotationJobPlan(
            genome_id=genome_id,
            fasta=fasta,
            tool=self.profile,
            output_dir=output_dir,
            command=command,
            gate=gate,
        )

    def _genus_species(self) -> tuple[str | None, str | None]:
        if not self.config.organism:
            return None, None
        parts = self.config.organism.split(None, 1)
        genus = parts[0]
        species = parts[1] if len(parts) > 1 else None
        return genus, species

    def _build_command(self, genome_id: str, fasta: Path, output_dir: Path) -> tuple[str, ...]:
        genus, species = self._genus_species()

        if self.profile.name == "prokka":
            command = [
                self.profile.executable,
                "--outdir", str(output_dir),
                "--prefix", f"{self.config.prefix}_{genome_id}",
                "--cpus", str(self.config.cpus),
            ]
            if self.config.compliant:
                command.append("--compliant")
            if genus:
                command.extend(["--genus", genus])
            if species:
                command.extend(["--species", species])
            command.append(str(fasta))
        elif self.profile.name == "bakta":
            command = [
                self.profile.executable,
                "--output", str(output_dir),
                "--prefix", f"{self.config.prefix}_{genome_id}",
                "--threads", str(self.config.cpus),
            ]
            if self.config.database:
                command.extend(["--db", str(self.config.database)])
            if self.config.keep_contig_headers:
                command.append("--keep-contig-headers")
            if genus:
                command.extend(["--genus", genus])
            if species:
                command.extend(["--species", species])
            command.append(str(fasta))
        else:
            raise ValueError(f"No command builder registered for {self.profile.name}")

        if self.config.conda_env:
            command = [
                resolve_conda_executable(), "run", "-n", self.config.conda_env, "--no-capture-output",
                *command,
            ]
        return tuple(command)
