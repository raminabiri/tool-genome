"""Collects a real, project-wide summary from files already on disk
(genome acquisition, dedup, BioSample coverage, and all 13 real
pipeline stages) and writes it as a narrative text report -- same
"regenerate from whatever is really on disk right now" pattern the
user asked for (referencing a sibling project's own report feature):
the SAME output file is rebuilt every time, so a project's report
grows to cover more phases as they complete, rather than a new file
being created per run.

Deliberately reads only real files (genome files, the download
manifest, biosample_metadata.tsv, each phase's own real output TSVs)
-- nothing here invents a number. A field is 0/empty when the
underlying real file/phase doesn't exist yet, exactly like the
webapp's own Report page (modules.project_report.collect_report_data
is now the single shared source both pull from).
"""

from __future__ import annotations

from modules.core.config import build_context

import csv
from dataclasses import dataclass
from pathlib import Path

import yaml

from modules.core.pipeline_phases import PHASE_OUTPUT_DIRS, PHASE_OUTPUT_MARKERS, PHASE_SHORT_LABELS
from modules.download.biosample_metadata import is_real_value, metadata_path as biosample_metadata_path
from modules.download.manifest import load_manifest, summarize_by_source
from modules.qc.duplicates import select_non_redundant_genome_ids
from modules.qc.input_manager import GenomeInputManager


@dataclass(frozen=True)
class PhaseOutputFile:
    relative_path: str
    row_count: int | None


@dataclass(frozen=True)
class PhaseEntry:
    phase_number: int
    label: str
    done: bool
    output_files: tuple[PhaseOutputFile, ...]


@dataclass(frozen=True)
class ProjectReportData:
    project_name: str
    organism: str | None
    discovered_genome_count: int
    duplicate_count: int
    remaining_genome_count: int
    download_counts: dict[str, int]
    biosample_with_date: int
    biosample_with_geo: int
    phases: tuple[PhaseEntry, ...]


def _read_organism(project_root: Path) -> str | None:
    config_path = project_root / "config" / "project.yaml"
    if not config_path.is_file():
        return None
    config = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
    return (config.get("project") or {}).get("organism")


def _count_tsv_rows(path: Path) -> int | None:
    if not path.is_file():
        return None
    try:
        count = sum(1 for _ in path.open(encoding="utf-8", errors="replace")) - 1
    except OSError:
        return None
    return count if count >= 0 else None


def _biosample_coverage(genome_dir: Path) -> tuple[int, int]:
    path = biosample_metadata_path(genome_dir)
    if not path.is_file():
        return 0, 0
    with_date = 0
    with_geo = 0
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if is_real_value(row.get("collection_date")):
                with_date += 1
            if is_real_value(row.get("geo_loc_name")):
                with_geo += 1
    return with_date, with_geo


def collect_report_data(project_root: Path) -> ProjectReportData:
    _cfg = project_root / "config" / "project.yaml"
    genome_dir = build_context(_cfg).input_root if _cfg.is_file() else project_root / "input" / "genomes"
    output_root = project_root / "output"

    genomes = GenomeInputManager(genome_dir).discover()
    non_redundant_ids = select_non_redundant_genome_ids(genomes)
    duplicate_count = len(genomes) - len(non_redundant_ids)

    download_counts = summarize_by_source(load_manifest(genome_dir))
    with_date, with_geo = _biosample_coverage(genome_dir)

    phases = []
    for phase_number, label in PHASE_SHORT_LABELS.items():
        marker = output_root / PHASE_OUTPUT_MARKERS[phase_number]
        done = marker.is_file()
        output_files: list[PhaseOutputFile] = []
        if done:
            for output_dir in PHASE_OUTPUT_DIRS[phase_number]:
                folder = output_root / output_dir
                if folder.is_dir():
                    for tsv_file in sorted(folder.rglob("*.tsv")):
                        output_files.append(PhaseOutputFile(
                            relative_path=str(tsv_file.relative_to(project_root)),
                            row_count=_count_tsv_rows(tsv_file),
                        ))
        phases.append(PhaseEntry(
            phase_number=phase_number, label=label, done=done, output_files=tuple(output_files),
        ))

    return ProjectReportData(
        project_name=project_root.name,
        organism=_read_organism(project_root),
        discovered_genome_count=len(genomes),
        duplicate_count=duplicate_count,
        remaining_genome_count=len(non_redundant_ids),
        download_counts=download_counts,
        biosample_with_date=with_date,
        biosample_with_geo=with_geo,
        phases=tuple(phases),
    )


def write_narrative_report(data: ProjectReportData, output_file: Path) -> None:
    """A self-contained English narrative: not just counts, but what
    each real phase actually produced, so the report alone explains
    every generated file without opening anything else."""
    output_file = Path(output_file)
    lines: list[str] = []

    def w(text: str = "") -> None:
        lines.append(text)

    w("=" * 60)
    w("Genomepipe Project Report")
    w("=" * 60)
    w()
    w(f"Project  : {data.project_name}")
    if data.organism:
        w(f"Organism : {data.organism}")
    w()

    w("-" * 60)
    w("1. Genome Acquisition")
    w("-" * 60)
    if data.download_counts:
        w("Real genomes downloaded per source:")
        for source, count in sorted(data.download_counts.items()):
            w(f"  {source:<15}: {count} genome(s)")
    else:
        w("No structured per-database download record for this project (genomes were added via a")
        w("local folder, or downloaded before this tracking existed).")
    w()
    w(f"Total genome files discovered   : {data.discovered_genome_count}")
    w(f"Real GCA/GCF duplicates removed : {data.duplicate_count}")
    w(f"Remaining unique genomes         : {data.remaining_genome_count}")
    w()
    w(f"Genomes with a real collection date     : {data.biosample_with_date}")
    w(f"Genomes with a real geographic location : {data.biosample_with_geo}")
    w()

    w("-" * 60)
    w("2. Pipeline Phases")
    w("-" * 60)
    for phase in data.phases:
        status = "DONE" if phase.done else "not yet run"
        w(f"Phase {phase.phase_number}. {phase.label} -- {status}")
        for output_file_entry in phase.output_files:
            count_text = f" ({output_file_entry.row_count} row(s))" if output_file_entry.row_count is not None else ""
            w(f"    {output_file_entry.relative_path}{count_text}")
        w()

    w("=" * 60)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    output_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
