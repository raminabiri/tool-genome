"""PPanGGOLiN pangenome -- for ANY organism; the large-set alternative to Panaroo.

Panaroo's graph cleaning needs memory far beyond linear in genome count
(H. pylori: 763 genomes ~31 GiB; panaroo-merge of 2 x 763 > 47 GiB), so a
set of ~1,500 genomes cannot be built on a 32 GB machine. PPanGGOLiN
clusters with MMseqs2 and partitions with a graph model: 100 H. pylori
genomes in 37 s / 0.95 GB on this machine (Panaroo: 519 s / ~3 GB).

Writes the same files the rest of the pipeline reads from Panaroo, into
config.output_root:
    gene_presence_absence.Rtab     sample names = GFF stems (as Panaroo)
    gene_presence_absence.csv      Roary-style, with annotations
    summary_statistics.txt         Panaroo/Roary core/soft/shell/cloud counts
The full PPanGGOLiN output (partitions, RGPs, spots, pangenome.h5) stays
in output_root/ppanggolin.

Caveat for Methods: no Panaroo-style removal of fragmented/contaminant
genes, so the cloud is larger (100 genomes: 2,842 cloud vs ~1,900 in
Panaroo strict); the core is comparable (1,169 vs ~1,180).
"""

from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

from modules.pangenomics.panaroo_screen import PanarooResult
from modules.utils.conda_exec import resolve_conda_executable

# Panaroo/Roary frequency bins: (label, lowest fraction of genomes, bounds text)
SUMMARY_BINS = (
    ("Core genes", 0.99, "(99% <= strains <= 100%)"),
    ("Soft core genes", 0.95, "(95% <= strains < 99%)"),
    ("Shell genes", 0.15, "(15% <= strains < 95%)"),
    ("Cloud genes", 0.0, "(0% <= strains < 15%)"),
)


@dataclass(frozen=True)
class PpanggolinConfig:
    output_root: Path
    conda_env: str | None = "ppanggolin_env"
    threads: int = 1


def _in_env(command: list[str], config: PpanggolinConfig) -> list[str]:
    if config.conda_env:
        return [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return command


def ppanggolin_command(anno_list: Path, out_dir: Path, tmp_dir: Path, config: PpanggolinConfig) -> list[str]:
    # --no_flat_files: `all` writes its flat files from forked workers that
    # each end up holding the whole pangenome (1,526 H. pylori: ~9 GiB each,
    # OOM at 22G) -- the build itself peaked at ~8 GiB.
    return _in_env([
        "ppanggolin", "all", "--anno", str(anno_list), "-o", str(out_dir),
        "-c", str(config.threads), "--tmpdir", str(tmp_dir), "--force", "--no_flat_files",
    ], config)


def write_command(out_dir: Path, config: PpanggolinConfig) -> list[str]:
    """Only the flat files the pipeline reads, in a single process."""
    return _in_env([
        "ppanggolin", "write_pangenome", "-p", str(out_dir / "pangenome.h5"), "-o", str(out_dir),
        "--Rtab", "--csv", "--stats", "--partitions", "-c", "1", "--force",
    ], config)


def write_summary_statistics(rtab: Path, target: Path) -> None:
    """Panaroo-format summary_statistics.txt from a presence/absence Rtab."""
    counts = {label: 0 for label, _, _ in SUMMARY_BINS}
    total = 0
    with rtab.open(encoding="utf-8") as handle:
        n_samples = len(handle.readline().rstrip("\n").split("\t")) - 1
        for line in handle:
            present = sum(1 for v in line.rstrip("\n").split("\t")[1:] if v not in ("", "0"))
            fraction = present / n_samples
            label = next(label for label, lower, _ in SUMMARY_BINS if fraction >= lower)
            counts[label] += 1
            total += 1
    lines = [f"{label}\t{bounds}\t{counts[label]}" for label, _, bounds in SUMMARY_BINS]
    lines.append(f"Total genes\t(0% <= strains <= 100%)\t{total}")
    target.write_text("\n".join(lines) + "\n", encoding="utf-8")


def execute_ppanggolin(gff_paths: tuple[Path, ...], config: PpanggolinConfig) -> PanarooResult:
    root = config.output_root
    out_dir, tmp_dir = root / "ppanggolin", root / "ppanggolin_tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    anno_list = root / "ppanggolin_annotations.tsv"
    anno_list.write_text("".join(f"{p.stem}\t{p}\n" for p in gff_paths), encoding="utf-8")
    # Output to a file, not a pipe: a pipe held open by a killed tool's
    # children would leave subprocess.run waiting forever.
    log_path = root / "ppanggolin.log"
    with log_path.open("w", encoding="utf-8") as log:
        completed = subprocess.run(ppanggolin_command(anno_list, out_dir, tmp_dir, config),
                                   stdout=log, stderr=subprocess.STDOUT)
        if completed.returncode == 0:
            completed = subprocess.run(write_command(out_dir, config), stdout=log, stderr=subprocess.STDOUT)
    shutil.rmtree(tmp_dir, ignore_errors=True)
    tail = log_path.read_text(encoding="utf-8", errors="replace")[-4000:]
    rtab = out_dir / "gene_presence_absence.Rtab"
    if completed.returncode != 0 or not rtab.is_file():
        return PanarooResult(executed=True, returncode=completed.returncode or 1, stderr=tail)
    shutil.copyfile(rtab, root / "gene_presence_absence.Rtab")
    shutil.copyfile(out_dir / "matrix.csv", root / "gene_presence_absence.csv")
    write_summary_statistics(rtab, root / "summary_statistics.txt")
    return PanarooResult(executed=True, returncode=0, stderr=tail)


def describe_parameters(config: PpanggolinConfig | None = None) -> list[tuple[str, str]]:
    """The options this pipeline sets for `ppanggolin all`, named for a
    Methods section.

    Everything not listed is PPanGGOLiN's own default for the recorded
    version. That is said explicitly rather than left out: "default settings"
    only means something next to a version number, which the version table
    supplies.
    """
    config = config or PpanggolinConfig(output_root=Path("."))
    return [
        ("workflow", "`ppanggolin all` (annotation input, MMseqs2 clustering, graph partitioning)"),
        ("input", "the pipeline's own GFF annotations, not re-annotated by the tool"),
        ("gene family clustering", "MMseqs2 at PPanGGOLiN's default identity and coverage"),
        ("partitioning", "PPanGGOLiN's default persistent/shell/cloud partitioning"),
        ("flat files", "suppressed (--no_flat_files) and derived from the presence/absence matrix"),
        ("carriage bands reported", "99-100% core, 95-99% soft core, 15-95% shell, 0-15% cloud"),
    ]
