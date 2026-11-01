"""Per-genome variant calling (SNP + indel) against a reference genome via
`snippy` (Torsten Seemann), Genomepipe Phase 11.1/11.2/11.4/11.5.

`reference` is never a hardcoded species-specific genome: it is always
one of the caller's own accepted input genomes (see runner.py's
reference_genome_id, defaulting to the first accepted genome), so this
stays organism-agnostic like every other phase.

Assembled genomes, not raw reads, are what this pipeline works with, so
snippy is run in its `--ctgs` (contigs) mode rather than the read-mapping
mode its name/most docs emphasize -- confirmed via a real run that this
mode works and produces the same snps.tab/snps.vcf/snps.txt shape.

Mutation annotation (roadmap subphase 11.5, "SnpEff") is not a separate
wrapper here: when `reference` is a GenBank/EMBL file with real gene
annotations (verified via a real run using this project's own Bakta
GenBank output as the reference), snippy's bundled SnpEff automatically
populates snps.tab's EFFECT/GENE/PRODUCT/AA_POS columns for free. If the
reference is a plain FASTA (annotation wasn't run, or wasn't run for the
chosen reference genome), those columns come back empty -- an honest
partial result, not a crash, and documented in the runner/README rather
than silently degraded.

Variant filtering (subphase 11.4) is snippy's own real filtering
(--mincov/--minfrac/--minqual/--mapqual/--basequal, producing
snps.filt.vcf internally) -- the defaults here match snippy's own
defaults exactly; nothing invented.
"""

from __future__ import annotations

import gzip
import shutil
import subprocess
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class SnippyConfig:
    output_root: Path
    conda_env: str | None = None
    cpus: int = 8
    mincov: int = 10
    minfrac: float = 0.0
    minqual: float = 100.0
    mapqual: int = 60
    basequal: int = 13


@dataclass(frozen=True)
class SnippyPlan:
    genome_id: str
    reference: Path
    query_fasta: Path
    output_dir: Path
    command: tuple[str, ...]


def plan_snippy(genome_id: str, reference: Path, query_fasta: Path, config: SnippyConfig) -> SnippyPlan:
    output_dir = config.output_root / genome_id
    command = [
        "snippy",
        "--outdir", str(output_dir),
        "--ref", str(reference),
        "--ctgs", str(query_fasta),
        "--cpus", str(config.cpus),
        "--mincov", str(config.mincov),
        "--minfrac", str(config.minfrac),
        "--minqual", str(config.minqual),
        "--mapqual", str(config.mapqual),
        "--basequal", str(config.basequal),
        "--force",
    ]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return SnippyPlan(
        genome_id=genome_id, reference=reference, query_fasta=query_fasta,
        output_dir=output_dir, command=tuple(command),
    )


@dataclass(frozen=True)
class SnippyResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


def execute_snippy(plan: SnippyPlan, timeout: int | None = None) -> SnippyResult:
    completed = subprocess.run(plan.command, capture_output=True, text=True, timeout=timeout)
    return SnippyResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=completed.returncode,
        stderr=completed.stderr[-4000:],
    )


# What later steps read from a snippy output dir: snps.txt (summary),
# snps.tab (annotated calls), snps.vcf + snps.aligned.fa (snippy-core),
# snps.log (provenance). Everything else -- the BAM of fake reads, raw/
# filtered/subs VCFs, consensus FASTAs, the per-genome reference/ copy
# with its SnpEff database -- is ~80 MB per genome that nothing reads,
# i.e. ~770 GB for a 9,480-genome project. The three big kept files are
# gzipped too (~53 MB -> ~5 MB per genome with a GenBank reference,
# whose SnpEff annotations make snps.vcf ~42 MB).
SNIPPY_KEEP_FILES = frozenset({"snps.txt", "snps.log"})
SNIPPY_GZIP_FILES = ("snps.vcf", "snps.tab", "snps.aligned.fa")
# snippy-core reads only these, and only uncompressed.
SNIPPY_CORE_INPUTS = ("snps.vcf", "snps.aligned.fa")


def prune_snippy_output(output_dir: Path) -> None:
    """Gzip SNIPPY_GZIP_FILES and delete everything else in a finished
    snippy output dir except SNIPPY_KEEP_FILES."""
    for name in SNIPPY_GZIP_FILES:
        source = output_dir / name
        if not source.is_file():
            continue
        partial = output_dir / f"{name}.gz.partial"
        with source.open("rb") as raw, gzip.open(partial, "wb", compresslevel=6) as packed:
            shutil.copyfileobj(raw, packed)
        partial.replace(output_dir / f"{name}.gz")
    kept = SNIPPY_KEEP_FILES | {f"{name}.gz" for name in SNIPPY_GZIP_FILES}
    for path in output_dir.iterdir():
        if path.name in kept:
            continue
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path)
        else:
            path.unlink()


@contextmanager
def unpacked_core_inputs(genome_dirs: tuple[Path, ...]) -> Iterator[None]:
    """Temporarily gunzip SNIPPY_CORE_INPUTS in each dir for snippy-core;
    the plain copies made here are deleted again afterwards (also on error)."""
    created: list[Path] = []
    try:
        for directory in genome_dirs:
            for name in SNIPPY_CORE_INPUTS:
                plain = directory / name
                packed = directory / f"{name}.gz"
                if plain.is_file() or not packed.is_file():
                    continue
                created.append(plain)
                with gzip.open(packed, "rb") as source, plain.open("wb") as target:
                    shutil.copyfileobj(source, target)
        yield
    finally:
        for path in created:
            path.unlink(missing_ok=True)


@dataclass(frozen=True)
class VariantRecord:
    genome_id: str
    chrom: str
    pos: str
    variant_type: str
    ref: str
    alt: str
    effect: str
    locus_tag: str
    gene: str
    product: str


def parse_snps_tab(genome_id: str, tab_path: Path | None) -> tuple[VariantRecord, ...]:
    if tab_path is None or not tab_path.is_file():
        return ()
    lines = tab_path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        return ()
    header = lines[0].split("\t")
    index = {name: i for i, name in enumerate(header)}

    def cell(fields: list[str], key: str) -> str:
        i = index.get(key)
        return fields[i] if i is not None and i < len(fields) else ""

    records = []
    for line in lines[1:]:
        fields = line.split("\t")
        records.append(VariantRecord(
            genome_id=genome_id,
            chrom=cell(fields, "CHROM"),
            pos=cell(fields, "POS"),
            variant_type=cell(fields, "TYPE"),
            ref=cell(fields, "REF"),
            alt=cell(fields, "ALT"),
            effect=cell(fields, "EFFECT"),
            locus_tag=cell(fields, "LOCUS_TAG"),
            gene=cell(fields, "GENE"),
            product=cell(fields, "PRODUCT"),
        ))
    return tuple(records)


@dataclass(frozen=True)
class SnippySummary:
    genome_id: str
    reference: str
    variant_counts: dict[str, int] = field(default_factory=dict)

    @property
    def total(self) -> int:
        return self.variant_counts.get("VariantTotal", 0)


def parse_snps_txt(genome_id: str, txt_path: Path | None) -> SnippySummary | None:
    if txt_path is None or not txt_path.is_file():
        return None
    counts: dict[str, int] = {}
    reference = ""
    for line in txt_path.read_text(encoding="utf-8").splitlines():
        key, _, value = line.partition("\t")
        if key == "Reference":
            reference = value
        elif key.startswith("Variant-") or key == "VariantTotal":
            try:
                counts[key] = int(value)
            except ValueError:
                pass
    return SnippySummary(genome_id=genome_id, reference=reference, variant_counts=counts)


def write_variant_summary(summaries: tuple[SnippySummary, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    type_keys = sorted({key for summary in summaries for key in summary.variant_counts if key != "VariantTotal"})
    header = ["genome_id", "reference", *type_keys, "VariantTotal"]
    lines = ["\t".join(header)]
    for summary in summaries:
        values = [
            summary.genome_id,
            summary.reference,
            *[str(summary.variant_counts.get(key, 0)) for key in type_keys],
            str(summary.total),
        ]
        lines.append("\t".join(values))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
