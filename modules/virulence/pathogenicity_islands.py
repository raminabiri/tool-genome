"""Pathogenicity/genomic island detection via IslandPath-DIMOB, for
Genomepipe Phase 5.4.

Takes a GenBank file -- Prokka's .gbk or Bakta's .gbff, resolved
generically via AnnotationSummaryRow.genbank_path from Phase 3.3, so this
works with either annotation tool without caring which one ran.
`conda_env`/`executable` are caller-supplied: IslandPath needs its own
dedicated conda environment on this machine (a perl dependency conflicts
with the annotation tools' env), which is a deployment detail this module
does not assume.

IslandPath-DIMOB only handles ONE sequence record correctly: with a
multi-contig (draft) GenBank it closes its gene table after the first
contig (GenomeUtils.pm `close($PTT_OUT)` inside the per-record loop), so
contigs 2..n are never analysed and coordinates come out mixed up. Every
genome is therefore merged into one pseudo-molecule first (contigs
concatenated in file order) and the islands are mapped back to
contig-local coordinates afterwards.
"""

from __future__ import annotations

import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from modules.utils.conda_exec import resolve_conda_executable


@dataclass(frozen=True)
class IslandPathConfig:
    output_root: Path
    conda_env: str | None = None
    executable: str = "islandpath"


@dataclass(frozen=True)
class IslandPathPlan:
    genome_id: str
    genbank_file: Path
    output_file: Path
    command: tuple[str, ...]


def plan_islandpath(genome_id: str, genbank_file: Path, config: IslandPathConfig) -> IslandPathPlan:
    # .tsv (not the old .txt): contig-mapped results from the merged
    # genome, so earlier first-contig-only .txt results are never reused.
    output_file = config.output_root / f"{genome_id}.islands.tsv"
    # Input/output paths are appended in execute_islandpath (merged genome).
    command = [config.executable]
    if config.conda_env:
        command = [resolve_conda_executable(), "run", "-n", config.conda_env, "--no-capture-output", *command]
    return IslandPathPlan(
        genome_id=genome_id,
        genbank_file=genbank_file,
        output_file=output_file,
        command=tuple(command),
    )


@dataclass(frozen=True)
class IslandPathResult:
    genome_id: str
    executed: bool
    returncode: int | None
    stderr: str


@dataclass(frozen=True)
class ContigSpan:
    contig: str
    offset: int
    length: int


def merge_contigs_genbank(genbank_file: Path, merged_file: Path) -> tuple[ContigSpan, ...]:
    """Concatenate all records of `genbank_file` (features shifted) into one
    linear record; returns where each contig landed in it."""
    from Bio import SeqIO

    records = list(SeqIO.parse(str(genbank_file), "genbank"))
    if not records:
        raise ValueError(f"no sequence records in {genbank_file}")
    spans = []
    offset = 0
    for record in records:
        spans.append(ContigSpan(record.id, offset, len(record.seq)))
        offset += len(record.seq)
    merged = sum(records[1:], records[0]) if len(records) > 1 else records[0]
    merged.id = merged.name = "merged"
    merged.description = f"{len(records)} contig(s) concatenated"
    merged.annotations = {"molecule_type": "DNA", "topology": "linear"}
    SeqIO.write(merged, str(merged_file), "genbank")
    return tuple(spans)


def to_contig_position(position: int, spans: tuple[ContigSpan, ...]) -> tuple[str, int]:
    for span in spans:
        if span.offset < position <= span.offset + span.length:
            return span.contig, position - span.offset
    raise ValueError(f"position {position} outside the merged genome")


def write_contig_islands(raw_output: Path, spans: tuple[ContigSpan, ...], output_file: Path) -> None:
    """Dimob's legacy `GI_n<TAB>start<TAB>end` on the merged genome ->
    island_id, contig, start, end, end_contig, length (end_contig !=
    contig when an island runs across a contig junction; length is taken
    from the merged coordinates so it stays right in that case)."""
    lines = []
    for line in raw_output.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        if len(fields) < 3:
            continue
        try:
            start, end = int(fields[1]), int(fields[2])
        except ValueError:
            continue
        contig, local_start = to_contig_position(start, spans)
        end_contig, local_end = to_contig_position(end, spans)
        lines.append(f"{fields[0]}\t{contig}\t{local_start}\t{local_end}\t{end_contig}\t{end - start + 1}\n")
    output_file.write_text("".join(lines), encoding="utf-8")


def execute_islandpath(plan: IslandPathPlan, timeout: int | None = None) -> IslandPathResult:
    plan.output_file.parent.mkdir(parents=True, exist_ok=True)
    # Temp dir next to the output (same disk); Dimob makes its own tmp dir
    # beside its input, so everything is cleaned up together.
    with tempfile.TemporaryDirectory(prefix=".dimob_", dir=plan.output_file.parent) as tmp:
        merged = Path(tmp) / f"{plan.genome_id}.gbk"
        raw_output = Path(tmp) / "islands.txt"
        try:
            spans = merge_contigs_genbank(plan.genbank_file, merged)
        except (OSError, ValueError) as error:
            return IslandPathResult(plan.genome_id, False, 1, f"merging contigs failed: {error}")
        completed = subprocess.run(
            [*plan.command, str(merged), str(raw_output)], capture_output=True, text=True, timeout=timeout
        )
        returncode = completed.returncode
        if returncode == 0:
            if raw_output.is_file():
                write_contig_islands(raw_output, spans, plan.output_file)
            else:
                returncode = 1
    return IslandPathResult(
        genome_id=plan.genome_id,
        executed=True,
        returncode=returncode,
        stderr=completed.stderr[-4000:],
    )


@dataclass(frozen=True)
class PathogenicityIsland:
    genome_id: str
    island_id: str
    start: int
    end: int
    contig: str = ""
    end_contig: str = ""
    span_length: int = 0

    @property
    def length(self) -> int:
        return self.span_length or self.end - self.start + 1


def parse_islandpath_output(genome_id: str, output_file: Path | None) -> tuple[PathogenicityIsland, ...]:
    if output_file is None or not output_file.is_file():
        return ()

    islands: list[PathogenicityIsland] = []
    with output_file.open("r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            if len(fields) >= 6:
                island_id, contig, start, end, end_contig, span_length = fields[:6]
            else:
                island_id, start, end = fields[:3]
                contig = end_contig = ""
                span_length = "0"
            try:
                islands.append(
                    PathogenicityIsland(
                        genome_id=genome_id, island_id=island_id, start=int(start), end=int(end),
                        contig=contig, end_contig=end_contig, span_length=int(span_length),
                    )
                )
            except ValueError:
                continue
    return tuple(islands)


def write_pathogenicity_islands(islands: tuple[PathogenicityIsland, ...], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "island_id", "contig", "start", "end", "end_contig", "length"]
    lines = ["\t".join(header)]
    for island in islands:
        lines.append(
            "\t".join(
                [
                    island.genome_id, island.island_id, island.contig, str(island.start), str(island.end),
                    island.end_contig, str(island.length),
                ]
            )
        )
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
