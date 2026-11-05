"""Does the tree survive recombination? -- for ANY organism.

Every claim this pipeline makes from the tree -- that a determinant arose
many times rather than once, that a gain stayed inside one country --
assumes the tree is a tree: that shared sequence means shared ancestry. In
a recombining species it can instead mean a recent import, and a reviewer
will say so before anything else.

Gubbins answers it directly. It walks the alignment looking for stretches
with an unusual density of substitutions on one branch, calls those
imported, removes them, and rebuilds -- iterating until the set of imports
stops changing. Two numbers come out of that:

    r/m    how much sequence divergence arrived by recombination versus by
           point mutation. Below ~1 recombination is a nuisance; well above
           it, the species' history is a network and a bifurcating tree is
           a summary rather than a model.
    the recombination-filtered tree, built from the clonal frame alone

The point of computing them here is not to produce a prettier tree. It is
so that the convergence result can be RE-RUN on the filtered tree and the
two answers compared: a determinant whose independent origins survive the
correction is a real convergence, and one that does not was partly an
artefact of imported sequence. `compare_origins()` does that comparison and
reports it either way.

An honest limit, stated because it decides how the output should be read:
Gubbins models a clonal frame with occasional imports. A species that
recombines so freely that no clonal frame exists violates that assumption,
and then a very small filtered alignment -- a large fraction of sites
removed -- is itself the finding, not a cleaner input. `verdict()` says
which of those two situations the numbers describe.
"""

from __future__ import annotations

import csv
import random
import subprocess
from dataclasses import dataclass
from pathlib import Path

OUTPUT_DIR = "recombination"
PREFIX = "gubbins"
DEFAULT_ENV = "gubbins_env"

# Above this share of the alignment removed as imported, the "clonal frame"
# left behind is too small to carry a phylogeny, and saying so is the result.
NO_CLONAL_FRAME = 0.5
# r/m above this means recombination, not mutation, drives divergence.
RECOMBINATION_DOMINATES = 1.0


@dataclass(frozen=True)
class RecombinationSummary:
    output_dir: Path
    taxa: int
    alignment_sites: int
    recombinant_sites: int
    recombinant_fraction: float
    blocks: int
    r_over_m: float
    branches: int
    filtered_tree: Path | None
    verdict: str


def _conda_prefix(env: str) -> list[str]:
    """Run inside the named conda environment without activating it."""
    return ["conda", "run", "-n", env, "--no-capture-output"]


def gubbins_command(alignment: Path, out_dir: Path, threads: int,
                    tree_builder: str, iterations: int) -> list[str]:
    """The command, built separately so a test can read it without running it.

    FastTree is the default tree builder here rather than RAxML: Gubbins
    rebuilds the tree on every iteration, and on a collection of this size
    RAxML turns a long job into an impossible one. The final tree is a
    recombination-filtered topology, not the published ML tree, so the
    trade is in the right place.
    """
    return [
        "run_gubbins.py",
        "--prefix", str(out_dir / PREFIX),
        "--threads", str(threads),
        "--tree-builder", tree_builder,
        "--iterations", str(iterations),
        str(alignment),
    ]


# --------------------------------------------- fitting the job in memory

# Gubbins holds the whole alignment plus per-branch structures in memory and
# rebuilds the tree each iteration, so its cost scales with taxa x sites. On
# a large collection that exceeds what an ordinary machine has: measured on a
# 1,526-genome, 1.7 Mb alignment it was killed by the OOM killer at 20 GB.
# A stratified subsample answers the same question -- r/m is a property of the
# species, not of how many genomes were sequenced -- at a cost that fits.
DEFAULT_SUBSAMPLE = 400


def stratified_ids(lineages: list[dict[str, str]], target: int, seed: int = 1) -> list[str]:
    """Up to `target` genome ids, spread across lineages in proportion to
    their size, chosen deterministically.

    Proportional rather than equal: an equal quota would over-weight a
    seven-genome lineage into a quarter of the sample and make the r/m
    estimate a statement about that lineage. Every lineage still gets at
    least one genome, so none disappears from the correction entirely.
    """
    groups: dict[str, list[str]] = {}
    for row in lineages:
        lineage = row.get("lineage_id", "")
        genome = row.get("genome_id", "")
        if lineage and genome:
            groups.setdefault(lineage, []).append(genome)
    if not groups:
        return []

    total = sum(len(members) for members in groups.values())
    if total <= target:
        return sorted(genome for members in groups.values() for genome in members)

    rng = random.Random(seed)
    chosen: list[str] = []
    for lineage in sorted(groups, key=lambda key: (-len(groups[key]), key)):
        members = sorted(groups[lineage])
        quota = max(1, round(target * len(members) / total))
        quota = min(quota, len(members))
        chosen.extend(rng.sample(members, quota))
    return sorted(chosen)


def write_subset_alignment(alignment: Path, keep: set[str], output: Path) -> int:
    """Copies the chosen records out of a multi-gigabyte FASTA by streaming.

    The alignment is larger than this machine's memory for the job it feeds,
    so it is never read whole -- the file is walked once, writing through the
    records that are wanted and skipping the rest.
    """
    output.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    keeping = False
    with alignment.open(encoding="utf-8", errors="replace") as source, \
            output.open("w", encoding="utf-8") as target:
        for line in source:
            if line.startswith(">"):
                name = line[1:].strip().split()[0] if line[1:].strip() else ""
                keeping = name in keep
                if keeping:
                    written += 1
            if keeping:
                target.write(line)
    return written


def prepare_alignment(project_root: Path, subsample: int | None = DEFAULT_SUBSAMPLE,
                      log=print) -> tuple[Path, int, str] | None:
    """The alignment Gubbins will actually be given, and a sentence saying
    what it is -- the sentence goes into the Methods, so the reader knows
    whether the correction saw the whole collection."""
    full = project_root / "output" / "variants" / "core" / "core.full.aln"
    if not full.is_file():
        log(f"Recombination: {full} missing -- run the core alignment first")
        return None

    lineages = []
    assignments = project_root / "output" / "phylogeny" / "lineage_assignments.tsv"
    if assignments.is_file():
        with assignments.open(newline="", encoding="utf-8", errors="replace") as handle:
            lineages = list(csv.DictReader(handle, delimiter="\t"))

    if not subsample or not lineages:
        taxa, _sites = alignment_shape(full)
        return full, taxa, f"the whole {taxa}-genome core alignment"

    keep = stratified_ids(lineages, subsample)
    total = len({row.get("genome_id", "") for row in lineages if row.get("genome_id")})
    if not keep or len(keep) >= total:
        taxa, _sites = alignment_shape(full)
        return full, taxa, f"the whole {taxa}-genome core alignment"

    subset = project_root / "output" / OUTPUT_DIR / "subsample.full.aln"
    subset.parent.mkdir(parents=True, exist_ok=True)
    if not subset.is_file() or alignment_shape(subset)[0] != len(keep):
        log(f"Recombination: writing a {len(keep)}-genome stratified subsample of {total}")
        written = write_subset_alignment(full, set(keep), subset)
        log(f"Recombination: subsample holds {written} genome(s)")
    (project_root / "output" / OUTPUT_DIR / "subsample_genomes.txt").write_text(
        "\n".join(keep) + "\n", encoding="utf-8")

    lineage_count = len({row.get("lineage_id", "") for row in lineages if row.get("lineage_id")})
    return subset, len(keep), (
        f"a {len(keep)}-genome subsample of the {total}-genome core alignment, drawn across the "
        f"{lineage_count} lineages in proportion to their size, because the whole alignment "
        f"exceeds the memory this analysis has available")


def run_gubbins(project_root: Path, threads: int = 12, tree_builder: str = "fasttree",
                iterations: int = 5, env: str = DEFAULT_ENV,
                alignment: Path | None = None, subsample: int | None = DEFAULT_SUBSAMPLE,
                log=print) -> Path | None:
    """Runs Gubbins on the whole-genome core alignment and leaves its output
    in output/recombination/. Returns the output directory, or None when the
    alignment is not there.

    The FULL alignment is required, not the SNP-only one: recombination is
    detected from where substitutions sit along the genome, and a SNP-only
    alignment has thrown those coordinates away.
    """
    out_dir = project_root / "output" / OUTPUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    if alignment is None:
        prepared = prepare_alignment(project_root, subsample, log)
        if prepared is None:
            return None
        alignment, taxa, description = prepared
        (out_dir / "alignment_used.txt").write_text(
            f"{alignment}\n{taxa}\n{description}\n", encoding="utf-8")
        log(f"Recombination: running on {description}")
    elif not alignment.is_file():
        log(f"Recombination: {alignment} missing -- run the core alignment first")
        return None
    done = out_dir / f"{PREFIX}.done"
    if done.is_file():
        log(f"Recombination: already done, reusing {out_dir}")
        return out_dir

    command = _conda_prefix(env) + gubbins_command(alignment, out_dir, threads,
                                                   tree_builder, iterations)
    log(f"Recombination: {' '.join(command)}")
    log_file = out_dir / f"{PREFIX}.log"
    with log_file.open("w", encoding="utf-8") as handle:
        result = subprocess.run(command, cwd=out_dir, stdout=handle,
                                stderr=subprocess.STDOUT, check=False)
    if result.returncode != 0:
        log(f"Recombination: Gubbins failed (returncode {result.returncode}), see {log_file}")
        return None
    done.write_text("", encoding="utf-8")
    return out_dir


# --------------------------------------------------------------- reading it

def read_per_branch(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        return list(csv.DictReader(handle))


def _number(row: dict[str, str], *names: str) -> float:
    """Gubbins has renamed these columns across versions, so each is looked
    up under every spelling it has used rather than one guessed name."""
    for name in names:
        value = row.get(name, "")
        if value not in ("", None):
            try:
                return float(value)
            except ValueError:
                continue
    return 0.0


def r_over_m(rows: list[dict[str, str]]) -> tuple[float, int]:
    """Genome-wide r/m: substitutions brought in by recombination divided by
    those arising by point mutation, summed over branches.

    Summing first and dividing once -- rather than averaging each branch's
    own ratio -- keeps short branches with one or two substitutions from
    dominating a mean they have no information to set.
    """
    recombination = mutation = 0.0
    counted = 0
    for row in rows:
        r = _number(row, "Num of SNPs Inside Recombinations", "Num of Substitutions Inside Recombinations")
        m = _number(row, "Num of SNPs Outside Recombinations", "Num of Substitutions Outside Recombinations")
        if r or m:
            counted += 1
        recombination += r
        mutation += m
    if mutation <= 0:
        return (float("inf") if recombination > 0 else 0.0), counted
    return recombination / mutation, counted


def count_blocks(gff: Path) -> int:
    if not gff.is_file():
        return 0
    return sum(1 for line in gff.read_text(encoding="utf-8", errors="replace").splitlines()
               if line.strip() and not line.startswith("#"))


def alignment_shape(path: Path) -> tuple[int, int]:
    """(taxa, sites) read by streaming -- these alignments are gigabytes and
    must never be loaded whole."""
    if not path.is_file():
        return 0, 0
    taxa = 0
    sites = 0
    measuring = False
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                taxa += 1
                if taxa == 1:
                    measuring = True
                elif taxa == 2:
                    measuring = False
            elif measuring:
                sites += len(line.strip())
    return taxa, sites


def verdict(recombinant_fraction: float, ratio: float) -> str:
    if recombinant_fraction >= NO_CLONAL_FRAME:
        return (f"no usable clonal frame -- {recombinant_fraction:.0%} of the alignment is called "
                "recombinant, so a bifurcating tree summarises this species rather than models it")
    if ratio >= RECOMBINATION_DOMINATES:
        return (f"recombination dominates (r/m {ratio:.2f}) -- tree-based claims need the "
                "recombination-filtered tree, not the raw one")
    if ratio > 0:
        return (f"recombination present but not dominant (r/m {ratio:.2f}) -- tree-based claims "
                "are defensible, with the correction reported")
    return "no recombination detected"


def summarise(project_root: Path) -> RecombinationSummary | None:
    out_dir = project_root / "output" / OUTPUT_DIR
    stats = out_dir / f"{PREFIX}.per_branch_statistics.csv"
    rows = read_per_branch(stats)
    if not rows:
        return None

    ratio, branches = r_over_m(rows)
    blocks = count_blocks(out_dir / f"{PREFIX}.recombination_predictions.gff")
    filtered = out_dir / f"{PREFIX}.filtered_polymorphic_sites.fasta"
    tree = out_dir / f"{PREFIX}.final_tree.tre"

    taxa, kept_sites = alignment_shape(filtered)
    # The denominator must be the alignment Gubbins was given, not the full
    # one: comparing a subsample's kept sites against the whole collection's
    # would report a fraction removed that was never computed.
    used = out_dir / "alignment_used.txt"
    source = project_root / "output" / "variants" / "core" / "core.full.aln"
    if used.is_file():
        recorded = used.read_text(encoding="utf-8").splitlines()
        if recorded and Path(recorded[0]).is_file():
            source = Path(recorded[0])
    _taxa, total_sites = alignment_shape(source) if source.is_file() else (0, 0)
    recombinant = max(total_sites - kept_sites, 0) if total_sites else 0
    fraction = recombinant / total_sites if total_sites else 0.0

    return RecombinationSummary(
        out_dir, taxa, total_sites, recombinant, round(fraction, 4), blocks,
        round(ratio, 4) if ratio != float("inf") else float("inf"), branches,
        tree if tree.is_file() else None, verdict(fraction, ratio))


def write_summary(summary: RecombinationSummary, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = [f for f in summary.__dataclass_fields__ if f != "output_dir"]
    lines = ["\t".join(fields),
             "\t".join(str(getattr(summary, f)) for f in fields)]
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ------------------------------------- the question the correction is for

@dataclass(frozen=True)
class OriginComparison:
    determinant: str
    drug_class: str
    carriers_raw: int
    carriers_filtered: int
    gains_raw: int
    gains_filtered: int
    gains_change: int
    p_raw: str
    p_filtered: str
    pattern_raw: str
    pattern_filtered: str
    survives: str


def compare_origins(project_root: Path, evidence_levels=None, min_carriers: int | None = None,
                    permutations: int | None = None) -> list[OriginComparison]:
    """Re-runs the independent-origins test on the recombination-filtered
    tree and sets the two answers side by side.

    This is the whole purpose of the correction. A determinant that still
    looks like repeated emergence once imported sequence is removed really
    did arise many times; one that collapses to a single origin was partly
    being counted twice because recombination had spread the same event into
    unrelated parts of the tree.

    Both runs use exactly the same determinant set, exclusion list and
    permutation null, so only the tree differs between them.
    """
    from modules.epidemiology.resistance_emergence import (
        DEFAULT_EVIDENCE_LEVELS,
        EXCLUSIONS_FILE,
        MIN_CARRIERS,
        PERMUTATIONS,
        drop_determinants,
        emergence_tables,
        midpoint_root,
        parse_newick,
        read_epi,
        read_exclusions,
        resistance_by_genome,
        _read_tsv,
    )

    evidence_levels = evidence_levels or DEFAULT_EVIDENCE_LEVELS
    min_carriers = MIN_CARRIERS if min_carriers is None else min_carriers
    permutations = PERMUTATIONS if permutations is None else permutations

    filtered_tree = project_root / "output" / OUTPUT_DIR / f"{PREFIX}.final_tree.tre"
    raw_tree = project_root / "output" / "phylogeny" / "tree.treefile"
    if not filtered_tree.is_file() or not raw_tree.is_file():
        return []

    amr = project_root / "output" / "amr"
    resistance = resistance_by_genome(_read_tsv(amr / "amr_hits.tsv"),
                                      _read_tsv(amr / "point_mutation_calls.tsv"), evidence_levels)
    resistance, _excluded = drop_determinants(
        resistance, read_exclusions(project_root / "input" / EXCLUSIONS_FILE))

    epi = read_epi(project_root / "output" / "epidemiology" / "epi_metadata.tsv")

    def origins(path: Path):
        tree = midpoint_root(parse_newick(path.read_text(encoding="utf-8")))
        rows, _clusters = emergence_tables(tree, resistance, epi, min_carriers, permutations)
        return {row.determinant: row for row in rows}

    raw, filtered = origins(raw_tree), origins(filtered_tree)

    rows = []
    for determinant in sorted(set(raw) | set(filtered)):
        a, b = raw.get(determinant), filtered.get(determinant)
        if a is None or b is None:
            # A determinant that drops out entirely is itself informative:
            # the filtered tree lost the tips that carried it.
            present = a or b
            rows.append(OriginComparison(
                determinant, present.drug_class,
                a.carriers_in_tree if a else 0, b.carriers_in_tree if b else 0,
                a.gains if a else 0, b.gains if b else 0,
                (b.gains if b else 0) - (a.gains if a else 0),
                str(a.p_clonal) if a else "", str(b.p_clonal) if b else "",
                a.pattern if a else "not testable on this tree",
                b.pattern if b else "not testable on this tree",
                "dropped out of the filtered tree"))
            continue
        same = a.pattern == b.pattern
        rows.append(OriginComparison(
            determinant, a.drug_class, a.carriers_in_tree, b.carriers_in_tree,
            a.gains, b.gains, b.gains - a.gains, str(a.p_clonal), str(b.p_clonal),
            a.pattern, b.pattern,
            "survives the correction" if same else "changes under the correction"))
    return rows


def write_comparison(rows: list[OriginComparison], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        output.write_text("", encoding="utf-8")
        return
    fields = list(rows[0].__dataclass_fields__)
    lines = ["\t".join(fields)]
    for row in rows:
        lines.append("\t".join(str(getattr(row, f)) for f in fields))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class RecombinationRunSummary:
    summary: RecombinationSummary | None
    comparison: list[OriginComparison]
    survived: int
    changed: int


def run_recombination_analysis(project_root: Path, threads: int = 12,
                               tree_builder: str = "fasttree", iterations: int = 5,
                               env: str = DEFAULT_ENV,
                               subsample: int | None = DEFAULT_SUBSAMPLE,
                               log=print) -> RecombinationRunSummary:
    """Gubbins, then the comparison the correction exists to make."""
    run_gubbins(project_root, threads, tree_builder, iterations, env,
                subsample=subsample, log=log)
    out = project_root / "output" / OUTPUT_DIR
    summary = summarise(project_root)
    if summary is not None:
        write_summary(summary, out / "recombination_summary.tsv")
    comparison = compare_origins(project_root)
    write_comparison(comparison, out / "origins_vs_recombination.tsv")
    return RecombinationRunSummary(
        summary, comparison,
        sum(1 for r in comparison if r.survives == "survives the correction"),
        sum(1 for r in comparison if r.survives != "survives the correction"))
