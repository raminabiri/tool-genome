"""Population-structure-aware bacterial GWAS with pyseer -- for ANY organism.

Question: which variants go with resistance beyond what shared ancestry
explains -- e.g. compensatory or co-selected changes. Variants are either
unitigs (default; unitig-caller on the assemblies, so point mutations and
gene presence/absence alike) or accessory genes (pangenome presence/absence). Phenotype per drug class = genotypic resistance from
the AMR stage (resistance_trends.resistance_by_genome), for the genomes on
the core-genome tree.

Population structure: pyseer's linear mixed model with a phylogenetic
similarity matrix built here from the midpoint-rooted tree (entry i,j =
root-to-MRCA distance, as pyseer's own phylogeny_distance.py --lmm).

Significance: Bonferroni over the number of unique presence/absence
patterns tested (pyseer's count_patterns logic), alpha 0.05.

Outputs (output/gwas/):
    phenotypes.tsv                 genome x drug class (0/1)
    similarity.tsv                 phylogenetic similarity matrix
    unitigs.pyseer                 unitig-caller calls, sample names = genome ids
    <DRUG_CLASS>.done              marker: that class's pyseer run finished
    gene_presence_absence.Rtab     (genes mode) pangenome's, names = genome ids
    <DRUG_CLASS>.pyseer.tsv        full pyseer output per phenotype
    significant_hits.tsv           all phenotypes, hits below threshold,
                                   with gene annotation (genes mode)
    gwas_summary.tsv               per phenotype: cases, controls,
                                   patterns, threshold, hits

Caveat: the resistance phenotype is itself genotypic (catalog calls);
genes in the same lineage as the causal mutation can still pass when the
LMM under-corrects -- check hits against the tree before interpreting.
"""

from __future__ import annotations

import csv
import hashlib
import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from modules.epidemiology.resistance_emergence import (
    EXCLUSIONS_FILE,
    Tree,
    drop_determinants,
    midpoint_root,
    parse_newick,
    read_exclusions,
)
from modules.epidemiology.resistance_trends import DEFAULT_EVIDENCE_LEVELS, _read_tsv, resistance_by_genome, write_rows
from modules.utils.conda_exec import resolve_conda_executable

MIN_CASES = 20
ALPHA = 0.05
PANAROO_SAMPLE_PREFIX = "genome_"
ASSEMBLY_SUFFIXES = (".fna", ".fasta", ".fa")
CLASS_DONE = ".done"


def similarity_matrix(tree: Tree) -> tuple[list[str], np.ndarray]:
    """Root-to-MRCA distance for every pair of tips (diagonal: root-to-tip)."""
    order = tree.postorder
    depth = [0.0] * len(tree.parent)
    for node in reversed(order):
        if node:
            depth[node] = depth[tree.parent[node]] + tree.length[node]
    tips = sorted(tree.tips().items(), key=lambda item: item[0])
    index = {node: i for i, (_, node) in enumerate(tips)}
    matrix = np.zeros((len(tips), len(tips)))
    below: dict[int, list[int]] = {}
    for node in order:
        if not tree.children[node]:
            if node in index:
                below[node] = [index[node]]
                matrix[index[node], index[node]] = depth[node]
            else:
                below[node] = []
            continue
        groups = [below.pop(k) for k in tree.children[node]]
        for a in range(len(groups)):
            for b in range(a + 1, len(groups)):
                if groups[a] and groups[b]:
                    matrix[np.ix_(groups[a], groups[b])] = depth[node]
                    matrix[np.ix_(groups[b], groups[a])] = depth[node]
        below[node] = [i for g in groups for i in g]
    return [name for name, _ in tips], matrix


def write_matrix(names: list[str], matrix: np.ndarray, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        handle.write("\t" + "\t".join(names) + "\n")
        for name, row in zip(names, matrix):
            handle.write(name + "\t" + "\t".join(f"{v:.6g}" for v in row) + "\n")


def rename_rtab(source: Path, target: Path, keep: set[str]) -> list[str]:
    """Copy Panaroo's Rtab with sample names as genome ids, keeping only
    `keep` samples; returns the samples kept."""
    with source.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        names = [h[len(PANAROO_SAMPLE_PREFIX):] if h.startswith(PANAROO_SAMPLE_PREFIX) else h for h in header[1:]]
        columns = [i for i, n in enumerate(names) if n in keep]
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("w", encoding="utf-8") as out:
            out.write("\t".join([header[0], *[names[i] for i in columns]]) + "\n")
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                out.write("\t".join([parts[0], *[parts[i + 1] for i in columns]]) + "\n")
    return [names[i] for i in columns]


def unitig_caller_command(refs: Path, prefix: Path, cpus: int, conda_env: str | None) -> list[str]:
    command = ["unitig-caller", "--call", "--refs", str(refs), "--out", str(prefix), "--threads", str(cpus)]
    if conda_env:
        command = [resolve_conda_executable(), "run", "-n", conda_env, "--no-capture-output", *command]
    return command


def _sample_name(name: str) -> str:
    name = Path(name).name
    for suffix in ASSEMBLY_SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def rename_unitigs(source: Path, target: Path) -> None:
    """Rewrite unitig-caller's `seq | sample:1 ...` lines with sample names
    reduced to genome ids (file name minus directory and FASTA suffix)."""
    with source.open(encoding="utf-8") as handle, target.open("w", encoding="utf-8") as out:
        for line in handle:
            seq, _, calls = line.rstrip("\n").partition(" | ")
            renamed = []
            for call in calls.split():
                name, _, count = call.rpartition(":")
                renamed.append(f"{_sample_name(name)}:{count}")
            out.write(f"{seq} | {' '.join(renamed)}\n")


def call_unitigs(samples: list[str], assembly_dir: Path, out: Path, cpus: int, conda_env: str | None) -> Path:
    """unitig-caller over the samples' assemblies; reuses an earlier call."""
    calls = out / "unitigs.pyseer"
    if calls.is_file():
        return calls
    refs = out / "unitig_refs.txt"
    refs.write_text("".join(f"{assembly_dir / (g + '.fna')}\n" for g in samples), encoding="utf-8")
    prefix = out / "unitig_caller"
    completed = subprocess.run(unitig_caller_command(refs, prefix, cpus, conda_env),
                               stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    raw = prefix.with_name(prefix.name + ".pyseer")
    if completed.returncode != 0 or not raw.is_file():
        raise RuntimeError(f"unitig-caller failed: {completed.stderr.strip()[-300:]}")
    partial = calls.with_suffix(".pyseer.part")
    rename_unitigs(raw, partial)
    partial.rename(calls)
    raw.unlink()
    return calls


def pyseer_command(phenotypes: Path, column: str, variants: Path, similarity: Path, patterns: Path,
                   cpus: int, conda_env: str | None, kmers: bool = False) -> list[str]:
    source = ["--kmers", str(variants), "--uncompressed"] if kmers else ["--pres", str(variants)]
    command = [
        "pyseer", "--phenotypes", str(phenotypes), "--phenotype-column", column,
        *source, "--similarity", str(similarity), "--lmm",
        "--min-af", "0.01", "--max-af", "0.99", "--cpu", str(cpus),
        "--output-patterns", str(patterns),
    ]
    if conda_env:
        command = [resolve_conda_executable(), "run", "-n", conda_env, "--no-capture-output", *command]
    return command


def bonferroni_threshold(patterns: Path, alpha: float = ALPHA) -> tuple[int, float]:
    if not patterns.is_file():
        return 0, float("nan")
    unique = len({line for line in patterns.read_text(encoding="utf-8").splitlines() if line.strip()})
    return unique, alpha / unique if unique else float("nan")


def read_annotations(panaroo_csv: Path) -> dict[str, str]:
    if not panaroo_csv.is_file():
        return {}
    with panaroo_csv.open(encoding="utf-8", newline="") as handle:
        return {row["Gene"]: row.get("Annotation", "") for row in csv.DictReader(handle)}


@dataclass(frozen=True)
class PhenotypeSummary:
    phenotype: str
    cases: int
    controls: int
    patterns: int
    threshold: str
    hits: int
    note: str


@dataclass(frozen=True)
class HitRow:
    phenotype: str
    gene: str
    af: str
    lrt_pvalue: str
    beta: str
    annotation: str


@dataclass(frozen=True)
class GwasSummary:
    phenotypes: int
    hits: int
    output_dir: Path


def phenotype_fingerprint(samples: list[str], resistance: dict[str, dict[str, set[str]]], cls: str) -> str:
    """Fingerprint of one drug class's 0/1 column.

    It is stored in that class's .done marker, so a phenotype that has
    changed since the class was run -- a determinant added to the exclusion
    list, a rerun of the AMR phase -- invalidates the marker instead of a
    stale result being reused for hours-long work nobody repeats.
    """
    column = "".join("1" if cls in resistance.get(g, {}) else "0" for g in samples)
    return hashlib.sha256(column.encode("ascii")).hexdigest()[:16]


def run_pyseer_gwas(
    project_root: Path,
    conda_env: str | None = "pyseer_env",
    cpus: int = 4,
    min_cases: int = MIN_CASES,
    evidence_levels: tuple[str, ...] = DEFAULT_EVIDENCE_LEVELS,
    variants: str = "unitigs",
    unitig_conda_env: str | None = "unitig_env",
    log=None,
) -> GwasSummary:
    """variants: "unitigs" (assemblies in output/standardized) or "genes"
    (output/pangenomics/gene_presence_absence.Rtab)."""
    output_root = project_root / "output"
    treefile = output_root / "phylogeny" / "tree.treefile"
    rtab_source = output_root / "pangenomics" / "gene_presence_absence.Rtab"
    assembly_dir = output_root / "standardized"
    needs = [(treefile, "Phylogenomics")]
    if variants == "genes":
        needs.append((rtab_source, "Pangenomics"))
    for needed, phase in needs:
        if not needed.is_file():
            raise FileNotFoundError(f"{needed} missing -- run {phase} first")
    out = output_root / "gwas"
    out.mkdir(parents=True, exist_ok=True)
    tree = midpoint_root(parse_newick(treefile.read_text(encoding="utf-8")))
    tree_names = set(tree.tips())
    if variants == "genes":
        variant_file = out / "gene_presence_absence.Rtab"
        samples = rename_rtab(rtab_source, variant_file, tree_names)
    else:
        samples = sorted(g for g in tree_names if (assembly_dir / f"{g}.fna").is_file())
        if not samples:
            raise FileNotFoundError(f"no tree genome has an assembly in {assembly_dir} -- run Standardization first")
        if log and not (out / "unitigs.pyseer").is_file():
            log(f"GWAS: calling unitigs over {len(samples)} assemblies...")
        variant_file = call_unitigs(samples, assembly_dir, out, cpus, unitig_conda_env)
    names, matrix = similarity_matrix(tree)
    keep = [i for i, n in enumerate(names) if n in set(samples)]
    write_matrix([names[i] for i in keep], matrix[np.ix_(keep, keep)], out / "similarity.tsv")

    amr = output_root / "amr"
    resistance = resistance_by_genome(_read_tsv(amr / "amr_hits.tsv"), _read_tsv(amr / "point_mutation_calls.tsv"),
                                      evidence_levels)
    # The same exclusion list the emergence phase applies: a determinant the
    # project rejected must not define a phenotype here either, or the GWAS
    # rediscovers it and the two phases describe different phenotypes.
    resistance, excluded = drop_determinants(resistance, read_exclusions(project_root / "input" / EXCLUSIONS_FILE))
    # Recorded next to the results, so a reader (and the manuscript draft)
    # can see which determinant set this phenotype was built from instead of
    # assuming it matches the emergence phase.
    write_rows(excluded, out / EXCLUSIONS_FILE)
    if excluded and log:
        log("GWAS: excluded from every phenotype: " + ", ".join(sorted(r.determinant for r in excluded)))
    classes = sorted({c for g in samples for c in resistance.get(g, {})})
    phenotypes = out / "phenotypes.tsv"
    with phenotypes.open("w", encoding="utf-8") as handle:
        handle.write("samples\t" + "\t".join(classes) + "\n")
        for g in samples:
            handle.write(g + "\t" + "\t".join("1" if c in resistance.get(g, {}) else "0" for c in classes) + "\n")

    annotations = read_annotations(output_root / "pangenomics" / "gene_presence_absence.csv")
    summaries, hits = [], []
    for index, cls in enumerate(classes, 1):
        cases = sum(1 for g in samples if cls in resistance.get(g, {}))
        controls = len(samples) - cases
        if min(cases, controls) < min_cases:
            summaries.append(PhenotypeSummary(cls, cases, controls, 0, "", 0, f"skipped: < {min_cases} cases or controls"))
            if log:
                log(f"GWAS: {index}/{len(classes)} {cls} skipped ({cases} cases, {controls} controls)")
            continue
        patterns = out / f"{cls}.patterns.txt"
        result = out / f"{cls}.pyseer.tsv"
        # One pyseer run per class takes hours over millions of unitigs, so a
        # finished class is marked and kept: an interrupted phase redoes only
        # the class it was on. The marker is written after a clean exit, so a
        # half-written result is never mistaken for a finished one.
        done = out / f"{cls}{CLASS_DONE}"
        fingerprint = phenotype_fingerprint(samples, resistance, cls)
        recorded = done.read_text(encoding="utf-8").strip() if done.is_file() else None
        if recorded is not None and recorded in ("", fingerprint):
            if log:
                log(f"GWAS: {index}/{len(classes)} {cls} already done, reusing"
                    + ("" if recorded else " (marker predates phenotype fingerprints -- not verified)"))
        else:
            if log and recorded:
                log(f"GWAS: {index}/{len(classes)} {cls} phenotype changed since it was run -- redoing")
            if log:
                log(f"GWAS: {index}/{len(classes)} {cls} ({cases} cases, {controls} controls)...")
            with result.open("w", encoding="utf-8") as handle:
                completed = subprocess.run(
                    pyseer_command(phenotypes, cls, variant_file, out / "similarity.tsv",
                                   patterns, cpus, conda_env, kmers=variants != "genes"),
                    stdout=handle, stderr=subprocess.PIPE, text=True,
                )
            if completed.returncode != 0:
                summaries.append(PhenotypeSummary(cls, cases, controls, 0, "", 0,
                                                  f"pyseer failed: {completed.stderr.strip()[-300:]}"))
                continue
            done.write_text(fingerprint, encoding="utf-8")
        n_patterns, threshold = bonferroni_threshold(patterns)
        found = 0
        for row in _read_tsv(result):
            try:
                p = float(row.get("lrt-pvalue", ""))
            except ValueError:
                continue
            if p < threshold:
                found += 1
                hits.append(HitRow(cls, row["variant"], row.get("af", ""), row["lrt-pvalue"], row.get("beta", ""),
                                   annotations.get(row["variant"], "")))
        summaries.append(PhenotypeSummary(cls, cases, controls, n_patterns, f"{threshold:.3g}", found, ""))
    write_rows(sorted(hits, key=lambda h: (h.phenotype, float(h.lrt_pvalue))), out / "significant_hits.tsv")
    write_rows(summaries, out / "gwas_summary.tsv")
    return GwasSummary(sum(1 for s in summaries if not s.note), len(hits), out)
