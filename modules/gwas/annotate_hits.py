"""Where the GWAS hits land, and whether each arose once or many times.

pyseer names a hit by its sequence, which says nothing on its own. Two
questions decide whether a hit is worth a sentence in a paper:

    1. Which gene is it in, and does it sit on a catalogued resistance
       site? Recovering the known sites is the positive control that the
       whole association run is working; everything else is a candidate.
    2. Did it arise repeatedly across the tree, or once in one clade? The
       mixed model absorbs population structure imperfectly, so a hit
       carried by a single lineage is usually structure, not biology.

Both answers come from files the pipeline already has: the mutation
catalogue's own reference genes, a sample of this project's annotated CDS
(so the gene names are the project's own, for any organism), the unitig
calls, and the core tree -- with the same parsimony test the resistance
emergence phase runs on catalogue determinants.

Outputs (output/gwas/):
    hits_annotated.tsv          every significant hit: gene, position in
                                that gene, catalogue site if any
    top_hits_lineage_test.tsv   the strongest hit per gene/site: carriers,
                                independent gains, and the verdict
"""

from __future__ import annotations

import random
import subprocess
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from modules.amr.point_mutations import MutationCatalog
from modules.epidemiology.resistance_emergence import (
    PERMUTATIONS,
    Tree,
    fitch,
    midpoint_root,
    origin_clades,
    parse_newick,
    read_epi,
)
from modules.epidemiology.resistance_trends import _read_tsv, write_rows
from modules.utils.conda_exec import resolve_conda_executable

# A hit must match its gene closely (unitigs are short, so a few percent is
# already a different allele), while a catalogue gene of a different strain
# needs a little more tolerance.
CDS_IDENTITY = 95
CATALOG_IDENTITY = 90
# Genomes whose annotated CDS make up the gene-name database. The point is
# coverage of the pangenome's common genes, not of every accessory family;
# 20-30 genomes already carry the core and most shell genes.
CDS_GENOMES = 23
TOP_HITS = 15
MIN_CARRIERS = 5
CLONAL_RATIO = 0.5
CLONAL_P = 0.05


@dataclass(frozen=True)
class AnnotatedHit:
    phenotype: str
    unitig: str
    af: str
    lrt_pvalue: str
    beta: str
    gene_product: str
    cds_position: str
    known_site: str
    catalog_gene: str


@dataclass(frozen=True)
class LineageRow:
    label: str
    drug_class: str
    af: str
    lrt_pvalue: str
    beta: str
    carriers_in_tree: int
    gains: int
    expected_gains_random: float
    gains_ratio: float
    p_clonal: float
    largest_clade: int
    largest_clade_countries: str
    verdict: str


@dataclass(frozen=True)
class HitAnalysisSummary:
    output_dir: Path
    hits: int
    known_site_hits: int
    lineage_tested: int
    clonal: int


# ------------------------------------------------------------- catalogue sites


def catalog_site_ranges(catalog: MutationCatalog) -> dict[str, list[tuple[int, int, str]]]:
    """Nucleotide span of every catalogue site inside its own reference gene.

    A cds entry's position is a codon, so codon n covers nt 3n-2..3n; an
    rna entry's position is already a nucleotide. Loss-of-function entries
    have no position and are skipped -- they are not a point on the gene.
    """
    ranges: dict[str, list[tuple[int, int, str]]] = {}
    for entry in catalog.entries:
        if entry.start is None:
            continue
        end = entry.end if entry.end is not None else entry.start
        if entry.molecule == "cds":
            span = (entry.start * 3 - 2, end * 3)
        else:
            span = (entry.start, end)
        label = entry.label or f"{entry.ref}{entry.start}"
        ranges.setdefault(entry.gene, []).append((span[0], span[1], label))
    return ranges


def known_site_for(gene: str, start: int, end: int, ranges: dict[str, list[tuple[int, int, str]]]) -> str:
    """The catalogue site(s) a hit spanning `start`-`end` of `gene` covers."""
    labels = [label for low, high, label in ranges.get(gene, []) if start <= high and end >= low]
    return f"{gene} {'/'.join(sorted(set(labels)))}" if labels else ""


# ------------------------------------------------------------------- blast


def _in_env(command: list[str], conda_env: str | None) -> list[str]:
    if conda_env:
        return [resolve_conda_executable(), "run", "-n", conda_env, "--no-capture-output", *command]
    return command


def makeblastdb_command(fasta: Path, out: Path, conda_env: str | None) -> list[str]:
    return _in_env(["makeblastdb", "-in", str(fasta), "-dbtype", "nucl", "-out", str(out)], conda_env)


def blastn_command(query: Path, db: Path, identity: int, cpus: int, conda_env: str | None) -> list[str]:
    return _in_env([
        "blastn", "-query", str(query), "-db", str(db),
        "-outfmt", "6 qseqid stitle sstart send pident",
        "-perc_identity", str(identity), "-max_target_seqs", "1", "-num_threads", str(cpus),
    ], conda_env)


def parse_best_hits(output: str) -> dict[str, tuple[str, int, int, float]]:
    """First (best) alignment per query: (subject title, start, end, identity)."""
    best: dict[str, tuple[str, int, int, float]] = {}
    for line in output.splitlines():
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        query, title, start, end, identity = parts[:5]
        low, high = sorted((int(start), int(end)))
        best.setdefault(query, (title, low, high, float(identity)))
    return best


def cds_sample(annotation_root: Path, genomes: int = CDS_GENOMES) -> list[Path]:
    """Evenly spaced annotated genomes' CDS files -- spread over the set
    rather than the first N, which in an accession-sorted directory would
    all be the same few studies."""
    directories = sorted(d for d in annotation_root.glob("*/") if d.is_dir())
    if not directories:
        return []
    step = max(len(directories) // max(genomes, 1), 1)
    chosen = directories[::step][:genomes]
    return [ffn for d in chosen for ffn in [d / f"genome_{d.name}.ffn"] if ffn.is_file()]


def write_cds_fasta(ffn_paths: list[Path], target: Path) -> int:
    """One FASTA of every sampled genome's CDS, each header prefixed with
    its genome id so a hit can be traced back."""
    written = 0
    with target.open("w", encoding="utf-8") as handle:
        for path in ffn_paths:
            genome = path.parent.name
            for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
                handle.write(f">{genome}__{line[1:]}\n" if line.startswith(">") else f"{line}\n")
                written += line.startswith(">")
    return written


# ------------------------------------------------------------- annotation


def _product_of(title: str) -> str:
    """Bakta's FASTA header is "<genome>__<locus> <product>"."""
    return title.split(" ", 1)[1].strip() if " " in title else ""


def hits_fasta(hit_rows: list[dict[str, str]], target: Path) -> dict[str, dict[str, str]]:
    """One FASTA record per significant hit, keyed so the blast output maps
    back to its row (the sequence itself is the pyseer variant name)."""
    keyed: dict[str, dict[str, str]] = {}
    with target.open("w", encoding="utf-8") as handle:
        for index, row in enumerate(hit_rows):
            key = f"h{index}"
            keyed[key] = row
            handle.write(f">{key}\n{row.get('gene', '')}\n")
    return keyed


def annotate_hits(
    project_root: Path,
    catalog: MutationCatalog,
    cpus: int = 1,
    conda_env: str | None = "genomepipe_tools",
    genomes: int = CDS_GENOMES,
    log=None,
) -> list[AnnotatedHit]:
    """Every significant hit, mapped to a gene and to a catalogue site."""
    out = project_root / "output" / "gwas"
    hit_rows = _read_tsv(out / "significant_hits.tsv")
    if not hit_rows:
        return []
    work = out / "annotation_work"
    work.mkdir(parents=True, exist_ok=True)
    query = work / "hits.fna"
    keyed = hits_fasta(hit_rows, query)

    def blast(db: Path, identity: int) -> dict[str, tuple[str, int, int, float]]:
        completed = subprocess.run(blastn_command(query, db, identity, cpus, conda_env),
                                   capture_output=True, text=True)
        if completed.returncode != 0 and log:
            log(f"GWAS annotation: blastn against {db.name} failed: {completed.stderr.strip()[-200:]}")
        return parse_best_hits(completed.stdout)

    catalog_best: dict[str, tuple[str, int, int, float]] = {}
    if catalog.reference_fasta and Path(catalog.reference_fasta).is_file():
        db = work / "catalog_genes"
        subprocess.run(makeblastdb_command(Path(catalog.reference_fasta), db, conda_env), capture_output=True)
        catalog_best = blast(db, CATALOG_IDENTITY)

    cds_best: dict[str, tuple[str, int, int, float]] = {}
    sampled = cds_sample(project_root / "output" / "annotation", genomes)
    if sampled:
        cds_fasta = work / "cds.fna"
        count = write_cds_fasta(sampled, cds_fasta)
        if log:
            log(f"GWAS annotation: {count} CDS from {len(sampled)} annotated genome(s)")
        db = work / "cds"
        subprocess.run(makeblastdb_command(cds_fasta, db, conda_env), capture_output=True)
        cds_best = blast(db, CDS_IDENTITY)

    ranges = catalog_site_ranges(catalog)
    annotated = []
    for key, row in keyed.items():
        product, position = "", ""
        if key in cds_best:
            title, low, high, _ = cds_best[key]
            product, position = _product_of(title), f"{low}-{high}"
        catalog_gene, site = "", ""
        if key in catalog_best:
            title, low, high, _ = catalog_best[key]
            catalog_gene = title.split(" ", 1)[0].split("__")[-1]
            site = known_site_for(catalog_gene, low, high, ranges)
        annotated.append(AnnotatedHit(
            row.get("phenotype", ""), row.get("gene", ""), row.get("af", ""),
            row.get("lrt_pvalue", ""), row.get("beta", ""), product, position, site, catalog_gene))
    return annotated


# ------------------------------------------------------------- lineage test


def select_top_hits(annotated: list[AnnotatedHit], limit: int = TOP_HITS) -> dict[str, AnnotatedHit]:
    """The strongest resistance-associated hit per gene or catalogue site.

    Only hits with a positive effect are kept: the mirror-image unitig of a
    wild-type allele carries the same information with the opposite sign and
    would otherwise fill the list. Grouping keeps one representative per
    gene, since neighbouring unitigs of one site are near-duplicates.
    """
    best: dict[str, AnnotatedHit] = {}
    for hit in annotated:
        try:
            beta, p = float(hit.beta), float(hit.lrt_pvalue)
        except ValueError:
            continue
        if beta <= 0:
            continue
        label = hit.known_site or hit.gene_product or hit.catalog_gene
        if not label:
            continue
        key = f"{hit.phenotype}|{label}"
        current = best.get(key)
        if current is None or p < float(current.lrt_pvalue):
            best[key] = hit
    # Identical frequency, p and effect mean the same presence/absence
    # pattern -- the unit pyseer itself counts for its threshold. Keep one
    # per pattern, preferring the hit a catalogue gene could name, since an
    # annotation gives one gene several product names across genomes (here:
    # pbp1a as both "peptidoglycan glycosyltransferase" and "transglycosylase
    # domain-containing protein") and would otherwise test it twice.
    ordered = sorted(best.items(), key=lambda kv: (float(kv[1].lrt_pvalue), not kv[1].known_site))
    unique: dict[str, AnnotatedHit] = {}
    patterns: set[tuple[str, str, str, str]] = set()
    for key, hit in ordered:
        pattern = (hit.phenotype, hit.af, hit.lrt_pvalue, hit.beta)
        if pattern in patterns:
            continue
        patterns.add(pattern)
        unique[key] = hit
        if len(unique) == limit:
            break
    return unique


def unitig_members(unitig_file: Path, wanted: set[str]) -> dict[str, set[str]]:
    """Genomes carrying each wanted unitig, in one pass over the calls.

    The file is tens of gigabytes for a few thousand genomes, so it is read
    line by line and never held in memory.
    """
    found: dict[str, set[str]] = {}
    if not unitig_file.is_file() or not wanted:
        return found
    with unitig_file.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            sequence, separator, rest = line.partition(" | ")
            if separator and sequence in wanted:
                found[sequence] = {token.rsplit(":", 1)[0] for token in rest.split()}
                if len(found) == len(wanted):
                    break
    return found


def lineage_rows(
    tree: Tree,
    selected: dict[str, AnnotatedHit],
    members: dict[str, set[str]],
    epi: dict[str, tuple[str, str]],
    permutations: int = PERMUTATIONS,
    seed: int = 1,
) -> list[LineageRow]:
    """The emergence phase's parsimony test, applied to a hit's carriers."""
    tip_index, order = tree.tips(), tree.postorder
    tip_nodes = list(tip_index.values())
    rng = random.Random(seed)
    rows = []
    for key, hit in selected.items():
        genomes = members.get(hit.unitig)
        if not genomes:
            continue
        carriers = {tip_index[g] for g in genomes if g in tip_index}
        if len(carriers) < MIN_CARRIERS or len(carriers) > len(tip_nodes) - MIN_CARRIERS:
            continue
        state, gains, _losses = fitch(tree, carriers, order)
        null = [fitch(tree, set(rng.sample(tip_nodes, len(carriers))), order)[1] for _ in range(permutations)]
        expected = float(np.mean(null)) if null else float("nan")
        ratio = gains / expected if expected else float("nan")
        p_clonal = (1 + sum(g <= gains for g in null)) / (1 + len(null))
        clades = sorted(origin_clades(tree, state), key=len, reverse=True)
        countries = Counter(epi.get(tree.name[t], ("", ""))[0] for t in clades[0]) if clades else Counter()
        verdict = ("clonal spread" if p_clonal < CLONAL_P and ratio < CLONAL_RATIO
                   else "repeated emergence" if ratio > 0.8 else "mixed")
        rows.append(LineageRow(
            key.split("|", 1)[1], hit.phenotype, hit.af, hit.lrt_pvalue, hit.beta,
            len(carriers), gains, round(expected, 2), round(ratio, 3), round(p_clonal, 4),
            len(clades[0]) if clades else 0,
            ";".join(f"{c}:{n}" for c, n in countries.most_common(3) if c), verdict))
    return sorted(rows, key=lambda r: float(r.lrt_pvalue))


def run_hit_analysis(
    project_root: Path,
    catalog: MutationCatalog,
    cpus: int = 1,
    conda_env: str | None = "genomepipe_tools",
    genomes: int = CDS_GENOMES,
    permutations: int = PERMUTATIONS,
    log=None,
) -> HitAnalysisSummary:
    out = project_root / "output" / "gwas"
    annotated = annotate_hits(project_root, catalog, cpus, conda_env, genomes, log)
    write_rows(annotated, out / "hits_annotated.tsv")
    known = sum(1 for hit in annotated if hit.known_site)
    if log:
        log(f"GWAS annotation: {len(annotated)} hit(s), {known} on a catalogued site")

    rows: list[LineageRow] = []
    treefile = project_root / "output" / "phylogeny" / "tree.treefile"
    selected = select_top_hits(annotated)
    if selected and treefile.is_file():
        if log:
            log(f"GWAS annotation: reading unitig carriers for {len(selected)} top hit(s)...")
        members = unitig_members(out / "unitigs.pyseer", {hit.unitig for hit in selected.values()})
        tree = midpoint_root(parse_newick(treefile.read_text(encoding="utf-8")))
        epi = read_epi(project_root / "output" / "epidemiology" / "epi_metadata.tsv")
        rows = lineage_rows(tree, selected, members, epi, permutations)
        write_rows(rows, out / "top_hits_lineage_test.tsv")
    clonal = sum(1 for row in rows if row.verdict == "clonal spread")
    return HitAnalysisSummary(out, len(annotated), known, len(rows), clonal)
