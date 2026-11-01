"""Missense effects in loss-of-function resistance genes, scored by a protein
language model (ESM-2) -- for ANY organism with a mutation catalog.

The catalog (modules/amr/point_mutations.py) calls a loss-of-function gene
(effect "loss_of_function", e.g. H. pylori rdxA/frxA -> metronidazole)
resistant only on a premature stop or frameshift; missense changes are not
called. Here every genome's copy of each such gene is translated, its
substitutions against the catalog's reference protein are listed, and each
substitution is scored by ESM-2 (wild-type marginal log-likelihood ratio,
LLR = log p(mut) - log p(wt); strongly negative = likely damaging).

predicted_lof per genome x gene:
    truncation  catalog call: premature stop / frameshift
    missense    intact reading frame, but some substitution's LLR is below
                `llr_threshold` (default -7, a common ESM cut-off for
                damaging variants; a heuristic, not calibrated per gene)
    no          otherwise

Outputs (output/protein_lm/):
    genome_gene_scores.tsv   genome x gene: status, substitutions, LLRs, call
    variant_scores.tsv       unique substitution per gene: genomes, LLR
    gene_summary.tsv         per gene: genomes, truncations, missense LoF

Caveats: ESM scores fitness-like constraint, not drug activation directly;
without phenotypes the threshold is unvalidated -- compare against any
published MIC data before using the calls as resistance.
"""

from __future__ import annotations

import json
import subprocess
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices

from modules.amr.point_mutations import (
    HSP,
    MutationCatalog,
    _call_loss_of_function,
    run_blast,
    translate,
)
from modules.epidemiology.resistance_trends import write_rows
from modules.utils.conda_exec import resolve_conda_executable

LLR_THRESHOLD = -7.0
DEFAULT_MODEL = "esm2_t33_650M_UR50D"
ESM_SCRIPT = Path(__file__).resolve().parent / "esm_score.py"


def lof_entries(catalog: MutationCatalog) -> dict[str, object]:
    return {e.gene: e for e in catalog.entries if e.effect == "loss_of_function"}


@dataclass(frozen=True)
class GeneCopy:
    genome_id: str
    gene: str
    status: str          # intact / truncation / missing
    detail: str          # catalog's observed text (e.g. Q50*, frameshift@120, partial(80%))
    protein: str


def gene_copies(genome_id: str, catalog: MutationCatalog, hsps: tuple[HSP, ...]) -> list[GeneCopy]:
    out = []
    for gene, entry in lof_entries(catalog).items():
        reference = catalog.references[gene]
        gene_hsps = [h for h in hsps if h.gene == gene]
        status, detail, _, _ = _call_loss_of_function(entry, gene_hsps, reference)
        if status == "missing":
            out.append(GeneCopy(genome_id, gene, "missing", detail, ""))
        elif status == "resistant":
            out.append(GeneCopy(genome_id, gene, "truncation", detail, ""))
        else:
            best = max(gene_hsps, key=lambda h: (h.coverage, h.pident))
            # A hit starting past the first base would be translated out of
            # frame; skip to the next whole reference codon.
            subject = best.sseq.replace("-", "")[(-(best.qstart - 1)) % 3:]
            out.append(GeneCopy(genome_id, gene, "intact", detail, translate(subject).rstrip("*")))
    return out


def _aligner() -> Align.PairwiseAligner:
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5
    return aligner


def substitutions(reference: str, protein: str) -> tuple[list[tuple[int, str, str]], bool]:
    """[(1-based reference position, wt, mut)], and whether indels exist."""
    if len(reference) == len(protein):
        return [(i + 1, r, p) for i, (r, p) in enumerate(zip(reference, protein)) if r != p], False
    alignment = _aligner().align(reference, protein)[0]
    ref_row, prot_row = alignment[0], alignment[1]
    changes, position, indel = [], 0, False
    for r, p in zip(ref_row, prot_row):
        if r != "-":
            position += 1
        if r == "-" or p == "-":
            indel = indel or 0 < position < len(reference)  # terminal overhangs are coverage, not indels
            continue
        if r != p:
            changes.append((position, r, p))
    return changes, indel


def esm_command(source: Path, target: Path, model: str, conda_env: str | None) -> list[str]:
    command = ["python", str(ESM_SCRIPT), str(source), str(target), model]
    if conda_env:
        command = [resolve_conda_executable(), "run", "-n", conda_env, "--no-capture-output", *command]
    return command


def score_references(references: dict[str, str], model: str, conda_env: str | None) -> dict[str, dict]:
    with tempfile.TemporaryDirectory() as tmp:
        source, target = Path(tmp) / "in.json", Path(tmp) / "out.json"
        source.write_text(json.dumps(references), encoding="utf-8")
        completed = subprocess.run(esm_command(source, target, model, conda_env), capture_output=True, text=True)
        if completed.returncode != 0:
            raise RuntimeError(f"ESM scoring failed: {completed.stderr.strip()[-1500:]}")
        return json.loads(target.read_text(encoding="utf-8"))


def llr(scores: dict, position: int, wt: str, mut: str) -> float | None:
    alphabet = scores["alphabet"]
    if wt not in alphabet or mut not in alphabet or position > len(scores["logp"]):
        return None
    row = scores["logp"][position - 1]
    return row[alphabet.index(mut)] - row[alphabet.index(wt)]


@dataclass(frozen=True)
class GenomeGeneRow:
    genome_id: str
    gene: str
    status: str
    detail: str
    n_substitutions: int
    has_indel: bool
    substitutions: str
    llr_sum: str
    llr_min: str
    worst: str
    predicted_lof: str


@dataclass(frozen=True)
class VariantRow:
    gene: str
    variant: str
    genomes: int
    llr: str


@dataclass(frozen=True)
class GeneSummaryRow:
    gene: str
    genomes: int
    missing: int
    truncation: int
    missense_lof: int
    no_lof: int


def _fmt(value: float | None) -> str:
    return "" if value is None else f"{value:.3f}"


def score_tables(
    copies: list[GeneCopy], reference_proteins: dict[str, str], esm: dict[str, dict],
    llr_threshold: float = LLR_THRESHOLD,
) -> tuple[list[GenomeGeneRow], list[VariantRow], list[GeneSummaryRow]]:
    rows, variant_genomes, variant_llr = [], defaultdict(set), {}
    for copy in copies:
        if copy.status != "intact":
            call = "truncation" if copy.status == "truncation" else ""
            rows.append(GenomeGeneRow(copy.genome_id, copy.gene, copy.status, copy.detail, 0, False, "", "", "", "", call))
            continue
        changes, indel = substitutions(reference_proteins[copy.gene], copy.protein)
        scored = []
        for position, wt, mut in changes:
            name = f"{wt}{position}{mut}"
            value = llr(esm[copy.gene], position, wt, mut)
            variant_genomes[(copy.gene, name)].add(copy.genome_id)
            variant_llr[(copy.gene, name)] = value
            if value is not None:
                scored.append((value, name))
        worst = min(scored) if scored else None
        call = "missense" if worst is not None and worst[0] < llr_threshold else "no"
        rows.append(GenomeGeneRow(
            copy.genome_id, copy.gene, "intact", copy.detail, len(changes), indel,
            ";".join(f"{wt}{p}{m}" for p, wt, m in changes),
            _fmt(sum(v for v, _ in scored)) if scored else "", _fmt(worst[0]) if worst else "",
            worst[1] if worst else "", call,
        ))
    variants = sorted(
        (VariantRow(gene, name, len(genomes), _fmt(variant_llr[(gene, name)]))
         for (gene, name), genomes in variant_genomes.items()),
        key=lambda v: (v.gene, float(v.llr) if v.llr else 0.0),
    )
    summary = []
    for gene in sorted({r.gene for r in rows}):
        calls = Counter((r.status, r.predicted_lof) for r in rows if r.gene == gene)
        summary.append(GeneSummaryRow(
            gene, sum(calls.values()), calls[("missing", "")], calls[("truncation", "truncation")],
            calls[("intact", "missense")], calls[("intact", "no")],
        ))
    return rows, variants, summary


@dataclass(frozen=True)
class ProteinLMSummary:
    genomes: int
    genes: tuple[str, ...]
    missense_lof: int
    output_dir: Path


def run_protein_lm(
    project_root: Path,
    catalog: MutationCatalog,
    genome_ids: tuple[str, ...],
    blast_conda_env: str | None,
    esm_conda_env: str | None = "esm_env",
    model: str = DEFAULT_MODEL,
    llr_threshold: float = LLR_THRESHOLD,
    workers: int = 8,
) -> ProteinLMSummary:
    output_root = project_root / "output"
    genes = lof_entries(catalog)
    if not genes:
        raise ValueError(f"mutation catalog for {catalog.organism} has no loss_of_function genes")
    fasta_dir = output_root / "standardized"

    def one(genome_id: str) -> list[GeneCopy]:
        fasta = fasta_dir / f"{genome_id}.fna"
        if not fasta.is_file():
            return []
        hsps, error = run_blast(catalog, fasta, blast_conda_env)
        return [] if error else gene_copies(genome_id, catalog, hsps)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        copies = [c for result in pool.map(one, genome_ids) for c in result]

    reference_proteins = {g: translate(catalog.references[g]).rstrip("*") for g in genes}
    esm = score_references(reference_proteins, model, esm_conda_env)
    rows, variants, summary = score_tables(copies, reference_proteins, esm, llr_threshold)
    out = output_root / "protein_lm"
    write_rows(rows, out / "genome_gene_scores.tsv")
    write_rows(variants, out / "variant_scores.tsv")
    write_rows(summary, out / "gene_summary.tsv")
    return ProteinLMSummary(len({c.genome_id for c in copies}), tuple(sorted(genes)),
                            sum(r.predicted_lof == "missense" for r in rows), out)
