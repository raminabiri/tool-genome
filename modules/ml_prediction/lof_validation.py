"""Does the protein language model's loss-of-function call predict the
measured phenotype? -- for ANY organism with measured susceptibility data.

An ESM-2 log-likelihood ratio is a statement about how unusual a substitution
looks to a model trained on sequences. That is not a measurement of anything,
and a paper that reports the scores alone is asking the reader to take the
model's word for it. Where a project has measured susceptibility for some of
its genomes, the question can be settled instead of asserted: hold the calls
against the phenotype and report what they get right and what they get wrong.

Several predictors are scored, not one, because they fail differently and the
difference is the finding. A truncation is a frameshift or a premature stop --
visible in the sequence, nothing to do with the model. A missense call is the
model's own judgement. Reporting them separately shows how much of the
performance the model actually contributes, which is the number a reviewer
will want and the one an author is tempted not to compute.

Nothing here tunes a cut-off against the phenotype. The calls are taken as the
scoring phase produced them; otherwise the validation is scoring itself.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from modules.utils.association import fisher_exact_greater_p

VALIDATION_FILE = "lof_validation.tsv"
LOF_CALLS = frozenset({"truncation", "missense"})

# Each predictor: how it reads a genome's per-gene records, and a label.
# Ordered from the model-independent to the model-dependent.
PREDICTORS = (
    ("rdxA truncated", "sequence only",
     lambda d: d.get("rdxA", {}).get("predicted_lof") == "truncation"),
    ("either gene truncated", "sequence only",
     lambda d: any(d.get(g, {}).get("predicted_lof") == "truncation" for g in ("rdxA", "frxA"))),
    ("rdxA loss of function", "model and sequence",
     lambda d: d.get("rdxA", {}).get("predicted_lof") in LOF_CALLS),
    ("frxA loss of function", "model and sequence",
     lambda d: d.get("frxA", {}).get("predicted_lof") in LOF_CALLS),
    ("either gene lost", "model and sequence",
     lambda d: any(d.get(g, {}).get("predicted_lof") in LOF_CALLS for g in ("rdxA", "frxA"))),
    ("both genes lost", "model and sequence",
     lambda d: all(d.get(g, {}).get("predicted_lof") in LOF_CALLS for g in ("rdxA", "frxA"))),
)


@dataclass(frozen=True)
class ValidationRow:
    predictor: str
    evidence: str
    drug_class: str
    genomes: int
    measured_resistant: int
    true_positive: int
    false_positive: int
    false_negative: int
    true_negative: int
    sensitivity: float
    specificity: float
    ppv: float
    npv: float
    odds_ratio: float
    p_value: float
    reading: str


def _rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def measured_phenotype(project_root: Path, drug_class: str) -> dict[str, str]:
    """{genome_id: resistant|susceptible} for one class, from the measured set."""
    out: dict[str, str] = {}
    for row in _rows(project_root / "input" / "measured_phenotypes.tsv"):
        if drug_class.upper() not in (row.get("drug_class") or "").upper():
            continue
        phenotype = (row.get("phenotype") or "").strip().lower()
        if phenotype in ("resistant", "susceptible"):
            out[row["genome_id"]] = phenotype
    return out


def scores_by_genome(project_root: Path) -> dict[str, dict[str, dict[str, str]]]:
    """{genome_id: {gene: record}} from the scoring phase."""
    out: dict[str, dict[str, dict[str, str]]] = {}
    for row in _rows(project_root / "output" / "protein_lm" / "genome_gene_scores.tsv"):
        out.setdefault(row["genome_id"], {})[row.get("gene", "")] = row
    return out


def score_predictor(name: str, evidence: str, predicate, drug_class: str,
                    phenotype: dict[str, str],
                    scores: dict[str, dict[str, dict[str, str]]]) -> ValidationRow | None:
    tp = fp = fn = tn = 0
    for genome, observed in phenotype.items():
        record = scores.get(genome)
        if record is None:
            continue
        predicted = bool(predicate(record))
        resistant = observed == "resistant"
        if predicted and resistant:
            tp += 1
        elif predicted:
            fp += 1
        elif resistant:
            fn += 1
        else:
            tn += 1

    total = tp + fp + fn + tn
    if not total:
        return None

    sensitivity = tp / (tp + fn) if tp + fn else 0.0
    specificity = tn / (tn + fp) if tn + fp else 0.0
    ppv = tp / (tp + fp) if tp + fp else 0.0
    npv = tn / (tn + fn) if tn + fn else 0.0
    odds = (tp * tn) / (fp * fn) if fp and fn else float("inf")
    p_value = fisher_exact_greater_p(tp, fp, fn, tn)

    # A positive call and a negative call can be worth very different amounts,
    # so the reading says both rather than picking the flattering one: a
    # predictor can be near-perfect when it fires and still miss most of the
    # resistant genomes, and reporting only the first half misleads.
    parts = []
    if ppv >= 0.9 and specificity >= 0.9:
        parts.append("a positive call is strong evidence of resistance")
    elif specificity < 0.5:
        parts.append("calls most susceptible genomes positive as well, so a positive call "
                     "carries little information on its own")
    elif ppv < 0.5:
        parts.append("most positive calls are on susceptible genomes")
    if sensitivity < 0.5:
        parts.append("misses most resistant genomes, so a negative call is not reassurance")
    reading = "; ".join(parts) if parts else "partially informative"

    return ValidationRow(
        name, evidence, drug_class.upper(), total,
        sum(1 for v in phenotype.values() if v == "resistant"),
        tp, fp, fn, tn,
        round(sensitivity, 4), round(specificity, 4), round(ppv, 4), round(npv, 4),
        round(odds, 3) if odds != float("inf") else float("inf"), p_value, reading)


@dataclass(frozen=True)
class ValidationSummary:
    output: Path
    drug_class: str
    genomes: int
    rows: tuple[ValidationRow, ...]


def run_lof_validation(project_root: Path,
                       drug_class: str = "NITROIMIDAZOLE") -> ValidationSummary | None:
    """Scores every predictor against the measured phenotype and writes the
    table. Returns None when the project has no measured data for the class."""
    phenotype = measured_phenotype(project_root, drug_class)
    scores = scores_by_genome(project_root)
    if not phenotype or not scores:
        return None

    rows = []
    for name, evidence, predicate in PREDICTORS:
        row = score_predictor(name, evidence, predicate, drug_class, phenotype, scores)
        if row is not None:
            rows.append(row)
    if not rows:
        return None

    output = project_root / "output" / "protein_lm" / VALIDATION_FILE
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0].__dataclass_fields__)
    lines = ["\t".join(fields)]
    for row in rows:
        lines.append("\t".join(str(getattr(row, f)) for f in fields))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return ValidationSummary(output, drug_class.upper(), rows[0].genomes, tuple(rows))
