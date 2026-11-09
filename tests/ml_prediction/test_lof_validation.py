"""The loss-of-function calls are scored against measured phenotype, and the
model's contribution is kept separate from the sequence's."""

from __future__ import annotations

from pathlib import Path

import pytest

from modules.ml_prediction.lof_validation import (
    LOF_CALLS,
    PREDICTORS,
    VALIDATION_FILE,
    measured_phenotype,
    run_lof_validation,
    score_predictor,
    scores_by_genome,
)


def _project(tmp_path: Path, phenotypes: list[tuple[str, str]],
             calls: list[tuple[str, str, str]]) -> Path:
    (tmp_path / "input").mkdir(parents=True, exist_ok=True)
    (tmp_path / "input" / "measured_phenotypes.tsv").write_text(
        "genome_id\tdrug_class\tphenotype\tmic_mg_per_l\n"
        + "".join(f"{g}\tNITROIMIDAZOLE\t{p}\t\n" for g, p in phenotypes), encoding="utf-8")
    out = tmp_path / "output" / "protein_lm"
    out.mkdir(parents=True, exist_ok=True)
    (out / "genome_gene_scores.tsv").write_text(
        "genome_id\tgene\tstatus\tpredicted_lof\n"
        + "".join(f"{g}\t{gene}\tintact\t{call}\n" for g, gene, call in calls), encoding="utf-8")
    return tmp_path


def test_the_call_column_is_not_yes_or_no():
    """It took a wrong first attempt to notice: the column holds
    'truncation'/'missense'/'no', so testing for 'yes' scored every genome
    negative and produced a clean, wrong, entirely plausible zero."""
    assert "yes" not in LOF_CALLS
    assert LOF_CALLS == {"truncation", "missense"}


def test_only_resistant_and_susceptible_rows_are_used(tmp_path: Path):
    root = _project(tmp_path,
                    [("g1", "resistant"), ("g2", "susceptible"),
                     ("g3", "intermediate"), ("g4", "")], [])
    assert measured_phenotype(root, "NITROIMIDAZOLE") == {"g1": "resistant", "g2": "susceptible"}


def test_a_different_drug_class_is_not_counted(tmp_path: Path):
    root = _project(tmp_path, [("g1", "resistant")], [])
    assert measured_phenotype(root, "MACROLIDE") == {}


def test_a_perfect_predictor_scores_perfectly(tmp_path: Path):
    root = _project(
        tmp_path,
        [("g1", "resistant"), ("g2", "resistant"), ("g3", "susceptible"), ("g4", "susceptible")],
        [("g1", "rdxA", "truncation"), ("g2", "rdxA", "truncation"),
         ("g3", "rdxA", "no"), ("g4", "rdxA", "no")])
    row = score_predictor("rdxA truncated", "sequence only",
                          lambda d: d.get("rdxA", {}).get("predicted_lof") == "truncation",
                          "NITROIMIDAZOLE", measured_phenotype(root, "NITROIMIDAZOLE"),
                          scores_by_genome(root))
    assert (row.sensitivity, row.specificity, row.ppv) == (1.0, 1.0, 1.0)
    assert row.odds_ratio == float("inf")
    assert "strong evidence" in row.reading


def test_a_predictor_that_calls_everything_positive_is_named_as_such(tmp_path: Path):
    """The failure mode that matters: perfect sensitivity bought by calling
    every susceptible genome positive, with a significant p value attached."""
    root = _project(
        tmp_path,
        [("g1", "resistant"), ("g2", "susceptible"), ("g3", "susceptible"), ("g4", "susceptible")],
        [(g, "frxA", "missense") for g in ("g1", "g2", "g3", "g4")])
    row = score_predictor("frxA loss of function", "model and sequence",
                          lambda d: d.get("frxA", {}).get("predicted_lof") in LOF_CALLS,
                          "NITROIMIDAZOLE", measured_phenotype(root, "NITROIMIDAZOLE"),
                          scores_by_genome(root))
    assert row.sensitivity == 1.0
    assert row.specificity == 0.0
    assert "little information" in row.reading


def test_a_predictor_that_misses_most_resistant_genomes_is_named(tmp_path: Path):
    root = _project(
        tmp_path,
        [("g1", "resistant"), ("g2", "resistant"), ("g3", "resistant"), ("g4", "susceptible")],
        [("g1", "rdxA", "truncation"), ("g2", "rdxA", "no"), ("g3", "rdxA", "no"),
         ("g4", "rdxA", "no")])
    row = score_predictor("rdxA truncated", "sequence only",
                          lambda d: d.get("rdxA", {}).get("predicted_lof") == "truncation",
                          "NITROIMIDAZOLE", measured_phenotype(root, "NITROIMIDAZOLE"),
                          scores_by_genome(root))
    assert row.sensitivity < 0.5
    assert "negative call is not reassurance" in row.reading


def test_a_genome_without_scores_is_skipped_not_counted_negative(tmp_path: Path):
    """Treating a genome the scoring phase never saw as a negative call would
    inflate specificity with data that does not exist."""
    root = _project(tmp_path,
                    [("g1", "resistant"), ("g2", "susceptible"), ("absent", "susceptible")],
                    [("g1", "rdxA", "truncation"), ("g2", "rdxA", "no")])
    row = score_predictor("rdxA truncated", "sequence only",
                          lambda d: d.get("rdxA", {}).get("predicted_lof") == "truncation",
                          "NITROIMIDAZOLE", measured_phenotype(root, "NITROIMIDAZOLE"),
                          scores_by_genome(root))
    assert row.genomes == 2


def test_the_registry_keeps_sequence_only_predictors_separate():
    """The honest comparison the section exists to make: a truncation owes
    nothing to the model."""
    evidences = {evidence for _name, evidence, _p in PREDICTORS}
    assert "sequence only" in evidences
    assert "model and sequence" in evidences


def test_run_writes_a_row_per_predictor(tmp_path: Path):
    root = _project(
        tmp_path,
        [("g1", "resistant"), ("g2", "susceptible")],
        [("g1", "rdxA", "truncation"), ("g1", "frxA", "no"),
         ("g2", "rdxA", "no"), ("g2", "frxA", "no")])
    summary = run_lof_validation(root)
    assert summary is not None
    assert len(summary.rows) == len(PREDICTORS)
    lines = (root / "output" / "protein_lm" / VALIDATION_FILE).read_text(
        encoding="utf-8").splitlines()
    assert lines[0].startswith("predictor\tevidence\tdrug_class")
    assert len(lines) == len(PREDICTORS) + 1


def test_no_measured_data_means_no_validation(tmp_path: Path):
    root = _project(tmp_path, [], [("g1", "rdxA", "truncation")])
    assert run_lof_validation(root) is None
