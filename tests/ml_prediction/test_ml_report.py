from pathlib import Path

from modules.ml_prediction.classifier import PredictionResult
from modules.ml_prediction.ml_report import write_feature_importances, write_predictions, write_summary


def _result() -> PredictionResult:
    return PredictionResult(
        genome_ids=("g1", "g2", "g3"),
        true_labels=("resistant", "susceptible", "resistant"),
        predicted_labels=("resistant", "susceptible", "susceptible"),
        balanced_accuracy=0.75,
        feature_importances=(("amr_gene_count", 0.8), ("virulence_gene_count", 0.2)),
        model_type="random_forest",
        cv_strategy="leave-one-out",
    )


def test_write_predictions_marks_correct_column(tmp_path: Path):
    output = tmp_path / "ml_prediction" / "predictions.tsv"
    write_predictions(_result(), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "genome_id\ttrue_label\tpredicted_label\tcorrect"
    assert lines[1] == "g1\tresistant\tresistant\t1"
    assert lines[3] == "g3\tresistant\tsusceptible\t0"


def test_write_feature_importances_sorted_order_preserved(tmp_path: Path):
    output = tmp_path / "feature_importances.tsv"
    write_feature_importances(_result(), output)

    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[1] == "amr_gene_count\t0.800000"
    assert lines[2] == "virulence_gene_count\t0.200000"


def test_write_summary_includes_key_numbers(tmp_path: Path):
    output = tmp_path / "summary.txt"
    write_summary(_result(), output)

    text = output.read_text(encoding="utf-8")
    assert "random_forest" in text
    assert "leave-one-out" in text
    assert "0.750" in text
    assert "amr_gene_count" in text
    assert "Target:" not in text  # no target given -> no Target line at all


def test_write_summary_includes_target_when_given(tmp_path: Path):
    output = tmp_path / "summary.txt"
    write_summary(_result(), output, target="AMR resistance")

    text = output.read_text(encoding="utf-8")
    assert text.startswith("Target: AMR resistance\n")
