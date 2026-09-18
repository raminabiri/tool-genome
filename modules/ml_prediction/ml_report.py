"""Plain TSV report writers for modules.ml_prediction.classifier's
PredictionResult -- same convention as every other phase's report
writer in this codebase (plain tab-separated text, no pandas needed
just to write two small tables)."""

from __future__ import annotations

from pathlib import Path

from .classifier import PredictionResult


def write_predictions(result: PredictionResult, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["genome_id", "true_label", "predicted_label", "correct"]
    lines = ["\t".join(header)]
    for genome_id, true_label, predicted_label in zip(
        result.genome_ids, result.true_labels, result.predicted_labels
    ):
        correct = "1" if true_label == predicted_label else "0"
        lines.append("\t".join([genome_id, true_label, predicted_label, correct]))
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_feature_importances(result: PredictionResult, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    header = ["feature", "importance"]
    lines = ["\t".join(header)]
    for name, value in result.feature_importances:
        lines.append(f"{name}\t{value:.6f}")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_summary(result: PredictionResult, output: Path, target: str | None = None) -> None:
    """Short templated plain-text summary -- explicitly not a generated
    narrative, same honest pattern as
    modules.integration.interpretation_report."""
    output.parent.mkdir(parents=True, exist_ok=True)
    n = len(result.genome_ids)
    top_features = ", ".join(name for name, _ in result.feature_importances[:5])
    lines = []
    if target:
        lines.append(f"Target: {target}")
    lines += [
        f"Model: {result.model_type}",
        f"Cross-validation: {result.cv_strategy}",
        f"Genomes with a real label used: {n}",
        f"Balanced accuracy (cross-validated): {result.balanced_accuracy:.3f}",
        f"Top features: {top_features}" if top_features else "Top features: (none)",
    ]
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
