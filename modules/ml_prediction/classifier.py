"""Generic, organism-agnostic genotype -> phenotype classifier wrapper
around scikit-learn, built on top of feature_matrix.build_feature_matrix.

Real labels (drug susceptibility, virulence potential, outbreak risk --
whatever real phenotype a caller has real lab/surveillance records for)
are ALWAYS caller-supplied here, same "never fetched or invented"
contract as modules.epidemiology.metadata's epi_metadata, for the same
reason: no real phenotype-label dataset exists anywhere in this
codebase today (see README's limitations section). This module is
architecturally complete and unit-tested against synthetic labels; it
has NOT been verified against a real labeled dataset, because none
exists -- a materially lower claim than "verified against real data,"
kept distinct on purpose (see the real-data-testing standard).
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import LeaveOneOut, StratifiedKFold, cross_val_predict

MODEL_BUILDERS = {
    "random_forest": lambda random_state: RandomForestClassifier(n_estimators=200, random_state=random_state),
    "logistic_regression": lambda random_state: LogisticRegression(max_iter=1000, random_state=random_state),
}


@dataclass(frozen=True)
class PredictionResult:
    genome_ids: tuple[str, ...]
    true_labels: tuple[str, ...]
    predicted_labels: tuple[str, ...]
    balanced_accuracy: float
    feature_importances: tuple[tuple[str, float], ...]  # sorted, most important first
    model_type: str
    cv_strategy: str


def _cv_strategy(label_counts: dict[str, int], n_samples: int):
    if len(label_counts) < 2:
        raise ValueError("Need at least 2 distinct real labels to train/evaluate a classifier.")
    min_class_count = min(label_counts.values())
    if min_class_count < 2 or n_samples < 10:
        return LeaveOneOut(), "leave-one-out"
    n_splits = min(5, min_class_count)
    return StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=0), f"stratified-{n_splits}-fold"


def train_and_evaluate(
    feature_matrix: pd.DataFrame,
    labels: dict[str, str],
    model_type: str = "random_forest",
    random_state: int = 0,
) -> PredictionResult:
    """Cross-validated evaluation only -- no held-out "final" model is
    returned, since with the small real genome counts typical of a
    single Genomepipe project (a handful to a few hundred genomes) a
    single train/test split would be too noisy to mean much; every real
    genome instead gets a genuine held-out prediction via CV.

    Cross-validation strategy is chosen from how much real labeled data
    and class balance is actually present (leave-one-out below 10
    samples or with a rare class, stratified k-fold otherwise) -- never
    a fixed k regardless of what the real data can support.
    """
    if model_type not in MODEL_BUILDERS:
        raise ValueError(f"Unknown model_type '{model_type}'. Choose one of: {sorted(MODEL_BUILDERS)}")

    common_ids = [genome_id for genome_id in feature_matrix.index if genome_id in labels]
    if len(common_ids) < 2:
        raise ValueError(
            f"Only {len(common_ids)} genome(s) have both real features and a real label -- "
            "need at least 2 to train/evaluate anything."
        )

    X = feature_matrix.loc[common_ids]
    y = [labels[genome_id] for genome_id in common_ids]
    label_counts: dict[str, int] = {}
    for label in y:
        label_counts[label] = label_counts.get(label, 0) + 1

    cv, cv_name = _cv_strategy(label_counts, len(common_ids))
    model = MODEL_BUILDERS[model_type](random_state)
    predictions = cross_val_predict(model, X, y, cv=cv)
    accuracy = balanced_accuracy_score(y, predictions)

    model.fit(X, y)  # refit on everything only to report real feature importances, not for prediction
    importances = _feature_importances(model, X.columns)

    return PredictionResult(
        genome_ids=tuple(common_ids),
        true_labels=tuple(y),
        predicted_labels=tuple(predictions),
        balanced_accuracy=accuracy,
        feature_importances=importances,
        model_type=model_type,
        cv_strategy=cv_name,
    )


def _feature_importances(model, columns) -> tuple[tuple[str, float], ...]:
    if hasattr(model, "feature_importances_"):
        values = model.feature_importances_
    elif hasattr(model, "coef_"):
        # Binary logistic regression has one coefficient row; multi-class
        # has one row per class -- mean absolute coefficient across rows
        # is a real, standard way to collapse either case to one score.
        coef = model.coef_
        values = abs(coef[0]) if coef.shape[0] == 1 else abs(coef).mean(axis=0)
    else:
        return ()
    ranked = sorted(zip(columns, values), key=lambda pair: pair[1], reverse=True)
    return tuple((name, float(value)) for name, value in ranked)
