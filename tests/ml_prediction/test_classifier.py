import pandas as pd
import pytest

from modules.ml_prediction.classifier import train_and_evaluate


def _separable_matrix() -> pd.DataFrame:
    # Fully synthetic, deliberately linearly-separable-by-one-feature
    # data -- this test proves the scikit-learn wiring (CV strategy
    # selection, prediction, feature-importance extraction) is correct,
    # NOT a claim about any real biological signal. See classifier.py's
    # own docstring: no real labeled phenotype dataset exists yet.
    return pd.DataFrame(
        {
            "amr_gene_count": [10, 9, 11, 8, 0, 1, 0, 2],
            "virulence_gene_count": [1, 2, 0, 1, 9, 8, 10, 9],
        },
        index=[f"g{i}" for i in range(8)],
    )


def _labels_for(matrix: pd.DataFrame) -> dict[str, str]:
    return {
        genome_id: ("resistant" if row.amr_gene_count >= 5 else "susceptible")
        for genome_id, row in matrix.iterrows()
    }


def test_train_and_evaluate_random_forest_recovers_separable_signal():
    matrix = _separable_matrix()
    labels = _labels_for(matrix)

    result = train_and_evaluate(matrix, labels, model_type="random_forest")

    assert result.balanced_accuracy == pytest.approx(1.0)
    assert len(result.genome_ids) == 8
    # Both features were constructed to be perfectly separable by the same
    # label, so either can rank first -- what matters is both show up with
    # real, non-trivial importance rather than one being silently dropped.
    assert {name for name, _ in result.feature_importances} == {"amr_gene_count", "virulence_gene_count"}
    assert all(value > 0 for _, value in result.feature_importances)


def test_train_and_evaluate_logistic_regression_runs_and_reports_importances():
    matrix = _separable_matrix()
    labels = _labels_for(matrix)

    result = train_and_evaluate(matrix, labels, model_type="logistic_regression")

    assert result.balanced_accuracy > 0.5
    assert {name for name, _ in result.feature_importances} == {"amr_gene_count", "virulence_gene_count"}


def test_leave_one_out_used_for_small_sample_size():
    matrix = _separable_matrix().iloc[[0, 1, 4, 5]]  # 2 resistant + 2 susceptible, n=4 < 10
    labels = _labels_for(matrix)

    result = train_and_evaluate(matrix, labels)

    assert result.cv_strategy == "leave-one-out"


def test_unknown_model_type_raises():
    matrix = _separable_matrix()
    labels = _labels_for(matrix)
    with pytest.raises(ValueError, match="Unknown model_type"):
        train_and_evaluate(matrix, labels, model_type="not_a_real_model")


def test_single_class_labels_raise_clear_error():
    matrix = _separable_matrix()
    labels = {genome_id: "only_one_label" for genome_id in matrix.index}
    with pytest.raises(ValueError, match="at least 2 distinct real labels"):
        train_and_evaluate(matrix, labels)


def test_too_few_labeled_genomes_raise_clear_error():
    matrix = _separable_matrix()
    labels = {"g0": "resistant"}
    with pytest.raises(ValueError, match="need at least 2"):
        train_and_evaluate(matrix, labels)


def test_stratified_k_fold_used_once_enough_real_samples_exist():
    matrix = pd.DataFrame(
        {
            "amr_gene_count": [10, 9, 11, 8, 12, 9, 0, 1, 0, 2, 1, 0],
            "virulence_gene_count": [1, 2, 0, 1, 0, 1, 9, 8, 10, 9, 10, 8],
        },
        index=[f"g{i}" for i in range(12)],
    )
    labels = _labels_for(matrix)

    result = train_and_evaluate(matrix, labels)

    assert result.cv_strategy == "stratified-5-fold"


def test_labels_for_genomes_not_in_feature_matrix_are_ignored():
    matrix = _separable_matrix()
    labels = _labels_for(matrix)
    labels["not_a_real_genome"] = "resistant"

    result = train_and_evaluate(matrix, labels)

    assert "not_a_real_genome" not in result.genome_ids
    assert len(result.genome_ids) == 8
