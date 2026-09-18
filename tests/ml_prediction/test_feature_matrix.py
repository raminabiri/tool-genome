from pathlib import Path

from modules.integration.data_model import IntegratedGenomeRow, write_integrated_rows
from modules.ml_prediction.feature_matrix import (
    CATEGORICAL_FEATURE_FIELDS,
    NUMERIC_FEATURE_FIELDS,
    build_feature_matrix,
    load_integrated_rows,
)


def _row(**overrides) -> IntegratedGenomeRow:
    base = dict(genome_id="g1", amr_gene_count=0, mlst_st="", cas_types="", plasmid_replicons="")
    base.update(overrides)
    return IntegratedGenomeRow(**base)


def test_numeric_and_categorical_fields_are_discovered_generically():
    assert "amr_gene_count" in NUMERIC_FEATURE_FIELDS
    assert "genome_id" not in NUMERIC_FEATURE_FIELDS
    assert "genome_id" not in CATEGORICAL_FEATURE_FIELDS
    assert "mlst_scheme" in CATEGORICAL_FEATURE_FIELDS
    # No hardcoded bacterium/gene name anywhere in the discovered fields.
    for name in NUMERIC_FEATURE_FIELDS + CATEGORICAL_FEATURE_FIELDS:
        assert "pylori" not in name.lower() and "helicobacter" not in name.lower()


def test_build_feature_matrix_empty_rows_returns_empty_frame():
    assert build_feature_matrix(()).empty


def test_numeric_fields_pass_through_unchanged():
    rows = (_row(genome_id="g1", amr_gene_count=5), _row(genome_id="g2", amr_gene_count=0))
    matrix = build_feature_matrix(rows)
    assert list(matrix["amr_gene_count"]) == [5, 0]
    assert list(matrix.index) == ["g1", "g2"]


def test_single_value_categorical_one_hot_encoded():
    rows = (_row(genome_id="g1", mlst_st="ST-1"), _row(genome_id="g2", mlst_st="ST-2"))
    matrix = build_feature_matrix(rows)
    assert matrix.loc["g1", "mlst_st=ST-1"] == 1
    assert matrix.loc["g1", "mlst_st=ST-2"] == 0
    assert matrix.loc["g2", "mlst_st=ST-2"] == 1


def test_multi_value_categorical_splits_on_comma():
    rows = (
        _row(genome_id="g1", plasmid_replicons="IncFIB,IncFIC"),
        _row(genome_id="g2", plasmid_replicons="IncFIB"),
    )
    matrix = build_feature_matrix(rows)
    assert matrix.loc["g1", "plasmid_replicons=IncFIB"] == 1
    assert matrix.loc["g1", "plasmid_replicons=IncFIC"] == 1
    assert matrix.loc["g2", "plasmid_replicons=IncFIC"] == 0


def test_empty_string_categorical_produces_no_column():
    rows = (_row(genome_id="g1", cas_types=""),)
    matrix = build_feature_matrix(rows)
    assert not any(col.startswith("cas_types=") for col in matrix.columns)


def test_load_integrated_rows_missing_file_returns_empty(tmp_path: Path):
    assert load_integrated_rows(tmp_path / "nope.tsv") == ()


def test_load_integrated_rows_real_roundtrip(tmp_path: Path):
    original = (
        _row(genome_id="g1", amr_gene_count=3, mlst_st="ST-99", plasmid_replicons="IncFIB,IncFIC"),
        _row(genome_id="g2", amr_gene_count=0),
    )
    path = tmp_path / "integrated_genome_data.tsv"
    write_integrated_rows(original, path)

    loaded = load_integrated_rows(path)
    assert loaded == original
