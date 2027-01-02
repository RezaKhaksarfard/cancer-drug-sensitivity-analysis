import pandas as pd
import pytest

from cancer_drug_sensitivity_analysis.data_processing import process_expression as expression


def test_select_default_records_filters_and_rejects_duplicate_models():
    records = pd.DataFrame(
        {
            "ModelID": [" M1 ", "M1", "M2"],
            "SequencingID": ["S1", "S2", "S3"],
            "IsDefaultEntryForModel": [" yes ", "YES", "No"],
            "TP53 (7157)": [1.0, 2.0, 3.0],
        }
    )

    with pytest.raises(ValueError, match="Duplicate ModelIDs"):
        expression.select_default_records(records)

    records.loc[1, "IsDefaultEntryForModel"] = "No"
    result = expression.select_default_records(records)
    assert result[["ModelID", "SequencingID"]].values.tolist() == [["M1", "S1"]]


def test_create_expression_matrix_maps_sorts_and_rejects_negative_values():
    records = pd.DataFrame(
        {
            "ModelID": ["M2", "M1"],
            "TP53 (7157)": [2.0, 1.0],
            "KRAS (3845)": [4.0, 3.0],
        }
    )

    result = expression.create_expression_matrix(records)

    assert result.to_dict(orient="records") == [
        {"ModelID": "M1", "KRAS": 3.0, "TP53": 1.0},
        {"ModelID": "M2", "KRAS": 4.0, "TP53": 2.0},
    ]

    records.loc[0, "TP53 (7157)"] = -1
    with pytest.raises(ValueError, match="Negative expression values"):
        expression.create_expression_matrix(records)


def test_filter_low_variance_genes_keeps_only_genes_above_threshold(monkeypatch):
    matrix = pd.DataFrame(
        {"ModelID": ["M1", "M2", "M3"], "variable": [0.0, 1.0, 2.0],
         "constant": [1.0, 1.0, 1.0]}
    )
    monkeypatch.setattr(expression.config, "EXPRESSION_VARIANCE_THRESHOLD", 0.1)

    result = expression.filter_low_variance_genes(matrix)

    assert result.columns.tolist() == ["ModelID", "variable"]
