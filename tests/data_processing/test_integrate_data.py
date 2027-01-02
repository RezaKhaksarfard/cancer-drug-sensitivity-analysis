import pandas as pd
import pytest

from cancer_drug_sensitivity_analysis.data_processing import integrate_data


def test_integrate_features_prefixes_sorts_and_keeps_common_models():
    mutation = pd.DataFrame(
        {"ModelID": [" M2 ", "M1"], "TP53": [1, 0]}
    )
    expression = pd.DataFrame(
        {"ModelID": ["M1", "M3", "M2"], "TP53": [2.0, 3.0, 4.0]}
    )

    result = integrate_data.integrate_features(mutation, expression)

    assert result.to_dict(orient="records") == [
        {"ModelID": "M1", "MUT_TP53": 0, "EXP_TP53": 2.0},
        {"ModelID": "M2", "MUT_TP53": 1, "EXP_TP53": 4.0},
    ]


def test_integrate_features_rejects_invalid_and_disjoint_inputs():
    mutation = pd.DataFrame({"ModelID": ["M1", "M1"], "TP53": [1, 0]})
    expression = pd.DataFrame({"ModelID": ["M1"], "EGFR": [2.0]})

    with pytest.raises(ValueError, match="Duplicate ModelID"):
        integrate_data.integrate_features(mutation, expression)

    mutation = pd.DataFrame({"ModelID": ["M1"], "TP53": [1]})
    expression = pd.DataFrame({"ModelID": ["M2"], "EGFR": [2.0]})
    with pytest.raises(ValueError, match="No common ModelIDs"):
        integrate_data.integrate_features(mutation, expression)
