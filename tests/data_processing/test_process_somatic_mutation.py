import pandas as pd
import pytest

from cancer_drug_sensitivity_analysis.data_processing import process_somatic_mutation as mutation


def test_load_mutation_data_cleans_and_keeps_required_columns(tmp_path, monkeypatch):
    source = tmp_path / "mutations.csv"
    pd.DataFrame(
        {
            "Unnamed: 0": [0, 1, 2],
            " SequencingID ": [" S1 ", "S2", "S3"],
            " ModelID ": [" M1 ", "M2", "M3"],
            " HugoSymbol ": [" TP53 ", "KRAS", None],
            " IsDefaultEntryForModel ": ["Yes", "No", "Yes"],
            "extra": [1, 2, 3],
        }
    ).to_csv(source, index=False)
    monkeypatch.setattr(mutation, "INPUT_FILE", source)

    result = mutation.load_mutation_data()

    assert result.columns.tolist() == [
        "SequencingID", "ModelID", "HugoSymbol", "IsDefaultEntryForModel"
    ]
    assert result[["SequencingID", "ModelID", "HugoSymbol"]].values.tolist() == [
        ["S1", "M1", "TP53"], ["S2", "M2", "KRAS"]
    ]


def test_load_mutation_data_raises_for_missing_file(tmp_path, monkeypatch):
    missing = tmp_path / "missing.csv"
    monkeypatch.setattr(mutation, "INPUT_FILE", missing)

    with pytest.raises(FileNotFoundError):
        mutation.load_mutation_data()


def test_select_default_records_filters_and_rejects_multiple_sequencing_ids():
    records = pd.DataFrame(
        {
            "SequencingID": ["S1", "S2", "S3"],
            "ModelID": ["M1", "M1", "M2"],
            "HugoSymbol": ["TP53", "KRAS", "EGFR"],
            "IsDefaultEntryForModel": [" yes ", "YES", "No"],
        }
    )

    with pytest.raises(ValueError, match="multiple default SequencingIDs"):
        mutation.select_default_records(records)

    records.loc[1, "IsDefaultEntryForModel"] = "No"
    result = mutation.select_default_records(records)
    assert result[["SequencingID", "ModelID"]].values.tolist() == [["S1", "M1"]]


def test_select_default_records_raises_when_no_defaults():
    records = pd.DataFrame(
        {
            "SequencingID": ["S1"],
            "ModelID": ["M1"],
            "HugoSymbol": ["TP53"],
            "IsDefaultEntryForModel": ["No"],
        }
    )

    with pytest.raises(ValueError, match="No default sequencing records"):
        mutation.select_default_records(records)


def test_create_mutation_matrix_is_binary_sorted_and_keeps_model_id():
    records = pd.DataFrame(
        {
            "ModelID": ["M2", "M1", "M1"],
            "HugoSymbol": ["TP53", "KRAS", "KRAS"],
        }
    )

    result = mutation.create_mutation_matrix(records)

    assert result.to_dict(orient="records") == [
        {"ModelID": "M1", "KRAS": 1, "TP53": 0},
        {"ModelID": "M2", "KRAS": 0, "TP53": 1},
    ]


def test_filter_mutation_frequency_keeps_threshold_boundary_and_model_id():
    matrix = pd.DataFrame(
        {"ModelID": ["M1", "M2", "M3", "M4"], "common": [1, 0, 1, 0],
         "boundary": [1, 0, 0, 0], "rare": [0, 0, 0, 0]}
    )

    result = mutation.filter_mutation_frequency(matrix, threshold=0.25)

    assert result.columns.tolist() == ["ModelID", "common", "boundary"]
    assert result["ModelID"].tolist() == ["M1", "M2", "M3", "M4"]
