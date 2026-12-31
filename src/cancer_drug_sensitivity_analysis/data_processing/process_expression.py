
from pathlib import Path
import logging
import re
import pandas as pd

from cancer_drug_sensitivity_analysis import config


INPUT_FILE = config.EXPRESSION_INPUT_FILE
OUTPUT_FILE = config.EXPRESSION_OUTPUT_FILE

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s"
)

logger = logging.getLogger(__name__)


def load_expression_data() -> pd.DataFrame:
    """
    Load expression data
    """

    logger.info("Loading expression data.")

    expression = pd.read_csv(
        INPUT_FILE,
        low_memory=False
    )

    # Remove unnecessary columns
    expression = expression.loc[
        :,
        ~expression.columns.str.startswith("Unnamed:")
    ]

    expression.columns = expression.columns.str.strip()

    return expression


def select_default_records(expression: pd.DataFrame) -> pd.DataFrame:
    """
    Select default records
    """

    logger.info("Selecting default sequencing records.")

    expression = expression[
        expression["IsDefaultEntryForModel"]
        .astype("string")
        .str.strip()
        .str.lower()
        .eq("yes")
    ].copy()

    expression = expression.dropna(
        subset=["ModelID", "SequencingID"]
    )

    expression["ModelID"] = (
        expression["ModelID"].astype(str).str.strip()
    )

    if expression["ModelID"].duplicated().any():
        raise ValueError("Duplicate ModelIDs detected.")

    return expression


def create_expression_matrix(expression: pd.DataFrame) -> pd.DataFrame:
    """
    Create expression matrix
    """

    logger.info("Creating expression matrix.")

    metadata_columns = [
        "SequencingID",
        "ModelConditionID",
        "ModelID",
        "IsDefaultEntryForMC",
        "IsDefaultEntryForModel"
    ]

    gene_columns = [
        col for col in expression.columns
        if col not in metadata_columns
    ]

    # Extract HugoSymbol from gene column names

    gene_mapping = {}

    for col in gene_columns:

        match = re.fullmatch(
            r"(.+?)\s*\(\d+\)",
            col
        )

        if match:
            gene_mapping[col] = match.group(1).strip()

    if not gene_mapping:
        raise ValueError("No valid gene columns found.")

    # Keep ModelID and gene expression

    matrix = expression[
        ["ModelID"] + list(gene_mapping.keys())
    ].copy()

    matrix = matrix.rename(columns=gene_mapping)

    if matrix.columns.duplicated().any():
        raise ValueError("Duplicate HugoSymbols detected.")

    # Convert expression values to numeric

    matrix.iloc[:, 1:] = matrix.iloc[:, 1:].apply(
        pd.to_numeric,
        errors="coerce"
    )

    # Validate expression values

    if (matrix.iloc[:, 1:] < 0).any().any():
        raise ValueError("Negative expression values detected.")

    # Sort rows and genes

    matrix = matrix.sort_values("ModelID")

    matrix = matrix[
        ["ModelID"] +
        sorted(col for col in matrix.columns if col != "ModelID")
    ]

    logger.info(
        "Matrix created: %s cell lines, %s genes.",
        matrix.shape[0],
        matrix.shape[1] - 1
    )

    return matrix


def save_expression_matrix(matrix: pd.DataFrame) -> None:
    """
    Save expression matrix
    """

    matrix.to_parquet(
        OUTPUT_FILE,
        engine="pyarrow",
        compression="snappy",
        index=False
    )

    logger.info("Saved: %s", OUTPUT_FILE)


def filter_low_variance_genes(
    matrix: pd.DataFrame
) -> pd.DataFrame:
    """
    Remove genes with low expression variance across cell lines.
    """

    logger.info("Filtering low-variance genes.")

    gene_columns = matrix.columns.drop("ModelID")

    gene_variances = matrix[gene_columns].var(axis=0)

    selected_genes = gene_variances[
        gene_variances > config.EXPRESSION_VARIANCE_THRESHOLD
    ].index

    filtered_matrix = matrix[
        ["ModelID"] + selected_genes.tolist()
    ].copy()

    removed_genes = len(gene_columns) - len(selected_genes)

    logger.info(
        "Variance filtering completed: "
        "%s genes retained, %s genes removed. "
        "Threshold: %s.",
        len(selected_genes),
        removed_genes,
        config.EXPRESSION_VARIANCE_THRESHOLD
    )

    return filtered_matrix


def process_expression_data() -> pd.DataFrame:
    """
    Main pipeline
    """

    logger.info("=" * 60)
    logger.info("Starting expression data processing.")

    # Check whether processed data already exists
    if OUTPUT_FILE.exists() and not config.RECREATE_EXPRESSION_MATRIX:

        logger.info(
            "Loading existing expression matrix: %s",
            OUTPUT_FILE
        )

        matrix = pd.read_parquet(OUTPUT_FILE)

        logger.info(
            "Loaded expression matrix: %s cell lines, %s genes.",
            matrix.shape[0],
            matrix.shape[1] - 1
        )

        return matrix

    # Process raw data if file does not exist or recreation is requested
    if config.RECREATE_EXPRESSION_MATRIX:
        logger.info("Expression matrix recreation requested.")

    else:
        logger.info("Expression matrix does not exist. Creating it.")

    expression = load_expression_data()

    expression = select_default_records(expression)

    matrix = create_expression_matrix(expression)

    matrix = filter_low_variance_genes(matrix)

    save_expression_matrix(matrix)

    logger.info("Expression matrix successfully created.")
    logger.info("=" * 60)

    return matrix

