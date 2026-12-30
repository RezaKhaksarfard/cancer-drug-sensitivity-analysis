
"""
DepMap Gene Expression Processing

Input:
    data/raw/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv

Output:
    data/processed/expression_matrix.parquet

Rows    = ModelID
Columns = HugoSymbol
Values  = log2(TPM + 1)
"""

from pathlib import Path
import logging
import re
import pandas as pd

from cancer_drug_sensitivity_analysis import config

# ============================================================
# 1. CONFIGURATION
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[3]

RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"

PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

INPUT_FILE = (
    RAW_DIR /
    "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"
)

OUTPUT_FILE = (
    PROCESSED_DIR / "expression_matrix.parquet"
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s"
)

logger = logging.getLogger(__name__)


# ============================================================
# 2. LOAD EXPRESSION DATA
# ============================================================

def load_expression_data():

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


# ============================================================
# 3. SELECT DEFAULT RECORDS
# ============================================================

def select_default_records(expression):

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


# ============================================================
# 4. CREATE EXPRESSION MATRIX
# ============================================================

def create_expression_matrix(expression):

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


# ============================================================
# 5. SAVE EXPRESSION MATRIX
# ============================================================

def save_expression_matrix(matrix):

    matrix.to_parquet(
        OUTPUT_FILE,
        engine="pyarrow",
        compression="snappy",
        index=False
    )

    logger.info("Saved: %s", OUTPUT_FILE)


# ============================================================
# 6. MAIN PIPELINE
# ============================================================

def process_expression_data():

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

    save_expression_matrix(matrix)

    logger.info("Expression matrix successfully created.")
    logger.info("=" * 60)

    return matrix

