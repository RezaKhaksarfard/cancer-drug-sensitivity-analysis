
"""
DepMap Somatic Mutation Matrix
================================

Input:
    data/raw/OmicsSomaticMutations.csv

Output:
    data/processed/mutation_matrix.parquet

Rows    = ModelID (cancer cell lines)
Columns = HugoSymbol (genes)
Values  = 1 (mutation detected), 0 (no mutation detected)
"""

from pathlib import Path
import logging
import pandas as pd

from cancer_drug_sensitivity_analysis import config

# ============================================================
# 1. PROJECT CONFIGURATION
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[3]

RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"

PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S"
)

logger = logging.getLogger(__name__)


# ============================================================
# 2. LOAD MUTATION DATA
# ============================================================

def load_mutation_data():

    filepath = RAW_DIR / "OmicsSomaticMutations.csv"

    if not filepath.exists():
        raise FileNotFoundError(filepath)

    logger.info("Loading mutation dataset: %s", filepath)

    mut = pd.read_csv(filepath, low_memory=False)

    # Remove unnecessary index columns
    mut = mut.loc[
        :, ~mut.columns.str.startswith("Unnamed:")
    ]

    mut.columns = mut.columns.str.strip()

    # Keep required columns
    mut = mut[
        [
            "SequencingID",
            "ModelID",
            "HugoSymbol",
            "IsDefaultEntryForModel"
        ]
    ].copy()

    # Remove missing identifiers
    mut = mut.dropna(
        subset=["SequencingID", "ModelID", "HugoSymbol"]
    )

    # Clean identifiers
    for col in ["SequencingID", "ModelID", "HugoSymbol"]:
        mut[col] = mut[col].astype(str).str.strip()

    logger.info(
        "Mutation dataset loaded: %s records, %s ModelIDs",
        len(mut),
        mut["ModelID"].nunique()
    )

    return mut


# ============================================================
# 3. SELECT DEFAULT SEQUENCING RECORDS
# ============================================================

def select_default_records(mut):

    logger.info("Selecting default sequencing records.")

    mut = mut[
        mut["IsDefaultEntryForModel"]
        .astype("string")
        .str.strip()
        .str.lower()
        .eq("yes")
    ].copy()

    if mut.empty:
        raise ValueError("No default sequencing records found.")

    # Verify one default SequencingID per ModelID
    sequencing_counts = (
        mut.groupby("ModelID")["SequencingID"].nunique()
    )

    if not sequencing_counts.eq(1).all():
        raise ValueError(
            "Some ModelIDs have multiple default SequencingIDs."
        )

    logger.info(
        "Default records selected: %s records, %s ModelIDs",
        len(mut),
        mut["ModelID"].nunique()
    )

    return mut


# ============================================================
# 4. CREATE BINARY MUTATION MATRIX
# ============================================================

def create_mutation_matrix(mut):

    logger.info("Creating binary mutation matrix.")

    matrix = pd.crosstab(
        mut["ModelID"],
        mut["HugoSymbol"]
    )

    # Convert mutation counts to binary values
    matrix = (matrix > 0).astype("int8")

    matrix.index.name = "ModelID"
    matrix.columns.name = "HugoSymbol"

    # Ensure consistent rows and columns
    matrix = matrix.reindex(
        index=sorted(mut["ModelID"].unique()),
        columns=sorted(mut["HugoSymbol"].unique()),
        fill_value=0
    )

    matrix = matrix.reset_index()

    logger.info(
        "Mutation matrix created: %s cell lines, %s genes",
        matrix.shape[0],
        matrix.shape[1] - 1
    )

    return matrix


# ============================================================
# 5. SAVE MUTATION MATRIX
# ============================================================

def save_mutation_matrix(matrix):

    output_path = PROCESSED_DIR / "mutation_matrix.parquet"

    logger.info("Saving mutation matrix: %s", output_path)

    matrix.to_parquet(
        output_path,
        engine="pyarrow",
        compression="snappy",
        index=False
    )

    logger.info("Mutation matrix saved successfully.")

    return output_path


# ============================================================
# 6. MAIN PROCESSING PIPELINE
# ============================================================

def process_mutation_data():

    logger.info("=" * 60)
    logger.info("Starting somatic mutation data processing.")

    output_path = PROCESSED_DIR / "mutation_matrix.parquet"

    # Check whether processed data already exists
    if output_path.exists() and not config.RECREATE_MUTATION_MATRIX:

        logger.info(
            "Loading existing mutation matrix: %s",
            output_path
        )

        matrix = pd.read_parquet(output_path)

        logger.info(
            "Loaded mutation matrix: %s cell lines, %s genes.",
            matrix.shape[0],
            matrix.shape[1] - 1
        )

        return matrix

    # Process raw data if file does not exist or recreation is requested
    if config.RECREATE_MUTATION_MATRIX:
        logger.info("Mutation matrix recreation requested.")

    else:
        logger.info("Mutation matrix does not exist. Creating it.")

    mut = load_mutation_data()

    mut = select_default_records(mut)

    matrix = create_mutation_matrix(mut)

    output_path = save_mutation_matrix(matrix)

    mutation_entries = (
        matrix.drop(columns="ModelID").sum().sum()
    )

    logger.info("Mutation matrix successfully created.")
    logger.info("Cell lines: %s", matrix.shape[0])
    logger.info("Genes: %s", matrix.shape[1] - 1)
    logger.info("Mutation entries: %s", mutation_entries)
    logger.info("Output: %s", output_path)
    logger.info("=" * 60)

    return matrix

