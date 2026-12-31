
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

INPUT_FILE = config.MUTATION_INPUT_FILE
OUTPUT_FILE = config.MUTATION_OUTPUT_FILE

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

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    logger.info("Loading mutation dataset: %s", INPUT_FILE)

    mut = pd.read_csv(INPUT_FILE, low_memory=False)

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

    logger.info("Saving mutation matrix: %s", OUTPUT_FILE)

    matrix.to_parquet(
        OUTPUT_FILE,
        engine="pyarrow",
        compression="snappy",
        index=False
    )

    logger.info("Mutation matrix saved successfully.")

    return OUTPUT_FILE


def filter_mutation_frequency(mutation_matrix, threshold):
    """
    Remove genes with mutation frequency below the threshold.

    Parameters
    ----------
    mutation_matrix : pd.DataFrame
        Rows represent cancer cell lines.
        Columns represent genes.
        ModelID identifies each cell line.

    threshold : float
        Minimum mutation frequency required.
        Default: 0.01 (1%).

    Returns
    -------
    pd.DataFrame
        Filtered mutation matrix.
    """

    # Separate gene columns from ModelID
    gene_columns = mutation_matrix.drop(columns=['ModelID'])

    # Calculate mutation frequency for each gene
    mutation_frequency = gene_columns.mean(axis=0)

    # Select genes meeting the threshold
    selected_genes = mutation_frequency[
        mutation_frequency >= threshold
    ].index

    # Preserve ModelID and selected genes
    filtered_matrix = mutation_matrix[
        ['ModelID'] + list(selected_genes)
    ]

    print(f"Original number of genes: {gene_columns.shape[1]}")
    print(f"Remaining number of genes: {len(selected_genes)}")
    print(f"Removed genes: {gene_columns.shape[1] - len(selected_genes)}")

    return filtered_matrix

# ============================================================
# 6. MAIN PROCESSING PIPELINE
# ============================================================

def process_mutation_data():

    logger.info("=" * 60)
    logger.info("Starting somatic mutation data processing.")

    # Check whether processed data already exists
    if OUTPUT_FILE.exists() and not config.RECREATE_MUTATION_MATRIX:

        logger.info(
            "Loading existing mutation matrix: %s",
            OUTPUT_FILE
        )

        matrix = pd.read_parquet(OUTPUT_FILE)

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

    matrix = filter_mutation_frequency(
        matrix, threshold=config.FREQUENCY_THRESHOLD
    )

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

