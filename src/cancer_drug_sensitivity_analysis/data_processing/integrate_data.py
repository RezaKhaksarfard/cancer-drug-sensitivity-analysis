
"""
Integrate DepMap somatic mutation and gene expression features.

Inputs:
    data/processed/mutation_matrix.parquet
    data/processed/expression_matrix.parquet

Output:
    data/processed/integrated_features.parquet

Rows = ModelID
Features = mutation and gene expression features
"""

import logging

import pandas as pd

from cancer_drug_sensitivity_analysis import config


# ============================================================
# 1. PROJECT CONFIGURATION
# ============================================================

MUTATION_FILE = config.MUTATION_OUTPUT_FILE
EXPRESSION_FILE = config.EXPRESSION_OUTPUT_FILE
OUTPUT_FILE = config.INTEGRATED_FEATURES_OUTPUT_FILE

logger = logging.getLogger(__name__)


# ============================================================
# 2. LOAD PROCESSED MATRICES
# ============================================================

def load_feature_matrices():

    if not MUTATION_FILE.exists():
        raise FileNotFoundError(MUTATION_FILE)

    if not EXPRESSION_FILE.exists():
        raise FileNotFoundError(EXPRESSION_FILE)

    mutation = pd.read_parquet(MUTATION_FILE)
    expression = pd.read_parquet(EXPRESSION_FILE)

    logger.info("Mutation matrix shape: %s", mutation.shape)
    logger.info("Expression matrix shape: %s", expression.shape)

    return mutation, expression


# ============================================================
# 3. VALIDATE MATRICES
# ============================================================

def validate_feature_matrices(mutation, expression):

    for name, matrix in [
        ("mutation", mutation),
        ("expression", expression)
    ]:

        if "ModelID" not in matrix.columns:
            raise ValueError(
                f"ModelID missing from {name} matrix."
            )

        if matrix["ModelID"].isna().any():
            raise ValueError(
                f"Missing ModelID in {name} matrix."
            )

        model_ids = matrix["ModelID"].astype(str).str.strip()

        if model_ids.eq("").any():
            raise ValueError(
                f"Empty ModelID in {name} matrix."
            )

        if model_ids.duplicated().any():
            raise ValueError(
                f"Duplicate ModelID in {name} matrix."
            )

    # Check for overlapping gene symbols
    overlapping_genes = (
        mutation.drop(columns="ModelID").columns.intersection(
            expression.drop(columns="ModelID").columns
        )
    )

    if len(overlapping_genes) > 0:
        logger.info(
            "Found %s overlapping gene symbols.",
            len(overlapping_genes)
        )


# ============================================================
# 4. INTEGRATE FEATURES
# ============================================================

def integrate_features(mutation, expression):

    logger.info("Starting feature integration.")

    validate_feature_matrices(mutation, expression)

    mutation = mutation.copy()
    expression = expression.copy()

    # Standardize ModelID
    mutation["ModelID"] = (
        mutation["ModelID"].astype(str).str.strip()
    )

    expression["ModelID"] = (
        expression["ModelID"].astype(str).str.strip()
    )

    # Set ModelID as index
    mutation = mutation.set_index("ModelID")
    expression = expression.set_index("ModelID")

    # Add prefixes to distinguish feature types
    mutation = mutation.add_prefix("MUT_")
    expression = expression.add_prefix("EXP_")

    # Identify common cell lines
    common_models = mutation.index.intersection(
        expression.index
    )

    if len(common_models) == 0:
        raise ValueError(
            "No common ModelIDs found between datasets."
        )

    logger.info(
        "Common cell lines: %s",
        len(common_models)
    )

    logger.info(
        "Cell lines excluded from mutation matrix: %s",
        len(expression.index.difference(mutation.index))
    )

    logger.info(
        "Cell lines excluded from expression matrix: %s",
        len(mutation.index.difference(expression.index))
    )

    # Combine features using common cell lines
    integrated = pd.concat(
        [
            mutation.loc[common_models],
            expression.loc[common_models]
        ],
        axis=1
    )

    # Sort cell lines
    integrated = integrated.sort_index()

    # Restore ModelID as a column
    integrated = integrated.reset_index()

    logger.info(
        "Integrated feature matrix shape: %s",
        integrated.shape
    )

    return integrated


# ============================================================
# 5. SAVE INTEGRATED FEATURES
# ============================================================

def save_integrated_features(integrated):

    integrated.to_parquet(
        OUTPUT_FILE,
        engine="pyarrow",
        compression="snappy",
        index=False
    )

    logger.info(
        "Saved integrated feature matrix: %s",
        OUTPUT_FILE
    )


# ============================================================
# 6. MAIN PROCESSING FUNCTION
# ============================================================

def process_integrated_features():

    logger.info("Starting integrated feature processing.")

    # Load cached features if available
    if (
        OUTPUT_FILE.exists()
        and not config.RECREATE_INTEGRATED_FEATURES
    ):

        logger.info(
            "Loading existing integrated feature matrix: %s",
            OUTPUT_FILE
        )

        integrated = pd.read_parquet(OUTPUT_FILE)

        logger.info(
            "Loaded integrated features: %s cell lines, %s features.",
            integrated.shape[0],
            integrated.shape[1] - 1
        )

        return integrated

    # Recreate if requested or if output does not exist
    if config.RECREATE_INTEGRATED_FEATURES:
        logger.info("Integrated feature recreation requested.")
    else:
        logger.info("Integrated feature matrix does not exist. Creating it.")

    # Load source feature matrices
    mutation, expression = load_feature_matrices()

    # Integrate features
    integrated = integrate_features(
        mutation,
        expression
    )

    # Save integrated feature matrix
    save_integrated_features(integrated)

    logger.info("Integrated feature processing completed.")

    return integrated
