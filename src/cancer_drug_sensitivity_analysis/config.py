from pathlib import Path

# Project directories
PROJECT_ROOT = Path(__file__).resolve().parents[2]

RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"

# Expression data
EXPRESSION_INPUT_FILE = (
    RAW_DIR / "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"
)
EXPRESSION_OUTPUT_FILE = PROCESSED_DIR / "expression_matrix.parquet"
RECREATE_EXPRESSION_MATRIX = False
EXPRESSION_VARIANCE_THRESHOLD = 0.01


# Somatic mutation data
MUTATION_INPUT_FILE = RAW_DIR / "OmicsSomaticMutations.csv"
MUTATION_OUTPUT_FILE = PROCESSED_DIR / "mutation_matrix.parquet"
RECREATE_MUTATION_MATRIX = False
FREQUENCY_THRESHOLD = 0.01

# Integrated data
INTEGRATED_FEATURES_OUTPUT_FILE = (
    PROCESSED_DIR / "integrated_features.parquet"
)
RECREATE_INTEGRATED_FEATURES = False