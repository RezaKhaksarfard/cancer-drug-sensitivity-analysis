# Agent Guide

## Project overview

This project processes cancer cell line omics data into model-level feature matrices. It builds binary somatic mutation features, filters RNA expression features, and joins both matrices by `ModelID`.

The code is Python and uses pandas and NumPy for tabular processing, with PyArrow for Parquet input/output. Paths, filtering thresholds, and cache/recreation flags are defined in `config.py`.

## Structure and entry point

The processing pipeline is orchestrated by
`src/cancer_drug_sensitivity_analysis/main.py`: it builds mutation and
expression feature matrices, then integrates them by `ModelID`.

Processing code lives under
`src/cancer_drug_sensitivity_analysis/data_processing/`.

`config.py` defines input/output paths, thresholds, and recreation flags.

Dependencies are listed in `requirements.txt`.

## Repository scope

Focus work on production code under `src/` and relevant root-level configuration or documentation. Do not inspect or search `data/`, `notebooks/`, `.venv/`, `.git/`, `**/__pycache__/`, `**/.ipynb_checkpoints/`, or `**/.pytest_cache/`, nor generated files, large logs, or datasets, unless the user explicitly authorizes it. Apply these exclusions to recursive searches too.

## Development guidelines

- Follow the existing module structure and data-processing conventions.
- Prefer simple, readable, maintainable solutions and minimal, targeted changes.
- Reuse existing functions and utilities; avoid unrelated refactoring, unnecessary abstractions, and unnecessary dependencies.
- Preserve existing behavior unless the user requests a change.
- Read only files relevant to the task and use targeted searches instead of broad exploration.
- Run code only when needed for validation; do not execute the application for routine inspection.
- Keep command output and responses concise. Investigate failed commands before retrying, and summarize changes, affected files, and validation results without reproducing whole source files.

## Testing
- Run relevant tests after making code changes.
- Run the full test suite after completing a task.
- Use `pytest -q` to minimize output.
- Run tests from the repository root with
  `PYTHONPATH=src .venv/bin/python -m pytest -q`.
- Place tests under `tests/`, mirroring the source layout where practical.
- Do not run tests for documentation-only changes.
- Avoid redundant test executions.
