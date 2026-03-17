"""
tests/test_sample_data.py
pytest test suite for sample_data.generate_data()
"""

import sys
import os

# Ensure the project root is on the path so sample_data can be imported
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pandas as pd
import pytest

from sample_data import generate_data

EXPECTED_COLUMNS = [
    "participant_id",
    "age",
    "sex",
    "bmi",
    "smoking_status",
    "lung_function_fev1",
    "lung_function_fvc",
    "phenotype",
    "rs1042713",
    "rs1800888",
    "rs8192288",
    "rs2070600",
    "gwas_pvalue",
    "effect_size",
    "linked_health_record_visits",
    "drug_exposure",
]

SNP_COLUMNS = ["rs1042713", "rs1800888", "rs8192288", "rs2070600"]
VALID_PHENOTYPES = {"COPD", "Asthma", "Healthy"}
VALID_DOSAGES = {0, 1, 2}


def test_data_shape():
    """DataFrame must have exactly 500 rows and all expected columns."""
    df = generate_data()
    assert df.shape[0] == 500, f"Expected 500 rows, got {df.shape[0]}"
    for col in EXPECTED_COLUMNS:
        assert col in df.columns, f"Missing column: {col}"


def test_phenotype_values():
    """All phenotype values must be in {COPD, Asthma, Healthy}."""
    df = generate_data()
    unique_phenotypes = set(df["phenotype"].unique())
    assert unique_phenotypes.issubset(VALID_PHENOTYPES), (
        f"Unexpected phenotype values: {unique_phenotypes - VALID_PHENOTYPES}"
    )


def test_snp_dosage_range():
    """All SNP genotype dosage values must be in {0, 1, 2}."""
    df = generate_data()
    for snp in SNP_COLUMNS:
        unique_vals = set(df[snp].unique())
        assert unique_vals.issubset(VALID_DOSAGES), (
            f"SNP {snp} has unexpected dosage values: {unique_vals - VALID_DOSAGES}"
        )


def test_reproducibility():
    """Calling generate_data() twice must return identical DataFrames."""
    df1 = generate_data()
    df2 = generate_data()
    pd.testing.assert_frame_equal(df1, df2, check_exact=True)


def test_lung_function_positive():
    """All FEV1 and FVC values must be strictly positive."""
    df = generate_data()
    assert (df["lung_function_fev1"] > 0).all(), (
        "Some FEV1 values are not positive"
    )
    assert (df["lung_function_fvc"] > 0).all(), (
        "Some FVC values are not positive"
    )
