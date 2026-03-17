"""
sample_data.py
Synthetic EXCEED-style cohort genetic epidemiology dataset generator.
Simulates a University of Leicester EXCEED cohort for respiratory disease research.
"""

import numpy as np
import pandas as pd
import os


def generate_data() -> pd.DataFrame:
    """
    Generate a synthetic EXCEED-style cohort dataset of 500 participants.

    Returns
    -------
    pd.DataFrame
        DataFrame with 500 rows and columns covering participant demographics,
        lung function, SNP genotype dosages, GWAS statistics, health records,
        and drug exposure.
    """
    np.random.seed(42)
    n = 500

    # --- Demographics ---
    participant_ids = [f"EXCEED_{str(i).zfill(4)}" for i in range(1, n + 1)]
    age = np.random.randint(18, 80, size=n)
    sex = np.random.choice(["Male", "Female"], size=n, p=[0.5, 0.5])
    bmi = np.round(np.random.normal(26.5, 4.5, size=n), 1)
    bmi = np.clip(bmi, 15.0, 50.0)
    smoking_status = np.random.choice(
        ["Never", "Former", "Current"], size=n, p=[0.45, 0.35, 0.20]
    )

    # --- Phenotype: COPD 20%, Asthma 30%, Healthy 50% ---
    phenotype = np.random.choice(
        ["COPD", "Asthma", "Healthy"], size=n, p=[0.20, 0.30, 0.50]
    )

    # --- Lung function: FEV1 and FVC ---
    # Healthy: higher baseline; COPD: reduced; Asthma: moderately reduced
    fev1_base = np.where(
        phenotype == "COPD",
        np.random.normal(1.8, 0.4, n),
        np.where(
            phenotype == "Asthma",
            np.random.normal(2.4, 0.4, n),
            np.random.normal(3.0, 0.4, n),
        ),
    )
    lung_function_fev1 = np.round(np.clip(fev1_base, 0.5, 5.0), 2)

    fvc_base = lung_function_fev1 + np.random.normal(0.8, 0.2, n)
    lung_function_fvc = np.round(np.clip(fvc_base, 0.8, 6.5), 2)

    # --- SNP genotype dosages (0, 1, 2) ---
    rs1042713 = np.random.choice([0, 1, 2], size=n, p=[0.36, 0.48, 0.16])
    rs1800888 = np.random.choice([0, 1, 2], size=n, p=[0.49, 0.42, 0.09])
    rs8192288 = np.random.choice([0, 1, 2], size=n, p=[0.30, 0.50, 0.20])
    rs2070600 = np.random.choice([0, 1, 2], size=n, p=[0.40, 0.45, 0.15])

    # --- GWAS p-values: generally uniform, enriched low p-values for cases ---
    gwas_pvalue = np.random.uniform(0.0001, 0.5, size=n)
    case_mask = phenotype != "Healthy"
    n_cases = case_mask.sum()
    # ~30% of cases get a very significant signal
    sig_indices = np.where(case_mask)[0]
    n_sig = max(1, int(n_cases * 0.30))
    sig_chosen = np.random.choice(sig_indices, size=n_sig, replace=False)
    gwas_pvalue[sig_chosen] = np.random.uniform(1e-8, 1e-4, size=n_sig)
    gwas_pvalue = np.round(gwas_pvalue, 8)

    # --- Effect size: random normal centred around 0.25 ---
    effect_size = np.round(np.abs(np.random.normal(0.25, 0.12, size=n)), 3)
    effect_size = np.clip(effect_size, 0.05, 0.80)

    # --- Linked health record visits ---
    linked_health_record_visits = np.where(
        phenotype == "Healthy",
        np.random.randint(1, 8, size=n),
        np.random.randint(5, 21, size=n),
    )

    # --- Drug exposure ---
    # Assign per-participant drug based on phenotype probabilities
    prob_map = {
        "COPD":    [0.10, 0.60, 0.30],   # more Tiotropium
        "Asthma":  [0.55, 0.10, 0.35],   # more Salbutamol
        "Healthy": [0.05, 0.05, 0.90],   # mostly None
    }
    drug_exposure = np.array(
        [
            np.random.choice(
                ["Salbutamol", "Tiotropium", "None"],
                p=prob_map[phen],
            )
            for phen in phenotype
        ]
    )

    df = pd.DataFrame(
        {
            "participant_id": participant_ids,
            "age": age,
            "sex": sex,
            "bmi": bmi,
            "smoking_status": smoking_status,
            "lung_function_fev1": lung_function_fev1,
            "lung_function_fvc": lung_function_fvc,
            "phenotype": phenotype,
            "rs1042713": rs1042713,
            "rs1800888": rs1800888,
            "rs8192288": rs8192288,
            "rs2070600": rs2070600,
            "gwas_pvalue": gwas_pvalue,
            "effect_size": effect_size,
            "linked_health_record_visits": linked_health_record_visits,
            "drug_exposure": drug_exposure,
        }
    )

    # Save to data/
    os.makedirs("data", exist_ok=True)
    df.to_csv("data/synthetic_exceed_data.csv", index=False)

    return df


if __name__ == "__main__":
    df = generate_data()
    print(f"Dataset generated: {df.shape[0]} rows x {df.shape[1]} columns")
    print(df.head())
    print("\nPhenotype distribution:")
    print(df["phenotype"].value_counts())
