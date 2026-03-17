"""
app.py
EXCEED-Style Genomic Epidemiology Streamlit Dashboard
University of Leicester — Research Assistant (Statistics and Genetic Epidemiology)

Demonstrates:
  - Cohort overview with phenotype / BMI / smoking breakdowns
  - GWAS Manhattan-style scatter plot and top-SNP table
  - Drug exposure and lung function analysis
"""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from sample_data import generate_data

# ── Page config ──────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="EXCEED-Style Genomic Epidemiology Dashboard",
    page_icon="🧬",
    layout="wide",
)


# ── Load data (cached) ────────────────────────────────────────────────────────
@st.cache_data
def load_data() -> pd.DataFrame:
    return generate_data()


df_full = load_data()

# ── Sidebar filters ───────────────────────────────────────────────────────────
st.sidebar.title("EXCEED Cohort Filters")
st.sidebar.markdown("---")

phenotype_options = ["All"] + sorted(df_full["phenotype"].unique().tolist())
selected_phenotype = st.sidebar.selectbox("Phenotype", phenotype_options)

sex_options = ["All"] + sorted(df_full["sex"].unique().tolist())
selected_sex = st.sidebar.selectbox("Sex", sex_options)

# Apply filters
df = df_full.copy()
if selected_phenotype != "All":
    df = df[df["phenotype"] == selected_phenotype]
if selected_sex != "All":
    df = df[df["sex"] == selected_sex]

st.sidebar.markdown("---")
st.sidebar.metric("Filtered Participants", len(df))
st.sidebar.markdown(
    "**EXCEED** (Extended Cohort for E-health, Environment and DNA) is a "
    "University of Leicester cohort linking genetic data to electronic health records."
)

# ── Page selector ─────────────────────────────────────────────────────────────
st.title("EXCEED-Style Genomic Epidemiology Dashboard")
st.markdown(
    "Interactive platform simulating a Leicester EXCEED cohort analysis for "
    "respiratory disease genetic epidemiology research."
)

page = st.radio(
    "Select Analysis Page",
    ["Cohort Overview", "Genetic Association", "Drug Analysis"],
    horizontal=True,
)
st.markdown("---")

# ═══════════════════════════════════════════════════════════════════════════════
# PAGE 1 — COHORT OVERVIEW
# ═══════════════════════════════════════════════════════════════════════════════
if page == "Cohort Overview":
    st.header("Cohort Overview")

    # KPI row
    col1, col2, col3 = st.columns(3)
    col1.metric("Total Participants", len(df))
    col2.metric("Mean Age", f"{df['age'].mean():.1f} yrs")
    col3.metric("Mean BMI", f"{df['bmi'].mean():.1f}")

    st.markdown("### Participant Counts by Phenotype")
    pheno_counts = df["phenotype"].value_counts().reset_index()
    pheno_counts.columns = ["Phenotype", "Count"]
    fig_bar = px.bar(
        pheno_counts,
        x="Phenotype",
        y="Count",
        color="Phenotype",
        color_discrete_map={"COPD": "#E45756", "Asthma": "#F58518", "Healthy": "#54A24B"},
        text="Count",
        title="Participant Counts by Phenotype",
    )
    fig_bar.update_traces(textposition="outside")
    fig_bar.update_layout(showlegend=False, yaxis_title="Number of Participants")
    st.plotly_chart(fig_bar, use_container_width=True)

    col_l, col_r = st.columns(2)

    with col_l:
        st.markdown("### BMI Distribution by Phenotype")
        fig_box = px.box(
            df,
            x="phenotype",
            y="bmi",
            color="phenotype",
            color_discrete_map={
                "COPD": "#E45756",
                "Asthma": "#F58518",
                "Healthy": "#54A24B",
            },
            points="outliers",
            title="BMI Distribution by Phenotype",
        )
        fig_box.update_layout(showlegend=False, xaxis_title="Phenotype", yaxis_title="BMI")
        st.plotly_chart(fig_box, use_container_width=True)

    with col_r:
        st.markdown("### Smoking Status")
        smoke_counts = (
            df.groupby(["phenotype", "smoking_status"])
            .size()
            .reset_index(name="Count")
        )
        fig_smoke = px.bar(
            smoke_counts,
            x="smoking_status",
            y="Count",
            color="phenotype",
            barmode="group",
            color_discrete_map={
                "COPD": "#E45756",
                "Asthma": "#F58518",
                "Healthy": "#54A24B",
            },
            title="Smoking Status by Phenotype",
            category_orders={"smoking_status": ["Never", "Former", "Current"]},
        )
        fig_smoke.update_layout(
            xaxis_title="Smoking Status",
            yaxis_title="Count",
            legend_title="Phenotype",
        )
        st.plotly_chart(fig_smoke, use_container_width=True)

# ═══════════════════════════════════════════════════════════════════════════════
# PAGE 2 — GENETIC ASSOCIATION
# ═══════════════════════════════════════════════════════════════════════════════
elif page == "Genetic Association":
    st.header("Genetic Association Analysis")

    snp_cols = ["rs1042713", "rs1800888", "rs8192288", "rs2070600"]

    # Build a per-SNP summary for the Manhattan plot
    snp_records = []
    for i, snp in enumerate(snp_cols):
        subset = df[["gwas_pvalue", "effect_size", snp]].copy()
        # Use median p-value weighted by dosage as a simple summary
        mask_alt = subset[snp] > 0
        pval = subset.loc[mask_alt, "gwas_pvalue"].min() if mask_alt.any() else subset["gwas_pvalue"].median()
        eff = subset.loc[mask_alt, "effect_size"].mean() if mask_alt.any() else subset["effect_size"].mean()
        snp_records.append(
            {
                "SNP": snp,
                "Chromosome": np.random.choice([2, 5, 12, 16], replace=False)[0]
                if False
                else [2, 5, 12, 16][i],
                "Position": [148_206_440, 148_826_877, 57_527_283, 15_832_534][i],
                "min_pvalue": round(pval, 8),
                "mean_effect_size": round(eff, 3),
                "neg_log10_p": round(-np.log10(max(pval, 1e-10)), 3),
            }
        )
    snp_df = pd.DataFrame(snp_records)

    st.markdown("### Manhattan-Style SNP Association Plot")
    # Also plot individual participant-level p-values
    plot_df = df[["participant_id", "gwas_pvalue", "effect_size", "phenotype"]].copy()
    plot_df["neg_log10_p"] = -np.log10(plot_df["gwas_pvalue"].clip(lower=1e-10))
    plot_df["genomic_position"] = np.random.default_rng(seed=0).integers(
        1_000_000, 250_000_000, size=len(plot_df)
    )

    fig_manhattan = px.scatter(
        plot_df,
        x="genomic_position",
        y="neg_log10_p",
        color="phenotype",
        color_discrete_map={"COPD": "#E45756", "Asthma": "#F58518", "Healthy": "#54A24B"},
        hover_data=["participant_id", "gwas_pvalue", "effect_size"],
        title="Manhattan Plot — GWAS Association (simulated)",
        labels={
            "genomic_position": "Genomic Position (bp)",
            "neg_log10_p": "-log₁₀(p-value)",
        },
        opacity=0.65,
    )
    # Genome-wide significance threshold
    fig_manhattan.add_hline(
        y=-np.log10(5e-8),
        line_dash="dash",
        line_color="red",
        annotation_text="p = 5×10⁻⁸ (GWS threshold)",
        annotation_position="top right",
    )
    fig_manhattan.add_hline(
        y=-np.log10(1e-5),
        line_dash="dot",
        line_color="orange",
        annotation_text="p = 1×10⁻⁵ (suggestive)",
        annotation_position="bottom right",
    )
    st.plotly_chart(fig_manhattan, use_container_width=True)

    col_t, col_e = st.columns(2)

    with col_t:
        st.markdown("### Top 10 Most Significant Associations")
        top10 = (
            df[["participant_id", "gwas_pvalue", "effect_size", "phenotype"]]
            .nsmallest(10, "gwas_pvalue")
            .reset_index(drop=True)
        )
        top10.index += 1
        top10["gwas_pvalue"] = top10["gwas_pvalue"].apply(lambda x: f"{x:.2e}")
        st.dataframe(top10, use_container_width=True)

    with col_e:
        st.markdown("### Effect Size by SNP (Cohort Aggregated)")
        fig_eff = px.bar(
            snp_df,
            x="SNP",
            y="mean_effect_size",
            color="neg_log10_p",
            color_continuous_scale="Reds",
            title="Mean Effect Size per SNP",
            labels={
                "mean_effect_size": "Mean Effect Size (β)",
                "neg_log10_p": "-log₁₀(p)",
            },
            text="mean_effect_size",
        )
        fig_eff.update_traces(textposition="outside")
        fig_eff.update_layout(yaxis_title="Mean Effect Size (β)")
        st.plotly_chart(fig_eff, use_container_width=True)

    st.markdown("### SNP Summary Table")
    st.dataframe(snp_df, use_container_width=True)

# ═══════════════════════════════════════════════════════════════════════════════
# PAGE 3 — DRUG ANALYSIS
# ═══════════════════════════════════════════════════════════════════════════════
elif page == "Drug Analysis":
    st.header("Drug Exposure & Lung Function Analysis")

    col_d, col_r = st.columns(2)

    with col_d:
        st.markdown("### Drug Exposure by Phenotype")
        drug_pheno = (
            df.groupby(["phenotype", "drug_exposure"])
            .size()
            .reset_index(name="Count")
        )
        fig_drug = px.bar(
            drug_pheno,
            x="phenotype",
            y="Count",
            color="drug_exposure",
            barmode="stack",
            color_discrete_map={
                "Salbutamol": "#4C78A8",
                "Tiotropium": "#F58518",
                "None": "#BAB0AC",
            },
            title="Drug Exposure Distribution by Phenotype",
        )
        fig_drug.update_layout(
            xaxis_title="Phenotype",
            yaxis_title="Number of Participants",
            legend_title="Drug Exposure",
        )
        st.plotly_chart(fig_drug, use_container_width=True)

    with col_r:
        st.markdown("### FEV1/FVC Ratio by Drug Exposure Group")
        df_ratio = df.copy()
        df_ratio["fev1_fvc_ratio"] = (
            df_ratio["lung_function_fev1"] / df_ratio["lung_function_fvc"]
        ).round(3)

        fig_ratio = px.box(
            df_ratio,
            x="drug_exposure",
            y="fev1_fvc_ratio",
            color="drug_exposure",
            color_discrete_map={
                "Salbutamol": "#4C78A8",
                "Tiotropium": "#F58518",
                "None": "#BAB0AC",
            },
            points="outliers",
            title="FEV1/FVC Ratio by Drug Exposure Group",
            category_orders={
                "drug_exposure": ["Salbutamol", "Tiotropium", "None"]
            },
        )
        fig_ratio.update_layout(
            showlegend=False,
            xaxis_title="Drug Exposure",
            yaxis_title="FEV1/FVC Ratio",
        )
        fig_ratio.add_hline(
            y=0.70,
            line_dash="dash",
            line_color="red",
            annotation_text="COPD threshold (0.70)",
            annotation_position="top right",
        )
        st.plotly_chart(fig_ratio, use_container_width=True)

    # Lung function scatter
    st.markdown("### FEV1 vs FVC by Phenotype and Drug Exposure")
    fig_scatter = px.scatter(
        df.assign(
            fev1_fvc_ratio=(df["lung_function_fev1"] / df["lung_function_fvc"]).round(3)
        ),
        x="lung_function_fvc",
        y="lung_function_fev1",
        color="phenotype",
        symbol="drug_exposure",
        color_discrete_map={
            "COPD": "#E45756",
            "Asthma": "#F58518",
            "Healthy": "#54A24B",
        },
        hover_data=["participant_id", "fev1_fvc_ratio", "age", "smoking_status"],
        title="FEV1 vs FVC — Phenotype and Drug Exposure",
        labels={
            "lung_function_fvc": "FVC (L)",
            "lung_function_fev1": "FEV1 (L)",
        },
        opacity=0.7,
    )
    fig_scatter.add_shape(
        type="line",
        x0=0.8,
        x1=6.5,
        y0=0.8 * 0.70,
        y1=6.5 * 0.70,
        line=dict(color="red", width=1, dash="dash"),
    )
    st.plotly_chart(fig_scatter, use_container_width=True)

    # Summary stats table
    st.markdown("### Mean Lung Function by Drug Exposure Group")
    summary = (
        df.groupby("drug_exposure")[["lung_function_fev1", "lung_function_fvc"]]
        .agg(["mean", "std"])
        .round(3)
    )
    st.dataframe(summary, use_container_width=True)
