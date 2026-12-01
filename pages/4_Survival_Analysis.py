from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from scipy.stats import zscore


# --------------------------------------------------
# Data files
# --------------------------------------------------
OOF_PATH = Path("data/survival_oof_predictions.csv")
COMPARISON_PATH = Path("data/survival_model_comparison.csv")
MODULE_PATH = Path("data/GSE2034_WGCNA_module_eigengenes.csv")

MODEL_COLORS = {
    "Gene-level elastic-net Cox": "#257DE0",
    "Gene-level elastic-net Cox + ER": "#F47230",
    "Module eigengene Cox": "#00B894",
}

RISK_COLORS = {
    "High risk": "#D95F59",
    "Low risk": "#3182BD",
}

RISK_FILLS = {
    "High risk": "rgba(217, 95, 89, 0.12)",
    "Low risk": "rgba(49, 130, 189, 0.12)",
}

COVARIATE_LABELS = {
    "MEdarkgrey": "Proliferation module (MEdarkgrey)",
    "MEwhitesmoke": "Apoptosis/ERBB2 module (MEwhitesmoke)",
    "ER_positive": "ER-positive",
}


@st.cache_data
def load_csv(path: str) -> pd.DataFrame:
    return pd.read_csv(path)


def require_file(path: Path) -> None:
    if not path.exists():
        st.error(
            f"Missing `{path}`. Run the relevant analysis notebook/export "
            "cell, or check the data folder."
        )
        st.stop()


for path in (OOF_PATH, COMPARISON_PATH, MODULE_PATH):
    require_file(path)

oof = load_csv(str(OOF_PATH))
comparison = load_csv(str(COMPARISON_PATH))


@st.cache_data
def compute_module_cox(sample_order: tuple) -> pd.DataFrame:
    """Fit the module-eigengene Cox model and return HR / PH summary."""
    me = (
        pd.read_csv(MODULE_PATH)
        .set_index("Sample_Accession")
        .loc[list(sample_order)]
        .reset_index()
    )

    module_df = pd.DataFrame({
        "time": me["Follow_up_months"].values,
        "event": me["Relapse"].astype(int).values,
        "MEdarkgrey": zscore(me["MEdarkgrey"]),
        "MEwhitesmoke": zscore(me["MEwhitesmoke"]),
        "ER_positive": (me["ER_status"] == "ER+").astype(int).values,
    })

    model = CoxPHFitter()
    model.fit(module_df, duration_col="time", event_col="event")

    hr = model.summary[
        [
            "exp(coef)",
            "exp(coef) lower 95%",
            "exp(coef) upper 95%",
            "p",
        ]
    ].copy()

    ph = proportional_hazard_test(
        model, module_df, time_transform="rank"
    ).summary[["p"]].rename(columns={"p": "PH p"})

    hr = (
        hr.join(ph)
        .reset_index()
        .rename(
            columns={
                "covariate": "Covariate",
                "exp(coef)": "HR",
                "exp(coef) lower 95%": "CI lower",
                "exp(coef) upper 95%": "CI upper",
                "p": "p-value",
            }
        )
    )
    hr["Covariate"] = hr["Covariate"].map(COVARIATE_LABELS).fillna(
        hr["Covariate"]
    )
    return hr


def create_cindex_chart(comparison_df: pd.DataFrame) -> go.Figure:
    fig = go.Figure()

    for _, row in comparison_df.iterrows():
        color = MODEL_COLORS.get(row["Model"], "#666666")
        fig.add_trace(
            go.Scatter(
                x=[row["Pooled_OOF_C_index"]],
                y=[row["Model"]],
                mode="markers",
                marker=dict(
                    size=12,
                    color=color,
                    line=dict(width=1.5, color="white"),
                ),
                error_x=dict(
                    type="data",
                    symmetric=False,
                    array=[row["CI_upper"] - row["Pooled_OOF_C_index"]],
                    arrayminus=[
                        row["Pooled_OOF_C_index"] - row["CI_lower"]
                    ],
                    color=color,
                    thickness=2,
                    width=0,
                ),
                showlegend=False,
                hovertemplate=(
                    f"{row['Model']}<br>"
                    "Pooled OOF C-index: %{x:.3f}<extra></extra>"
                ),
            )
        )

        fig.add_annotation(
            x=row["CI_upper"],
            y=row["Model"],
            text=(
                f"{row['Pooled_OOF_C_index']:.2f} "
                f"({row['CI_lower']:.2f}–{row['CI_upper']:.2f})"
            ),
            showarrow=False,
            xanchor="left",
            font=dict(size=11, color="#666666"),
        )

    fig.add_vline(x=0.5, line_dash="dash", line_color="#C8CDD2")

    xmin = min(0.48, comparison_df["CI_lower"].min() - 0.02)
    xmax = max(0.72, comparison_df["CI_upper"].max() + 0.08)

    fig.update_xaxes(
        range=[xmin, xmax],
        title="Concordance index (higher is better)",
        tickformat=".2f",
    )
    fig.update_yaxes(
        categoryorder="array",
        categoryarray=comparison_df["Model"].tolist()[::-1],
    )
    fig.update_layout(
        template="plotly_white",
        height=380,
        showlegend=False,
        margin=dict(l=10, r=20, t=20, b=10),
    )
    return fig


def create_km_chart(oof_df: pd.DataFrame, risk_col: str):
    """Kaplan-Meier curves by median-split OOF risk group."""
    risk = oof_df[risk_col]
    group = np.where(
        risk >= risk.median(),
        "High risk",
        "Low risk",
    )

    km_df = oof_df[["Follow_up_months", "Relapse"]].copy()
    km_df["Risk group"] = group

    fig = go.Figure()

    for group_name in ["High risk", "Low risk"]:
        mask = km_df["Risk group"] == group_name
        kmf = KaplanMeierFitter()
        kmf.fit(
            km_df.loc[mask, "Follow_up_months"],
            km_df.loc[mask, "Relapse"],
            label=group_name,
        )

        timeline = kmf.survival_function_.index
        survival = kmf.survival_function_.iloc[:, 0]
        ci = kmf.confidence_interval_

        # Confidence band: upper trace, then lower trace filled to upper.
        fig.add_trace(
            go.Scatter(
                x=timeline,
                y=ci.iloc[:, 1],
                mode="lines",
                line=dict(width=0),
                hoverinfo="skip",
                showlegend=False,
            )
        )
        fig.add_trace(
            go.Scatter(
                x=timeline,
                y=ci.iloc[:, 0],
                mode="lines",
                line=dict(width=0),
                fill="tonexty",
                fillcolor=RISK_FILLS[group_name],
                hoverinfo="skip",
                showlegend=False,
            )
        )
        fig.add_trace(
            go.Scatter(
                x=timeline,
                y=survival,
                mode="lines",
                line_shape="hv",
                line=dict(
                    color=RISK_COLORS[group_name],
                    width=2.5,
                ),
                name=group_name,
            )
        )

    high = km_df["Risk group"] == "High risk"
    logrank = logrank_test(
        km_df.loc[high, "Follow_up_months"],
        km_df.loc[~high, "Follow_up_months"],
        event_observed_A=km_df.loc[high, "Relapse"],
        event_observed_B=km_df.loc[~high, "Relapse"],
    )

    counts = (
        km_df.groupby("Risk group")
        .agg(
            n=("Relapse", "size"),
            events=("Relapse", "sum"),
            median_follow_up=("Follow_up_months", "median"),
        )
    )

    fig.update_layout(
        template="plotly_white",
        height=430,
        xaxis_title="Months",
        yaxis_title="Relapse-free survival",
        yaxis_range=[0, 1.05],
        xaxis_range=[0, 180],
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=1.02,
            xanchor="left",
            x=0,
        ),
        margin=dict(l=10, r=10, t=55, b=10),
    )

    return fig, logrank.p_value, counts


# --------------------------------------------------
# Page header
# --------------------------------------------------
st.title("Survival Analysis")

st.write(
    "Time-to-relapse analysis using Cox proportional hazards. "
    "The model uses follow-up time and censoring, rather than collapsing "
    "every patient into a binary relapse/no-relapse label."
)

with st.expander("About the survival models", expanded=False):
    st.markdown(
        """
        - **Time:** months to relapse or last follow-up.
        - **Event:** relapse (1) or censored at last follow-up (0).
        - **Gene-level Cox:** elastic-net Cox on 100 ANOVA-selected genes
          from the top 3,000 variable genes, with nested 5-fold CV.
        - **Module Cox:** Cox model on MEdarkgrey, MEwhitesmoke, and ER status.
        - **Metric:** concordance index (C-index). 0.5 = chance, 1.0 = perfect
          ranking. It is the survival analogue of AUC.
        - **Risk groups:** median split of out-of-fold risk scores, for
          visualization only; not a validated clinical cutoff.
        """
    )


# --------------------------------------------------
# Key metrics
# --------------------------------------------------
patients = len(oof)
events = int(oof["Relapse"].sum())
median_follow_up = oof["Follow_up_months"].median()
best = comparison.loc[comparison["Pooled_OOF_C_index"].idxmax()]

metric_cols = st.columns(4)

metric_cols[0].metric("Patients", f"{patients:,}")
metric_cols[1].metric("Relapse events", f"{events:,}")
metric_cols[2].metric("Median follow-up", f"{median_follow_up:.0f} months")
metric_cols[3].metric(
    "Best pooled C-index",
    f"{best['Pooled_OOF_C_index']:.3f}",
    help=f"Best model: {best['Model']}",
)

st.caption(f"Best survival model: **{best['Model']}**.")


# --------------------------------------------------
# Why time-to-event
# --------------------------------------------------
st.header("Why Time-to-Event?")

followup = oof.copy()
followup["Relapse group"] = followup["Relapse"].map(
    {0: "No relapse", 1: "Relapse"}
)

median_no_relapse = followup.loc[
    followup["Relapse"] == 0, "Follow_up_months"
].median()
median_relapse = followup.loc[
    followup["Relapse"] == 1, "Follow_up_months"
].median()

followup_col, followup_text_col = st.columns([1.2, 1], gap="large")

with followup_col:
    followup_fig = px.box(
        followup,
        x="Relapse group",
        y="Follow_up_months",
        color="Relapse group",
        color_discrete_map={
            "No relapse": "#3182BD",
            "Relapse": "#D95F59",
        },
        points="all",
        labels={
            "Follow_up_months": "Follow-up (months)",
            "Relapse group": "",
        },
    )
    followup_fig.update_traces(
        marker=dict(size=3, opacity=0.35)
    )
    followup_fig.update_layout(
        template="plotly_white",
        height=370,
        showlegend=False,
        margin=dict(l=10, r=10, t=20, b=10),
    )
    st.plotly_chart(
        followup_fig,
        use_container_width=True,
        key="followup_box",
    )

with followup_text_col:
    st.markdown(
        f"""
        **Follow-up is part of the outcome, not just a background variable.**

        - Patients who did not relapse had a median follow-up of
          **{median_no_relapse:.0f} months**.
        - Patients who relapsed had a median time-to-relapse of
          **{median_relapse:.0f} months**.

        A binary label treats a relapse at 2 months the same as a relapse
        at 80 months, and a patient followed for 50 months the same as one
        followed for 170 months. Cox uses both the event and the time.
        """
    )


# --------------------------------------------------
# Model comparison
# --------------------------------------------------
st.header("Survival Model Comparison")

st.caption(
    "Pooled out-of-fold C-index with 95% bootstrap confidence intervals. "
    "C-index is not directly comparable to AUC, but both measure "
    "discrimination on a 0.5–1.0 scale."
)

comparison_fig = create_cindex_chart(comparison)
st.plotly_chart(
    comparison_fig,
    use_container_width=True,
    key="survival_cindex_chart",
)

comparison_table = comparison.copy()
comparison_table["95% CI"] = comparison_table.apply(
    lambda row: f"{row['CI_lower']:.3f}–{row['CI_upper']:.3f}",
    axis=1,
)
comparison_table = comparison_table[
    [
        "Model",
        "Mean_C_index",
        "SD_C_index",
        "Pooled_OOF_C_index",
        "95% CI",
    ]
].rename(
    columns={
        "Mean_C_index": "Mean C-index",
        "SD_C_index": "SD across folds",
        "Pooled_OOF_C_index": "Pooled OOF C-index",
    }
)

st.dataframe(
    comparison_table,
    use_container_width=True,
    hide_index=True,
    column_config={
        "Mean C-index": st.column_config.NumberColumn(format="%.3f"),
        "SD across folds": st.column_config.NumberColumn(format="%.3f"),
        "Pooled OOF C-index": st.column_config.NumberColumn(
            format="%.3f"
        ),
    },
)

with st.expander("Model definitions", expanded=False):
    st.dataframe(
        comparison[["Model", "Features"]],
        use_container_width=True,
        hide_index=True,
    )


# --------------------------------------------------
# Risk stratification
# --------------------------------------------------
st.header("Risk Stratification")

risk_choice = st.radio(
    "Risk score",
    options=["Gene-level Cox", "Module Cox"],
    horizontal=True,
    key="survival_risk_choice",
)

risk_column = (
    "risk_gene_cox"
    if risk_choice == "Gene-level Cox"
    else "risk_module_cox"
)

km_fig, logrank_p, risk_counts = create_km_chart(
    oof, risk_column
)

st.plotly_chart(
    km_fig,
    use_container_width=True,
    key="survival_km_chart",
)

high_count = risk_counts.loc["High risk"]
low_count = risk_counts.loc["Low risk"]

st.caption(
    f"High risk: n={int(high_count['n'])}, "
    f"events={int(high_count['events'])}. "
    f"Low risk: n={int(low_count['n'])}, "
    f"events={int(low_count['events'])}. "
    f"Log-rank p = {logrank_p:.4f}. "
    "Median split of out-of-fold risk scores; descriptive only."
)


# --------------------------------------------------
# Module Cox hazard ratios
# --------------------------------------------------
st.header("Module Cox Hazard Ratios")

module_hr = compute_module_cox(
    tuple(oof["Sample_Accession"].tolist())
)

module_hr_display = module_hr.copy()
module_hr_display["95% CI"] = module_hr_display.apply(
    lambda row: f"{row['CI lower']:.2f}–{row['CI upper']:.2f}",
    axis=1,
)
module_hr_display = module_hr_display[
    [
        "Covariate",
        "HR",
        "95% CI",
        "p-value",
        "PH p",
    ]
].rename(
    columns={
        "HR": "Hazard ratio",
        "p-value": "p-value",
        "PH p": "PH assumption p",
    }
)

st.dataframe(
    module_hr_display,
    use_container_width=True,
    hide_index=True,
    column_config={
        "Hazard ratio": st.column_config.NumberColumn(format="%.2f"),
        "p-value": st.column_config.NumberColumn(format="%.3f"),
        "PH assumption p": st.column_config.NumberColumn(
            format="%.3f"
        ),
    },
)

st.caption(
    "Hazard ratios are per 1 SD for module eigengenes; ER is binary. "
    "The proliferation module shows evidence against proportional hazards "
    "(PH p < 0.05), so its hazard ratio is descriptive rather than constant "
    "over time."
)


# --------------------------------------------------
# What this means
# --------------------------------------------------
st.divider()

with st.container(border=True):
    st.header("What this means")

    gene = comparison.loc[
        comparison["Model"] == "Gene-level elastic-net Cox"
    ].iloc[0]
    gene_er = comparison.loc[
        comparison["Model"] == "Gene-level elastic-net Cox + ER"
    ].iloc[0]
    module = comparison.loc[
        comparison["Model"] == "Module eigengene Cox"
    ].iloc[0]

    darkgrey = module_hr[
        module_hr["Covariate"].str.contains("Proliferation")
    ]
    darkgrey_hr = darkgrey["HR"].iloc[0] if not darkgrey.empty else np.nan
    darkgrey_p = darkgrey["p-value"].iloc[0] if not darkgrey.empty else np.nan
    darkgrey_ph = darkgrey["PH p"].iloc[0] if not darkgrey.empty else np.nan

    st.markdown(
        f"""
        - **Gene-level Cox is the best survival model.** Pooled out-of-fold
          C-index **{gene['Pooled_OOF_C_index']:.3f}**
          (95% CI {gene['CI_lower']:.3f}–{gene['CI_upper']:.3f});
          mean outer-fold C-index **{gene['Mean_C_index']:.3f} ±
          {gene['SD_C_index']:.3f}**.
        - **Module Cox is lower.** Pooled C-index
          **{module['Pooled_OOF_C_index']:.3f}**. The gene-level features
          discriminate better; the modules are useful for interpretation,
          not the best prediction.
        - **ER adds nothing.** Gene expression + ER reaches
          **{gene_er['Pooled_OOF_C_index']:.3f}**, essentially identical
          to gene expression alone. The signal is in the genes.
        - **Proliferation module:** HR **{darkgrey_hr:.2f}** per SD
          (p = {darkgrey_p:.3f}), but the proportional hazards assumption
          is violated (PH p = {darkgrey_ph:.3f}), so the HR is descriptive.
        - **The ceiling is still modest.** A C-index of
          **{gene['Pooled_OOF_C_index']:.2f}** is similar to the
          classifier’s AUC of about 0.65–0.70. Modeling time gives a more
          clinically meaningful target, but it does not create a stronger
          signal.
        - **Bottom line:** this is a research benchmark, not a clinical
          tool. External validation, calibration, and time-dependent AUC
          are the next steps.
        """
    )

    st.warning(
        "The survival model is not ready for clinical use. "
        "It requires external validation, calibration, and a clinically "
        "chosen risk threshold before any patient-facing application."
    )