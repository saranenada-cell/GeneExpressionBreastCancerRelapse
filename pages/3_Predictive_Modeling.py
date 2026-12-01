from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

st.title("Predictive Modeling")

st.write(
    "Predictive modeling helps evaluate whether gene-expression patterns can distinguish patients " \
    "who are more likely to experience breast cancer relapse from those who are less likely to do so. " \
    "Beyond identifying individual genes associated with relapse, " \
    "these models combine multiple molecular features to estimate risk, " \
    "potentially supporting more personalized surveillance strategies and informing decisions about follow-up care. " \
    "By assessing how accurately relapse can be predicted from gene-expression data, " \
    "we can explore whether molecular profiles offer meaningful prognostic information beyond traditional clinical factors."
)


st.subheader("Predictive Models")

st.write(
    "Nested cross-validated models predicting relapse from gene expression. "
    "Metrics are mean values across the five outer folds; error bars show "
    "fold-to-fold variability.")

models = [
    (
        "Baseline",
        "Establishes a reference performance level to determine whether models learn meaningful patterns beyond a default prediction."
    ),
    (
        "Linear SVM",
        "Identifies linear patterns separating relapse groups and is well-suited to high-dimensional gene-expression data."
    ),
    (
        "RBF SVM",
        "Captures potentially nonlinear relationships between gene-expression patterns and relapse."
    ),
    (
        "Random Forest",
        "Captures nonlinear patterns and feature interactions using an ensemble of decision trees."
    ),
    (
        "Logistic Regression",
        "Provides a relatively interpretable model for estimating relapse probabilities from a combination of features."
    ),
]

cols = st.columns(5)

for col, (name, description) in zip(cols, models):
    with col:
        st.markdown(
            f""" 
            <div style="
                border: 1px solid #D3D3D3;
                border-radius: 10px;
                padding: 20px;
                min-height: 250px;
                height: 250px;
            ">
                <h4 style="margin-top: 0;">{name}</h4>
                <p>{description}</p>
            </div>
            """,
            unsafe_allow_html=True,
        )

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st


# --------------------------------------------------
# Data loading
# --------------------------------------------------
METRICS_PATH = Path("data/model_evaluation_metrics.csv")

MODEL_ORDER = [
    "Baseline",
    "Linear SVM",
    "RBF SVM",
    "Random Forest",
    "Logistic Regression",
]

METRICS = [
    "ROC-AUC",
    "PR-AUC",
    "Balanced Accuracy",
    "Sensitivity",
    "Specificity",
]

METRIC_HELP = {
    "ROC-AUC": (
        "Probability that a randomly chosen relapsed patient is ranked "
        "above a randomly chosen non-relapsed patient. 0.5 = chance."
    ),
    "PR-AUC": (
        "Precision–recall AUC, focused on the positive (relapse) class. "
        "The baseline is approximately the relapse prevalence (0.374)."
    ),
    "Balanced Accuracy": (
        "Average of sensitivity and specificity. 0.5 = chance under "
        "a balanced threshold."
    ),
    "Sensitivity": "Proportion of relapses detected (recall).",
    "Specificity": "Proportion of non-relapses correctly identified.",
}


@st.cache_data
def load_csv(path: str) -> pd.DataFrame:
    return pd.read_csv(path)


if not METRICS_PATH.exists():
    st.error(
        f"Missing `{METRICS_PATH}`. Run the model-metrics export cell "
        "in `analysis/05_machine_learning.ipynb` first."
    )
    st.stop()

metrics_df = load_csv(str(METRICS_PATH))

required_columns = {"Model", "Metric", "Mean", "SD"}
if not required_columns.issubset(metrics_df.columns):
    st.error(
        "The metrics file must contain Model, Metric, Mean, and SD columns."
    )
    st.stop()


# --------------------------------------------------
# Shape the metrics
# --------------------------------------------------
wide = (
    metrics_df.pivot(index="Model", columns="Metric", values="Mean")
    .reindex(MODEL_ORDER)[METRICS]
)

table_df = (
    wide.reset_index()
    .sort_values("ROC-AUC", ascending=False)
    .reset_index(drop=True)
)
table_df.insert(0, "Rank", np.arange(1, len(table_df) + 1))


# --------------------------------------------------
# Model notes
# --------------------------------------------------

with st.expander("Model notes and validation", expanded=False):
    st.markdown(
        """
        - **Cohort:** 286 lymph-node-negative patients; 107 relapses.
        - **Features:** top 3,000 most variable genes + ER status.
        - **Feature selection:** 100 ANOVA-selected genes inside each
          training fold.
        - **Validation:** nested 5-fold outer CV, 5-fold inner CV.
        - **Tuning:** hyperparameters selected by inner-fold ROC-AUC.
        - **Class imbalance:** `class_weight="balanced"` for all models.
        - **Baseline:** majority-class classifier; it never predicts relapse.
        - **Metrics:** ROC-AUC, PR-AUC, balanced accuracy, sensitivity,
          specificity.
        """
    )


# --------------------------------------------------
# Metric chart
# --------------------------------------------------
st.header("Model Evaluation")

selected_metric = st.radio(
    "Select a metric",
    options=METRICS,
    horizontal=True,
    index=0,
    key="metric_selector",
)

metric_df = (
    metrics_df[metrics_df["Metric"] == selected_metric]
    .set_index("Model")
    .reindex(MODEL_ORDER)
    .dropna()
)

chart_df = metric_df.reset_index().sort_values("Mean", ascending=True)
chart_df["Color"] = np.where(
    chart_df["Model"] == "Baseline",
    "Baseline",
    "Model",
)

best_model = wide["ROC-AUC"].idxmax()
best = wide.loc[best_model]
runner_up = wide["ROC-AUC"].drop(best_model).idxmax()
baseline = wide.loc["Baseline"]

st.caption(
    f"Best {selected_metric}: **{best_model}** "
    f"({wide.loc[best_model, selected_metric]:.3f}). "
    f"{METRIC_HELP[selected_metric]}"
)

fig = px.bar(
    chart_df,
    x="Mean",
    y="Model",
    orientation="h",
    error_x="SD",
    text=chart_df["Mean"].map(lambda value: f"{value:.3f}"),
    color="Color",
    color_discrete_map={
        "Baseline": "#C8CDD2",
        "Model": "#257DE0",
    },
    labels={
        "Mean": selected_metric,
        "Model": "",
    },
    title=f"{selected_metric} by model",
)

fig.update_traces(
    textposition="outside",
    cliponaxis=False,
    marker_line_width=0,
)
fig.update_layout(
    template="plotly_white",
    height=410,
    showlegend=False,
    title_x=0.01,
    margin=dict(l=10, r=20, t=60, b=10),
)

xmax = max(
    0.8,
    (chart_df["Mean"] + chart_df["SD"]).max() + 0.05,
)
fig.update_xaxes(range=[0, xmax], tickformat=".2f")

st.plotly_chart(
    fig,
    use_container_width=True,
    key="model_metric_chart",
)

st.caption(
    "Bars show the mean across the five outer folds; error bars show "
    "±1 SD across folds. The gray bar is the majority-class baseline."
)


# # --------------------------------------------------
# # Summary table
# # --------------------------------------------------
# st.header("Model Comparison Table")

# st.dataframe(
#     table_df,
#     use_container_width=True,
#     hide_index=True,
#     column_config={
#         "Rank": st.column_config.NumberColumn(format="%d"),
#         "ROC-AUC": st.column_config.ProgressColumn(
#             format="%.3f",
#             min_value=0.0,
#             max_value=1.0,
#         ),
#         "PR-AUC": st.column_config.ProgressColumn(
#             format="%.3f",
#             min_value=0.0,
#             max_value=1.0,
#         ),
#         "Balanced Accuracy": st.column_config.ProgressColumn(
#             format="%.3f",
#             min_value=0.0,
#             max_value=1.0,
#         ),
#         "Sensitivity": st.column_config.ProgressColumn(
#             format="%.3f",
#             min_value=0.0,
#             max_value=1.0,
#         ),
#         "Specificity": st.column_config.ProgressColumn(
#             format="%.3f",
#             min_value=0.0,
#             max_value=1.0,
#         ),
#     },
# )

# st.caption(
#     "Values are mean metrics across the five outer folds. "
#     "Progress bars are scaled from 0 to 1. "
#     "The table is sorted by ROC-AUC."
# )

# with st.expander("Fold-to-fold variability (mean ± SD)", expanded=False):
#     variability = metrics_df.copy()
#     variability["Mean ± SD"] = variability.apply(
#         lambda row: f"{row['Mean']:.3f} ± {row['SD']:.3f}",
#         axis=1,
#     )
#     variability_wide = (
#         variability.pivot(
#             index="Model",
#             columns="Metric",
#             values="Mean ± SD",
#         )
#         .reindex(MODEL_ORDER)[METRICS]
#     )
#     st.dataframe(
#         variability_wide,
#         use_container_width=True,
#     )


# --------------------------------------------------
# What this means
# --------------------------------------------------
st.divider()

with st.container(border=True):
    st.header("What this means")

    missed = 1 - best["Sensitivity"]
    pr_gain = best["PR-AUC"] - baseline["PR-AUC"]

    st.markdown(
        f"""
        - **Discrimination is modest but above chance.** The baseline
          ROC-AUC is **{baseline['ROC-AUC']:.2f}**; the best model,
          **{best_model}**, reaches **{best['ROC-AUC']:.3f}**.
        - **{best_model}** is the strongest overall model in this run:
          balanced accuracy **{best['Balanced Accuracy']:.3f}**,
          sensitivity **{best['Sensitivity']:.3f}**,
          specificity **{best['Specificity']:.3f}**, and
          PR-AUC **{best['PR-AUC']:.3f}**.
        - **Sensitivity is the clinical bottleneck.** At the default
          threshold, the best model misses about **{missed:.0%}** of
          relapses. That is not acceptable for a clinical risk tool.
        - **PR-AUC improves over the baseline**, from
          **{baseline['PR-AUC']:.3f}** to **{best['PR-AUC']:.3f}**
          (+{pr_gain:.3f}), but the absolute performance remains modest.
        - **The models are close.** **{best_model}** is the best point
          estimate; **{runner_up}** is next. The difference is within the
          fold-to-fold variability, so I do not claim a reliable winner.
        - **ER status adds no value.** The ER-only model is essentially
          chance, and adding ER to the gene-expression model does not
          improve discrimination. The signal is in the genes.
        - **Bottom line:** this is a research benchmark, not a clinical
          tool. External validation, calibration, and a clinically chosen
          decision threshold are the next steps.
        """
    )

    st.warning(
        "These models are not ready for clinical use. "
        f"A model that misses about {missed:.0%} of relapses at the default "
        "threshold would require recalibration and external validation "
        "before any patient-facing application."
    )