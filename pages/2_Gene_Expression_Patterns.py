from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st


# --------------------------------------------------
# Data loading
# --------------------------------------------------
DATA_DIR = Path("data")

OVERALL_PATH = DATA_DIR / "gene_level_limma_results.csv"
ER_POS_PATH = DATA_DIR / "ER_positive_gene_level_limma_results.csv"
ER_NEG_PATH = DATA_DIR / "ER_negative_gene_level_limma_results.csv"


@st.cache_data
def load_csv(path: str) -> pd.DataFrame:
    return pd.read_csv(path)


def require_file(path: Path) -> None:
    if not path.exists():
        st.error(
            f"Missing `{path}`. Run the gene-level export cell in "
            "`analysis/03_exploratory_report.ipynb` to create the dashboard files."
        )
        st.stop()


for path in (OVERALL_PATH, ER_POS_PATH, ER_NEG_PATH):
    require_file(path)

de_results = load_csv(str(OVERALL_PATH))
er_positive = load_csv(str(ER_POS_PATH))
er_negative = load_csv(str(ER_NEG_PATH))
dashboard_dataset = load_csv("data/dashboard_dataset.csv")


# --------------------------------------------------
# Helpers
# --------------------------------------------------
def add_direction(df: pd.DataFrame) -> pd.DataFrame:
    """Add FDR significance, -log10(FDR), and expression direction."""
    out = df.copy()
    out["Significant"] = out["Adjusted_P_Value"] < 0.05
    out["Neg_Log10_FDR"] = -np.log10(
        out["Adjusted_P_Value"].clip(lower=1e-300)
    )
    out["Direction"] = np.select(
        [
            out["Significant"] & (out["Mean_Difference"] > 0),
            out["Significant"] & (out["Mean_Difference"] < 0),
        ],
        ["Higher in relapse", "Lower in relapse"],
        default="Not significant",
    )
    return out


def summarize_de(df: pd.DataFrame) -> dict:
    significant = df[df["Adjusted_P_Value"] < 0.05]
    return {
        "total": len(df),
        "significant": len(significant),
        "higher": int((significant["Mean_Difference"] > 0).sum()),
        "lower": int((significant["Mean_Difference"] < 0).sum()),
    }


def create_volcano_plot(
    df: pd.DataFrame,
    title: str,
    label_top: int = 5,
    height: int = 560,
):
    """Gene-level volcano plot using FDR-adjusted p-values."""
    plot_df = add_direction(df)

    hover_fields = {
        "Mean_Difference": ":.3f",
        "Adjusted_P_Value": ":.3e",
        "P_Value": ":.3e",
        "Direction": False,
        "Neg_Log10_FDR": False,
    }
    for extra_col in ("AveExpr", "t"):
        if extra_col in plot_df.columns:
            hover_fields[extra_col] = ":.2f"

    fig = px.scatter(
        plot_df,
        x="Mean_Difference",
        y="Neg_Log10_FDR",
        color="Direction",
        hover_name="Gene_Symbol",
        hover_data=hover_fields,
        color_discrete_map={
            "Higher in relapse": "#D95F59",
            "Lower in relapse": "#3182BD",
            "Not significant": "#C8CDD2",
        },
        category_orders={
            "Direction": [
                "Not significant",
                "Higher in relapse",
                "Lower in relapse",
            ]
        },
        title=title,
    )

    for trace in fig.data:
        if trace.name == "Not significant":
            trace.marker.size = 4
            trace.marker.opacity = 0.45
        else:
            trace.marker.size = 6
            trace.marker.opacity = 0.9

    fig.add_hline(
        y=-np.log10(0.05),
        line_dash="dash",
        line_color="#666666",
        annotation_text="FDR = 0.05",
        annotation_position="top left",
    )
    fig.add_vline(x=0, line_dash="dash", line_color="#666666")

    top_sig = plot_df[plot_df["Significant"]].nlargest(
        label_top, "Neg_Log10_FDR"
    )
    for _, row in top_sig.iterrows():
        fig.add_annotation(
            x=row["Mean_Difference"],
            y=row["Neg_Log10_FDR"],
            text=row["Gene_Symbol"],
            showarrow=True,
            arrowhead=0,
            ax=0,
            ay=-18,
            font=dict(size=10, color="#191919"),
            bgcolor="rgba(255,255,255,0.85)",
            borderpad=2,
        )

    fig.update_layout(
        template="plotly_white",
        height=height,
        title_x=0.01,
        legend_title_text="Expression direction",
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=1.02,
            xanchor="right",
            x=1,
        ),
        margin=dict(l=10, r=10, t=90, b=10),
        xaxis_title="Mean expression difference (log2; relapse − no relapse)",
        yaxis_title="−log10(FDR-adjusted p-value)",
    )
    return fig


def create_er_consistency_plot(
    overall_df: pd.DataFrame,
    er_pos: pd.DataFrame,
    er_neg: pd.DataFrame,
):
    """Compare ER+ and ER- effect sizes for genes significant in both overall and ER+."""
    overall_sig = overall_df.loc[
        overall_df["Adjusted_P_Value"] < 0.05, "Gene_Symbol"
    ]

    pos = er_pos[
        (er_pos["Adjusted_P_Value"] < 0.05)
        & (er_pos["Gene_Symbol"].isin(overall_sig))
    ][["Gene_Symbol", "Mean_Difference"]].rename(
        columns={"Mean_Difference": "ER_positive_logFC"}
    )

    neg = er_neg[["Gene_Symbol", "Mean_Difference"]].rename(
        columns={"Mean_Difference": "ER_negative_logFC"}
    )

    comparison = pos.merge(neg, on="Gene_Symbol", how="inner").dropna()

    if comparison.empty:
        return None, comparison, None

    r = comparison["ER_positive_logFC"].corr(
        comparison["ER_negative_logFC"]
    )
    same_direction = int(
        (
            (comparison["ER_positive_logFC"] > 0)
            == (comparison["ER_negative_logFC"] > 0)
        ).sum()
    )

    fig = px.scatter(
        comparison,
        x="ER_positive_logFC",
        y="ER_negative_logFC",
        hover_name="Gene_Symbol",
        title=f"ER+ vs ER− effect sizes for shared significant genes (r = {r:.2f})",
        labels={
            "ER_positive_logFC": "Mean difference in ER+ (log2)",
            "ER_negative_logFC": "Mean difference in ER− (log2)",
        },
    )
    fig.update_traces(
        marker=dict(size=6, color="#6A4CE2", opacity=0.75)
    )

    low = min(
        comparison["ER_positive_logFC"].min(),
        comparison["ER_negative_logFC"].min(),
    )
    high = max(
        comparison["ER_positive_logFC"].max(),
        comparison["ER_negative_logFC"].max(),
    )
    fig.add_shape(
        type="line",
        x0=low,
        y0=low,
        x1=high,
        y1=high,
        line=dict(color="#999999", dash="dash"),
    )
    fig.add_hline(y=0, line_color="#C8CDD2", line_width=1)
    fig.add_vline(x=0, line_color="#C8CDD2", line_width=1)
    fig.update_layout(
        template="plotly_white",
        height=480,
        title_x=0.01,
        margin=dict(l=10, r=10, t=70, b=10),
    )

    return fig, comparison, (r, same_direction)


# --------------------------------------------------
# Page header
# --------------------------------------------------
st.title("Gene Expression Patterns")

st.write(
    "Gene expression patterns can tell us about how the gene's abundance changes across relapsed patients versus relapse free patients. " \
    "It can help us understand which genes seem to be higher or lower in the relapsed groups, as well as by how much (direction and magnitude of change)."
)

with st.expander("About this analysis", expanded=False):
    st.markdown(
        """
        - **Unit of analysis:** gene-level expression after probe collapse.
        - **Method:** limma with empirical Bayes moderation and
          Benjamini–Hochberg FDR correction.
        - **Direction:** mean expression difference (relapse − no relapse).
        - **Significance:** FDR-adjusted p-value < 0.05.
        - ER-positive and ER-negative subgroup models are fit separately.
        """
    )


# --------------------------------------------------
# Relapse vs no relapse
# --------------------------------------------------
st.header("Relapse vs No Relapse")

summary = summarize_de(de_results)

plot_col, metrics_col = st.columns([2.6, 1], gap="large")

with plot_col:
    volcano = create_volcano_plot(
        de_results,
        "Differential expression: relapse vs no relapse",
        label_top=5,
    )
    st.plotly_chart(
        volcano,
        use_container_width=True,
        key="volcano_overall",
    )
    st.caption(
        "Horizontal dashed line: FDR = 0.05. "
        "Vertical dashed line: zero mean difference. "
        "Labels show the top five significant genes by FDR."
    )

with metrics_col:
    st.metric("Genes analyzed", f"{summary['total']:,}")
    st.metric("FDR-significant genes", f"{summary['significant']:,}")
    st.metric("Higher in relapse", f"{summary['higher']:,}")
    st.metric("Lower in relapse", f"{summary['lower']:,}")
    st.caption(
        "FDR < 0.05, Benjamini–Hochberg. "
        "Direction is based on the mean expression difference."
    )

    st.subheader("What does this mean?")

    st.write(
     "This volcano plot shows us that of the 181 genes seem to show significant change in the relapsed group, " \
     "with 138 of them being seen to be more highly expressed in the relapse group, "
     "and 43 of them being lower in the relapse group. " \
     )

with st.expander("View differential expression table", expanded=False):
    significant_only = st.checkbox(
        "Significant genes only",
        value=True,
        key="table_significant_only",
    )

    display_df = de_results.copy()
    if significant_only:
        display_df = display_df[
            display_df["Adjusted_P_Value"] < 0.05
        ]

    display_columns = [
        "Gene_Symbol",
        "Mean_Difference",
        "P_Value",
        "Adjusted_P_Value",
        "AveExpr",
        "t",
    ]
    display_columns = [
        col for col in display_columns if col in display_df.columns
    ]

    display_df = (
        display_df[display_columns]
        .sort_values("Adjusted_P_Value")
        .rename(
            columns={
                "Gene_Symbol": "Gene",
                "Mean_Difference": "Mean Difference (log2)",
                "P_Value": "Raw P-value",
                "Adjusted_P_Value": "Adjusted P-value",
                "AveExpr": "Average Expression",
                "t": "Moderated t",
            }
        )
    )

    st.caption(f"Showing {len(display_df):,} genes")
    st.dataframe(
        display_df,
        use_container_width=True,
        hide_index=True,
        column_config={
            "Mean Difference (log2)": st.column_config.NumberColumn(
                format="%.3f"
            ),
            "Raw P-value": st.column_config.NumberColumn(format="%.2e"),
            "Adjusted P-value": st.column_config.NumberColumn(
                format="%.4f"
            ),
            "Average Expression": st.column_config.NumberColumn(
                format="%.2f"
            ),
            "Moderated t": st.column_config.NumberColumn(format="%.2f"),
        },
    )


# --------------------------------------------------
# ER subgroup analysis
# --------------------------------------------------
st.divider()
st.header("Estrogen Receptor Subgroup Analysis")

st.write(
    "In Breast cancer, Estrogen Receptor (ER) status is one of the strongest drivers, " \
    "it can alter thousands of genes on its own. Here, I analyze the differential expression of the genes accounting for ER status."
)

st.write(
    "Differential expression was fit separately in ER-positive and "
    "ER-negative patients. The volcano plots below use the same FDR "
    "threshold and direction convention as the overall analysis."
)

er_pos_summary = summarize_de(er_positive)
er_neg_summary = summarize_de(er_negative)

er_col_pos, er_col_neg = st.columns(2, gap="large")

with er_col_pos:
    st.subheader("ER-positive patients (n=209)")
    er_pos_fig = create_volcano_plot(
        er_positive,
        "ER-positive: relapse vs no relapse",
        label_top=3,
        height=480,
    )
    st.plotly_chart(
        er_pos_fig,
        use_container_width=True,
        key="volcano_er_positive",
    )
    st.caption(
        f"{len(er_positive):,} genes · "
        f"{er_pos_summary['significant']:,} FDR-significant · "
        f"{er_pos_summary['higher']:,} higher in relapse · "
        f"{er_pos_summary['lower']:,} lower in relapse"
    )

with er_col_neg:
    st.subheader("ER-negative patients (n=77)")
    er_neg_fig = create_volcano_plot(
        er_negative,
        "ER-negative: relapse vs no relapse",
        label_top=3,
        height=480,
    )
    st.plotly_chart(
        er_neg_fig,
        use_container_width=True,
        key="volcano_er_negative",
    )
    st.caption(
        f"{len(er_negative):,} genes · "
        f"{er_neg_summary['significant']:,} FDR-significant · "
        f"{er_neg_summary['higher']:,} higher in relapse · "
        f"{er_neg_summary['lower']:,} lower in relapse"
    )

st.subheader("What does this mean?")

st.write(
    "This analysis shows 0 significant genes in ER- subgroup, which is a common and meaningful outcome. " \
    "A combination of factors could play a role in this. The groups small samples size (77 samples) could negatively impact its statistical power. " \
    "Additionally, ER- tumours tend to be highly heterogenous, individual gene signals could get diluted across the group." \
    "Lastly, ER- tumours tend to exhibit elevated baseline expressions compared to ER+. So when most tumours in a cohort share high baseline risk, " \
    "the gap between patients who relapsed versus patients who were relapse free may be narrower and harder to detect at the gene-level." \
    )

st.write(
    "We don't have to stop there with our analysis. We can take a look at the overall significant genes, "
    "and explore their direction and effect size within our two ER groups. The analysis below outlines their behaviour." \
    )

st.subheader("Consistency of effect sizes across ER subgroups")

consistency_fig, consistency_df, consistency_stats = (
    create_er_consistency_plot(de_results, er_positive, er_negative)
)

if consistency_fig is None:
    st.warning(
        "No shared significant genes were available for the ER consistency plot."
    )
else:
    r, same_direction = consistency_stats
    consistency_plot_col, consistency_text_col = st.columns(
        [1.5, 1], gap="large"
    )

    with consistency_plot_col:
        st.plotly_chart(
            consistency_fig,
            use_container_width=True,
            key="er_consistency_scatter",
        )

    with consistency_text_col:
        st.markdown(
            f"""
            **Genes compared:** {len(consistency_df):,}

            **Pearson correlation:** r = {r:.2f}

            **Same direction in ER−:** {same_direction:,} of {len(consistency_df):,}

            """
        )
        st.subheader("What does this mean?")

        st.write(
            "The effect sizes are broadly consistent across ER subgroups. " \
            "However, there are no FDR-significant genes in the ER− subgroup, " \
            "so this is evidence of directional consistency, not statistical significance"
            " in ER− patients." \
         )


# --------------------------------------------------
# Individual gene explorer
# --------------------------------------------------
# st.divider()
# st.header("Individual Gene Explorer")

# significant_genes_only = st.checkbox(
#     "Show FDR-significant genes only",
#     value=False,
#     key="gene_explorer_significant_only",
# )

# gene_source = de_results
# if significant_genes_only:
#     gene_source = de_results[
#         de_results["Adjusted_P_Value"] < 0.05
#     ]

# gene_options = sorted(
#     gene_source["Gene_Symbol"].dropna().unique().tolist()
# )

# selected_gene = st.selectbox(
#     "Select a gene",
#     options=gene_options,
#     key="gene_explorer_select",
# )

# gene_row = de_results.loc[
#     de_results["Gene_Symbol"] == selected_gene
# ].iloc[0]

# adjusted_p = gene_row["Adjusted_P_Value"]
# mean_difference = gene_row["Mean_Difference"]
# is_significant = adjusted_p < 0.05

# st.markdown(f"**Gene:** {selected_gene}")

# if is_significant:
#     st.success(
#         f"FDR-significant (adjusted p-value = {adjusted_p:.4e})"
#     )
# else:
#     st.info(
#         f"Not FDR-significant (adjusted p-value = {adjusted_p:.4e})"
#     )

# if mean_difference > 0:
#     direction = "Higher expression in the relapse group"
# elif mean_difference < 0:
#     direction = "Higher expression in the no-relapse group"
# else:
#     direction = "Equal mean expression between groups"

# st.markdown(f"**Direction:** {direction}")
# st.write(
#     f"**Mean expression difference:** {mean_difference:.3f} "
#     "(relapse − no relapse)"
# )
# st.caption(
#     "Significance is defined as a Benjamini–Hochberg adjusted p-value "
#     "below 0.05. Direction describes the difference in group means, "
#     "not a causal relationship."
# )

# if selected_gene not in dashboard_dataset.columns:
#     st.warning(
#         "This gene is not present in the dashboard expression matrix."
#     )
# else:
#     expression_df = dashboard_dataset[
#         ["Relapse", selected_gene]
#     ].rename(columns={selected_gene: "Expression"})

#     expression_df["Relapse Group"] = expression_df["Relapse"].map(
#         {0: "No relapse", 1: "Relapse"}
#     )

#     gene_fig = px.box(
#         expression_df,
#         x="Relapse Group",
#         y="Expression",
#         color="Relapse Group",
#         color_discrete_map={
#             "No relapse": "#3182BD",
#             "Relapse": "#D95F59",
#         },
#         points="all",
#         labels={
#             "Expression": "Gene expression (log2)",
#             "Relapse Group": "",
#         },
#     )
#     gene_fig.update_layout(
#         template="plotly_white",
#         height=450,
#         showlegend=False,
#         xaxis_title="",
#         yaxis_title="Gene expression (log2)",
#     )
#     st.plotly_chart(
#         gene_fig,
#         use_container_width=True,
#         key="gene_expression_box",
#     )