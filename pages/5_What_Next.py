from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st


# --------------------------------------------------
# Data
# --------------------------------------------------
GENE_RESULTS_PATH = Path("data/gene_level_results_clean.csv")


@st.cache_data
def load_csv(path: str) -> pd.DataFrame:
    return pd.read_csv(path)


if not GENE_RESULTS_PATH.exists():
    st.error(
        f"Missing `{GENE_RESULTS_PATH}`. Run the gene-level mapping "
        "notebook or check the data folder."
    )
    st.stop()

gene_results = load_csv(str(GENE_RESULTS_PATH))


# --------------------------------------------------
# Page header
# --------------------------------------------------
st.title("What Next?")

st.write(
    "Exploratory directions that go beyond the current project: "
    "where the relapse-associated genes sit in the genome, what biology "
    "they represent, and what would be needed to make the predictive "
    "models more useful."
)

st.caption(
    "These are future directions and hypothesis-generating analyses, "
    "not current clinical results."
)


# --------------------------------------------------
# Chromosomal map
# --------------------------------------------------
st.header("Genomic Regions")

st.write(
    "The map below places genes with at least one relapse-associated probe "
    "on their GRCh38 chromosomal coordinates. It is a descriptive view of "
    "where the signal sits across the genome."
)

map_df = gene_results.copy()
map_df["Position_Mb"] = map_df["start"] / 1_000_000
map_df["Chromosome"] = map_df["Chromosome"].astype(str)

chromosome_order = [str(i) for i in range(1, 23)] + ["X", "Y"]

show_non_significant = st.checkbox(
    "Show non-significant genes",
    value=True,
    key="chromosome_show_nonsignificant",
)

if not show_non_significant:
    map_df = map_df[
        map_df["Expression_Category"] != "Not significant"
    ]

higher_count = int(
    (gene_results["Expression_Category"] == "Higher in relapse").sum()
)
lower_count = int(
    (gene_results["Expression_Category"] == "Higher in no relapse").sum()
)
conflicting_count = int(
    (gene_results["Expression_Category"] == "Conflicting directions").sum()
)
significant_count = higher_count + lower_count + conflicting_count

metric_cols = st.columns(4)
metric_cols[0].metric("Genes mapped", f"{len(gene_results):,}")
metric_cols[1].metric("Higher in relapse", f"{higher_count:,}")
metric_cols[2].metric("Higher in no relapse", f"{lower_count:,}")
metric_cols[3].metric("Conflicting directions", f"{conflicting_count:,}")

st.caption(
    f"{significant_count:,} genes have at least one significant probe. "
    "This map uses the probe-level exploratory track; the primary "
    "analysis uses gene-level limma results."
)

map_fig = px.scatter(
    map_df,
    x="Position_Mb",
    y="Chromosome",
    color="Expression_Category",
    hover_name="Gene_Symbol",
    hover_data={
        "Entrez_ID": True,
        "Chromosome": True,
        "Mean_Difference": ":.3f",
        "Adjusted_P_Value": ":.3e",
        "Significant_Probe_Count": True,
        "Position_Mb": ":.2f",
        "Expression_Category": False,
    },
    category_orders={
        "Chromosome": chromosome_order,
        "Expression_Category": [
            "Not significant",
            "Higher in relapse",
            "Higher in no relapse",
            "Conflicting directions",
        ],
    },
    color_discrete_map={
        "Higher in relapse": "#D95F59",
        "Higher in no relapse": "#3182BD",
        "Conflicting directions": "#6A4CE2",
        "Not significant": "#D9DEE3",
    },
    labels={
        "Position_Mb": "Genomic position (Mb, GRCh38)",
        "Chromosome": "Chromosome",
        "Expression_Category": "Expression category",
    },
)

for trace in map_fig.data:
    if trace.name == "Not significant":
        trace.marker.size = 3
        trace.marker.opacity = 0.25
    else:
        trace.marker.size = 7
        trace.marker.opacity = 0.85

map_fig.update_yaxes(
    categoryorder="array",
    categoryarray=chromosome_order[::-1],
)
map_fig.update_xaxes(range=[0, 250])
map_fig.update_layout(
    template="plotly_white",
    height=720,
    legend=dict(
        orientation="h",
        yanchor="bottom",
        y=1.02,
        xanchor="left",
        x=0,
    ),
    margin=dict(l=10, r=10, t=60, b=10),
)

st.plotly_chart(
    map_fig,
    use_container_width=True,
    key="chromosome_map",
)

st.subheader("What could be interesting to look into")

region_col_1, region_col_2 = st.columns(2, gap="large")

with region_col_1:
    with st.container(border=True):
        st.markdown(
            """
            #### Cytoband clustering

            Are the significant genes concentrated in known breast-cancer
            amplicons or cytobands, such as 1q, 8q, 11q13, 17q12, or 19q?
            A formal spatial enrichment or permutation test would be needed
            to distinguish real clustering from gene density and chromosome
            length.
            """
        )

    with st.container(border=True):
        st.markdown(
            """
            #### Copy-number confounding

            Expression changes can reflect DNA amplification or deletion
            rather than transcriptional regulation. Integrating copy-number
            data would help separate “more copies” from “more transcription.”
            """
        )

with region_col_2:
    with st.container(border=True):
        st.markdown(
            """
            #### ER subgroup regions

            Do ER-positive and ER-negative relapse signals sit in different
            genomic regions? A subgroup-specific map could show whether the
            shared signal is driven by different cytobands.
            """
        )

    with st.container(border=True):
        st.markdown(
            """
            #### Regulatory context

            Are the genes near enhancers, transcription-factor binding sites,
            or chromatin domains that suggest a common regulatory mechanism?
            This would require external regulatory annotations and a
            hypothesis-driven follow-up.
            """
        )

st.info(
    "The chromosomal map is descriptive. It does not test clustering, "
    "causality, or copy-number effects; those require formal spatial "
    "statistics and external data."
)


# --------------------------------------------------
# Enrichment analysis
# --------------------------------------------------
st.divider()
st.header("Enrichment Analysis")

st.write(
    "Enrichment analysis asks whether a gene list contains more genes from "
    "a biological pathway than expected by chance. It turns a list of genes "
    "into a testable biological hypothesis."
)

st.subheader("Questions enrichment could answer")

enrichment_col_1, enrichment_col_2 = st.columns(2, gap="large")

with enrichment_col_1:
    st.markdown(
        """
        - **Which pathways are enriched among the 181 relapse-associated
          genes?** Proliferation and cell-cycle pathways would be the
          expected signal.
        - **Do ER-positive and ER-negative signals enrich for different
          pathways?** ER+ may reflect estrogen-receptor biology; ER− may
          reflect basal, immune, or proliferation programs.
        - **Do the WGCNA modules correspond to known pathways?** The
          darkgrey module is already enriched for cell cycle and DNA
          replication; the whitesmoke module is less clear after background
          matching.
        """
    )

with enrichment_col_2:
    st.markdown(
        """
        - **Are there pathways with therapeutic relevance?** Cell-cycle
          checkpoints, ERBB2 signaling, and immune pathways could suggest
          targets or repurposing hypotheses.
        - **Which pathways are shared across ER subgroups?** Shared
          enrichment would support a common biology; divergent enrichment
          would support subgroup-specific mechanisms.
        - **Are there pathways that explain false positives or false
          negatives?** Enrichment of immune or stromal programs could
          reflect tissue composition rather than tumor-intrinsic biology.
        """
    )

st.subheader("Existing evidence from the WGCNA modules")

enrichment_evidence = pd.DataFrame({
    "Module": ["Darkgrey", "Whitesmoke"],
    "Genes": [871, 639],
    "Enrichment finding": [
        "24 significant GO Biological Process terms; cell cycle, DNA replication, mitosis",
        "0 significant terms after matching the 3,000-gene WGCNA background",
    ],
})

st.dataframe(
    enrichment_evidence,
    use_container_width=True,
    hide_index=True,
)

st.subheader("Planned enrichment workflow")

st.markdown(
    """
    1. **Define the gene list:** overall significant genes, ER+ genes,
       ER− genes, or module genes.
    2. **Choose a matched background:** all 7,882 genes, the 3,000 WGCNA
       input genes, or a platform-specific universe.
    3. **Run multiple databases:** GO Biological Process, Reactome, KEGG,
       and MSigDB Hallmark.
    4. **Use FDR control:** Benjamini–Hochberg adjusted p < 0.05.
    5. **Interpret cautiously:** enrichment is hypothesis-generating; it
       depends on the background and database, and it does not establish
       causality.
    """
)

st.markdown(
    "Useful resources: "
    "[Enrichr](https://maayanlab.cloud/Enrichr/), "
    "[Reactome](https://reactome.org/), "
    "[MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/)."
)

st.info(
    "A negative enrichment result is still informative. For example, the "
    "whitesmoke module had no significant terms after matching the WGCNA "
    "background, which suggests that its biology is less clear than the "
    "proliferation module."
)


# --------------------------------------------------
# Adding predictive power
# --------------------------------------------------
st.divider()
st.header("Adding Predictive Power")

st.write(
    "The current models reach AUC ≈ 0.65–0.70 and C-index ≈ 0.65. "
    "The next step is not a more complex classifier; it is better evidence, "
    "better calibration, and better features."
)

priority_col_1, priority_col_2, priority_col_3 = st.columns(3, gap="large")

with priority_col_1:
    with st.container(border=True):
        st.markdown(
            """
            #### Highest priority

            **External validation.** Apply a locked model to GSE158309 or
            GSE45255 after harmonization. This tests generalizability, not
            just internal fit.

            **Calibration and decision curves.** AUC is discrimination, not
            usefulness. Reliability plots, Brier score, and net benefit
            would show whether the probabilities are trustworthy.

            **Stable features.** Use stability selection, repeated CV, or
            pathway/module scores. The selected gene sets currently vary
            across folds.
            """
        )

with priority_col_2:
    with st.container(border=True):
        st.markdown(
            """
            #### Worth testing

            **Clinical covariates.** Age, grade, tumor size, and treatment
            context could add information, but they are limited in the
            current GSE2034 clinical file.

            **Threshold optimization.** Choose a threshold based on the
            cost of false negatives versus false positives and report
            sensitivity at a fixed specificity.

            **Time-dependent AUC.** Extend the Cox model with
            time-dependent discrimination and calibration.

            **Competing risks and time-varying effects.** Death without
            relapse and non-proportional hazards may matter.
            """
        )

with priority_col_3:
    with st.container(border=True):
        st.markdown(
            """
            #### Longer term

            **Multi-omics integration.** Copy number, methylation, and
            immune/stromal data could separate tumor-intrinsic signal from
            tissue composition.

            **Nonlinear or ensemble models.** Random survival forests or
            gradient boosting are worth testing as sensitivity analyses,
            but with 286 patients they are more likely to overfit.

            **Prospective or multi-cohort validation.** The strongest
            evidence would come from a locked model tested in an independent
            cohort with a prespecified endpoint.
            """
        )

st.subheader("What would move the needle most?")

st.markdown(
    """
    - **External validation** is the biggest credibility gain. A modest
      model that holds up in an independent cohort is more valuable than a
      slightly higher AUC that does not generalize.
    - **Calibration** is the biggest clinical-utility gain. A model that
      ranks patients well but gives unreliable probabilities cannot guide
      decisions.
    - **Better features** — pathway scores, copy-number context, or
      multi-omics — are more likely to add signal than a more complex model
      on the same 7,882 genes.
    """
)

st.caption(
    "This page is a roadmap, not a set of completed analyses. Each direction "
    "would need its own validation plan, data-access review, and reporting."
)