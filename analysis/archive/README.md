## Why this archive exists

The final project asks whether gene expression can predict breast cancer relapse in GSE2034, using three layers:

1. **Association** — limma differential expression, ER-stratified analysis, and WGCNA modules.
2. **Prediction** — nested cross-validated machine-learning models.
3. **Time** — Cox proportional hazards using the WGCNA module eigengenes.

Several exploratory branches were informative but did not fit the final 10-minute story. Rather than delete them, they are archived here with a short explanation of what they did, what they found, and what would be needed to promote them back into the main analysis.

The main analysis lives in:

- `analysis/01_rma_preprocessing.R`
- `analysis/02_preprocessing_data.ipynb`
- `analysis/03_exploratory_report.ipynb`
- `analysis/04_wgcna_survival.ipynb`
- `analysis/05_machine_learning.ipynb`

---

## Archive contents

```text
analysis/archive/
├── README.md
├── chromosomal_mapping/
│   └── 07_chromosomal_mapping.ipynb
├── supplemental_external_validation/
│   ├── 06_supplemental_data_for_enrichment.ipynb
│   ├── geo_series_matrix.py
│   └── MANIFEST.md
└── machine_learning_all_genes/
    └── 05_machine_learning_all_genes.ipynb

┌───────────────────────────────────┬───────────────────┬─────────────────────────────────────────────────────────┐
│              Folder               │      Status       │                      Why archived                       │
├───────────────────────────────────┼───────────────────┼─────────────────────────────────────────────────────────┤
│ chromosomal_mapping/              │ Exploratory,      │ No clear biological conclusion; probe-level exploratory │
│                                   │ descriptive       │  track, not the gene-level limma analysis               │
├───────────────────────────────────┼───────────────────┼─────────────────────────────────────────────────────────┤
│ supplemental_external_validation/ │ Exploratory,      │ Candidate cohorts identified but not harmonized or      │
│                                   │ future work       │ validated                                               │
├───────────────────────────────────┼───────────────────┼─────────────────────────────────────────────────────────┤
│ machine_learning_all_genes/       │ Superseded        │ Earlier all-gene/no-ER model; final model is the        │
│                                   │ baseline          │ variance-filtered, ER-adjusted notebook                 │
└───────────────────────────────────┴───────────────────┴─────────────────────────────────────────────────────────┘

---

1. Chromosomal mapping

File: chromosomal_mapping/07_chromosomal_mapping.ipynb

Question: Are relapse-associated genes clustered in specific genomic regions?

What was done:
- Mapped significant probes to GRCh38 coordinates through Entrez Gene IDs.
- Collapsed multiple probes per gene for visualization.
- Compared the genomic distribution of genes higher in relapse, higher in no relapse, and non-significant genes.

What was found:
- 7,397 genes were mapped.
- 141 genes were higher in relapse, 53 were higher in no relapse, and 1 showed conflicting probe directions.
- Relapse-associated genes were distributed across multiple chromosomes; no obvious cytogenetic hotspot was identified.

Why it is archived:
- The analysis is descriptive and does not change the final conclusions.
- It uses the probe-level exploratory track (data/differential_expression_results.csv), not the gene-level limma results (181 FDR-significant genes) used in the final narrative.
- A formal genomic clustering analysis would require gene-level results, a permutation test or spatial enrichment statistic, and a clear biological hypothesis.

Data requirements if rerun:
- data/genomic.gff — GRCh38 GFF3; not committed due to size.
- data/differential_expression_results.csv — probe-level DE results.
- data/gene_level_results_clean.csv — gene-level mapping table.

To promote it back into the main analysis:
- Rerun using the gene-level limma results.
- Add a formal test for genomic clustering (e.g., permutation of gene locations).
- Connect any clustering to a known biological mechanism; otherwise keep it as a descriptive appendix.

---

2. Supplemental external validation

Files:
- supplemental_external_validation/06_supplemental_data_for_enrichment.ipynb
- supplemental_external_validation/geo_series_matrix.py
- supplemental_external_validation/MANIFEST.md

Question: Are there independent GEO cohorts that could be used for external validation?

What was done:
- Searched for breast-cancer cohorts on the same platform (GPL96, Affymetrix HG-U133A).
- Parsed series-matrix files with geo_series_matrix.py.
- Reviewed platform, sample size, lymph-node status, ER availability, relapse/time endpoint, and treatment context.

Candidate cohorts identified:

┌───────────┬──────────┬─────────┬─────────────┬────────┬─────────────┬─────────────────┬─────────────────────────┐
│ Accession │ Platform │ Samples │ LN-negative │ Events │  ER status  │    Endpoint     │          Note           │
├───────────┼──────────┼─────────┼─────────────┼────────┼─────────────┼─────────────────┼─────────────────────────┤
│ GSE158309 │ GPL96    │ 461     │ 253         │ 53     │ Not         │ DMFS            │ Best-sized validation   │
│           │          │         │             │        │ available   │                 │ candidate               │
├───────────┼──────────┼─────────┼─────────────┼────────┼─────────────┼─────────────────┼─────────────────────────┤
│ GSE45255  │ GPL96    │ 139     │ 51          │ 7      │ Available   │ DFS             │ Small validation        │
│           │          │         │             │        │             │                 │ candidate               │
├───────────┼──────────┼─────────┼─────────────┼────────┼─────────────┼─────────────────┼─────────────────────────┤
│ GSE25066  │ GPL96    │ 508     │ —           │ —      │ Available   │ Neoadjuvant     │ Not comparable;         │
│           │          │         │             │        │             │ response        │ treatment confounded    │
└───────────┴──────────┴─────────┴─────────────┴────────┴─────────────┴─────────────────┴─────────────────────────┘

Additional cohorts explored: GSE16446, GSE6532 (GPL570/GPL96), GSE7390, GSE9195. See MANIFEST.md for the full list and accessions.

What was found:
- Several cohorts have near-complete probe overlap with GSE2034.
- None were harmonized, normalized to a common reference, or used to validate a locked model.
- No external validation was performed in this project.

Why it is archived:
- External validation is future work, not a current result.
- Raw series-matrix files are hundreds of megabytes and are not committed to Git.
- Pooling these cohorts into training would confound treatment, platform processing, and endpoint definitions. They should be used for validation, not augmentation.

Data requirements if rerun:
- Download the series-matrix files from GEO into data/supplemental/.
- The notebook expects files under data/supplemental/ relative to the original project root; adjust relative paths if running from the archive.
- geo_series_matrix.py is a parser for GEO series-matrix files and is not imported by the dashboard.

To promote it back into the main analysis:
- Lock the final model (feature selection and hyperparameters) on GSE2034.
- Harmonize probe IDs and expression scale across cohorts.
- Apply the locked model without refitting.
- Report discrimination (AUC/C-index) and calibration in the external cohort.
- Prefer GSE158309 for a first proof of concept; GSE45255 is too small (7 events) for a stable estimate.

---

3. All-genes machine-learning baseline

File: machine_learning_all_genes/05_machine_learning_all_genes.ipynb

What it is:
- An earlier nested cross-validation run using all 7,882 genes and no ER status.
- Models: linear SVM, RBF SVM, random forest, and elastic-net logistic regression.
- Metrics: ROC-AUC, PR-AUC, balanced accuracy, sensitivity, specificity.

What was found:
- Mean outer-fold AUC was approximately 0.65–0.67 across models.
- The hardcoded summary table in the notebook may not match the computed fold results; treat the notebook's computed outputs as the source of truth.

Why it is archived:
- Superseded by analysis/05_machine_learning.ipynb, which uses the top 3,000 most variable genes plus ER status and reaches a mean linear-SVM AUC of approximately 0.70.
- Kept as a baseline/ablation, not as a second final model.
- The archived notebook is not a controlled ablation: it differs from the final notebook in both variance filtering and ER inclusion. Do not attribute the performance difference to variance filtering alone without a controlled comparison.

To promote it back into the main analysis:
- Add a controlled 2×2 comparison: all genes vs top-3,000 variance, with vs without ER, using the same pipeline and folds.
- Report the difference with confidence intervals; do not overinterpret small differences.

---

4. geo_series_matrix.py

A small parser for GEO series-matrix files, used by the supplemental-data notebook. It:
- Reads the expression matrix and sample metadata.
- Aligns samples between expression and metadata.
- Returns dataframes for inspection.

It is not imported by the live dashboard. If you reuse it, check the relative paths and the GEO series-matrix format, which can vary across submissions.

---

Data availability

Raw data are not committed to this repository because of size. The following are available from GEO:

- GSE2034: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2034
- GPL96: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL96
- GRCh38 GFF3: https://www.ncbi.nlm.nih.gov/genome/guide/human/

Supplemental cohorts: see supplemental_external_validation/MANIFEST.md for accessions and download links.

Processed files needed by the main analysis and dashboard are kept under data/, including dashboard_dataset.csv and the WGCNA module eigengenes.

---

Dependencies

The archived notebooks use the same Python environment as the main project. Direct dependencies are listed in the root requirements.txt, including:

- pandas, numpy, scipy, scikit-learn
- matplotlib, seaborn, plotly
- statsmodels, python-limma (imported as pylimma)
- lifelines, PyWGCNA, gseapy

The R preprocessing script (analysis/01_rma_preprocessing.R) requires the Bioconductor packages affy and hgu133acdf:

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(c("affy", "hgu133acdf"))

---

Promoting an archived analysis

Before moving an archived analysis back into the main narrative, check:

1. Does it answer a stated research question?
2. Is it consistent with the gene-level analysis track?
3. Does it have a clear metric, chart, or comparison?
4. Is it robust to reasonable changes in preprocessing or model specification?
5. Does it fit the final story without displacing a stronger analysis?

If the answer to any of these is no, keep it in the archive or report it as a limitation/future step.

---

Contact

Author: Sara Nenada
Course: CIND820 — Data Analytics Project
Project: Gene Expression Analysis and Breast Cancer Relapse Prediction (GSE2034)
Main repository: https://github.com/saranenada-cell/GeneExpressionBreastCancerRelapse