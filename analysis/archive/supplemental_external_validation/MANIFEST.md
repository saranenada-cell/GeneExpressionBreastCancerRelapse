# Supplemental GEO Cohorts — Manifest

## Purpose

This folder documents the GEO cohorts I explored as candidate external-validation datasets for the GSE2034 relapse project. The original idea was to increase the sample size beyond 286 patients; after reviewing the cohorts, I concluded that pooling heterogeneous datasets would confound treatment, platform, and endpoint differences. These cohorts are therefore **not used in the final analysis** and are retained as future external-validation candidates.

**No external validation was performed in this project.** The tables below describe what was parsed and what would be needed before validation.

---

## Status

| Item | Status |
|---|---|
| Candidate cohorts identified | Yes |
| Series matrices parsed | Yes, for the datasets listed below |
| Clinical metadata standardized | Partially |
| Probe overlap checked | Yes |
| Harmonization/normalization across cohorts | No |
| Locked model applied to an external cohort | No |
| External validation results | None |

---

## Quick summary

| Accession | Platform | Total samples | LN-negative with known relapse | Events | ER available | Endpoint | Treatment/context | Probe overlap | Validation potential |
|---|---|---|---|---|---|---|---|---|---|
| **GSE158309** | GPL96 | 461 | 253 | 53 | No | DMFS | Surgery; adjuvant treatment variable | 100% | Best-sized candidate; genes-only model only |
| **GSE45255** | GPL96 | 139 | 51 | 7 | Yes (32 ER+, 18 ER−) | DFS/DMFS | Varied; multiple hospitals | 99.93% | Small; sanity check only |
| **GSE25066** | GPL96 | 508 | 157 | 17 | Yes (104 ER+, 51 ER−) | DRFS | Neoadjuvant taxane-anthracycline | 100% | Not comparable; treatment-context sensitivity only |
| **GSE16446** | GPL570 | 120 | 52 | 10 | ER− only | DMFS | Context to check | 99.97% | ER− subgroup only; platform differs |
| **GSE6532 (GPL96)** | GPL96 | 327 | 59 | 8 | Yes (57 ER+, 2 ER−) | DMFS/RFS | Mixed/adjuvant context | 100% | Small; possible sample overlap |
| **GSE6532 (GPL570)** | GPL570 | 87 | 29 | 9 | All ER+ | DMFS | Mixed context | 99.97% | ER+ only; small; related to GPL96 series |
| **GSE9195** | GPL570 | 77 | 41 | 2 | All ER+ | DMFS | Context to check | ~99.97% | Too few events |
| **GSE7390** | GPL96/other | Not fully evaluated | — | — | — | — | TransBig 2006 | — | Round 2; incomplete |

**Raw candidate count:** 642 including GSE158309; 389 excluding GSE158309 (which lacks ER status). These are candidate counts, not usable validation sample sizes. Many cohorts have too few events, different platforms, treatment differences, or potential sample overlap.

---

## Dataset details

### GSE158309

- **Platform:** GPL96 (HG-U133A)
- **Samples:** 461
- **Values:** log2 frozen RMA signal
- **Treatment/context:** surgery; adjuvant treatment variable available; timeframe 1986–2000
- **Endpoint:** distant metastasis-free survival (`t.dmfs`, `e.dmfs`)
- **LN-negative candidates:** 253
- **Events:** 53 distant metastases; 200 relapse-free
- **ER status:** missing
- **Probe overlap with GSE2034:** 100% (22,283 probes)
- **Notes:**
  - Largest candidate cohort, and the most plausible first external-validation dataset.
  - ER status is missing, so it can validate a genes-only model, not an ER-adjusted model.
  - Treatment heterogeneity should be checked before using it as a clean validation cohort.

### GSE45255

- **Platform:** GPL96 (HG-U133A)
- **Samples:** 139
- **Values:** normalized log2 intensity
- **Treatment/context:** varied; samples derived from multiple hospitals, 1990–2002
- **Endpoint:** DFS/DMFS-related variables; check definitions
- **LN-negative with known relapse:** 51
- **Events:** 7 relapses; 44 relapse-free
- **ER status:** available (32 ER+, 18 ER−)
- **Probe overlap with GSE2034:** 99.93% (22,268 probes)
- **Notes:**
  - ER status makes it attractive for an ER-aware sanity check.
  - Only 7 events; an AUC/C-index estimate would have a very wide confidence interval.
  - Not suitable as a definitive validation cohort.

### GSE25066

- **Platform:** GPL96 (HG-U133A)
- **Samples:** 508
- **Values:** MAS5.0 signal intensity, log2 transformed and scaled to a reference distribution of 1,322 breast-cancer genes
- **Treatment/context:** neoadjuvant taxane-anthracycline chemotherapy
- **Endpoint:** distant relapse-free survival (`drfs_1_event_0_censored`, `drfs_even_time_years`)
- **LN-negative with known relapse:** 157
- **Events:** 17 relapses; 140 relapse-free
- **ER status:** available (104 ER+, 51 ER−; 2 indeterminate/missing)
- **Probe overlap with GSE2034:** 100% (22,283 probes)
- **Notes:**
  - Largest ER-available cohort, but treatment is neoadjuvant chemotherapy, so it is **not comparable** to the GSE2034 natural-history context.
  - Could be used only as a treatment-context sensitivity analysis, not as primary external validation.
  - The notebook markdown says “final total: 50; relapse: 7” for this dataset, but that text was copied from GSE45255. The computed output is **157 LN-negative / 17 events**; use the computed output.

### GSE16446

- **Platform:** GPL570 (HG-U133 Plus 2.0)
- **Samples:** 120
- **Values:** RMA normalized signal intensity plus gene median centering
- **Treatment/context:** ER-negative only; treatment context to check
- **Endpoint:** DMFS-related variables
- **LN-negative with known relapse:** 52
- **Events:** 10 relapses; 42 relapse-free
- **ER status:** ER-negative only
- **Probe overlap with GSE2034:** 99.97% (22,277 of 54,675 probes)
- **Notes:**
  - Useful only f
### GSE6532 (GPL96)

- **Platform:** GPL96 (HG-U133A)
- **Samples:** 327 in the GPL96 series
- **Values/context:** mixed; check GEO data-processing notes
- **Endpoint:** DMFS/RFS
- **LN-negative with known relapse:** 59
- **Events:** 8 relapses; 51 relapse-free
- **ER status:** 57 ER+, 2 ER−
- **Probe overlap with GSE2034:** 100% (22,283 probes)
- **Notes:**
  - Small event count.
  - GSE6532, GSE9195, and GSE7390 are likely related (same institution/consortium); check for sample overlap before treating them as independent cohorts.
  - Not a primary validation cohort.

### GSE6532 (GPL570)

- **Platform:** GPL570 (HG-U133 Plus 2.0)
- **Samples:** 87 in the GPL570 series
- **Endpoint:** DMFS
- **LN-negative with known relapse:** 29
- **Events:** 9 relapses; 20 relapse-free
- **ER status:** all ER+
- **Probe overlap with GSE2034:** 99.97% (22,277 of 54,675 probes)
- **Notes:**
  - ER+ only, small sample.
  - Related to th

- **Platform:** GPL570 (HG-U133 Plus 2.0)
- **Samples:** 77
- **Values:** appears gene-centered (negative and positive values), not raw log2; check scale before harmonization
- **Endpoint:** DMFS
- **LN-negative with known relapse:** 41
- **Events:** 2 relapses; 39 relapse-free
- **ER status:** all ER+
- **Probe overlap with GSE2034:** ~99.97%
- **Notes:**
  - Too few events for a stable validation estimate.
  - Likely related to GSE6532/GSE7390; check sample overlap.
  - Not a primary validation cohort.

### GSE7390 and Round 2

- **File:** `GSE7390_transbig2006affy_demo.txt`
- **Status:** loaded in the notebook’s “Round 2” section, but the notebook does not complete parsing, candidate counting, or evaluation.
- **Notes:**
  - TransBig 2006 cohort; likely related to GSE6532/GSE9195.
  - Treat as not yet evaluated.
  - Before use, confirm platform, sample count, endpoint, treatment context, and patient overlap with the other Guy’s/TransBig cohorts.

---

## Candidate totals

| Group | Raw candidates |
|---|---|
| GSE158309 (no ER) | 253 |
| GSE45255 | 51 |
| GSE6532 GPL570 | 29 |
| GSE9195 | 41 |
| **Total including GSE158309** | **642** |
| **Total excluding GSE158309** | **389** |

These are not usable validation sample sizes. Useful event counts are much smaller, and several cohorts are related or treatment-confounded.

---

## Known inconsistencies and caveats

1. **GSE25066 notebook text is wrong.** The markdown says “final total: 50; relapse: 7,” copied from GSE45255. The computed output is **157 LN-negative / 17 events**. Use the computed output.
2. **GSE45255 notebook text says 50; computed output is 51.** Use 51.
3. **GSE6532 has two platform series.** Do not combine the GPL96 and GPL570 series without checking patient overlap.
4. **GSE6532, GSE9195, and GSE7390 are likely related.** They may share samples from the same institution/consortium. Treat them as non-independent until proven otherwise.
5. **GSE9195 values look gene-centered**, not raw log2. Check the scale before harmonization.
6. **GSE158309 has no ER status.** It cannot validate an ER-adjusted model.
7. **GSE16446 is ER-negative only and uses GPL570.** It can validate the ER− subgroup only, and probe mapping is required.
8. **Treatment differences are substantial.** GSE25066 is neoadjuvant chemotherapy; GSE158309 includes an adjuvant-treatment variable; GSE45255 is multi-hospital with varied treatment. GSE2034’s treatment context should be checked against the original study before comparing.
9. **Raw candidate counts are not event counts.** GSE45255 has 7 events; GSE6532 GPL96 has 8; GSE9195 has 2. These are too small for stable AUC/C-index estimates.
10. **The notebook title says “enrichment,” but no samples were added.** These cohorts were evaluated for external validation, not p
## Data files and download links

The raw series-matrix files are **not committed** because of size. Expected filenames under `data/supplemental/`:

| Accession | Filename | GEO page |
|---|---|---|
| GSE158309 | `GSE158309_series_matrix.txt` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158309 |
| GSE45255 | `GSE45255_series_matrix.txt` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE45255 |
| GSE25066 | `GSE25066_series_matrix.txt` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25066 |
| GSE16446 | `GSE16446_series_matrix.txt` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16446 |
| GSE6532 (GPL96) | `GSE6532-GPL96_series_matrix.txt` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6532 |
| GSE6532 (GPL570) | `GSE6532-GPL570_series_matrix.txt` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6532 |
| GSE9195 | `GSE9195_series_matrix.txt` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE9195 |
| GSE7390 | `GSE7390_transbig2006affy_demo.txt` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE7390 |

Platform pages:

- GPL96: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL96
- GPL570: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570

Additional file `LUMINAL_demo.txt` is present in the data folder but was not evaluated in this notebook. It is not part of the candidate table.

---

## How to reproduce the parsing

1. Download the series-matrix files into `data/supplemental/` relative to the project root.
2. Open `supplemental_data_for_enrichment.ipynb`.
3. Adjust relative paths if running from the archive location; the notebook was written for the original `analysis/` location.
4. Use `geo_series_matrix.py` for parsing:

```python
import geo_series_matrix as geo

expression = geo.l

Available functions:

- load_expression_matrix(file_path) — extracts the matrix between !series_matrix_table_begin and !series_matrix_table_end.
- load_sample_metadata(file_path) — parses !Sample_* fields and sample characteristics.
- match_samples(expression, metadata) — aligns expression columns to sample IDs.
- standardize_clinical_metadata(metadata, column_map, value_maps, followup_to_months=1) — maps cohort-specific columns to Relapse, ER_status, Follow_up_months, and Lymph_node_status.
- review_clinical_metadata(metadata) — prints columns, missingness, and value counts.

Dependencies: pandas, numpy; no R required for this notebook.

---

What would be needed for external validation

Before using any cohort as external validation:

1. Choose the cohort for the question.
   - Genes-only model → GSE158309 is the best-sized candidate.
   - ER-aware sanity check → GSE45255, despite only 7 events.
   - ER− subgroup → GSE16446, with platform caveats.
   - Treatment-context sensitivity → GSE25066, with explicit acknowledgment that it is not comparable.
2. Download and parse the series matrix.
3. Map probes to the GSE2034 feature space; check overlap and ambiguous probes.
4. Harmonize expression scale (log2/RMA/MAS5/centering) to a common reference.
5. Lock the model — feature selection and hyperparameters fixed on GSE2034; no refitting on the external cohort.
6. Apply the locked model and report discrimination (AUC/C-index), calibration, and subgroup performance.
7. Check sample overlap among GSE6532/GSE9195/GSE7390 before treating them as independent.
8. Report limitations — event count, treatment differences, platform differences, missing ER, and wide confidence intervals.

Do not pool these cohorts into training. They are for validation, not augmentation.

---

Related files

- ../README.md — archive overview and rationale.
- analysis/05_machine_learning.ipynb — final prediction model.
- analysis/04_wgcna_survival.ipynb — WGCNA modules and Cox survival analysis.
- data/README.md — data availability and download instructions, if present.

---

Last updated: 2026-11-29