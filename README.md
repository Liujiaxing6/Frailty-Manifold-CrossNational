# Cross-National High-Dimensional Frailty Manifold Across Four International Aging Cohorts

Reproducible R analysis pipeline for deriving, externally validating, and biologically characterizing a continuous high-dimensional frailty manifold across **188,614 middle-aged and older adults** from four international longitudinal aging cohorts: **SHARE** (Europe), **HRS** (United States), **CHARLS** (China), and **ELSA** (United Kingdom).

---

## 1. Study Overview and Analytic Samples

* **Screened Baseline Population**: N = 219,047 participants across SHARE (n = 136,843), HRS (n = 36,529), CHARLS (n = 25,873), and ELSA (n = 19,802).
* **Analytic Baseline Cohort**: N = 188,614 participants with valid baseline bilateral handgrip measurement (SHARE: n = 128,588 across 29 countries; HRS: n = 26,087; CHARLS: n = 21,267; ELSA: n = 12,672). Participants excluded for missing baseline handgrip (n = 30,433) were accounted for via stabilized inverse probability weighting (IPW).
* **Manifold Derivation and Cross-Cohort Projection**:
  * A 2D discriminative dimensionality reduction tree (**DDRTree**, `monocle` v2) was derived in a random skeleton subset of SHARE (n = 15,000) using **19 harmonized phenotypic features** across 5 clinical domains: handgrip strength (2 items), mobility/physical function (6 items), basic activities of daily living (ADL, 5 items), instrumental ADL (IADL, 4 items), and episodic memory recall (2 items).
  * Chronic diseases, mortality outcomes, and blood biomarkers were strictly excluded from manifold derivation to prevent circularity.
  * Random forest models trained on the frozen SHARE manifold projected the remaining SHARE validation cohort (n = 113,588) and external cohorts (HRS, CHARLS, ELSA) into four clinically aligned states (**State 1** [healthiest] to **State 4** [most severe]) and an anchored continuous pseudotime scale (0-100).
* **Prognostic, Biomarker, and Longitudinal Validation Samples**:
  * **All-Cause Mortality**: N = 131,764 participants (27,030 deaths) with exact interview-to-death/censoring follow-up across SHARE (n = 86,051; 17,609 deaths), HRS (n = 25,102; 7,124 deaths), and CHARLS (n = 20,611; 2,297 deaths). ELSA (n = 11,562) was evaluated exclusively for incident chronic diseases because public ONS mortality linkage was truncated after 2012.
  * **Independent Blood Biomarker Validation**: N = 38,510 unique participants across the HRS 2016 Venous Blood Study (VBS, n = 9,672; Levine PhenoAge acceleration and 17 multi-pathway markers), HRS Dried Blood Spot (DBS, n = 21,852; 9,491 overlapping with VBS; 22,033 unique HRS participants), and CHARLS 16-item venous blood panel (n = 16,477).
  * **Three-Wave Within-Person Dynamics (RI-CLPM)**: N = 69,135 participants with >=3 longitudinal waves across SHARE (n = 46,289), HRS (n = 9,908), CHARLS (n = 7,329), and ELSA (n = 5,609).

---

## 2. Script Overview

* `00_setup_packages.R`: Installs and verifies required CRAN and Bioconductor packages (including `monocle` v2) and initializes local `data/` and `results/` folders.
* `01_data_harmonization_and_ipw.R`: Harmonizes the 19 core features, performs MICE (m = 1) imputation and age/sex residualization, computes stabilized IPW weights and covariate SMDs, extracts exact follow-up times, constructs the 38-item Rockwood FI (and 29-item no-disease FI), and extracts blood biomarker and >=3-wave wide tables.
* `02_manifold_derivation_and_topology.R`: Derives the SHARE DDRTree manifold, performs Moran's I spatial autocorrelation, 10% Gaussian perturbation ARI, external independent de novo DDRTree validation, strict zero-overlap 19-item external clinical profile concordance, frozen preprocessing sensitivity, and cross-cohort MICE (m = 5) Rubin's rules sensitivity.
* `03_mortality_and_fair_comparators.R`: Audits SHARE single-wave alive censoring and joint IPW, computes weighted Kaplan-Meier curves, 13-subgroup multivariable Cox and random-effects meta-analyses, 15 fair comparator models (with IJ and OOB bootstrap 95% CIs and 5-year NRI/IDI), within-FI stratification, frozen SHARE-coefficient 5-year external calibration, and 4-knot RCS trajectories.
* `04_competing_risks_loo_and_dca.R`: Runs IPW Fine-Gray competing-risk models (SHARE, HRS, CHARLS) and cause-specific/2012-censored analyses (ELSA) across 8 non-cancer chronic diseases, fair comparator benchmarking across 5 core diseases, true Leave-One-Domain-Out (LOO) DDRTree sensitivity, out-of-sample SHARE <75y 3-year survival DCA, and 97% HDR density-masked 2D mortality topography.
* `05_biomarker_validation.R`: Evaluates Levine (2018) PhenoAgeAccel and multi-pathway blood biomarkers in HRS 2016 VBS (dual-track), HRS DBS, and CHARLS 16-item venous blood across four nested adjustment models (M1, M2, M3b, M3) with component-substitution and State 4 vs. State 3 heterogeneity audits.
* `06_longitudinal_transitions_msm_mediation.R`: Projects all follow-up waves on frozen T0 scales, computes T0->T1 attrition disposition, Sankey transitions, longitudinal construct validity, 3-wave progression rates, exact-interval 16-state Landmark models with transition-history tests, fixed-scale time-varying Cox, 5-state continuous-time MSM, and exploratory strict-temporal HRS blood biomarker mediation.
* `07_clpn_and_riclpm_networks.R`: Fits 16 state-specific CLPNs with BH-FDR filtering and case-dropping CS(cor = 0.7) stability audits, and fits four-cohort 5-domain 3-wave stationary and unconstrained RI-CLPMs (`lavaan` MLR/FIML/IPW).

---

## 3. Data Availability & Access

Individual-level data from SHARE, HRS, CHARLS, and ELSA are restricted under cohort Data Use Agreements (DUAs) and are not redistributed in this repository. Qualified researchers can apply for data access through the official cohort portals and the Gateway to Global Aging Data:

1. **SHARE**: https://share-eric.eu/
2. **HRS**: https://hrs.isr.umich.edu/
3. **CHARLS**: https://charls.pku.edu.cn/
4. **ELSA**: https://www.elsa-project.ac.uk/
5. **Gateway to Global Aging Data**: https://g2aging.org/

After obtaining access, run `00_setup_packages.R` to create a local `data/` folder and place the harmonized cohort files (`share.RData`, `hrs.RData`, `hrs_bio_merged.RData`, `charls.RData`, `elsa.RData`) inside `data/` before executing scripts `01` through `07`.

---

## 4. Software Requirements & Execution Order

* **R version**: R >= 4.3.0 (tested on R 4.4.2).
* **Key dependency**: `monocle` v2.x (Bioconductor) is required for `DDRTree` reversed graph embedding.

Execute all scripts sequentially from the repository root directory:

```r
source("00_setup_packages.R")
source("01_data_harmonization_and_ipw.R")
source("02_manifold_derivation_and_topology.R")
source("03_mortality_and_fair_comparators.R")
source("04_competing_risks_loo_and_dca.R")
source("05_biomarker_validation.R")
source("06_longitudinal_transitions_msm_mediation.R")
source("07_clpn_and_riclpm_networks.R")
```

---

## 5. License

This codebase is released under the **MIT License**.