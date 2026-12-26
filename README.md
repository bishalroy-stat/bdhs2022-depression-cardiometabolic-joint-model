# Depressive symptoms and cardiometabolic risk: Bayesian multivariate joint model (BDHS 2022)

Code for the paper:

> Roy B, Sutradhar B, Rahaman S, Hossain MS. *Residual correlations between depressive symptoms and cardiometabolic markers among ever-married women in Bangladesh: Bayesian joint modelling of the 2022 Demographic and Health Survey.*

The model jointly analyses four outcomes for 5,005 ever-married women aged 18–49 years in 674 clusters:

| Outcome | Likelihood |
|---|---|
| PHQ-9 depressive-symptom score | Poisson-lognormal (count) |
| Body mass index | Gaussian on standardised log BMI |
| Blood pressure (normal / prehypertension / hypertension) | Ordinal probit |
| Fasting glucose (normal / impaired fasting glucose / diabetes) | Ordinal probit |

Woman-level residuals and cluster random intercepts are both correlated (LKJ(2) priors). The model is fitted in Stan through cmdstanr.

## Data (not included)

This repository contains **no survey data**. The DHS Program does not allow its datasets to be redistributed.

1. Register at <https://dhsprogram.com/data/> and request access to the **Bangladesh DHS 2022**.
2. Download the Individual Recode (**BDIR81**) and Household Member Recode (**BDPR81**) in Stata format.
3. Put them in one folder, for example `E:/new joint model/2022/` containing `BDIR81DT/` and `BDPR81DT.zip`.

## Software

* R 4.4.2
* cmdstanr 0.8.0, with CmdStan 2.40.0
* Other R packages, installed automatically by `00_config.R`: haven, dplyr, tidyr, stringr, survey, posterior, ggplot2, openxlsx, bayesplot, mvord, ordinal, car, AER, lme4, MASS, scales, ragg

## How to run

1. Open `00_config.R` and set `proj_dir` to your data folder. Results are written to `proj_dir/results/`.
2. Easiest: `source("run_all.R")` runs every step below in order with the settings used for the paper (about 27 hours on a Windows laptop). It is resumable: if R stops, source it again and finished steps are skipped.
3. Or run the scripts one by one in this order. Each one sources `00_config.R`.

| Script | What it does | Approx. time* |
|---|---|---|
| `01_data_prepare.R` | Merge IR and PR files, define outcomes and covariates, build the complete-case sample (flow numbers for Fig. 1). Fasting status is taken from the glucose appointment at which the woman was tested (up to three appointments, `sb263a`–`sb263c`) | < 1 min |
| `01b_check_fasting.R` | Checks of the fasting rule, variable labels and codes, BP readings and glucose units | < 1 min |
| `01c_glucose_check.R` | Recomputes the official BDHS 2022 glucose table (FR386 Table 14.6.1) from `sb267g` and from `sb267`/18 to show which variable the report used | < 1 min |
| `02_descriptive.R` | Survey-weighted Tables 1–2, Rao–Scott tests | < 1 min |
| `02b_overdispersion.R` | PHQ-9 overdispersion test and collinearity (GVIF) checks | < 1 min |
| `02c_reviewer_checks.R` | Stratum check (v022 vs v023) and comparison of women with and without BP/glucose readings (Additional file 1: Table S1) | < 1 min |
| `03_main_fit.R` | Joint model, separate models (correlations fixed at 0) and three-outcome model | ~2.5–4 h per model |
| `03c_check_cluster_corr.R` | Checks of the cluster-level correlations (Part A) and the long main refit (Part B; `run_all.R` instead fits the main model once at these settings, 4 × 3,500 draws after 2,000 warm-up) | ~4 h |
| `04_sensitivity.R` | Wide and tight priors, weighted pseudo-posterior, PHQ-9 as ordinal | ~2.5–4.5 h per model |
| `04b_prior_predictive.R` | Prior predictive simulation | minutes |
| `04c_sens_nonpregnant.R` | Refit excluding pregnant and < 2 months postpartum women | ~4.5 h |
| `05_tables_figures.R` | Tables 3–4, supplementary tables (Excel) and all figures (PDF/TIFF/PNG, 600 dpi) | minutes |
| `run_all.R` | All of the above in one resumable call | ~27 h |

\*On a Windows laptop with 4 parallel chains.

The Stan programs (`joint4.stan`, `joint3.stan`, `joint4o.stan`) are written out from `00_config.R` into the results folder when the scripts run. Fixed seed: 2026.

## Licence

Code: MIT licence (see `LICENSE`).

## Citation

If you use this code, please cite the paper above and this repository: https://github.com/bishalroy-stat/bdhs2022-depression-cardiometabolic-joint-model

## Output to manuscript mapping

Excel sheets written by `05_tables_figures.R` and the tables and figures of Additional file 1:

| Output | Additional file 1 |
|---|---|
| `02c_reviewer_checks.R` console output (`02c_output.txt` when run through `run_all.R`) | Table S1 |
| sheet `S3_prior_predictive` (from `04b_prior_predictive.R`) | Table S2 |
| sheet `S3_prior_contraction` | Table S3 |
| sheet `S2c_ICC` | Table S4 |
| sheet `S2c_total_corr` | Table S5 |
| sheet `S1a_sep_vs_joint_coef` | Table S6 |
| sheet `S1b_PPC_sep_vs_joint` | Table S7 |
| sheets `S2_diagnostics`, `S2b_PHQ_overdispersion` | Table S8 |
| sheet `S3_S4_sensitivity_corr` | Table S9 |
| `FigS1_trace`, `FigS2_ppc`, `FigS3_sensitivity_correlations` | Figs S1–S3 |
