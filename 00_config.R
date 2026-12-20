## =====================================================================
## 00_config.R  -  paths, packages and shared helpers (sourced by every script)
## Put ALL pipeline files (00-05 .R) in one folder (Stan code is inside this file),
## set proj_dir below, and run scripts 01 -> 05 in order.
## =====================================================================
proj_dir <- "E:/new joint model/2022"           # folder with BDIR81DT/ and BDPR81DT.zip
code_dir <- proj_dir                              # where the .R and .stan files are
res_dir  <- file.path(proj_dir, "results"); dir.create(res_dir, showWarnings = FALSE)

## Survey weight: women's weight v005. BDHS 2022 measured BP/glucose in a fixed
## 8 of 45 households per cluster (FR386 sec 1.2/1.4), so the subsample weight is
## v005 x constant; DHS releases no separate biomarker weight (Script 01 lists
## weight-like variables). Scaling to mean 1 (make_stan_data) removes the constant.
weight_var <- "v005"

## MCMC settings. TEST = TRUE runs a quick check on ~160 clusters first.
TEST       <- FALSE  # FULL RUN (set TRUE for a quick test)
n_chains   <- 4
n_warmup   <- 1500
n_sampling <- 2000
adapt_delta_set <- 0.95   # raised after the test run (cluster-level correlations mixed slowly)

pkgs <- c("haven", "dplyr", "tidyr", "stringr", "survey", "posterior", "ggplot2",
          "openxlsx", "bayesplot", "mvord", "ordinal")
miss <- setdiff(pkgs, rownames(installed.packages()))
if (length(miss)) install.packages(miss)
if (!requireNamespace("cmdstanr", quietly = TRUE))
  install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
invisible(lapply(c(pkgs, "cmdstanr"), library, character.only = TRUE))
## MASS (loaded by mvord) and car mask dplyr verbs -> pin the dplyr versions
select <- dplyr::select; filter <- dplyr::filter; recode <- dplyr::recode
options(width = 150, tibble.width = Inf, dplyr.summarise.inform = FALSE)


## ---- Stan model code (kept inside R; written to the results folder) ----------
stan_joint4 <- r"---(
// =====================================================================
// Bayesian joint model of 4 mixed-type outcomes (BDHS 2022 women 18-49)
//   1 PHQ-9 score          : Poisson-lognormal (count, over-dispersed)
//   2 log BMI (standardised): Gaussian
//   3 BP status (3 cats)    : ordinal probit (latent, data augmentation)
//   4 glycaemic status (3)  : ordinal probit
// Dependence: woman-level latent residual correlation R_e (4x4)
//             cluster random intercepts with correlation R_u (4x4)
// Switches (data): corr_e / corr_u = 0 gives the "separate models" version,
//   weighted = 1 gives a scaled-weight pseudo-posterior, use_dist = 1 adds a
//   district level (3-level model), prior_beta_sd / lkj_eta for prior sensitivity.
// =====================================================================
functions {
  vector lower_b(vector cut, array[] int y, real big) {
    int N = size(y); vector[N] out;
    for (i in 1:N) out[i] = (y[i] == 1) ? -big : cut[y[i] - 1];
    return out;
  }
  vector upper_b(vector cut, array[] int y, real big) {
    int N = size(y); int K = rows(cut) + 1; vector[N] out;
    for (i in 1:N) out[i] = (y[i] == K) ? big : cut[y[i]];
    return out;
  }
}
data {
  int<lower=1> N;
  int<lower=1> J;
  int<lower=1> P;
  matrix[N, P] X;
  array[N] int<lower=1, upper=J> cl;
  array[N] int<lower=0> y_phq;
  vector[N] y_bmi;
  array[N] int<lower=1, upper=3> y_bp;
  array[N] int<lower=1, upper=3> y_dm;
  int<lower=0, upper=1> corr_e;
  int<lower=0, upper=1> corr_u;
  int<lower=0, upper=1> weighted;
  vector<lower=0>[N] w;
  int<lower=0, upper=1> use_dist;
  int<lower=1> D;
  array[N] int<lower=1, upper=D> dist;
  real<lower=0> prior_beta_sd;
  real<lower=0> lkj_eta;
}
transformed data {
  real big = 30;
  matrix[4, 4] I4 = diag_matrix(rep_vector(1, 4));
}
parameters {
  real a_phq;
  real a_bmi;
  matrix[P, 4] beta;
  ordered[2] c_bp;
  ordered[2] c_dm;
  vector<lower=0>[4] s_u;
  cholesky_factor_corr[4] L_u;
  matrix[4, J] z_u;
  vector<lower=0>[4] s_d;
  matrix[4, D] z_d;
  real<lower=0> sig_phq;
  real<lower=0> sig_bmi;
  cholesky_factor_corr[4] L_e;
  vector[N] e_phq;
  vector<lower=lower_b(c_bp, y_bp, big), upper=upper_b(c_bp, y_bp, big)>[N] zl_bp;
  vector<lower=lower_b(c_dm, y_dm, big), upper=upper_b(c_dm, y_dm, big)>[N] zl_dm;
}
transformed parameters {
  matrix[J, 4] u;
  matrix[D, 4] v;
  {
    matrix[4, 4] Lu = I4;
    if (corr_u == 1) Lu = L_u;
    u = (diag_pre_multiply(s_u, Lu) * z_u)';
  }
  if (use_dist == 1) v = (diag_matrix(s_d) * z_d)';
  else v = rep_matrix(0, D, 4);
}
model {
  matrix[N, 4] eta = X * beta;
  vector[N] m_phq = a_phq + eta[, 1] + u[cl, 1] + v[dist, 1];
  vector[N] m_bmi = a_bmi + eta[, 2] + u[cl, 2] + v[dist, 2];
  vector[N] m_bp  = eta[, 3] + u[cl, 3] + v[dist, 3];
  vector[N] m_dm  = eta[, 4] + u[cl, 4] + v[dist, 4];
  matrix[4, 4] Le = I4;
  matrix[4, 4] L_S;
  array[N] vector[4] r;
  if (corr_e == 1) Le = L_e;
  L_S = diag_pre_multiply([sig_phq, sig_bmi, 1, 1]', Le);
  for (i in 1:N)
    r[i] = [e_phq[i], y_bmi[i] - m_bmi[i], zl_bp[i] - m_bp[i], zl_dm[i] - m_dm[i]]';
  if (weighted == 1) {
    for (i in 1:N)
      target += w[i] * (multi_normal_cholesky_lpdf(r[i] | rep_vector(0, 4), L_S)
                        + poisson_log_lpmf(y_phq[i] | m_phq[i] + e_phq[i]));
  } else {
    r ~ multi_normal_cholesky(rep_vector(0, 4), L_S);
    y_phq ~ poisson_log(m_phq + e_phq);
  }
  // priors
  a_phq ~ normal(1, 1.5);
  a_bmi ~ normal(0, 1.5);
  to_vector(beta) ~ normal(0, prior_beta_sd);
  c_bp ~ normal(0, 3);
  c_dm ~ normal(0, 3);
  s_u ~ normal(0, 1);
  s_d ~ normal(0, 1);
  sig_phq ~ normal(0, 1);
  sig_bmi ~ normal(0, 1);
  L_u ~ lkj_corr_cholesky(lkj_eta);
  L_e ~ lkj_corr_cholesky(lkj_eta);
  to_vector(z_u) ~ std_normal();
  to_vector(z_d) ~ std_normal();
}
generated quantities {
  corr_matrix[4] R_e = I4;
  corr_matrix[4] R_u = I4;
  // posterior predictive summary statistics (compare with observed values in R)
  real ppc_mean_phq; real ppc_p_phq10; real ppc_p_htn; real ppc_p_dm;
  real ppc_p_htn_dm; real ppc_p_phq10_dm; real ppc_p_phq10_htn; real ppc_cor_bmi_htn;
  real ppc_p_phq0; real ppc_var_phq;
  if (corr_e == 1) R_e = multiply_lower_tri_self_transpose(L_e);
  if (corr_u == 1) R_u = multiply_lower_tri_self_transpose(L_u);
  {
    matrix[N, 4] eta = X * beta;
    matrix[4, 4] Le = I4;
    matrix[4, 4] L_S;
    vector[N] phq_r; vector[N] bmi_r; vector[N] htn_r; vector[N] dm_r;
    if (corr_e == 1) Le = L_e;
    L_S = diag_pre_multiply([sig_phq, sig_bmi, 1, 1]', Le);
    for (i in 1:N) {
      vector[4] eps = L_S * to_vector(normal_rng(rep_vector(0, 4), 1));
      real zb = eta[i, 3] + u[cl[i], 3] + v[dist[i], 3] + eps[3];
      real zd = eta[i, 4] + u[cl[i], 4] + v[dist[i], 4] + eps[4];
      phq_r[i] = poisson_log_rng(fmin(a_phq + eta[i, 1] + u[cl[i], 1] + v[dist[i], 1] + eps[1], 10));
      bmi_r[i] = a_bmi + eta[i, 2] + u[cl[i], 2] + v[dist[i], 2] + eps[2];
      htn_r[i] = zb > c_bp[2];
      dm_r[i]  = zd > c_dm[2];
    }
    ppc_mean_phq    = mean(phq_r);
    ppc_var_phq     = variance(phq_r);
    ppc_p_phq0      = 0;
    for (i in 1:N) ppc_p_phq0 += (phq_r[i] == 0) / (1.0 * N);
    ppc_p_htn       = mean(htn_r);
    ppc_p_dm        = mean(dm_r);
    ppc_p_htn_dm    = mean(htn_r .* dm_r);
    ppc_p_phq10_dm  = 0; ppc_p_phq10_htn = 0; ppc_p_phq10 = 0;
    for (i in 1:N) {
      ppc_p_phq10     += (phq_r[i] >= 10) / (1.0 * N);
      ppc_p_phq10_dm  += (phq_r[i] >= 10) * dm_r[i] / N;
      ppc_p_phq10_htn += (phq_r[i] >= 10) * htn_r[i] / N;
    }
    ppc_cor_bmi_htn = (mean(bmi_r .* htn_r) - mean(bmi_r) * mean(htn_r)) /
                      (sd(bmi_r) * sd(htn_r) + 1e-9);
  }
}
)---"

stan_joint3 <- r"---(
// =====================================================================
// Comparison model (Table 4): 3 outcomes without BMI
//   1 PHQ-9 (Poisson-lognormal), 2 BP status (ordinal probit), 3 glycaemic status (ordinal probit)
// Same structure and switches as joint4.stan.
// =====================================================================
functions {
  vector lower_b(vector cut, array[] int y, real big) {
    int N = size(y); vector[N] out;
    for (i in 1:N) out[i] = (y[i] == 1) ? -big : cut[y[i] - 1];
    return out;
  }
  vector upper_b(vector cut, array[] int y, real big) {
    int N = size(y); int K = rows(cut) + 1; vector[N] out;
    for (i in 1:N) out[i] = (y[i] == K) ? big : cut[y[i]];
    return out;
  }
}
data {
  int<lower=1> N;
  int<lower=1> J;
  int<lower=1> P;
  matrix[N, P] X;
  array[N] int<lower=1, upper=J> cl;
  array[N] int<lower=0> y_phq;
  array[N] int<lower=1, upper=3> y_bp;
  array[N] int<lower=1, upper=3> y_dm;
  int<lower=0, upper=1> corr_e;
  int<lower=0, upper=1> corr_u;
  int<lower=0, upper=1> weighted;
  vector<lower=0>[N] w;
  real<lower=0> prior_beta_sd;
  real<lower=0> lkj_eta;
}
transformed data {
  real big = 30;
  matrix[3, 3] I3 = diag_matrix(rep_vector(1, 3));
}
parameters {
  real a_phq;
  matrix[P, 3] beta;
  ordered[2] c_bp;
  ordered[2] c_dm;
  vector<lower=0>[3] s_u;
  cholesky_factor_corr[3] L_u;
  matrix[3, J] z_u;
  real<lower=0> sig_phq;
  cholesky_factor_corr[3] L_e;
  vector[N] e_phq;
  vector<lower=lower_b(c_bp, y_bp, big), upper=upper_b(c_bp, y_bp, big)>[N] zl_bp;
  vector<lower=lower_b(c_dm, y_dm, big), upper=upper_b(c_dm, y_dm, big)>[N] zl_dm;
}
transformed parameters {
  matrix[J, 3] u;
  {
    matrix[3, 3] Lu = I3;
    if (corr_u == 1) Lu = L_u;
    u = (diag_pre_multiply(s_u, Lu) * z_u)';
  }
}
model {
  matrix[N, 3] eta = X * beta;
  vector[N] m_phq = a_phq + eta[, 1] + u[cl, 1];
  vector[N] m_bp  = eta[, 2] + u[cl, 2];
  vector[N] m_dm  = eta[, 3] + u[cl, 3];
  matrix[3, 3] Le = I3;
  matrix[3, 3] L_S;
  array[N] vector[3] r;
  if (corr_e == 1) Le = L_e;
  L_S = diag_pre_multiply([sig_phq, 1, 1]', Le);
  for (i in 1:N) r[i] = [e_phq[i], zl_bp[i] - m_bp[i], zl_dm[i] - m_dm[i]]';
  if (weighted == 1) {
    for (i in 1:N)
      target += w[i] * (multi_normal_cholesky_lpdf(r[i] | rep_vector(0, 3), L_S)
                        + poisson_log_lpmf(y_phq[i] | m_phq[i] + e_phq[i]));
  } else {
    r ~ multi_normal_cholesky(rep_vector(0, 3), L_S);
    y_phq ~ poisson_log(m_phq + e_phq);
  }
  a_phq ~ normal(1, 1.5);
  to_vector(beta) ~ normal(0, prior_beta_sd);
  c_bp ~ normal(0, 3);
  c_dm ~ normal(0, 3);
  s_u ~ normal(0, 1);
  sig_phq ~ normal(0, 1);
  L_u ~ lkj_corr_cholesky(lkj_eta);
  L_e ~ lkj_corr_cholesky(lkj_eta);
  to_vector(z_u) ~ std_normal();
}
generated quantities {
  corr_matrix[3] R_e = I3;
  corr_matrix[3] R_u = I3;
  if (corr_e == 1) R_e = multiply_lower_tri_self_transpose(L_e);
  if (corr_u == 1) R_u = multiply_lower_tri_self_transpose(L_u);
}
)---"

stan_joint4o <- r"---(
// =====================================================================
// Sensitivity model: PHQ-9 as 3-category ORDINAL (0-4 / 5-9 / >=10, clinical cut-offs)
//   1 PHQ-9 category (ordinal probit)  2 log BMI (Gaussian)
//   3 BP status (ordinal probit)       4 glycaemic status (ordinal probit)
// Same woman-level R_e and cluster-level R_u as joint4; no count-distribution assumption,
// so zero-inflation / overdispersion of the PHQ score cannot drive the correlations.
// =====================================================================
functions {
  vector lower_b(vector cut, array[] int y, real big) {
    int N = size(y); vector[N] out;
    for (i in 1:N) out[i] = (y[i] == 1) ? -big : cut[y[i] - 1];
    return out;
  }
  vector upper_b(vector cut, array[] int y, real big) {
    int N = size(y); int K = rows(cut) + 1; vector[N] out;
    for (i in 1:N) out[i] = (y[i] == K) ? big : cut[y[i]];
    return out;
  }
}
data {
  int<lower=1> N;
  int<lower=1> J;
  int<lower=1> P;
  matrix[N, P] X;
  array[N] int<lower=1, upper=J> cl;
  array[N] int<lower=1, upper=3> y_phq_cat;
  vector[N] y_bmi;
  array[N] int<lower=1, upper=3> y_bp;
  array[N] int<lower=1, upper=3> y_dm;
  real<lower=0> prior_beta_sd;
  real<lower=0> lkj_eta;
}
transformed data {
  real big = 30;
}
parameters {
  real a_bmi;
  matrix[P, 4] beta;
  ordered[2] c_phq;
  ordered[2] c_bp;
  ordered[2] c_dm;
  vector<lower=0>[4] s_u;
  cholesky_factor_corr[4] L_u;
  matrix[4, J] z_u;
  real<lower=0> sig_bmi;
  cholesky_factor_corr[4] L_e;
  vector<lower=lower_b(c_phq, y_phq_cat, big), upper=upper_b(c_phq, y_phq_cat, big)>[N] zl_phq;
  vector<lower=lower_b(c_bp, y_bp, big), upper=upper_b(c_bp, y_bp, big)>[N] zl_bp;
  vector<lower=lower_b(c_dm, y_dm, big), upper=upper_b(c_dm, y_dm, big)>[N] zl_dm;
}
transformed parameters {
  matrix[J, 4] u = (diag_pre_multiply(s_u, L_u) * z_u)';
}
model {
  matrix[N, 4] eta = X * beta;
  matrix[4, 4] L_S = diag_pre_multiply([1, sig_bmi, 1, 1]', L_e);
  array[N] vector[4] r;
  for (i in 1:N)
    r[i] = [zl_phq[i] - eta[i, 1] - u[cl[i], 1],
            y_bmi[i] - a_bmi - eta[i, 2] - u[cl[i], 2],
            zl_bp[i] - eta[i, 3] - u[cl[i], 3],
            zl_dm[i] - eta[i, 4] - u[cl[i], 4]]';
  r ~ multi_normal_cholesky(rep_vector(0, 4), L_S);
  a_bmi ~ normal(0, 1.5);
  to_vector(beta) ~ normal(0, prior_beta_sd);
  c_phq ~ normal(0, 3);
  c_bp ~ normal(0, 3);
  c_dm ~ normal(0, 3);
  s_u ~ normal(0, 1);
  sig_bmi ~ normal(0, 1);
  L_u ~ lkj_corr_cholesky(lkj_eta);
  L_e ~ lkj_corr_cholesky(lkj_eta);
  to_vector(z_u) ~ std_normal();
}
generated quantities {
  corr_matrix[4] R_e = multiply_lower_tri_self_transpose(L_e);
  corr_matrix[4] R_u = multiply_lower_tri_self_transpose(L_u);
}
)---"

writeLines(stan_joint4, file.path(res_dir, "joint4.stan"))
writeLines(stan_joint3, file.path(res_dir, "joint3.stan"))
writeLines(stan_joint4o, file.path(res_dir, "joint4o.stan"))

## ---- helpers --------------------------------------------------------------
## covariate design matrix: 12 covariates, parity 0 / 1-2 / 3+
make_X <- function(d) {
  d$division <- relevel(d$division, ref = "Dhaka")      # Dhaka = reference division
  model.matrix(~ age_c + I(age_c^2) + edu + wealth + urban + division + parity_c +
                 working + media + pregnant + formerly + muslim + pregloss, data = d)[, -1]
}
## Stan data list
make_stan_data <- function(d, n_out = 4, corr = TRUE, weighted = FALSE,
                           prior_beta_sd = 1, lkj_eta = 2) {
  X <- make_X(d)
  lb <- log(d$bmi)
  w <- d[[weight_var]] / mean(d[[weight_var]])       # scaled to mean 1
  sd_list <- list(
    N = nrow(d), J = length(unique(d$v001)), P = ncol(X), X = X,
    cl = as.integer(factor(d$v001)),
    y_phq = as.integer(d$phq),
    y_phq_cat = as.integer(cut(d$phq, c(-Inf, 4, 9, Inf), labels = FALSE)), y_bp = as.integer(d$bp_cat), y_dm = as.integer(d$dm_cat),
    corr_e = as.integer(corr), corr_u = as.integer(corr), weighted = as.integer(weighted),
    w = as.vector(w), prior_beta_sd = prior_beta_sd, lkj_eta = lkj_eta)
  if (n_out == 4) sd_list <- c(sd_list, list(
    y_bmi = (lb - mean(lb)) / sd(lb), use_dist = 0L, D = 1L, dist = rep(1L, nrow(d))))
  sd_list
}
## sample a model and save a compact summary + the fit
## save_full = FALSE: the full CmdStan object holds every latent draw (about 3 x N values per
## draw) and can need several GB of RAM/disk; the compact fit_<name>.rds has all 05 needs.
run_model <- function(stan_file, data, name, seed = 2026, save_full = FALSE) {
  mod <- cmdstan_model(file.path(res_dir, stan_file))
  t0 <- Sys.time()
  fit <- mod$sample(data = data, chains = n_chains, parallel_chains = n_chains,
                    iter_warmup = n_warmup, iter_sampling = n_sampling,
                    seed = seed, adapt_delta = adapt_delta_set, refresh = 200)
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  vars <- c("a_phq", "a_bmi", "beta", "c_phq", "c_bp", "c_dm", "s_u", "sig_phq", "sig_bmi", "R_e", "R_u",
            grep("^ppc_", fit$metadata()$stan_variables, value = TRUE))
  vars <- intersect(vars, fit$metadata()$stan_variables)
  summ <- fit$summary(variables = vars, "mean", "sd",
                      ~quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk", "ess_tail")
  draws <- fit$draws(variables = intersect(c("R_e", "R_u", "beta", "s_u", "sig_phq", "sig_bmi"), vars), format = "draws_df")
  out <- list(name = name, minutes = mins, summary = summ, draws = draws,
              diag = fit$diagnostic_summary(), colnames_X = colnames(data$X))
  saveRDS(out, file.path(res_dir, paste0("fit_", name, ".rds")))
  if (save_full) fit$save_object(file.path(res_dir, paste0("cmdstanfit_", name, ".rds")))
  cat("\n[", name, "] finished in", mins, "min | max Rhat =",
      round(max(summ$rhat, na.rm = TRUE), 3), "| divergences =",
      sum(out$diag$num_divergent), "\n")
  invisible(out)
}
## test subsample (160 random clusters)
subsample_test <- function(d) { set.seed(2026); d[d$v001 %in% sample(unique(d$v001), 160), ] }
