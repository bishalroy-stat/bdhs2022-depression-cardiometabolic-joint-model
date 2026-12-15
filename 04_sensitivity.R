## =====================================================================
## 04_sensitivity.R  -  Supplementary S3 (priors) and S4 (survey weights)
##   S3a prior predictive check (simulated in R from the priors)
##   S3b wider priors  : beta ~ N(0, 2.5), LKJ(1)
##   S3c tighter priors: beta ~ N(0, 0.5), LKJ(4)
##   S4  scaled-weight pseudo-posterior (weights scaled to mean 1)
##   S3d PHQ-9 as 3-category ordinal (0-4/5-9/>=10): checks that the correlations do not
##       depend on the Poisson-lognormal count assumption (zeros are under-predicted by it)
## =====================================================================
source("E:/new joint model/2022/00_config.R")
an <- readRDS(file.path(res_dir, "analytic.rds"))
if (TEST) { an <- subsample_test(an); n_warmup <- 300; n_sampling <- 300; n_chains <- 2 }
sink(file.path(res_dir, "04_output.txt"), split = TRUE, append = TRUE)

## ---- S3a prior predictive check (superseded by 04b; skipped if already saved) ----
if (!file.exists(file.path(res_dir, "prior_predictive.rds"))) {
set.seed(2026)
X <- make_X(an); N <- nrow(X); J <- n_distinct(an$v001); cl <- as.integer(factor(an$v001))
rlkj <- function(K, eta) { # onion-free simple sampler via accept-reject on random correlations
  repeat { A <- matrix(rnorm(K * K), K); S <- crossprod(A); R <- cov2cor(S)
           if (runif(1) < (det(R))^(eta - 1)) return(R) } }
sims <- replicate(200, {
  b <- matrix(rnorm(ncol(X) * 4, 0, 1), ncol(X), 4)
  s_u <- abs(rnorm(4)); Ru <- rlkj(4, 2); Re <- rlkj(4, 2)
  u <- MASS::mvrnorm(J, rep(0, 4), diag(s_u) %*% Ru %*% diag(s_u))
  sig <- c(abs(rnorm(1)), abs(rnorm(1)), 1, 1)
  e <- MASS::mvrnorm(N, rep(0, 4), diag(sig) %*% Re %*% diag(sig))
  eta <- X %*% b + u[cl, ]
  phq <- rpois(N, exp(pmin(rnorm(1, 1, 1.5) + eta[, 1] + e[, 1], 10)))
  cbp <- sort(rnorm(2, 0, 3)); cdm <- sort(rnorm(2, 0, 3))
  c(mean_phq = mean(phq), p_phq10 = mean(phq >= 10),
    p_htn = mean(eta[, 3] + e[, 3] > cbp[2]), p_dm = mean(eta[, 4] + e[, 4] > cdm[2]))
})
cat("#### S3a Prior predictive summaries (200 draws): median [2.5%, 97.5%]\n")
print(round(t(apply(sims, 1, quantile, c(0.5, 0.025, 0.975))), 3))
saveRDS(sims, file.path(res_dir, "prior_predictive.rds"))
}

## ---- S3b/S3c prior sensitivity, S4 weighted, S3d PHQ ordinal ------------------
## Resumable: a fit whose results/fit_<name>.rds already exists is skipped, so after a crash
## or restart just run this script again and only the missing fits are sampled.
fits <- list(
  prior_wide  = list("joint4.stan",  make_stan_data(an, 4, TRUE, prior_beta_sd = 2.5, lkj_eta = 1)),
  prior_tight = list("joint4.stan",  make_stan_data(an, 4, TRUE, prior_beta_sd = 0.5, lkj_eta = 4)),
  weighted    = list("joint4.stan",  make_stan_data(an, 4, TRUE, weighted = TRUE)),
  phq_ordinal = list("joint4o.stan", make_stan_data(an, 4, TRUE)))
for (nm in names(fits)) {
  if (file.exists(file.path(res_dir, paste0("fit_", nm, ".rds")))) { cat("Skipping", nm, "(already saved)\n"); next }
  f <- run_model(fits[[nm]][[1]], fits[[nm]][[2]], nm)
  ## short per-fit text report next to the fit file: results/04_<name>_output.txt
  sink(file.path(res_dir, paste0("04_", nm, "_output.txt")))
  cat("Fit:", nm, "| minutes:", f$minutes, "| divergences:", sum(f$diag$num_divergent),
      "| max Rhat:", round(max(f$summary$rhat, na.rm = TRUE), 3),
      "| min bulk ESS:", round(min(f$summary$ess_bulk, na.rm = TRUE)), "\n\n")
  print(f$summary %>% dplyr::filter(grepl("^R_[eu]\\[", variable)) %>%
          dplyr::filter(as.integer(substr(variable, 5, 5)) > as.integer(substr(variable, 7, 7))), n = 20)
  print(f$summary %>% dplyr::filter(variable %in% c("sig_phq", "sig_bmi") | grepl("^s_u|^c_", variable)), n = 20)
  sink()
}
sink()
