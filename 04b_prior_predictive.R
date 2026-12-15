## =====================================================================
## 04b_prior_predictive.R  -  prior predictive check for all three prior settings
##   main  : beta ~ N(0, 1),   LKJ(2)   (used in the paper)
##   wide  : beta ~ N(0, 2.5), LKJ(1)
##   tight : beta ~ N(0, 0.5), LKJ(4)
## Runs in ~1-2 min, no Stan. Safe to run in a second R window while 04 is still sampling.
## Output: results/prior_predictive_all.rds (used by 05, sheet S3_prior_predictive)
## The PHQ-9 prior draws are also truncated to the possible range 0-27 for a second summary,
## because the Poisson-lognormal has no upper bound and its raw prior mean is dominated by
## a few extreme draws.
## =====================================================================
source("E:/new joint model/2022/00_config.R")
an <- readRDS(file.path(res_dir, "analytic.rds"))
sink(file.path(res_dir, "04b_output.txt"), split = TRUE)
set.seed(2026)
X <- make_X(an); N <- nrow(X); J <- n_distinct(an$v001); cl <- as.integer(factor(an$v001))
rlkj <- function(K, eta) {
  repeat { A <- matrix(rnorm(K * K), K); R <- cov2cor(crossprod(A))
           if (runif(1) < (det(R))^(eta - 1)) return(R) } }
sim_one <- function(beta_sd, eta) {
  b <- matrix(rnorm(ncol(X) * 4, 0, beta_sd), ncol(X), 4)
  s_u <- abs(rnorm(4)); Ru <- rlkj(4, eta); Re <- rlkj(4, eta)
  u <- MASS::mvrnorm(J, rep(0, 4), diag(s_u) %*% Ru %*% diag(s_u))
  sig <- c(abs(rnorm(1)), abs(rnorm(1)), 1, 1)
  e <- MASS::mvrnorm(N, rep(0, 4), diag(sig) %*% Re %*% diag(sig))
  lp <- X %*% b + u[cl, ]
  phq <- rpois(N, exp(pmin(rnorm(1, 1, 1.5) + lp[, 1] + e[, 1], 10)))
  cbp <- sort(rnorm(2, 0, 3)); cdm <- sort(rnorm(2, 0, 3))
  c(median_phq = median(phq), mean_phq_trunc27 = mean(pmin(phq, 27)), p_phq10 = mean(phq >= 10),
    p_phq0 = mean(phq == 0), p_htn = mean(lp[, 3] + e[, 3] > cbp[2]), p_dm = mean(lp[, 4] + e[, 4] > cdm[2]))
}
settings <- list(main = c(1, 2), wide = c(2.5, 1), tight = c(0.5, 4))
obs <- c(median_phq = median(an$phq), mean_phq_trunc27 = mean(an$phq), p_phq10 = mean(an$phq >= 10),
         p_phq0 = mean(an$phq == 0), p_htn = mean(an$bp_cat == 3), p_dm = mean(an$dm_cat == 3))
pp_all <- bind_rows(lapply(names(settings), function(s) {
  sims <- replicate(200, sim_one(settings[[s]][1], settings[[s]][2]))
  tibble(prior = s, stat = rownames(sims), observed = round(obs[rownames(sims)], 3),
         median = apply(sims, 1, median), q2.5 = apply(sims, 1, quantile, .025),
         q97.5 = apply(sims, 1, quantile, .975))
}))
print(pp_all %>% mutate(across(c(median, q2.5, q97.5), ~ round(.x, 3))), n = 30)
saveRDS(pp_all, file.path(res_dir, "prior_predictive_all.rds"))
cat("\nSaved: results/prior_predictive_all.rds\n")
sink()
