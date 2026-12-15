## =====================================================================
## 03c_check_cluster_corr.R  -  reviewer checks on the 03 results (joint4)
##   PART A (2-3 min): why do cluster-level BP-glucose (rho_u = -0.56) and BMI-glucose
##          correlations mix slowly, and is the negative cluster correlation real?
##   PART B (optional, ~4 h): refit joint4 with longer chains so that every parameter
##          meets Rhat < 1.01 and bulk/tail ESS > 400 (Vehtari et al. 2021).
##          Set LONG_REFIT <- TRUE to run it. It overwrites fit_joint4.rds, which 05 uses.
## =====================================================================
source("E:/new joint model/2022/00_config.R")
LONG_REFIT <- TRUE
an <- readRDS(file.path(res_dir, "analytic.rds"))
if (!LONG_REFIT) {   # Part A uses the saved first-run object; skipped during the refit
sink(file.path(res_dir, "03c_output.txt"), split = TRUE)

## ---- A1. cluster SDs and full convergence table ----------------------------------------
fo <- readRDS(file.path(res_dir, "cmdstanfit_joint4.rds"))
cat("\n#### A1. Cluster-level SDs (latent scale) and residual SDs\n")
print(fo$summary(variables = c("s_u", "sig_phq", "sig_bmi", "c_bp", "c_dm")), n = 20)
cat("\n#### Parameters failing Rhat >= 1.01 or ESS < 400 (excluding fixed diagonal of R)\n")
allp <- fo$summary(variables = c("a_phq", "a_bmi", "beta", "c_bp", "c_dm", "s_u", "sig_phq", "sig_bmi", "R_e", "R_u"))
print(allp %>% filter(!is.na(rhat), rhat >= 1.01 | ess_bulk < 400 | ess_tail < 400), n = 50)
cat("\nWoman-level latent errors (e_phq, zl_bp, zl_dm) are not checked here; check E-BFMI below.\n")
print(fo$diagnostic_summary())

## posterior dependence between R_u[4,3] and the cluster SDs (funnel-type geometry?)
dr <- fo$draws(variables = c("R_u[4,3]", "R_u[4,2]", "s_u[2]", "s_u[3]", "s_u[4]"), format = "draws_df")
cat("\nPosterior correlations among R_u[4,3], R_u[4,2] and the cluster SDs:\n")
print(round(cor(as.data.frame(dr)[, 1:5]), 2))
ggsave(file.path(res_dir, "FigS_pairs_Ru.png"),
       mcmc_pairs(fo$draws(variables = c("R_u[4,3]", "R_u[4,2]", "s_u[2]", "s_u[3]", "s_u[4]"))),
       width = 9, height = 9, dpi = 200)

## ---- A2. is the negative cluster BP-glucose association in the raw data? ---------------
cm <- an %>% group_by(v001) %>%
  summarise(n = n(), sbp = mean(sbp), dbp = mean(dbp), fpg = mean(fpg), bmi = mean(bmi),
            htn = mean(bp_cat == 3), dm = mean(dm_cat == 3), division = first(division), .groups = "drop")
wcor <- function(x, y, w) cov.wt(cbind(x, y), wt = w, cor = TRUE)$cor[1, 2]
cat("\n#### A2. Crude cluster-mean correlations (weighted by cluster size; n clusters =", nrow(cm), ")\n")
print(round(c(SBP_FPG = wcor(cm$sbp, cm$fpg, cm$n), DBP_FPG = wcor(cm$dbp, cm$fpg, cm$n),
              HTN_DM = wcor(cm$htn, cm$dm, cm$n), BMI_FPG = wcor(cm$bmi, cm$fpg, cm$n),
              BMI_SBP = wcor(cm$bmi, cm$sbp, cm$n)), 3))
cat("\nSame correlations WITHIN division (removes between-division differences, e.g. field teams):\n")
cmw <- cm %>% group_by(division) %>%
  mutate(across(c(sbp, dbp, fpg, bmi, htn, dm), ~ .x - weighted.mean(.x, n))) %>% ungroup()
print(round(c(SBP_FPG = wcor(cmw$sbp, cmw$fpg, cmw$n), HTN_DM = wcor(cmw$htn, cmw$dm, cmw$n),
              BMI_FPG = wcor(cmw$bmi, cmw$fpg, cmw$n)), 3))
cat("\nDivision means (are BP and glucose ranked in opposite order across divisions?):\n")
print(an %>% group_by(division) %>% summarise(n = n(), mean_sbp = mean(sbp), mean_fpg = mean(fpg),
                                              htn = mean(bp_cat == 3), dm = mean(dm_cat == 3)), n = 10)
cat("\nWoman-level crude correlation SBP-FPG:", round(cor(an$sbp, an$fpg), 3), "\n")

## ---- A3. influence: drop the 5% of clusters with the most extreme mean FPG ---------------
ext <- cm %>% mutate(z = abs(as.numeric(scale(fpg)))) %>% arrange(desc(z)) %>% slice_head(prop = 0.05)
cat("\n#### A3. Most extreme clusters by mean FPG (top 5%):\n"); print(ext %>% select(v001, n, fpg, sbp, division), n = 40)
cm2 <- cm %>% filter(!v001 %in% ext$v001)
cat("SBP-FPG cluster-mean correlation without them:", round(wcor(cm2$sbp, cm2$fpg, cm2$n), 3), "\n")

sink()
}

## ---- PART B: longer refit of the main model (only if LONG_REFIT <- TRUE) -----------------
if (LONG_REFIT) {
  n_warmup <- 2000; n_sampling <- 3500          # 4 x 3,500 = 14,000 draws (ESS ~1.75x the first run)
  ## add zero-proportion and variance of PHQ-9 to the observed PPC statistics
  obs <- readRDS(file.path(res_dir, "ppc_observed.rds"))
  obs$p_phq0 <- mean(an$phq == 0); obs$var_phq <- var(an$phq)
  saveRDS(obs, file.path(res_dir, "ppc_observed.rds"))
  sink(file.path(res_dir, "03c_partB_output.txt"), split = TRUE)
  f4 <- run_model("joint4.stan", make_stan_data(an, 4, corr = TRUE), "joint4")
  cat("\n#### Refit: parameters still failing Rhat >= 1.01 or ESS < 400\n")
  print(f4$summary %>% filter(!is.na(rhat), rhat >= 1.01 | ess_bulk < 400 | ess_tail < 400), n = 50)
  cat("\n#### Refit: correlations\n")
  print(f4$summary %>% filter(grepl("^R_[eu]\\[", variable)) %>%
          filter(as.integer(substr(variable, 5, 5)) > as.integer(substr(variable, 7, 7))), n = 20)
  cat("\n#### PPC (observed vs posterior predictive)\n"); print(unlist(obs))
  print(f4$summary %>% filter(grepl("^ppc_", variable)) %>% dplyr::select(variable, mean, `2.5%`, `97.5%`))
  sink()
}
