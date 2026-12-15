## =====================================================================
## 03_main_fit.R  -  main Bayesian models
##   M_joint4 : 4-outcome joint model (MAIN, Table 3, Fig 2-3)
##   M_sep4   : same model, R_e = R_u = I  (separate models; Supp S1)
##   M_joint3 : 3-outcome joint model without BMI (comparison, Table 4)
## Set TEST <- TRUE in 00_config.R for a quick check first (~10-20 min).
## Full run: several hours -> run overnight.
## =====================================================================
source("E:/new joint model/2022/00_config.R")
an <- readRDS(file.path(res_dir, "analytic.rds"))
if (TEST) { an <- subsample_test(an); n_warmup <- 300; n_sampling <- 300; n_chains <- 2 }
sink(file.path(res_dir, "03_output.txt"), split = TRUE)
cat("N =", nrow(an), "| clusters =", n_distinct(an$v001), "| TEST =", TEST, "\n")

## observed statistics for posterior predictive checks
obs <- an %>% summarise(mean_phq = mean(phq), p_phq10 = mean(phq >= 10),
                        p_htn = mean(bp_cat == 3), p_dm = mean(dm_cat == 3),
                        p_htn_dm = mean(bp_cat == 3 & dm_cat == 3),
                        p_phq10_dm = mean(phq >= 10 & dm_cat == 3),
                        p_phq10_htn = mean(phq >= 10 & bp_cat == 3),
                        cor_bmi_htn = cor(log(bmi), bp_cat == 3))
saveRDS(obs, file.path(res_dir, "ppc_observed.rds"))
print(obs)

f_joint4 <- run_model("joint4.stan", make_stan_data(an, 4, corr = TRUE),  "joint4")
f_sep4   <- run_model("joint4.stan", make_stan_data(an, 4, corr = FALSE), "sep4")
f_joint3 <- run_model("joint3.stan", make_stan_data(an, 3, corr = TRUE),  "joint3")

cat("\n#### Main model: residual (woman) and cluster correlations\n")
print(f_joint4$summary %>% filter(grepl("^R_[eu]\\[", variable)) %>%
        filter(as.integer(substr(variable, 5, 5)) > as.integer(substr(variable, 7, 7))), n = 20)
cat("\n#### Run times (min):", f_joint4$minutes, f_sep4$minutes, f_joint3$minutes, "\n")
sink()
