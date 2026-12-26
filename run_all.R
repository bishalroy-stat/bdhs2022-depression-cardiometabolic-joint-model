## =====================================================================
## run_all.R  -  runs the whole analysis in order, in one call (resumable)
##
##   1. Set proj_dir in 00_config.R and keep TEST <- FALSE.
##   2. source("<your folder>/run_all.R")   (or set RUN_ALL_CONFIG to the path of 00_config.R)
##
## Steps: 01, 01b, 01c, 02, 02b, 02c, 04b, 03 (joint4, sep4, joint3), 03c Part A,
## 04 (wide/tight priors, weighted, PHQ-9 ordinal), 04c (non-pregnant), 05.
## A step finished earlier is skipped when the file is sourced again after a crash or
## restart (log: results/run_all_steps.csv; minutes per model: run_all_model_minutes.csv).
##
## Settings used for the paper:
##   * joint4 (main model): 4 chains x (2,000 warm-up + 3,500 draws). This replaces the
##     1,500 + 2,000 fit in 03_main_fit.R and the long refit in 03c Part B.
##   * sep4, joint3 and the 04 sensitivity fits: 1,500 + 2,000 (00_config.R).
##   * 04c (non-pregnant): 2,000 + 3,500.
##   * 03c Part A runs here from the compact fit_joint4.rds (03c_check_cluster_corr.R itself
##     expects the full cmdstan object, which run_model() does not save).
## Total run time on a Windows laptop: about 27 hours.
## =====================================================================
.RA <- new.env()
.RA$cfg <- Sys.getenv("RUN_ALL_CONFIG", "E:/new joint model/2022/00_config.R")
source(.RA$cfg)
if (isTRUE(TEST)) stop("TEST is TRUE in 00_config.R. Set TEST <- FALSE for the full run.")
.RA$code_dir  <- dirname(.RA$cfg)
.RA$res       <- res_dir
.RA$steplog   <- file.path(res_dir, "run_all_steps.csv")
.RA$modlog    <- file.path(res_dir, "run_all_model_minutes.csv")
.RA$say <- function(...) {
  msg <- paste0("[run_all ", format(Sys.time(), "%Y-%m-%d %H:%M"), "] ", paste0(...))
  message(msg); cat(msg, "\n", file = file.path(.RA$res, "run_all_log.txt"), append = TRUE)
}
.RA$close_sinks <- function() while (sink.number() > 0) sink()

## ---- 3. step runner -------------------------------------------------------------------------
.RA$done <- function() if (file.exists(.RA$steplog)) read.csv(.RA$steplog, stringsAsFactors = FALSE) else
  data.frame(step = character(), start = character(), end = character(), minutes = numeric())
.RA$log_model <- function(name) {   # minutes of a fit made in this rerun
  f <- file.path(.RA$res, paste0("fit_", name, ".rds")); if (!file.exists(f)) return(invisible())
  x <- readRDS(f); old <- if (file.exists(.RA$modlog)) read.csv(.RA$modlog, stringsAsFactors = FALSE) else NULL
  if (!is.null(old) && name %in% old$model) return(invisible())
  write.csv(rbind(old, data.frame(model = name, minutes = x$minutes,
                                  max_rhat = round(max(x$summary$rhat, na.rm = TRUE), 3),
                                  divergences = sum(x$diag$num_divergent))), .RA$modlog, row.names = FALSE)
}
.RA$step <- function(name, expr_fun) {
  if (name %in% .RA$done()$step) { .RA$say("Skip ", name, " (finished in this rerun)"); return(invisible()) }
  .RA$say("Start ", name); t0 <- Sys.time()
  ok <- tryCatch({ expr_fun(); TRUE }, error = function(e) { .RA$close_sinks(); .RA$say("FAILED ", name, ": ", conditionMessage(e)); FALSE })
  .RA$close_sinks()
  if (!ok) stop("Step ", name, " failed. Fix the problem and source run_all.R again; finished steps are skipped.")
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  write.csv(rbind(.RA$done(), data.frame(step = name, start = format(t0), end = format(Sys.time()), minutes = mins)),
            .RA$steplog, row.names = FALSE)
  .RA$say("Done ", name, " in ", mins, " min")
}
.RA$src <- function(file) function() { owd <- setwd(.RA$code_dir); on.exit(setwd(owd)); source(file.path(.RA$code_dir, file)) }
.RA$new_fit <- function(name) file.exists(file.path(.RA$res, paste0("fit_", name, ".rds")))  # fit already made by this run

## ---- 4. the steps -----------------------------------------------------------------------------
.RA$step("01_data_prepare",   .RA$src("01_data_prepare.R"))
.RA$step("01b_check_fasting", .RA$src("01b_check_fasting.R"))
.RA$step("01c_glucose_check", function() {      # 01c prints to the console only; keep a copy
  sink(file.path(.RA$res, "01c_glucose_check_output.txt"), split = TRUE); .RA$src("01c_glucose_check.R")() })
.RA$step("02_descriptive",    .RA$src("02_descriptive.R"))
.RA$step("02b_overdispersion", .RA$src("02b_overdispersion.R"))
.RA$step("02c_reviewer_checks", function() {     # 02c prints to the console only; keep a copy
  sink(file.path(.RA$res, "02c_output.txt"), split = TRUE); .RA$src("02c_reviewer_checks.R")() })
.RA$step("04b_prior_predictive", .RA$src("04b_prior_predictive.R"))

.RA$step("03_main_fit", function() {
  source(.RA$cfg)
  an <- readRDS(file.path(res_dir, "analytic.rds"))
  sink(file.path(res_dir, "03_output.txt"), split = TRUE, append = TRUE)
  cat("N =", nrow(an), "| clusters =", n_distinct(an$v001), "| TEST =", TEST, "\n")
  ## observed PPC statistics: 03 set + the two added in 03c Part B
  obs <- an %>% summarise(mean_phq = mean(phq), p_phq10 = mean(phq >= 10),
                          p_htn = mean(bp_cat == 3), p_dm = mean(dm_cat == 3),
                          p_htn_dm = mean(bp_cat == 3 & dm_cat == 3),
                          p_phq10_dm = mean(phq >= 10 & dm_cat == 3),
                          p_phq10_htn = mean(phq >= 10 & bp_cat == 3),
                          cor_bmi_htn = cor(log(bmi), bp_cat == 3))
  obs$p_phq0 <- mean(an$phq == 0); obs$var_phq <- var(an$phq)
  saveRDS(obs, file.path(res_dir, "ppc_observed.rds")); print(unlist(obs))
  ## main model once, at the 03c Part B settings
  if (!.RA$new_fit("joint4")) {
    n_warmup <<- 2000; n_sampling <<- 3500
    f4 <- run_model("joint4.stan", make_stan_data(an, 4, corr = TRUE), "joint4")
    source(.RA$cfg)                                   # back to 1,500 + 2,000 for the next models
    cat("\n#### joint4: parameters failing Rhat >= 1.01 or ESS < 400\n")
    print(f4$summary %>% filter(!is.na(rhat), rhat >= 1.01 | ess_bulk < 400 | ess_tail < 400), n = 50)
    cat("\n#### joint4: correlations\n")
    print(f4$summary %>% filter(grepl("^R_[eu]\\[", variable)) %>%
            filter(as.integer(substr(variable, 5, 5)) > as.integer(substr(variable, 7, 7))), n = 20)
    cat("\n#### PPC (observed vs posterior predictive)\n")
    print(f4$summary %>% filter(grepl("^ppc_", variable)) %>% dplyr::select(variable, mean, `2.5%`, `97.5%`))
  }
  .RA$log_model("joint4")
  if (!.RA$new_fit("sep4"))   run_model("joint4.stan", make_stan_data(an, 4, corr = FALSE), "sep4")
  .RA$log_model("sep4")
  if (!.RA$new_fit("joint3")) run_model("joint3.stan", make_stan_data(an, 3, corr = TRUE), "joint3")
  .RA$log_model("joint3")
})

.RA$step("03c_partA_checks", function() {   # 03c Part A (cluster-correlation checks); A1 from the compact fit
  source(.RA$cfg)
  an <- readRDS(file.path(res_dir, "analytic.rds"))
  f4 <- readRDS(file.path(res_dir, "fit_joint4.rds"))
  sink(file.path(res_dir, "03c_output.txt"), split = TRUE)
  cat("\n#### A1. Cluster-level SDs and residual SDs (compact fit)\n")
  print(f4$summary %>% filter(grepl("^s_u|^sig_|^c_bp|^c_dm", variable)), n = 20)
  cat("\n#### Parameters failing Rhat >= 1.01 or ESS < 400\n")
  print(f4$summary %>% filter(!is.na(rhat), rhat >= 1.01 | ess_bulk < 400 | ess_tail < 400), n = 50)
  print(f4$diag)
  dr <- as.data.frame(f4$draws)[, c("R_u[4,3]", "R_u[4,2]", "s_u[2]", "s_u[3]", "s_u[4]")]
  cat("\nPosterior correlations among R_u[4,3], R_u[4,2] and the cluster SDs:\n"); print(round(cor(dr), 2))
  cm <- an %>% group_by(v001) %>%
    summarise(n = n(), sbp = mean(sbp), dbp = mean(dbp), fpg = mean(fpg), bmi = mean(bmi),
              htn = mean(bp_cat == 3), dm = mean(dm_cat == 3), division = first(division), .groups = "drop")
  wcor <- function(x, y, w) cov.wt(cbind(x, y), wt = w, cor = TRUE)$cor[1, 2]
  cat("\n#### A2. Crude cluster-mean correlations (weighted by cluster size; n clusters =", nrow(cm), ")\n")
  print(round(c(SBP_FPG = wcor(cm$sbp, cm$fpg, cm$n), DBP_FPG = wcor(cm$dbp, cm$fpg, cm$n),
                HTN_DM = wcor(cm$htn, cm$dm, cm$n), BMI_FPG = wcor(cm$bmi, cm$fpg, cm$n),
                BMI_SBP = wcor(cm$bmi, cm$sbp, cm$n)), 3))
  cat("\nSame correlations WITHIN division:\n")
  cmw <- cm %>% group_by(division) %>%
    mutate(across(c(sbp, dbp, fpg, bmi, htn, dm), ~ .x - weighted.mean(.x, n))) %>% ungroup()
  print(round(c(SBP_FPG = wcor(cmw$sbp, cmw$fpg, cmw$n), HTN_DM = wcor(cmw$htn, cmw$dm, cmw$n),
                BMI_FPG = wcor(cmw$bmi, cmw$fpg, cmw$n)), 3))
  cat("\nDivision means:\n")
  print(an %>% group_by(division) %>% summarise(n = n(), mean_sbp = mean(sbp), mean_fpg = mean(fpg),
                                                htn = mean(bp_cat == 3), dm = mean(dm_cat == 3)), n = 10)
  cat("\nWoman-level crude correlation SBP-FPG:", round(cor(an$sbp, an$fpg), 3), "\n")
  ext <- cm %>% mutate(z = abs(as.numeric(scale(fpg)))) %>% arrange(desc(z)) %>% slice_head(prop = 0.05)
  cat("\n#### A3. Most extreme clusters by mean FPG (top 5%):\n"); print(ext %>% dplyr::select(v001, n, fpg, sbp, division), n = 40)
  cm2 <- cm %>% filter(!v001 %in% ext$v001)
  cat("SBP-FPG cluster-mean correlation without them:", round(wcor(cm2$sbp, cm2$fpg, cm2$n), 3), "\n")
})

.RA$step("04_sensitivity", function() {
  .RA$src("04_sensitivity.R")()
  for (nm in c("prior_wide", "prior_tight", "weighted", "phq_ordinal")) .RA$log_model(nm)
})
.RA$step("04c_sens_nonpregnant", function() { .RA$src("04c_sens_nonpregnant.R")(); .RA$log_model("nonpregnant") })
.RA$step("05_tables_figures", .RA$src("05_tables_figures.R"))

## ---- 5. summary --------------------------------------------------------------------------------
.RA$say("ALL STEPS FINISHED")
cat("\n#### Minutes per step\n"); print(.RA$done())
if (file.exists(.RA$modlog)) { cat("\n#### Minutes per model\n"); print(read.csv(.RA$modlog)) }
cat("\nTotal:", round(sum(.RA$done()$minutes) / 60, 1), "hours\n")
