## =====================================================================
## 05_tables_figures.R  -  all tables (Excel) and figures (PNG)
##   Main:  Table 1-2 (from 02), Table 3 coefficients, Table 4 correlations
##          (Table 4 = joint4 woman-level, partial-given-BMI and cluster-level correlations)
##          Fig 1 flow chart, Fig 2 forest plot, Fig 3 correlation matrices, Fig S1 trace, Fig S2 PPC, Fig S3 sensitivity
##          (all figures: results/figures/, as PDF + TIFF 600 dpi + PNG 600 dpi)
##   Supp:  S1 separate vs joint, S2 MCMC diagnostics + PPC, S3 priors, S4 weighted
## =====================================================================
source("E:/new joint model/2022/00_config.R")
an   <- readRDS(file.path(res_dir, "analytic.rds"))
rd   <- function(n) readRDS(file.path(res_dir, paste0("fit_", n, ".rds")))
F    <- list(joint4 = rd("joint4"), sep4 = rd("sep4"), joint3 = rd("joint3"))
opt  <- c("prior_wide", "prior_tight", "weighted", "phq_ordinal", "nonpregnant")
for (n in opt) if (file.exists(file.path(res_dir, paste0("fit_", n, ".rds")))) F[[n]] <- rd(n)
t12  <- readRDS(file.path(res_dir, "tables_1_2.rds"))
flow <- readRDS(file.path(res_dir, "flow.rds"))
obs  <- readRDS(file.path(res_dir, "ppc_observed.rds"))
out_names <- c("Depressive symptoms (PHQ-9)", "BMI", "Blood pressure", "Glycaemic status")
sd_lbmi <- sd(log(an$bmi))
## readable covariate labels for Table 3 / Fig 2 (reference categories in the table note)
lab_cov <- function(x) {
  x <- sub("^I\\(age_c\\^2\\)$", "Age\u00b2 (centred at 30, per 10 years)", x)
  x <- sub("^age_c$", "Age (per 10 years, centred at 30)", x)
  x <- sub("^edu", "Education: ", x); x <- sub("^wealth", "Wealth: ", x)
  x <- sub("^division", "Division: ", x); x <- sub("^parity_c", "Parity: ", x)
  ## typographic labels to match the manuscript (factor levels in 01 stay "1-2"/"3+" so fitted column names still match)
  x <- sub("^Parity: 1-2$", "Parity: 1\u20132", x); x <- sub("^Parity: 3\\+$", "Parity: \u22653", x)
  x <- dplyr::recode(x, urban = "Urban residence", working = "Currently working", media = "Mass-media exposure",
                     pregnant = "Currently pregnant", formerly = "Formerly married", muslim = "Muslim",
                     pregloss = "Ever had pregnancy loss")
  x
}
## posterior probability, formatted so that 0/1 from finite draws are not reported as exact
fmt_pp <- function(x) { p <- mean(x > 0); ifelse(p > 0.999, ">0.999", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))) }
fmt <- function(m, l, u, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), m, l, u)

## ---- Table 3: coefficients of the main model --------------------------------
coef_tab <- function(fit) {
  s <- fit$summary %>% filter(grepl("^beta\\[", variable)) %>%
    mutate(p = as.integer(sub("beta\\[(\\d+),.*", "\\1", variable)),
           k = as.integer(sub(".*,(\\d+)\\]", "\\1", variable)),
           covariate = lab_cov(fit$colnames_X[p]), outcome = out_names[k])
  s %>% mutate(est = case_when(k == 1 ~ fmt(exp(mean), exp(`2.5%`), exp(`97.5%`)),          # IRR
                               k == 2 ~ fmt(100 * (exp(mean * sd_lbmi) - 1), 100 * (exp(`2.5%` * sd_lbmi) - 1),
                                            100 * (exp(`97.5%` * sd_lbmi) - 1), 1),           # % change in BMI
                               TRUE   ~ fmt(mean, `2.5%`, `97.5%`)))                          # probit beta
}
t3 <- coef_tab(F$joint4)
tab3 <- t3 %>% select(covariate, outcome, est) %>% tidyr::pivot_wider(names_from = outcome, values_from = est)
names(tab3)[-1] <- c("PHQ-9: IRR (95% CrI)", "BMI: % change (95% CrI)", "BP: probit beta (95% CrI)", "Glucose: probit beta (95% CrI)")
tab3_note <- c("Reference categories: no education; poorest; rural; Dhaka division; parity 0; not working; no mass-media exposure; not pregnant; currently married; non-Muslim; no pregnancy loss.",
               "IRR = incidence rate ratio of the PHQ-9 score; BMI effect = % change in BMI; BP and glucose = probit coefficients on the latent scale (positive = higher category).",
               "All estimates are posterior means (95% equal-tailed credible intervals) from the 4-outcome joint model with correlated woman- and cluster-level effects.")

## ---- Table 4: residual correlations from the main 4-outcome model (joint4 only) ------
## Why not 4-outcome vs 3-outcome: dropping BMI from a multivariate normal leaves the
## other correlations (marginally) unchanged, so that comparison cannot show "BMI explains"
## anything. The correct quantity is the PARTIAL correlation given BMI, computed per draw:
##   rho_ij.BMI = (r_ij - r_iB * r_jB) / sqrt((1 - r_iB^2) * (1 - r_jB^2))
## (identical to inverting the 3x3 sub-matrix {i, j, BMI} of R_e). Posterior summaries of
## this transformed quantity are valid because it is computed draw by draw.
## Outcome index: 1 = PHQ-9, 2 = BMI, 3 = BP, 4 = Glucose
## generic correlation summary (used for the S3/S4 sensitivity sheet)
corr_tab <- function(fit, names_k) {
  K <- length(names_k)
  d <- fit$draws
  bind_rows(lapply(c("R_e", "R_u"), function(R) bind_rows(unlist(lapply(2:K, function(i) lapply(1:(i - 1), function(j) {
    x <- d[[sprintf("%s[%d,%d]", R, i, j)]]
    tibble(level = ifelse(R == "R_e", "Woman (residual)", "Cluster"),
           pair = paste(names_k[j], "-", names_k[i]),
           `mean (95% CrI)` = fmt(mean(x), quantile(x, .025), quantile(x, .975)),
           `P(rho > 0)` = round(mean(x > 0), 3))
  })), recursive = FALSE))))
}
short4 <- c("PHQ-9", "BMI", "BP", "Glucose")
d4 <- F$joint4$draws
rget <- function(R, i, j) { if (i < j) { t <- i; i <- j; j <- t }; d4[[sprintf("%s[%d,%d]", R, i, j)]] }
summ <- function(x) fmt(mean(x), quantile(x, .025), quantile(x, .975))
pairs4 <- list(c(2, 3), c(2, 4), c(3, 4), c(1, 3), c(1, 4), c(1, 2))   # BMI-BP, BMI-Glu, BP-Glu, PHQ-BP, PHQ-Glu, PHQ-BMI
tab4 <- bind_rows(lapply(pairs4, function(pq) {
  i <- pq[1]; j <- pq[2]
  re <- rget("R_e", i, j); ru <- rget("R_u", i, j)
  if (!(2 %in% pq)) {
    riB <- rget("R_e", i, 2); rjB <- rget("R_e", j, 2)
    pr <- (re - riB * rjB) / sqrt((1 - riB^2) * (1 - rjB^2))
    pr_txt <- summ(pr); pr_p <- fmt_pp(pr)
  } else { pr_txt <- "—"; pr_p <- "—" }
  tibble(Pair = paste(short4[i], "–", short4[j]),
         `Woman-level rho (95% CrI)` = summ(re), `P(rho > 0)` = fmt_pp(re),
         `Woman-level partial rho | BMI (95% CrI)` = pr_txt, `P(partial > 0)` = pr_p,
         `Cluster-level rho (95% CrI)` = summ(ru), `P(rho_u > 0)` = fmt_pp(ru))
}))
tab4_note <- c("Woman-level rho: correlation of the residual (latent) errors after adjustment for the 12 covariates and cluster effects; for PHQ-9 this is the woman-level log-rate error of the Poisson-lognormal model, for BP and glucose the latent probit scale.",
               "Partial rho | BMI: woman-level correlation conditional on the BMI residual, computed for each posterior draw; not defined for pairs that include BMI.",
               "Cluster-level rho: correlation of the cluster random intercepts. P(rho > 0): posterior probability that the correlation is positive.",
               sprintf("Values are posterior means (95%% equal-tailed credible intervals) from %d chains x %s post-warm-up draws.",
                       length(unique(d4$.chain)), format(max(d4$.iteration), big.mark = ",")))
cat("\n#### Table 4 (joint4)\n"); print(as.data.frame(tab4))
## robustness note only (not a table): 3-outcome model correlations, expected to match joint4 marginals
if (!is.null(F$joint3)) {
  cat("\nRobustness note - 3-outcome model (no BMI), woman-level:\n")
  d3 <- F$joint3$draws
  for (pq in list(c(2, 3), c(1, 2), c(1, 3))) {   # in joint3: 1 = PHQ, 2 = BP, 3 = Glucose
    x <- d3[[sprintf("R_e[%d,%d]", max(pq), min(pq))]]
    cat(" ", c("PHQ-9", "BP", "Glucose")[pq[1]], "-", c("PHQ-9", "BP", "Glucose")[pq[2]], ":", summ(x), "\n")
  }
}

## ---- S1: separate vs joint ---------------------------------------------------------
s1a <- left_join(coef_tab(F$joint4) %>% select(variable, covariate, outcome, mean_joint = mean, sd_joint = sd),
                 coef_tab(F$sep4)   %>% select(variable, mean_sep = mean, sd_sep = sd), by = "variable") %>%
  mutate(diff = round(mean_joint - mean_sep, 3), sd_ratio = round(sd_joint / sd_sep, 3))
ppc <- function(fit) fit$summary %>% filter(grepl("^ppc_", variable)) %>%
  transmute(stat = sub("^ppc_", "", variable), pred = fmt(mean, `2.5%`, `97.5%`, 3))
s1b <- tibble(stat = names(obs), observed = round(unlist(obs), 3)) %>%
  left_join(ppc(F$joint4), by = "stat") %>% rename(joint = pred) %>%
  left_join(ppc(F$sep4), by = "stat") %>% rename(separate = pred)

## ---- S2: diagnostics -----------------------------------------------------------------
s2 <- bind_rows(lapply(F, function(f) tibble(model = f$name, minutes = f$minutes,
  max_rhat = round(max(f$summary$rhat, na.rm = TRUE), 3),
  min_ess_bulk = round(min(f$summary$ess_bulk, na.rm = TRUE)),
  min_ess_tail = round(min(f$summary$ess_tail, na.rm = TRUE)),
  divergences = sum(f$diag$num_divergent), max_treedepth_hits = sum(f$diag$num_max_treedepth))))

## ---- S2b: PHQ-9 extra-Poisson variation (Poisson-lognormal) --------------------------
## sig_phq = SD of the woman-level latent error on the log-rate scale.
## Marginal Var = mu + alpha*mu^2 with alpha = exp(sig^2) - 1 (same form as NB2), so alpha
## is directly comparable with the NB alpha from 02b. Quantiles transform monotonically.
s2b <- bind_rows(lapply(F, function(f) f$summary %>% filter(variable == "sig_phq") %>%
  transmute(model = f$name, sig_phq = fmt(mean, `2.5%`, `97.5%`),
            implied_alpha = fmt(exp(mean^2) - 1, exp(`2.5%`^2) - 1, exp(`97.5%`^2) - 1))))
od_file <- file.path(res_dir, "overdispersion.rds")
if (file.exists(od_file)) {
  od <- readRDS(od_file)
  s2b <- bind_rows(s2b, tibble(model = c("Poisson GLM: Pearson chi2/df", "NB GLM: alpha",
                                         "Cameron-Trivedi test p", "Raw variance/mean"),
    sig_phq = "", implied_alpha = c(sprintf("%.2f", od$pearson_disp), sprintf("%.2f", od$alpha_nb),
                                    format.pval(od$ct$p.value, digits = 3), sprintf("%.2f", od$raw$var_mean_ratio))))
}

## ---- S3 / S4: correlations across sensitivity fits -------------------------------------
sens <- bind_rows(lapply(intersect(c("joint4", opt), names(F)), function(n)
  corr_tab(F[[n]], short4) %>% mutate(model = n))) %>%
  select(model, level, pair, `mean (95% CrI)`) %>% tidyr::pivot_wider(names_from = model, values_from = `mean (95% CrI)`)
s3_prior_pred <- if (file.exists(file.path(res_dir, "prior_predictive_all.rds"))) {
  readRDS(file.path(res_dir, "prior_predictive_all.rds"))
} else if (file.exists(file.path(res_dir, "prior_predictive.rds"))) {
  pp <- readRDS(file.path(res_dir, "prior_predictive.rds"))
  tibble(stat = rownames(pp), median = apply(pp, 1, median), q2.5 = apply(pp, 1, quantile, .025),
         q97.5 = apply(pp, 1, quantile, .975)) } else tibble()

## ---- S2c: variance decomposition (ICC) and total residual correlation, joint4 -----------
## Reviewer check for the cluster-level correlations: a cluster correlation only matters in
## proportion to the cluster variance. Per draw:
##   ICC_k   = s_u[k]^2 / (s_u[k]^2 + sigma_k^2)     (latent scale; sigma = sig_phq, sig_bmi, 1, 1)
##   total_ij = (R_e[ij] sigma_i sigma_j + R_u[ij] s_i s_j) / sqrt((sigma_i^2 + s_i^2)(sigma_j^2 + s_j^2))
dv <- as.data.frame(F$joint4$draws)
if (!"s_u[1]" %in% names(dv))
  stop("fit_joint4.rds has no s_u draws: run 03c Part B (LONG_REFIT <- TRUE) with the updated 00_config.R first.")
sig_k <- cbind(dv$sig_phq, dv$sig_bmi, 1, 1)
su_k  <- sapply(1:4, function(k) dv[[sprintf("s_u[%d]", k)]])
icc <- su_k^2 / (su_k^2 + sig_k^2)
s2c_icc <- tibble(Outcome = short4, `Cluster SD (95% CrI)` = sapply(1:4, function(k) summ(su_k[, k])),
                  `Latent ICC (95% CrI)` = sapply(1:4, function(k) summ(icc[, k])))
s2c_tot <- bind_rows(lapply(pairs4, function(pq) {
  i <- pq[1]; j <- pq[2]; a <- max(i, j); b <- min(i, j)
  ce <- dv[[sprintf("R_e[%d,%d]", a, b)]] * sig_k[, i] * sig_k[, j]
  cu <- dv[[sprintf("R_u[%d,%d]", a, b)]] * su_k[, i] * su_k[, j]
  tot <- (ce + cu) / sqrt((sig_k[, i]^2 + su_k[, i]^2) * (sig_k[, j]^2 + su_k[, j]^2))
  tibble(Pair = paste(short4[i], "\u2013", short4[j]), `Woman-level covariance` = summ(ce),
         `Cluster-level covariance` = summ(cu), `Total residual correlation (95% CrI)` = summ(tot))
}))
cat("\n#### S2c ICC\n"); print(as.data.frame(s2c_icc)); cat("\n#### S2c total residual correlation\n"); print(as.data.frame(s2c_tot))

## ---- S3: prior contraction (how much the data dominate the prior), joint4 ---------------
## contraction = 1 - posterior var / prior var (Schad, Betancourt & Vasishth 2021);
## values near 1 mean the posterior is driven by the data, not the prior (beta prior SD = 1).
s3_contr <- F$joint4$summary %>% dplyr::filter(grepl("^beta\\[", variable)) %>%
  dplyr::mutate(k = as.integer(sub(".*,(\\d+)\\]", "\\1", variable)), contraction = 1 - sd^2 / 1^2) %>%
  dplyr::group_by(Outcome = out_names[k]) %>%
  dplyr::summarise(min_contraction = round(min(contraction), 3), median_contraction = round(median(contraction), 3),
                   max_post_sd = round(max(sd), 3), .groups = "drop")
cat("\n#### S3 prior contraction\n"); print(as.data.frame(s3_contr))

## ---- write Excel ---------------------------------------------------------------------
wb <- createWorkbook()
add <- function(name, x, note = NULL) {
  addWorksheet(wb, name); writeData(wb, name, x)
  if (!is.null(note)) writeData(wb, name, data.frame(Note = note), startRow = nrow(x) + 3, colNames = FALSE)
}
add("Table1", t12$tab1); add("Table2", t12$tab2); add("Table3_coefficients", tab3, tab3_note); add("Table4_correlations", tab4, tab4_note)
add("S1a_sep_vs_joint_coef", s1a); add("S1b_PPC_sep_vs_joint", s1b)
add("S2_diagnostics", s2); add("S2b_PHQ_overdispersion", s2b); add("S2c_ICC", s2c_icc); add("S2c_total_corr", s2c_tot); add("S3_S4_sensitivity_corr", sens); add("S3_prior_predictive", s3_prior_pred); add("S3_prior_contraction", s3_contr)
saveWorkbook(wb, file.path(res_dir, "tables_main_and_supplement.xlsx"), overwrite = TRUE)

## =====================================================================
## FIGURES - publication style (journal-ready)
##   One theme for every figure, colour-blind-safe colours, Arial/Helvetica,
##   sizes in mm for journal columns (single 85 mm, 1.5 col 120 mm, double 174 mm),
##   each figure saved as PDF (vector), TIFF (600 dpi, LZW) and PNG (600 dpi).
## =====================================================================
if (!requireNamespace("ragg", quietly = TRUE)) install.packages("ragg")
fig_dir <- file.path(res_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE)
if (!exists("base_family")) base_family <- if (.Platform$OS.type == "windows") "Arial" else "Helvetica"
ink  <- "#1f1f1f"; ink2 <- "#5c5c5c"; rule <- "#d9d9d9"
col_main <- "#1b64be"                      # one accent hue (blue) for highlighted marks
col_mute <- "#a6a6a6"                      # marks whose 95% CrI includes 0
div_lo <- "#1b64be"; div_mid <- "#f2f2f2"; div_hi <- "#c0392b"   # diverging pair, grey midpoint

theme_pub <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      text             = element_text(colour = ink),
      axis.text        = element_text(colour = ink, size = rel(0.95)),
      axis.title       = element_text(colour = ink, size = rel(1)),
      axis.line        = element_line(colour = ink, linewidth = 0.3),
      axis.ticks       = element_line(colour = ink, linewidth = 0.3),
      axis.ticks.length = unit(1.5, "pt"),
      panel.grid.major.x = element_line(colour = rule, linewidth = 0.25),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", size = rel(1), hjust = 0, margin = margin(b = 3)),
      strip.placement  = "outside",
      legend.title     = element_text(size = rel(0.95)),
      legend.text      = element_text(size = rel(0.9)),
      legend.key.size  = unit(3, "mm"),
      plot.caption     = element_text(colour = ink2, size = rel(0.85), hjust = 0, margin = margin(t = 6)),
      plot.caption.position = "plot",
      plot.margin      = margin(4, 6, 4, 4))
}
save_fig <- function(p, name, width_mm, height_mm) {
  f <- file.path(fig_dir, name)
  p <- p + theme(plot.background = element_rect(fill = "white", colour = NA))   # never transparent
  ggsave(paste0(f, ".pdf"), p, width = width_mm, height = height_mm, units = "mm", device = cairo_pdf, bg = "white")
  ggsave(paste0(f, ".tiff"), p, width = width_mm, height = height_mm, units = "mm", dpi = 600,
         device = ragg::agg_tiff, compression = "lzw", bg = "white")
  ggsave(paste0(f, ".png"), p, width = width_mm, height = height_mm, units = "mm", dpi = 600,
         device = ragg::agg_png, bg = "white")
  cat("Saved", name, "(.pdf .tiff .png)\n")
}
cri_lab <- function(x) gsub("-", "\u2212", sprintf("%.2f\n(%.2f, %.2f)", mean(x), quantile(x, .025), quantile(x, .975)))   # true minus sign

## ---- Fig 1: participant flow (STROBE) ------------------------------------------------------
fl <- flow %>% mutate(drop = dplyr::lag(n) - n) %>% dplyr::filter(is.na(drop) | drop > 0)
excl_text <- c("Ever-married women interviewed (IR)" = NA,
               "In households selected for BP/glucose testing" = "Household not selected for\nbiomarker subsample",
               "Aged 18-49" = "Aged 15–17 years\n(no biomarker measurement)",
               "Completed PHQ-9" = "PHQ-9 not completed",
               "BP and glucose measured" = "BP or glucose\nnot measured",
               "Fasted 8+ hours before glucose test" = "Not fasted \u2265 8 hours\nat the glucose visit",
               "Complete data on all outcomes and covariates (ANALYTIC SAMPLE)" = NA)
## last exclusion box: name the variables that were actually missing (saved by 01)
cc_miss <- attr(flow, "cc_missing")
cc_lab  <- c(bmi = "BMI", phq = "PHQ-9", age_c = "age", edu = "education", wealth = "wealth", working = "employment",
             media = "media exposure", pregnant = "pregnancy", formerly = "marital status", muslim = "religion",
             pregloss = "pregnancy loss", parity_c = "parity", division = "division", urban = "residence")
excl_text["Complete data on all outcomes and covariates (ANALYTIC SAMPLE)"] <-
  if (length(cc_miss) == 0) "Missing data" else
    paste0("Missing ", paste(ifelse(names(cc_miss) %in% names(cc_lab), cc_lab[names(cc_miss)], names(cc_miss)), collapse = ", "))
main_text <- c("Ever-married women interviewed (IR)" = "Ever-married women interviewed\nBDHS 2022",
               "In households selected for BP/glucose testing" = "Women in households selected\nfor biomarker testing",
               "Aged 18-49" = "Aged 18–49 years",
               "Completed PHQ-9" = "Completed PHQ-9",
               "BP and glucose measured" = "Blood pressure and\nglucose measured",   # fasting filter is the next step
               "Fasted 8+ hours before glucose test" = "Fasted \u2265 8 hours",
               "Complete data on all outcomes and covariates (ANALYTIC SAMPLE)" = "Analytic sample\n(complete outcome and covariate data)")
## stage of each kept step (PRISMA-style side bands)
stage_of <- c("Ever-married women interviewed (IR)" = "Survey",
              "In households selected for BP/glucose testing" = "Eligibility", "Aged 18-49" = "Eligibility",
              "Completed PHQ-9" = "Measurement", "BP and glucose measured" = "Measurement",
              "Fasted 8+ hours before glucose test" = "Measurement",
              "Complete data on all outcomes and covariates (ANALYTIC SAMPLE)" = "Analysis")
k  <- nrow(fl); gap <- 1.25
mb <- tibble(y = -(seq_len(k) - 1) * 2 * gap, title = main_text[fl$step],
             nlab = paste0("n = ", format(fl$n, big.mark = ",", trim = TRUE)),
             last = seq_len(k) == k, stage = stage_of[fl$step])
eb <- tibble(y = head(mb$y, -1) - gap, title = excl_text[fl$step[-1]],
             nlab = paste0("n = ", format(fl$drop[-1], big.mark = ",", trim = TRUE)))
bw <- 3.0; bh <- 0.95; ew <- 2.4; eh <- 0.85; ex <- 3.4; sx <- -bw / 2 - 0.55
nl <- function(t) lengths(regmatches(t, gregexpr("\n", t)))            # line count helper
bands <- mb %>% group_by(stage) %>% summarise(top = max(y) + bh / 2, bot = min(y) - bh / 2, .groups = "drop") %>%
  mutate(mid = (top + bot) / 2)
blue <- "#1b64be"; blue_lt <- "#eaf2fb"
g1 <- ggplot() +
  geom_rect(data = bands, aes(xmin = sx - 0.22, xmax = sx + 0.22, ymin = bot, ymax = top),
            fill = blue_lt, colour = NA) +
  geom_text(data = bands, aes(x = sx, y = mid, label = stage), angle = 90, size = 2.5,
            fontface = "bold", colour = blue, family = base_family) +
  geom_segment(data = mb[-k, ], aes(x = 0, xend = 0, y = y - bh / 2, yend = y - 2 * gap + bh / 2),
               linewidth = 0.4, colour = ink, arrow = arrow(length = unit(1.5, "mm"), type = "closed")) +
  geom_segment(data = eb, aes(x = 0, xend = ex - ew / 2, y = y, yend = y),
               linewidth = 0.3, colour = ink2, arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
  geom_rect(data = mb, aes(xmin = -bw / 2, xmax = bw / 2, ymin = y - bh / 2, ymax = y + bh / 2, fill = last),
            colour = blue, linewidth = 0.45) +
  geom_rect(data = eb, aes(xmin = ex - ew / 2, xmax = ex + ew / 2, ymin = y - eh / 2, ymax = y + eh / 2),
            fill = "#f7f7f7", colour = "#bdbdbd", linewidth = 0.3) +
  geom_text(data = mb, aes(x = 0, y = y + 0.15, label = title, colour = last), size = 2.55, lineheight = 0.95,
            family = base_family) +
  geom_text(data = mb, aes(x = 0, y = y - 0.16 - 0.11 * nl(title), label = nlab, colour = last), size = 2.75,
            fontface = "bold", family = base_family) +
  geom_text(data = eb, aes(x = ex, y = y + 0.12, label = title), size = 2.25, lineheight = 0.95,
            family = base_family, colour = ink2) +
  geom_text(data = eb, aes(x = ex, y = y - 0.16 - 0.1 * nl(title), label = nlab), size = 2.35,
            fontface = "bold", family = base_family, colour = ink2) +
  scale_fill_manual(values = c(`FALSE` = blue_lt, `TRUE` = blue), guide = "none") +
  scale_colour_manual(values = c(`FALSE` = ink, `TRUE` = "white"), guide = "none") +
  coord_cartesian(xlim = c(sx - 0.25, ex + ew / 2 + 0.05), clip = "off") + theme_void(base_family = base_family) +
  theme(plot.margin = margin(4, 4, 4, 4))
save_fig(g1, "Fig1_flow", 150, 28 * k)

## ---- Fig 3: residual correlation matrices (woman level | cluster level) ---------------------
d4  <- F$joint4$draws
ord <- c(1, 2, 3, 4)
hm <- bind_rows(lapply(c("R_e", "R_u"), function(R) {
  expand.grid(i = 1:4, j = 1:4) %>% dplyr::filter(i > j) %>% rowwise() %>%
    mutate(x = list(d4[[sprintf("%s[%d,%d]", R, i, j)]]),
           rho = mean(x), lo = quantile(x, .025), hi = quantile(x, .975),
           sig = lo > 0 | hi < 0, lab = cri_lab(x)) %>% ungroup() %>% select(-x) %>%
    mutate(level = ifelse(R == "R_e", "A  Woman level (residual)", "B  Cluster level"))
})) %>% mutate(level = factor(level, c("A  Woman level (residual)", "B  Cluster level")),
               row = factor(short4[i], rev(short4[2:4])), col = factor(short4[j], short4[1:3]),
               flag = "",
               lab = paste0(sub("\n.*", "", lab), flag, "\n", sub("^[^\n]*\n", "", lab)))   # marker after the estimate, clear of the cell border
## robustness markers, computed from the sensitivity fits (not typed in): a cell whose 95% CrI
## excludes 0 in the main model gets a marker if, in any sensitivity fit, the CrI rounded to
## 2 decimals includes 0. The same table is printed for the Table 4 / Fig 3 footnotes.
sens_lab <- c(prior_wide = "wide priors", prior_tight = "tight priors", weighted = "survey-weighted analysis",
              phq_ordinal = "PHQ-9 modelled as ordinal", nonpregnant = "pregnant/postpartum women excluded")
rob <- bind_rows(lapply(intersect(names(sens_lab), names(F)), function(m) bind_rows(lapply(c("R_e", "R_u"), function(R)
  expand.grid(i = 1:4, j = 1:4) %>% dplyr::filter(i > j) %>% rowwise() %>%
    mutate(x = list(F[[m]]$draws[[sprintf("%s[%d,%d]", R, i, j)]]), lo = round(quantile(x, .025), 2),
           hi = round(quantile(x, .975), 2), R = R, model = m) %>% ungroup() %>% select(-x)))))
main_sig <- hm %>% dplyr::filter(sig) %>% transmute(i, j, R = ifelse(grepl("^A", level), "R_e", "R_u"))
lost <- rob %>% dplyr::semi_join(main_sig, by = c("i", "j", "R")) %>% dplyr::filter(lo <= 0, hi >= 0) %>%
  group_by(R, i, j) %>% summarise(where = paste(sens_lab[model], collapse = "; "), .groups = "drop") %>%
  arrange(R, desc(i), j)
marks <- c("\u2020", "\u2021", "\u00a7", "\u00b6", "#", "**")[seq_len(nrow(lost))]
lost$mark <- marks
cat("\n#### Robustness of the main-model correlations whose 95% CrI excludes 0\n")
cat("(cells whose CrI, rounded to 2 decimals, includes 0 in a sensitivity fit; use for Table 4 / Fig 3 footnotes)\n")
print(as.data.frame(lost %>% mutate(level = ifelse(R == "R_e", "woman", "cluster"),
                                    pair = paste(short4[j], "-", short4[i])) %>% select(mark, level, pair, where)))
hm <- hm %>% mutate(R = ifelse(grepl("^A", level), "R_e", "R_u")) %>%
  left_join(lost %>% select(R, i, j, mark), by = c("R", "i", "j")) %>%
  mutate(flag = ifelse(is.na(mark), "", mark),
         lab = paste0(sub("\n.*", "", lab), flag, "\n", sub("^[^\n]*\n", "", lab)))
rob_caption <- if (nrow(lost)) paste(vapply(paste0(lost$mark, " 95% CrI included 0 with ", lost$where, "."),
  function(t) paste(strwrap(t, 105, exdent = 3), collapse = "\n"), ""), collapse = "\n") else ""
lim <- 0.6
g2 <- ggplot(hm, aes(col, row)) +
  geom_tile(aes(fill = pmax(pmin(rho, lim), -lim)), colour = "white", linewidth = 0.8) +
  geom_tile(data = hm %>% dplyr::filter(sig), fill = NA, colour = ink, linewidth = 0.45, width = 0.94, height = 0.94) +
  geom_text(aes(label = lab, fontface = ifelse(sig, "bold", "plain")), size = 2.5, lineheight = 0.9,
            family = base_family, colour = ink) +
  scale_fill_gradient2(low = div_lo, mid = div_mid, high = div_hi, midpoint = 0, limits = c(-lim, lim),
                       breaks = seq(-0.6, 0.6, 0.3), labels = c("\u2264\u22120.6", "\u22120.3", "0", "0.3", "\u22650.6"),
                       name = "Posterior\nmean \u03c1") +

  facet_wrap(~level) + coord_fixed() +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
  labs(x = NULL, y = NULL,
       caption = paste0("Cells: posterior mean (95% credible interval). Outlined, bold cells: 95% CrI excludes 0.\n",
                        rob_caption)) +
  theme_pub(7) + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                      panel.grid.major.x = element_blank(), legend.position = "bottom",
                      legend.key.width = unit(10, "mm"), legend.key.height = unit(2.5, "mm"),
                      strip.text = element_text(size = rel(1.05)))
save_fig(g2, "Fig3_correlations", 174, 120)   # taller so cells fit labels with true minus signs

## ---- Fig 2: covariate effects (forest plot, grouped) ------------------------------------------
facet_lab <- setNames(c("PHQ-9\n(log IRR)", "BMI\n(SD log BMI)", "BP\n(probit)",
                        "Glucose\n(probit)"), out_names)
grp_of <- function(x) dplyr::case_when(grepl("^Age", x) ~ "Age", grepl("^Education", x) ~ "Education",
  grepl("^Wealth", x) ~ "Wealth", grepl("^Division", x) ~ "Division", grepl("^Parity", x) ~ "Parity",
  TRUE ~ "Other")
fp <- t3 %>% mutate(group = factor(grp_of(covariate), c("Age", "Education", "Wealth", "Division", "Parity", "Other")),
                    level = sub("^(Education|Wealth|Division|Parity): ", "", covariate),
                    level = ifelse(grepl("^Age \\(per", covariate), "Age (per 10 years)",
                                   ifelse(grepl("^Age", covariate), "Age\u00b2", level)),
                    level = factor(level, rev(unique(level))),
                    outcome = factor(facet_lab[outcome], facet_lab),
                    sig = `2.5%` > 0 | `97.5%` < 0)
g3 <- ggplot(fp, aes(mean, level)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.3, linetype = "22") +
  geom_errorbar(aes(xmin = `2.5%`, xmax = `97.5%`, colour = sig), width = 0, orientation = "y", linewidth = 0.45) +
  geom_point(aes(colour = sig, fill = sig), shape = 21, size = 1.2, stroke = 0.4) +
  scale_colour_manual(values = c(`TRUE` = col_main, `FALSE` = col_mute), guide = "none") +
  scale_fill_manual(values = c(`TRUE` = col_main, `FALSE` = "white"), guide = "none") +
  facet_grid(group ~ outcome, scales = "free", space = "free_y", switch = "y") +
  scale_x_continuous(breaks = scales::breaks_extended(n = 4), labels = scales::label_number(accuracy = 0.1, style_negative = "minus")) +
  labs(x = "Posterior mean (95% CrI)", y = NULL,
       caption = paste0("Filled blue: 95% CrI excludes 0. Age per 10 years, centred at 30 years.\n",
                        "Reference: no education; poorest; Dhaka; parity 0; rural; not working; no mass-media exposure;\n",
                        "not pregnant; currently married; non-Muslim; no pregnancy loss.")) +
  theme_pub(7) + theme(strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
                       strip.text.x = element_text(face = "bold", hjust = 0.5), strip.clip = "off",
                       axis.text.x = element_text(size = 5.5),
                       panel.spacing.x = unit(4, "mm"), panel.spacing.y = unit(1.5, "mm"),
                       panel.border = element_rect(fill = NA, colour = rule, linewidth = 0.3))
save_fig(g3, "Fig2_forest", 174, 190)

## ---- Fig S1: trace plots of woman-level correlations -----------------------------------------
rv  <- sprintf("R_e[%d,%d]", c(2, 3, 4, 3, 4, 4), c(1, 1, 1, 2, 2, 3))
nm  <- setNames(sprintf("%s – %s", short4[c(1, 1, 1, 2, 2, 3)], short4[c(2, 3, 4, 3, 4, 4)]), rv)
gS <- mcmc_trace(F$joint4$draws, pars = rv, size = 0.15, facet_args = list(ncol = 3, labeller = as_labeller(nm))) +
  scale_colour_manual(values = c("#257de0", "#f47230", "#00b894", "#f2a600"), name = "Chain") +
  guides(colour = guide_legend(override.aes = list(linewidth = 1))) +
  labs(x = "Post-warm-up iteration", y = "ρ") + theme_pub(7) +
  theme(legend.position = "bottom", panel.grid.major.x = element_blank())
save_fig(gS, "FigS1_trace", 174, 100)

## ---- Fig S3: woman-level correlations across sensitivity analyses ---------------------------
mods <- intersect(c("joint4", "prior_wide", "prior_tight", "weighted", "phq_ordinal", "nonpregnant"), names(F))
mod_lab <- c(joint4 = "Main model", prior_wide = "Wide priors", prior_tight = "Tight priors",
             weighted = "Survey-weighted", phq_ordinal = "PHQ-9 ordinal",
             nonpregnant = "Excl. pregnant/postpartum")
pairs6 <- list(c(3, 2), c(4, 2), c(4, 3), c(3, 1), c(4, 1), c(2, 1))
sv <- bind_rows(lapply(mods, function(m) bind_rows(lapply(pairs6, function(pq) {
  x <- F[[m]]$draws[[sprintf("R_e[%d,%d]", pq[1], pq[2])]]
  tibble(model = mod_lab[m], pair = paste(short4[pq[2]], "–", short4[pq[1]]),
         mean = mean(x), lo = quantile(x, .025), hi = quantile(x, .975))
})))) %>% mutate(model = factor(model, rev(mod_lab[mods])),
                 pair = factor(pair, unique(pair)))
sens_cols <- setNames(c(ink, "#257de0", "#00b894", "#f47230", "#ee7fac", "#8e44ad")[seq_along(mods)], mod_lab[mods])
gS3 <- ggplot(sv, aes(mean, model, colour = model)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.3, linetype = "22") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.45) +
  geom_point(size = 1.5) +
  scale_colour_manual(values = sens_cols, guide = "none") +
  facet_wrap(~pair, ncol = 3) +
  labs(x = "Woman-level residual correlation, posterior mean (95% CrI)", y = NULL) +
  theme_pub(7) + theme(panel.spacing = unit(3, "mm"))
save_fig(gS3, "FigS3_sensitivity_correlations", 174, 95)
## ---- Fig S2: posterior predictive checks, joint vs separate models ----------------------------
## Observed statistic (vertical line) vs posterior predictive mean and 95% interval from each model.
ppc_lab <- c(mean_phq = "Mean PHQ-9 score", var_phq = "Variance of PHQ-9", p_phq0 = "PHQ-9 = 0 (%)",
             p_phq10 = "PHQ-9 \u2265 10 (%)", p_htn = "Hypertension (%)", p_dm = "Diabetes (%)",
             p_htn_dm = "Hypertension and diabetes (%)", p_phq10_htn = "PHQ-9 \u2265 10 and hypertension (%)",
             p_phq10_dm = "PHQ-9 \u2265 10 and diabetes (%)", cor_bmi_htn = "Correlation: BMI and hypertension")
pct <- function(stat) ifelse(stat %in% c("mean_phq", "var_phq", "cor_bmi_htn"), 1, 100)
ppc_df <- bind_rows(lapply(intersect(c("joint4", "sep4"), names(F)), function(m)
  F[[m]]$summary %>% dplyr::filter(grepl("^ppc_", variable)) %>%
    transmute(stat = sub("^ppc_", "", variable), model = ifelse(m == "joint4", "Joint model", "Separate models"),
              mean, lo = `2.5%`, hi = `97.5%`))) %>%
  dplyr::filter(stat %in% names(ppc_lab)) %>%
  mutate(across(c(mean, lo, hi), ~ .x * pct(stat)))
obs_df <- tibble(stat = names(obs), observed = unlist(obs)) %>% dplyr::filter(stat %in% unique(ppc_df$stat)) %>%
  mutate(observed = observed * pct(stat))
ppc_df <- ppc_df %>% left_join(obs_df, by = "stat") %>%
  mutate(covers = observed >= lo & observed <= hi,
         stat = factor(ppc_lab[stat], ppc_lab[intersect(names(ppc_lab), stat)]),
         model = factor(model, c("Separate models", "Joint model")))
obs_df <- obs_df %>% mutate(stat = factor(ppc_lab[stat], levels(ppc_df$stat)))
gS1 <- ggplot(ppc_df, aes(mean, model)) +
  geom_vline(data = obs_df, aes(xintercept = observed), colour = "#c0392b", linewidth = 0.5) +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = model), width = 0, orientation = "y", linewidth = 0.6) +
  geom_point(aes(colour = model, shape = covers), size = 1.6, stroke = 0.5, fill = "white") +
  scale_colour_manual(values = c(`Joint model` = col_main, `Separate models` = col_mute), guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
  scale_x_continuous(breaks = scales::breaks_extended(n = 4), labels = scales::label_number(style_negative = "minus"),
                     expand = expansion(mult = 0.08)) +
  facet_wrap(~stat, scales = "free_x", ncol = 2) +
  labs(x = "Posterior predictive mean (95% interval)", y = NULL,
       caption = paste0("Red line: observed value in the analytic sample (n = ", format(nrow(an), big.mark = ","), ").\n",
                        "Open circle: observed value outside the 95% posterior predictive interval.",
                        if (!any(F$sep4$summary$variable == "ppc_p_phq0"))
                          "\nPHQ-9 = 0 and variance were added after the separate models were fitted (joint model only)." else "")) +
  theme_pub(7) + theme(panel.spacing.x = unit(5, "mm"), panel.spacing.y = unit(2, "mm"),
                       strip.text = element_text(face = "bold", size = rel(0.95)),
                       plot.margin = margin(2, 6, 2, 2, "mm"))   # room for the last x-axis label
save_fig(gS1, "FigS2_ppc", 174, 150)

cat("All figures written to", fig_dir, "\n")
