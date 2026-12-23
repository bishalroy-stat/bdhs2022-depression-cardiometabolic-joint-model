## =====================================================================
## 02_descriptive.R  -  Tables 1-2 (weighted %, unweighted n)
## Design: PSU v021, strata v023, weight = weight_var (see 00_config.R)
## =====================================================================
source("E:/new joint model/2022/00_config.R")
an <- readRDS(file.path(res_dir, "analytic.rds"))
sink(file.path(res_dir, "02_output.txt"), split = TRUE)
options(survey.lonely.psu = "adjust")

an <- an %>% mutate(
  age_grp   = cut(v012, c(17, 24, 34, 49), labels = c("18-24", "25-34", "35-49")),
  bmi_grp   = cut(bmi, c(0, 18.5, 23, 27.5, 100), right = FALSE,
                  labels = c("Underweight (<18.5)", "Normal (18.5-22.9)", "Overweight (23-27.4)", "Obese (>=27.5)")),
  phq_grp   = cut(phq, c(-1, 4, 9, 27), labels = c("None/minimal (0-4)", "Mild (5-9)", "Moderate+ (>=10)")),
  bp_lab    = factor(bp_cat, 1:3, c("Normal", "Prehypertension", "Hypertension")),
  dm_lab    = factor(dm_cat, 1:3, c("Normal", "Impaired fasting glucose", "Diabetes")),
  residence = factor(urban, 0:1, c("Rural", "Urban")),
  across(c(working, media, pregnant, formerly, muslim, pregloss), ~ factor(.x, 0:1, c("No", "Yes"))),
  htn = as.integer(bp_cat == 3), dm = as.integer(dm_cat == 3), dep = as.integer(phq >= 10),
  ow  = as.integer(bmi >= 23)
)
des <- svydesign(ids = ~v021, strata = ~v023, weights = ~wt, data = an, nest = TRUE)

covs <- c("age_grp", "edu", "wealth", "residence", "division", "parity_c", "working", "media",
          "pregnant", "formerly", "muslim", "pregloss")
labs <- c(age_grp = "Age (years)", edu = "Education", wealth = "Wealth quintile", residence = "Residence",
          division = "Division", parity_c = "Parity", working = "Currently working",
          media = "Mass-media exposure", pregnant = "Currently pregnant", formerly = "Formerly married",
          muslim = "Muslim", pregloss = "Ever had pregnancy loss",
          phq_grp = "Depressive symptoms (PHQ-9)", bmi_grp = "BMI (Asian cut-offs, kg/m2)",
          bp_lab = "Blood pressure", dm_lab = "Fasting plasma glucose")

## ---- Table 1: sample characteristics + outcome distributions --------------
tab1 <- bind_rows(lapply(c(covs, "phq_grp", "bmi_grp", "bp_lab", "dm_lab"), function(v) {
  p <- svymean(as.formula(paste0("~", v)), des, na.rm = TRUE)
  tibble(variable = ifelse(v %in% names(labs), labs[v], v),
         category = sub(paste0("^", v), "", names(p)),
         n_unweighted = as.vector(table(an[[v]])),
         pct_weighted = round(100 * as.vector(coef(p)), 1))
}))
cat("#### Table 1\n"); print(tab1, n = 100)
m <- svymean(~phq + bmi, des)
cat("\nWeighted mean PHQ-9 =", round(coef(m)[1], 2), "| mean BMI =", round(coef(m)[2], 2), "\n")

## ---- Table 2: outcome prevalence by covariates ------------------------------
## design-based Rao-Scott second-order corrected chi-square test (F statistic); p shown once per variable (first row)
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
tab2 <- bind_rows(lapply(covs, function(v) {
  f <- as.formula(paste0("~", v))
  r <- svyby(~dep + ow + htn + dm, f, des, svymean, na.rm = TRUE)
  pv <- sapply(c("dep", "ow", "htn", "dm"), function(y)
    tryCatch(as.numeric(svychisq(as.formula(paste0("~", y, "+", v)), des, statistic = "F")$p.value),
             error = function(e) NA_real_))
  names(pv) <- c("dep", "ow", "htn", "dm")
  tibble(variable = labs[v], category = as.character(r[[v]]),
         `Depression PHQ>=10 (%)` = round(100 * r$dep, 1),
         `Overweight/obese BMI>=23 (%)` = round(100 * r$ow, 1),
         `Hypertension (%)` = round(100 * r$htn, 1),
         `Diabetes (%)` = round(100 * r$dm, 1),
         p_dep = ifelse(seq_along(r[[v]]) == 1, fmt_p(pv["dep"]), ""),
         p_ow  = ifelse(seq_along(r[[v]]) == 1, fmt_p(pv["ow"]),  ""),
         p_htn = ifelse(seq_along(r[[v]]) == 1, fmt_p(pv["htn"]), ""),
         p_dm  = ifelse(seq_along(r[[v]]) == 1, fmt_p(pv["dm"]),  ""))
}))
cat("\n#### Table 2\n"); print(tab2, n = 100)

## ---- for the Methods text: fasting vs all biomarker women ---------------------
ba <- readRDS(file.path(res_dir, "biomarker_all.rds"))
cat("\n#### Fasting vs non-fasting (for 1-2 lines in Methods)\n")
print(ba %>% group_by(fasting) %>% summarise(n = n(), age = mean(v012), urban = mean(v025 == 1),
                                             htn = mean(bp_cat == 3), dm = mean(dm_cat == 3), phq = mean(phq)))

saveRDS(list(tab1 = tab1, tab2 = tab2), file.path(res_dir, "tables_1_2.rds"))
sink()
