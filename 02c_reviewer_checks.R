## 02c_reviewer_checks.R  -  (1) stratum variable v022 vs v023; (2) women with
## missing BP/glucose (excluded) vs measured (included). Run from code/pipeline.
source("00_config.R")
source("01_data_prepare.R")        # creates dat, s3, s4, an
library(survey)

## ---- 1. v022 vs v023 ---------------------------------------------------------
cat("\n#### 1. Stratum check (v022 vs v023) in analytic sample\n")
tab <- table(an$v022, an$v023)
cat("Distinct v022:", n_distinct(an$v022), "| distinct v023:", n_distinct(an$v023), "\n")
one_to_one <- all(rowSums(tab > 0) == 1) && all(colSums(tab > 0) == 1)
cat("One-to-one mapping:", one_to_one, "\n")
if (!one_to_one) cat("-> NOT 1:1. Change strata = ~v023 to ~v022 in 02_descriptive.R and rerun Tables 1-2.\n")

## ---- 2. Excluded (missing BP/glucose) vs included -----------------------------
cat("\n#### 2. Women with PHQ-9 but missing BP or glucose vs with both measured\n")
cmp <- s3 %>%
  mutate(group = ifelse(is.na(bp_cat) | is.na(dm_cat), "Missing BP/glucose", "Measured"),
         residence = ifelse(urban == 1, "Urban", "Rural"))
cat("n per group:\n"); print(table(cmp$group))
des <- svydesign(ids = ~v021, strata = ~v023, weights = ~wt, data = cmp, nest = TRUE)

vars <- c("edu", "wealth", "residence", "division", "parity_c", "working", "media",
          "pregnant", "formerly", "muslim", "pregloss")   # all categorical model covariates
out <- lapply(vars, function(v) {
  f <- as.formula(paste0("~", v))
  p <- svychisq(as.formula(paste0("~", v, "+group")), des)$p.value
  pr <- svyby(f, ~group, des, svymean, na.rm = TRUE)
  data.frame(variable = v, p_value = signif(p, 3))
})
age <- svyttest(v012 ~ group, des)
mean_age <- svyby(~v012, ~group, des, svymean)
phq <- svyttest(phq ~ group, des)
mean_phq <- svyby(~phq, ~group, des, svymean)

cat("\nMean age by group:\n"); print(mean_age); cat("p =", signif(age$p.value, 3), "\n")
cat("\nMean PHQ-9 by group:\n"); print(mean_phq); cat("p =", signif(phq$p.value, 3), "\n")
cat("\nCategorical covariates (Rao-Scott chi-square p-values):\n"); print(do.call(rbind, out))
for (v in vars) { cat("\n--", v, "(weighted %)\n"); print(round(100 * prop.table(svytable(as.formula(paste0("~", v, "+group")), des), 2), 1)) }
