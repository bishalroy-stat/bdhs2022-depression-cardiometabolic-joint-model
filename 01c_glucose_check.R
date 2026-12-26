## =====================================================================
## 01c_glucose_check.R  -  which glucose variable reproduces the official BDHS 2022
## diabetes figures? (no model, < 1 min). Run after the corrected 01.
##
## 01b found sb267 (mg/dL) / sb267g (mmol/L) = 16.2, not 18. 16.2 = 18 / 1.11, so
## sb267g = sb267 x 1.11 / 18. FR386 Table 14.6.1 note: the HemoCue 201 "automatically
## converted the fasting whole blood glucose measurements ... to fasting plasma glucose
## equivalent values". If sb267 is already plasma-equivalent, the x1.11 in sb267g is a
## second conversion. This script recomputes FR386 Table 14.6.1 (women 18+, all marital
## statuses, PR file) with (A) sb267g as released and (B) sb267 / 18, and prints the
## published values beside them. Whichever matches is what the report used.
## =====================================================================
source("E:/new joint model/2022/00_config.R")
sink(file.path(res_dir, "01c_glucose_check_output.txt"), split = TRUE)
pr_dir  <- file.path(proj_dir, "BDPR81DT")
pr_file <- list.files(pr_dir, "\\.dta$", ignore.case = TRUE, full.names = TRUE, recursive = TRUE)[1]
pr <- read_dta(pr_file, col_select = any_of(c("hv001", "hv005", "hv104", "hv105", "sb240", "sb267", "sb267g"))) %>%
  mutate(across(everything(), ~ as.numeric(zap_labels(.x)))) %>%
  filter(hv104 == 2, hv105 >= 18, hv105 < 98, sb267 < 900, sb267g < 900)
cat("Women 18+ with a glucose reading (unweighted):", nrow(pr), "\n")
cat("Ratio sb267 / sb267g:", round(quantile(pr$sb267 / pr$sb267g, c(.01, .5, .99)), 3), "\n")

classify <- function(fpg, med) tibble(
  prevalence_diabetes = 100 * (fpg >= 7 | med),
  hypo                = 100 * (fpg < 3.9),
  normal              = 100 * (fpg >= 3.9 & fpg < 6.1),
  ifg                 = 100 * (fpg >= 6.1 & fpg < 7),
  elevated            = 100 * (fpg >= 7),
  below7_on_med       = 100 * (fpg < 7 & med))
tab_for <- function(fpg, d) {
  med <- d$sb240 %in% 1
  w <- d$hv005 / 1e6
  grp <- cut(d$hv105, c(17, 34, Inf), labels = c("18-34", "35+"))
  bind_rows(
    classify(fpg, med) %>% summarise(across(everything(), ~ weighted.mean(.x, w))) %>% mutate(group = "Total"),
    bind_cols(classify(fpg, med), grp = grp, w = w) %>% group_by(group = as.character(grp)) %>%
      summarise(across(prevalence_diabetes:below7_on_med, ~ weighted.mean(.x, w))))
}
pub <- tibble(group = c("Total", "18-34", "35+"),
              prevalence_diabetes = c(16.8, 9.4, 22.7), hypo = c(0.5, 0.5, 0.5),
              normal = c(51.4, 59.0, 45.2), ifg = c(32.4, 31.3, 33.2), elevated = c(15.8, 9.2, 21.1),
              below7_on_med = c(1.0, 0.2, 1.7))
out <- bind_rows(
  pub %>% mutate(source = "FR386 Table 14.6.1"),
  tab_for(pr$sb267g, pr) %>% mutate(source = "A: sb267g as released"),
  tab_for(pr$sb267 / 18, pr) %>% mutate(source = "B: sb267 / 18")) %>%
  mutate(across(where(is.numeric), ~ round(.x, 1))) %>% select(source, group, everything()) %>% arrange(group, source)
cat("\n#### Women 18+: published vs recomputed (weighted %, hv005)\n"); print(as.data.frame(out))

## the same two definitions in OUR analytic sample (ever-married women 18-49)
an <- readRDS(file.path(res_dir, "analytic.rds"))
pr2 <- read_dta(pr_file, col_select = any_of(c("hv001", "hv002", "hvidx", "sb267"))) %>%
  mutate(across(everything(), ~ as.numeric(zap_labels(.x))))
if (!"sb267" %in% names(an)) an <- an %>% left_join(pr2, by = c("v001" = "hv001", "v002" = "hv002", "v003" = "hvidx"))
dm_cat_B <- with(an, case_when(sb267 / 18 >= 7 | dmmed == 1 ~ 3, sb267 / 18 >= 6.1 ~ 2, TRUE ~ 1))
cat("\n#### Analytic sample: glycaemic category under A (current dm_cat) and B (sb267 / 18), weighted %\n")
w <- an$wt
print(round(rbind(A_sb267g = sapply(1:3, function(k) 100 * weighted.mean(an$dm_cat == k, w)),
                  B_sb267_div18 = sapply(1:3, function(k) 100 * weighted.mean(dm_cat_B == k, w))), 1))
cat("Cross-tab A (rows) vs B (columns):\n"); print(table(A = an$dm_cat, B = dm_cat_B))
sink()
