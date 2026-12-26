## =====================================================================
## 01b_check_fasting.R  -  run AFTER the corrected 01_data_prepare.R
## Checks the fasting rule and prints the new sample flow next to the old one.
## Nothing here changes any results file.
## =====================================================================
source("E:/new joint model/2022/00_config.R")
sink(file.path(res_dir, "01b_check_fasting_output.txt"), split = TRUE)

pr_dir  <- file.path(proj_dir, "BDPR81DT")
pr_file <- list.files(pr_dir, "\\.dta$", ignore.case = TRUE, full.names = TRUE, recursive = TRUE)[1]
ir_file <- list.files(file.path(proj_dir, "BDIR81DT"), "\\.dta$", ignore.case = TRUE, full.names = TRUE)[1]
pv <- intersect(c("hv001","hv002","hvidx","sb260a","sb260b","sb260c","sb263a","sb263b","sb263c",
                  "sb266d","sb266m","sb266y","sb267g"), names(read_dta(pr_file, n_max = 0)))
pr <- read_dta(pr_file, col_select = all_of(pv)) %>% mutate(across(everything(), ~ as.numeric(zap_labels(.x))))
ir <- read_dta(ir_file, col_select = c("v001","v002","v003","v006","v007","v016","v012","sbpbg")) %>%
  mutate(across(everything(), ~ as.numeric(zap_labels(.x))))
d <- ir %>% filter(sbpbg == 1, v012 >= 18) %>%
  left_join(pr, by = c("v001" = "hv001", "v002" = "hv002", "v003" = "hvidx")) %>%
  mutate(sb267 = if ("sb267" %in% names(.)) sb267 else NA_real_,
         glu = !is.na(sb267g) & sb267g < 900 & !(sb267 %in% 994:999) & sb267g > 0 & sb267g <= 33.3,   # same rule as 01
         fast_appt = case_when(!is.na(sb263c) ~ 3L, !is.na(sb263b) ~ 2L, !is.na(sb263a) ~ 1L),
         fast_last = case_when(fast_appt == 3L ~ sb263c, fast_appt == 2L ~ sb263b, fast_appt == 1L ~ sb263a),
         perm_last = case_when(fast_appt == 3L ~ sb260c, fast_appt == 2L ~ sb260b, fast_appt == 1L ~ sb260a),
         days_after_interview = as.numeric(as.Date(sprintf("%04d-%02d-%02d", sb266y, sb266m, sb266d), format = "%Y-%m-%d") -
                                           as.Date(sprintf("%04d-%02d-%02d", v007, v006, v016), format = "%Y-%m-%d")))

cat("#### 1. Fasting answers at the three appointments (women 18+ in biomarker households)\n")
print(with(d, table(a = sb263a, b = sb263b, c = sb263c, useNA = "ifany")))

cat("\n#### 2. Glucose reading present, by appointment used and fasting answer there\n")
print(with(d, table(appointment = fast_appt, fasted_8h = fast_last, glucose_recorded = glu, useNA = "ifany")))

cat("\n#### 3. Permission (sb260) at the appointment used: 1 granted, 2 refused, 3 not present\n")
print(with(d, table(appointment = fast_appt, permission = perm_last, glucose_recorded = glu, useNA = "ifany")))

cat("\n#### 4. Days from interview to glucose test, by appointment used\n")
cat("   (later appointments should be tested later; this supports 'reading = last appointment')\n")
print(d %>% filter(glu) %>% group_by(fast_appt) %>%
        summarise(n = n(), median_days = median(days_after_interview, na.rm = TRUE),
                  p10 = quantile(days_after_interview, .1, na.rm = TRUE),
                  p90 = quantile(days_after_interview, .9, na.rm = TRUE)))

cat("\n#### 5. Women fasting at appointment 1 but NOT at a later one (excluded under the new rule)\n")
print(d %>% filter(sb263a %in% 1, (sb263b %in% 2) | (sb263c %in% 2)) %>%
        select(v001, v002, v003, sb260a:sb260c, sb263a:sb263c, sb267g, days_after_interview))

cat("\n#### 6. Glucose (mmol/L) by fasting at the appointment used (non-fasting readings should be higher)\n")
print(d %>% filter(glu) %>% group_by(fasted_8h = fast_last) %>%
        summarise(n = n(), mean = mean(sb267g), median = median(sb267g), pct_ge7 = mean(sb267g >= 7) * 100))

## ---- 8. every BDHS variable the pipeline uses: label, value labels, special codes ----------
## (the sb263a error came from not checking sibling variables and codes; this prints them all)
lab_of <- function(f, vars) { d <- read_dta(f, n_max = 0, col_select = any_of(vars))
  for (v in names(d)) { cat("\n--", v, ":", attr(d[[v]], "label"), "\n"); l <- attr(d[[v]], "labels"); if (length(l)) print(l) } }
cat("\n#### 8a. IR variables used (label and value labels)\n")
lab_of(ir_file, c("v012","v024","v025","v106","v130","v157","v158","v159","v190","v201","v213","v222","v228","v501","v714","sbpbg","mth22"))
cat("\n#### 8b. PR variables used, plus every wbp* and sb2* sibling (BP readings, medication, glucose)\n")
prn <- names(read_dta(pr_file, n_max = 0))
lab_of(pr_file, c("ha40", grep("^wbp|^sb2[3-6]", prn, value = TRUE), "sb267", "sb267g"))

full <- read_dta(ir_file, col_select = any_of(c("v001","v002","v003","v012","v106","v130","v157","v158","v159","v201",
                                                 "v213","v228","v501","v714","sbpbg","mth22"))) %>%
  mutate(across(everything(), ~ as.numeric(zap_labels(.x)))) %>% filter(sbpbg == 1, v012 >= 18) %>%
  left_join(read_dta(pr_file, col_select = any_of(c("hv001","hv002","hvidx","ha40", grep("^wbp|^sb2[3-6]", prn, value = TRUE),
                                                    "sb267", "sb267g"))) %>%
              mutate(across(everything(), ~ as.numeric(zap_labels(.x)))),
            by = c("v001" = "hv001", "v002" = "hv002", "v003" = "hvidx"))
tab <- function(v) { cat("\n--", v, "\n"); print(table(full[[v]], useNA = "ifany")) }
cat("\n#### 8c. Codes of the covariates (NA or 8/9/98/99 here would be coded 'no' by %in% 1)\n")
for (v in c("v106","v130","v157","v158","v159","v213","v228","v501","v714")) tab(v)
cat("\n#### 8d. PHQ-9 score mth22: range and codes (valid 0-27)\n"); tab("mth22")
cat("\n#### 8e. BMI ha40 (x100): codes >= 9000 and range; by pregnancy (DHS blanks BMI for pregnant women?)\n")
print(summary(full$ha40)); print(table(code = full$ha40[full$ha40 >= 9000], useNA = "ifany"))
print(full %>% group_by(pregnant = v213) %>% summarise(n = n(), bmi_missing = sum(is.na(ha40) | ha40 >= 9000)))
cat("\n#### 8f. Glucose: sb267 (mg/dL) vs sb267g (mmol/L); codes; implied conversion factor\n")
print(summary(full$sb267g)); print(table(sb267g_ge_30 = full$sb267g >= 30, useNA = "ifany"))
if ("sb267" %in% names(full)) {
  print(table(sb267_code = full$sb267[full$sb267 >= 900], useNA = "ifany"))
  ok <- full$sb267 < 900 & full$sb267g < 900 & !is.na(full$sb267) & !is.na(full$sb267g)
  cat("mg/dL / mmol/L ratio (should be ~18):", round(summary(full$sb267[ok] / full$sb267g[ok]), 2), "\n")
  cat("sb267g value where sb267 is a 994-996 code:\n"); print(table(full$sb267g[full$sb267 >= 900], useNA = "ifany"))
}
cat("\n#### 8g. BP: which wbp variable is the value used (wbp24/wbp25)? Means of all numeric wbp vars\n")
cat("   Methods says 'mean of the second and third readings'. Questionnaire: if the 3rd reading is\n")
cat("   missing, the 2nd is used; if the 2nd is missing, the 1st (FR386 App F, Q250-252).\n")
wb <- grep("^wbp", names(full), value = TRUE)
print(sapply(full[wb], function(x) c(n = sum(!is.na(x) & x < 900), mean = round(mean(x[x < 900], na.rm = TRUE), 1),
                                    codes_ge900 = sum(x >= 900, na.rm = TRUE))))
cat("Correlation of wbp24 (systolic used) with every wbp variable:\n")
print(round(sapply(full[wb], function(x) suppressWarnings(cor(x, full$wbp24, use = "pairwise.complete.obs"))), 3))
cat("\n#### 8h. Medication questions: are NAs only from the skip pattern (never told / not prescribed)?\n")
for (v in grep("^wbp1[0-9]$|^sb2(3[5-9]|40)$", names(full), value = TRUE)) tab(v)
cat("\nWomen on medication but with a missing BP or glucose reading (dropped by the complete-case rule):\n")
print(c(bp_med_no_reading = sum(full$wbp19 %in% 1 & (is.na(full$wbp24) | full$wbp24 >= 900 | is.na(full$wbp25) | full$wbp25 >= 900)),
        dm_med_no_reading = sum(full$sb240 %in% 1 & (is.na(full$sb267g) | full$sb267g >= 900))))

cat("\n#### 9. New sample flow (from the corrected 01) and the old one\n")
new <- readRDS(file.path(res_dir, "flow.rds"))
old <- tibble(step = new$step, n_old = c(NA, NA, NA, NA, 5011, 4878, 4875))
print(left_join(new, old, by = "step") %>% mutate(change = n - n_old))
an <- readRDS(file.path(res_dir, "analytic.rds"))
cat("\nNew analytic n =", nrow(an), "| clusters =", n_distinct(an$v001), "\n")
cat("Appointment used in the analytic sample:\n"); print(table(an$fast_appt, useNA = "ifany"))
sink()
