## =====================================================================
## 01_data_prepare.R
## Merge women (IR) with biomarker records (PR), code outcomes and the
## 12 covariates, apply exclusions, save the analytic data + flow counts.
## FASTING FIX (Dec 2026): BDHS 2022 records up to three glucose appointments
## (sb260a-c permission, sb263a-c fasted 8+ h). Questionnaire Q263A-C (FR386,
## Appendix F, p. 416): 8+ hours -> skip to 265 (test done); < 8 hours -> make the
## next appointment; < 8 hours at the 3rd -> no test. So the single glucose reading
## (sb267g, 'taken for 1 day only', FR386 sec 14.3) comes from the LAST appointment
## with a fasting answer. Fasting status is taken from that appointment (c, else b,
## else a), not from the first one only. Off-protocol pattern 1st = 8+ h, later
## = < 8 h (n = 1) is excluded as not fasting (conservative).
## =====================================================================
source("E:/new joint model/2022/00_config.R")
sink(file.path(res_dir, "01_output.txt"), split = TRUE)

ir_file <- list.files(file.path(proj_dir, "BDIR81DT"), "\\.dta$", ignore.case = TRUE, full.names = TRUE)[1]
pr_dir  <- file.path(proj_dir, "BDPR81DT")
if (!dir.exists(pr_dir)) unzip(file.path(proj_dir, "BDPR81DT.zip"), exdir = pr_dir)
pr_file <- list.files(pr_dir, "\\.dta$", ignore.case = TRUE, full.names = TRUE, recursive = TRUE)[1]

## ---- weight-like variables (to confirm the right weight) -----------------
lab <- function(f) { d <- read_dta(f, n_max = 0)
  tibble(var = names(d), label = vapply(d, function(x) { l <- attr(x, "label"); if (is.null(l)) "" else l }, "")) }
ir_lab <- lab(ir_file); pr_lab <- lab(pr_file)
cat("#### Weight-like variables\n")
print(bind_rows(IR = ir_lab, PR = pr_lab, .id = "file") %>%
        filter(str_detect(str_to_lower(label), "weight|wt|factor") | str_detect(var, "^v005|^hv005|wt$")) %>%
        filter(!str_detect(str_to_lower(label), "^na -|birth weight|child's weight|woman's weight|man's weight")), n = 50)

## ---- read needed columns --------------------------------------------------
ir_vars <- intersect(c("v001","v002","v003","v005","v021","v022","v023","v012","v024","v025","v106","v130",
                       "v190","v201","v213","v228","v501","v714","v157","v158","v159","sbpbg","sdist","mth22","mth24"),
                     ir_lab$var)
pr_vars <- intersect(c("hv001","hv002","hvidx","hv005","ha40","wbp24","wbp25","wbp19","sb240","sb267","sb267g",
               "sb260a","sb260b","sb260c","sb263a","sb263b","sb263c"),
                     pr_lab$var)
z <- function(d) d %>% mutate(across(everything(), ~ as.numeric(zap_labels(.x))))
ir <- z(read_dta(ir_file, col_select = all_of(ir_vars)))
pr <- z(read_dta(pr_file, col_select = all_of(pr_vars)))
if (!"v021" %in% names(ir)) ir$v021 <- ir$v001
if (!"sb267" %in% names(pr)) pr$sb267 <- NA_real_   # glucose in mg/dL (holds the 994-996 codes)

cat("\n#### v024 value labels (check division names):\n")
print(attr(read_dta(ir_file, col_select = "v024")$v024, "labels"))
dat <- ir %>% left_join(pr, by = c("v001" = "hv001", "v002" = "hv002", "v003" = "hvidx"))

## ---- outcomes -----------------------------------------------------------
dat <- dat %>% mutate(
  phq   = mth22,
  sbp   = ifelse(wbp24 >= 900, NA, wbp24),
  dbp   = ifelse(wbp25 >= 900, NA, wbp25),
  ## glucose: NA for the not-measured codes 994-996, whether they sit in sb267 (mg/dL) or in sb267g;
  ## a code converted to mmol/L (994 / 18 = 55.2) would otherwise pass as a valid reading.
  ## HemoCue 201 RT measures 0-33.3 mmol/L; anything outside is set to NA (01b prints how many).
  fpg   = ifelse(sb267g >= 900 | (!is.na(sb267) & sb267 >= 900) | sb267g <= 0 | sb267g > 33.3, NA, sb267g),
  bmi   = ifelse(ha40 >= 9000, NA, ha40 / 100),
  bpmed = as.integer(wbp19 %in% 1),
  dmmed = as.integer(sb240 %in% 1),
  bp_cat = case_when(is.na(sbp) | is.na(dbp) ~ NA_real_,
                     sbp >= 140 | dbp >= 90 | bpmed == 1 ~ 3,
                     sbp >= 120 | dbp >= 80 ~ 2, TRUE ~ 1),
  dm_cat = case_when(is.na(fpg) ~ NA_real_,
                     fpg >= 7.0 | dmmed == 1 ~ 3,
                     fpg >= 6.1 ~ 2, TRUE ~ 1),
  ## appointment whose fasting answer goes with the glucose reading: the last one answered
  fast_appt = case_when(!is.na(sb263c) ~ 3L, !is.na(sb263b) ~ 2L, !is.na(sb263a) ~ 1L, TRUE ~ NA_integer_),
  fast_last = case_when(fast_appt == 3L ~ sb263c, fast_appt == 2L ~ sb263b, fast_appt == 1L ~ sb263a),
  fasting   = fast_last %in% 1,
  fasting_first_only = sb263a %in% 1          # old rule, kept only for the comparison printed below
)

## ---- covariates -----------------------------------------------------------
dat <- dat %>% mutate(
  age_c    = (v012 - 30) / 10,
  edu      = factor(pmin(v106, 3), levels = 0:3, labels = c("No education", "Primary", "Secondary", "Higher")),
  wealth   = factor(v190, levels = 1:5, labels = c("Poorest", "Poorer", "Middle", "Richer", "Richest")),
  urban    = as.integer(v025 == 1),
  division = factor(v024, levels = 1:8, labels = c("Barishal", "Chattogram", "Dhaka", "Khulna",
                                                    "Mymensingh", "Rajshahi", "Rangpur", "Sylhet")),
  parity_c = factor(case_when(v201 == 0 ~ "0", v201 <= 2 ~ "1-2", TRUE ~ "3+"), levels = c("0", "1-2", "3+")),
  working  = as.integer(v714 %in% 1),
  media    = as.integer((v157 %in% 1:3) | (v158 %in% 1:3) | (v159 %in% 1:3)),
  pregnant = as.integer(v213 %in% 1),
  formerly = as.integer(v501 %in% 3:5),
  muslim   = as.integer(v130 %in% 1),
  pregloss = as.integer(v228 %in% 1),
  wt       = .data[[weight_var]] / 1e6
)

## ---- flow ---------------------------------------------------------------------
s0 <- dat
s1 <- s0 %>% filter(sbpbg == 1)
s2 <- s1 %>% filter(v012 >= 18)
s3 <- s2 %>% filter(!is.na(phq))
s4 <- s3 %>% filter(!is.na(bp_cat), !is.na(dm_cat))
s5 <- s4 %>% filter(fasting)
## ONE complete-case filter over all 4 outcomes + 12 covariates + design variables,
## so every table, figure and model uses exactly the same women.
model_vars <- c("phq", "bmi", "bp_cat", "dm_cat",                                  # 4 outcomes
                "age_c", "edu", "wealth", "urban", "division", "parity_c", "working", # 12 covariates
                "media", "pregnant", "formerly", "muslim", "pregloss",
                "v001", "v021", "v023", "wt")                                         # design
cat("\n#### Missing values among fasting women (before the complete-case filter)\n")
print(colSums(is.na(s5[model_vars])))
s6 <- s5 %>% filter(if_all(all_of(model_vars), ~ !is.na(.x)))
cc_missing <- colSums(is.na(s5[model_vars])); cc_missing <- cc_missing[cc_missing > 0]
flow <- tibble(step = c("Ever-married women interviewed (IR)",
                        "In households selected for BP/glucose testing",
                        "Aged 18-49",
                        "Completed PHQ-9",
                        "BP and glucose measured",
                        "Fasted 8+ hours before glucose test",
                        "Complete data on all outcomes and covariates (ANALYTIC SAMPLE)"),
               n = c(nrow(s0), nrow(s1), nrow(s2), nrow(s3), nrow(s4), nrow(s5), nrow(s6)))
cat("\n#### Sample flow\n"); print(flow)
cat("\n#### Fasting appointment used (women with BP + glucose, before the fasting filter)\n")
print(with(s4, table(appointment = fast_appt, fasted_8h = fast_last, useNA = "ifany")))
cat("\n#### Old rule (sb263a only) vs new rule (last appointment)\n")
print(with(s4, table(old_sb263a = fasting_first_only, new_last_appt = fasting)))
an <- s6
cat("\nFINAL analytic n =", nrow(an), "| clusters =", n_distinct(an$v001),
    "| any missing left:", sum(!complete.cases(an[model_vars])), "\n")

saveRDS(an, file.path(res_dir, "analytic.rds"))
saveRDS(s4, file.path(res_dir, "biomarker_all.rds"))       # before fasting filter (for 1 line in Methods)
attr(flow, "cc_missing") <- cc_missing        # used by 05 to label the last exclusion box of Fig 1
saveRDS(flow, file.path(res_dir, "flow.rds"))
sink()
