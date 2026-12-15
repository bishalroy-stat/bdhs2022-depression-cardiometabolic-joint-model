## =====================================================================
## 04c_sens_nonpregnant.R  -  Reviewer-driven sensitivity analysis
##   BMI, blood pressure and fasting glucose are physiologically altered in
##   pregnancy and the early postpartum period (DHS excludes pregnant women and
##   women < 2 months postpartum from its BMI tables). Main model keeps them
##   (adjusted for 'pregnant'); this script refits joint4 WITHOUT
##     (a) currently pregnant women and
##     (b) women whose last birth was < 2 months before interview (v222 < 2)
##   and compares R_e / R_u with the main model.
##   Run after 03 (needs analytic.rds and fit_joint4.rds). ~2-3 h.
## =====================================================================
source("E:/new joint model/2022/00_config.R")
an <- readRDS(file.path(res_dir, "analytic.rds"))
sink(file.path(res_dir, "04c_output.txt"), split = TRUE)

## months since last birth (v222) from the IR file
ir_file <- list.files(file.path(proj_dir, "BDIR81DT"), "\\.dta$", ignore.case = TRUE, full.names = TRUE)[1]
ir222 <- read_dta(ir_file, col_select = any_of(c("v001", "v002", "v003", "v222"))) %>%
  mutate(across(everything(), ~ as.numeric(zap_labels(.x))))
an2 <- an %>% left_join(ir222, by = c("v001", "v002", "v003")) %>%
  mutate(postpartum2 = !is.na(v222) & v222 < 2)

cat("#### Exclusions for this sensitivity analysis\n")
cat("Main analytic n             :", nrow(an2), "\n")
cat("Currently pregnant          :", sum(an2$pregnant == 1), "\n")
cat("Last birth < 2 months ago   :", sum(an2$postpartum2 & an2$pregnant == 0), "\n")
an_np <- an2 %>% filter(pregnant == 0, !postpartum2)
cat("Sensitivity n               :", nrow(an_np), "| clusters =", n_distinct(an_np$v001), "\n\n")

## design matrix without the (now constant) 'pregnant' covariate
make_X <- function(d) {
  d$division <- relevel(d$division, ref = "Dhaka")
  model.matrix(~ age_c + I(age_c^2) + edu + wealth + urban + division + parity_c +
                 working + media + formerly + muslim + pregloss, data = d)[, -1]
}

n_warmup <- 2000; n_sampling <- 3500          # same settings as the main joint4 fit
nm <- "nonpregnant"
if (!file.exists(file.path(res_dir, paste0("fit_", nm, ".rds")))) {
  f <- run_model("joint4.stan", make_stan_data(an_np, 4, TRUE), nm)
} else f <- readRDS(file.path(res_dir, paste0("fit_", nm, ".rds")))

main <- readRDS(file.path(res_dir, "fit_joint4.rds"))
labs <- c("PHQ-9", "BMI", "BP", "Glucose")
pairs <- expand.grid(i = 1:4, j = 1:4) %>% filter(i > j)
get_r <- function(fit, lev) {
  s <- fit$summary
  bind_rows(lapply(seq_len(nrow(pairs)), function(k) {
    v <- sprintf("R_%s[%d,%d]", lev, pairs$i[k], pairs$j[k])
    r <- s[s$variable == v, ]
    tibble(level = ifelse(lev == "e", "woman", "cluster"),
           pair = paste(labs[pairs$j[k]], labs[pairs$i[k]], sep = "-"),
           est = sprintf("%.2f (%.2f, %.2f)", r$mean, r$`2.5%`, r$`97.5%`))
  }))
}
cmp <- full_join(bind_rows(get_r(main, "e"), get_r(main, "u")) %>% rename(main = est),
                 bind_rows(get_r(f, "e"), get_r(f, "u")) %>% rename(nonpregnant = est),
                 by = c("level", "pair"))
cat("#### Residual correlations: main model vs excluding pregnant / <2 months postpartum\n")
print(cmp, n = 20)
cat("\nDiagnostics:", "max Rhat =", round(max(f$summary$rhat, na.rm = TRUE), 3),
    "| min bulk ESS =", round(min(f$summary$ess_bulk, na.rm = TRUE)),
    "| divergences =", sum(f$diag$num_divergent), "\n")
write.csv(cmp, file.path(res_dir, "S_nonpregnant_comparison.csv"), row.names = FALSE)
sink()
