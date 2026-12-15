## =====================================================================
## 02b_overdispersion.R  -  formal overdispersion check for PHQ-9 (count outcome)
##   Does NOT need the Bayesian fits. Run after 01. Takes 1-3 minutes.
##   Output: printed results + results/overdispersion.rds (used in 05 / Table S2)
##
##   1. Raw mean, variance, variance/mean ratio, % zeros
##   2. Poisson GLM with the 12 covariates: Pearson dispersion + Cameron-Trivedi test
##   3. Negative binomial GLM: alpha, LR test vs Poisson, AIC
##   4. Clustering check: Poisson GLMM (cluster RE) vs Poisson-lognormal GLMM
##      (cluster RE + woman-level RE = frequentist version of our Stan PHQ model)
##   5. Observed vs expected zeros and P(PHQ >= 10) under each model
##   6. Multicollinearity of the 12 covariates: GVIF and GVIF^(1/(2*df)) (car::vif)
## =====================================================================
source("E:/new joint model/2022/00_config.R")
for (p in c("MASS", "AER", "lme4", "car")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(MASS); library(AER); library(lme4); library(car)

an <- readRDS(file.path(res_dir, "analytic.rds"))
an$division <- relevel(an$division, ref = "Dhaka")
an$id <- factor(seq_len(nrow(an)))
an$clus <- factor(an$v001)
y <- an$phq
f <- phq ~ age_c + I(age_c^2) + edu + wealth + urban + division + parity_c +
  working + media + pregnant + formerly + muslim + pregloss

## ---- 1. raw distribution -------------------------------------------------------------
raw <- data.frame(n = length(y), mean = mean(y), variance = var(y), var_mean_ratio = var(y) / mean(y),
                  pct_zero = 100 * mean(y == 0), pct_ge10 = 100 * mean(y >= 10), max = max(y))
cat("\n#### 1. Raw PHQ-9 distribution\n"); print(round(raw, 3))
cat("\nFrequency table (0-27):\n"); print(table(factor(y, levels = 0:27)))

## ---- 2. Poisson GLM ------------------------------------------------------------------
m_pois <- glm(f, family = poisson, data = an)
pearson_disp <- sum(residuals(m_pois, type = "pearson")^2) / df.residual(m_pois)
ct <- dispersiontest(m_pois, trafo = 2)        # H1: Var = mu + alpha*mu^2 (NB2 form)
cat("\n#### 2. Poisson GLM (12 covariates)\n")
cat("Pearson chi2 / df =", round(pearson_disp, 3), " (1 = no overdispersion)\n")
cat("Cameron-Trivedi test (NB2 form): alpha =", round(ct$estimate, 3),
    " z =", round(ct$statistic, 2), " p =", format.pval(ct$p.value, digits = 3), "\n")

## ---- 3. Negative binomial GLM ------------------------------------------------------
m_nb <- glm.nb(f, data = an)
alpha_nb <- 1 / m_nb$theta
lr <- as.numeric(2 * (logLik(m_nb) - logLik(m_pois)))
p_lr <- 0.5 * pchisq(lr, df = 1, lower.tail = FALSE)    # boundary-corrected (alpha >= 0)
cat("\n#### 3. Negative binomial GLM\n")
cat("theta =", round(m_nb$theta, 3), " alpha = 1/theta =", round(alpha_nb, 3), "\n")
cat("LR test NB vs Poisson: chi2 =", round(lr, 1), " p =", format.pval(p_lr, digits = 3), "\n")
cat("AIC  Poisson =", round(AIC(m_pois), 1), " | NB =", round(AIC(m_nb), 1), "\n")

## ---- 4. clustering: Poisson GLMM vs Poisson-lognormal GLMM ----------------------------
X <- scale(make_X(an), scale = FALSE)            # centred design (helps glmer convergence)
dd <- data.frame(phq = y, X, clus = an$clus, id = an$id)
colnames(dd)[2:(ncol(X) + 1)] <- make.names(colnames(X)); rhs <- paste(make.names(colnames(X)), collapse = " + ")
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
m_pglmm <- glmer(as.formula(paste("phq ~", rhs, "+ (1 | clus)")), family = poisson, data = dd, control = ctrl)
m_plnm  <- glmer(as.formula(paste("phq ~", rhs, "+ (1 | clus) + (1 | id)")), family = poisson, data = dd, control = ctrl)
pd_glmm <- sum(residuals(m_pglmm, type = "pearson")^2) / df.residual(m_pglmm)
sd_id <- attr(VarCorr(m_plnm)$id, "stddev"); sd_cl <- attr(VarCorr(m_plnm)$clus, "stddev")
lr2 <- as.numeric(2 * (logLik(m_plnm) - logLik(m_pglmm)))
cat("\n#### 4. Is overdispersion only clustering?\n")
cat("Poisson GLMM (cluster RE): Pearson chi2/df =", round(pd_glmm, 3), "\n")
cat("Poisson-lognormal GLMM: woman-level SD =", round(sd_id, 3), " cluster SD =", round(sd_cl, 3), "\n")
cat("  implied NB-type alpha = exp(sd^2) - 1 =", round(exp(sd_id^2) - 1, 3), "\n")
cat("LR test (woman-level RE): chi2 =", round(lr2, 1), " p =",
    format.pval(0.5 * pchisq(lr2, 1, lower.tail = FALSE), digits = 3), "\n")
cat("AIC  Poisson GLMM =", round(AIC(m_pglmm), 1), " | Poisson-lognormal GLMM =", round(AIC(m_plnm), 1),
    " | NB GLM =", round(AIC(m_nb), 1), "\n")

## ---- 5. observed vs expected zeros and PHQ >= 10 --------------------------------------
mu_p <- fitted(m_pois); mu_nb <- fitted(m_nb)
## Poisson-lognormal: integrate over woman-level RE by simulation
set.seed(2022)
eta_c <- predict(m_plnm, re.form = ~ (1 | clus))
sim <- sapply(1:200, function(s) rpois(length(eta_c), exp(eta_c + rnorm(length(eta_c), 0, sd_id))))
fitstat <- data.frame(
  model = c("Observed", "Poisson GLM", "Negative binomial GLM", "Poisson-lognormal GLMM"),
  pct_zero = c(100 * mean(y == 0), 100 * mean(dpois(0, mu_p)), 100 * mean(dnbinom(0, size = m_nb$theta, mu = mu_nb)),
               100 * mean(sim == 0)),
  pct_ge10 = c(100 * mean(y >= 10), 100 * mean(ppois(9, mu_p, lower.tail = FALSE)),
               100 * mean(pnbinom(9, size = m_nb$theta, mu = mu_nb, lower.tail = FALSE)), 100 * mean(sim >= 10)),
  variance = c(var(y), NA, NA, mean(apply(sim, 2, var))))
fitstat$variance[2] <- mean(apply(sapply(1:200, function(s) rpois(length(mu_p), mu_p)), 2, var))
fitstat$variance[3] <- mean(apply(sapply(1:200, function(s) rnbinom(length(mu_nb), size = m_nb$theta, mu = mu_nb)), 2, var))
cat("\n#### 5. Observed vs model-implied PHQ-9 distribution\n"); print(fitstat, digits = 3)

## ---- 6. multicollinearity of the covariates -------------------------------------------
## VIF depends only on the design matrix, so any outcome gives the same values (log BMI used).
## GVIF^(1/(2*df)) makes factors with several dummies comparable; squared it is on the VIF scale.
## Rule of thumb: GVIF^(1/(2df)) > sqrt(5) = 2.24 (VIF > 5) worth discussing, > sqrt(10) = 3.16 serious.
## Age and age^2 are polynomial terms of one variable, so their VIF is expected to be higher;
## centring age at 30 (age_c) already reduces this. They are reported but not interpreted separately.
m_vif <- lm(update(f, log(bmi) ~ .), data = an)
gv <- car::vif(m_vif)
gv <- as.data.frame(gv); gv$term <- rownames(gv)
names(gv)[1:3] <- c("GVIF", "Df", "GVIF_adj")
gv$VIF_equiv <- gv$GVIF_adj^2
cat("\n#### 6. Multicollinearity (GVIF)\n"); print(gv[, c("term", "GVIF", "Df", "GVIF_adj", "VIF_equiv")], digits = 3, row.names = FALSE)
cat("Max VIF-equivalent excluding age terms:", round(max(gv$VIF_equiv[!grepl("age", gv$term)]), 2), "\n")
cat("Correlation age_c vs age_c^2:", round(cor(an$age_c, an$age_c^2), 3),
    "| raw age vs raw age^2:", round(cor(an$age_c * 10 + 30, (an$age_c * 10 + 30)^2), 3), "\n")
cat("Spearman correlation parity vs age:", round(cor(as.integer(an$parity_c), an$age_c, method = "spearman"), 3), "\n")
saveRDS(gv, file.path(res_dir, "vif.rds"))

saveRDS(list(raw = raw, pearson_disp = pearson_disp, ct = ct, alpha_nb = alpha_nb, lr_nb = lr, p_lr_nb = p_lr,
             aic = c(pois = AIC(m_pois), nb = AIC(m_nb), pglmm = AIC(m_pglmm), plnm = AIC(m_plnm)),
             pd_glmm = pd_glmm, sd_id = sd_id, sd_cl = sd_cl, fitstat = fitstat),
        file.path(res_dir, "overdispersion.rds"))
cat("\nSaved: results/overdispersion.rds\n")
