# 05_large_scale_ps.R
# Large-scale propensity model: L1-regularized (lasso) logistic regression on a broad
# feature set (about 200 features), with the penalty chosen by 10-fold cross-validation.
# Hybrid version (primary): known risk factors for NSAID-related GI bleeding are
# pre-specified and left unpenalized, so the lasso cannot drop them; it selects among the rest.
# Diagnostics for three PS models (simple hand-picked, lasso only, hybrid): AUC, empirical
# equipoise, and balance on EVERY feature.

library(DBI)
library(RSQLite)
library(Matrix)
library(glmnet)
library(ggplot2)
source("R/00_functions.R")

params <- list(target_id = 1118084, comparator_id = 1124300)
d <- readRDS("data/analysis_data_ps.rds")      # cohort + simple-model PS, IPTW, matches

# 1. Broad feature set -> sparse matrix
con <- dbConnect(SQLite(), "data/cdm.sqlite")
feat <- dbGetQuery(con, render_sql("sql/03_covariates_large_scale.sql", params))
dbDisconnect(con)
feat <- feat[feat$person_id %in% d$person_id & feat$value != 0, ]
n_pers <- tapply(feat$person_id, feat$covariate, function(p) length(unique(p)))
keep <- names(n_pers)[n_pers >= 5 & n_pers <= nrow(d) - 5]     # present in 5+ and absent in 5+ people
feat <- feat[feat$covariate %in% keep, ]
X <- sparseMatrix(i = match(feat$person_id, d$person_id), j = match(feat$covariate, keep),
                  x = feat$value, dims = c(nrow(d), length(keep)), dimnames = list(NULL, keep))
cat("Candidate features:", ncol(X), "\n")

# 2. Pre-specified GI-bleeding risk factors (clinical knowledge), left unpenalized:
#    age group, sex; history of peptic ulcer, angiodysplasia of stomach, esophagitis,
#    ulcerative colitis, colon polyp; aspirin, clopidogrel, heparin, corticosteroids,
#    other NSAIDs (ibuprofen, naproxen)
gi_conditions <- c(4027663, 4310024, 30753, 81893, 4285898)
bleed_drugs   <- c(1112807, 1322184, 1367571, 1551099, 975125, 1177480, 1115008)
forced <- grepl("^age_group_|^female$", keep) |
  keep %in% c(paste0("cond365_", gi_conditions), paste0("condany_", gi_conditions),
              paste0("drug365_", bleed_drugs),   paste0("drugany_", bleed_drugs))
cat("Pre-specified (unpenalized) features:", sum(forced), "\n")

# 3. Lasso logistic regression, penalty chosen by cross-validated deviance:
#    (a) lasso only, (b) hybrid with pre-specified confounders unpenalized (primary)
set.seed(2026)
fold_id <- sample(rep(1:10, length.out = nrow(d)))
cv_lasso  <- cv.glmnet(X, d$treatment, family = "binomial", alpha = 1, foldid = fold_id)
cv_hybrid <- cv.glmnet(X, d$treatment, family = "binomial", alpha = 1, foldid = fold_id,
                       penalty.factor = ifelse(forced, 0, 1))
d$ps_lasso <- as.vector(predict(cv_lasso,  X, s = "lambda.min", type = "response"))
d$ps_ls    <- as.vector(predict(cv_hybrid, X, s = "lambda.min", type = "response"))
n_sel_lasso  <- sum(coef(cv_lasso,  s = "lambda.min")[-1] != 0)
n_selected   <- sum(coef(cv_hybrid, s = "lambda.min")[-1] != 0)
cat("Non-zero coefficients: lasso only", n_sel_lasso, "| hybrid", n_selected, "\n")

# 4. Diagnostics
auc <- function(score, y) {            # Mann-Whitney form of the c-statistic
  r <- rank(score); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
# Preference score (Walker et al., 2013): PS rescaled for the treated fraction.
# Equipoise = share of patients with preference score between 0.3 and 0.7.
p1 <- mean(d$treatment)
pref <- function(ps) plogis(qlogis(ps) - qlogis(p1))
d$pref_ls <- pref(d$ps_ls)
equipoise <- mean(d$pref_ls >= 0.3 & d$pref_ls <= 0.7)

# Stabilized IPTW, truncated at the 1st/99th percentiles
iptw_from <- function(ps) {
  w <- ifelse(d$treatment == 1, p1 / ps, (1 - p1) / (1 - ps))
  q <- quantile(w, c(0.01, 0.99)); pmin(pmax(w, q[1]), q[2])
}
d$iptw_lasso <- iptw_from(d$ps_lasso)
d$iptw_ls    <- iptw_from(d$ps_ls)

# Balance on every feature: before, simple-model IPTW, large-scale IPTW
Xd <- as.matrix(X)
bal_all <- data.frame(
  feature = keep, prespecified = forced,
  smd_before    = apply(Xd, 2, smd, treat = d$treatment),
  smd_simple_ps = apply(Xd, 2, smd, treat = d$treatment, w = d$iptw),
  smd_lasso_ps  = apply(Xd, 2, smd, treat = d$treatment, w = d$iptw_lasso),
  smd_hybrid_ps = apply(Xd, 2, smd, treat = d$treatment, w = d$iptw_ls))
write.csv(bal_all, "results/balance_all_features.csv", row.names = FALSE)

n_simple <- length(readRDS("data/covariate_labels.rds"))
eq <- function(ps) mean(pref(ps) >= 0.3 & pref(ps) <= 0.7)
diag <- data.frame(
  model = c("Simple PS (hand-picked, prior year)", "Large-scale PS (lasso only)",
            "Large-scale PS (hybrid, primary)"),
  features_offered = c(n_simple, ncol(X), ncol(X)),
  features_used = c(n_simple, n_sel_lasso, n_selected),
  auc = round(c(auc(d$ps, d$treatment), auc(d$ps_lasso, d$treatment), auc(d$ps_ls, d$treatment)), 3),
  equipoise = round(c(eq(d$ps), eq(d$ps_lasso), eq(d$ps_ls)), 3),
  max_abs_smd_after = round(c(max(abs(bal_all$smd_simple_ps)), max(abs(bal_all$smd_lasso_ps)),
                              max(abs(bal_all$smd_hybrid_ps))), 3),
  n_features_smd_over_0.1 = c(sum(abs(bal_all$smd_simple_ps) > 0.1), sum(abs(bal_all$smd_lasso_ps) > 0.1),
                              sum(abs(bal_all$smd_hybrid_ps) > 0.1)))
print(diag, row.names = FALSE)
cat(sprintf("Before adjustment: max |SMD| %.3f, %d of %d features above 0.1\n",
            max(abs(bal_all$smd_before)), sum(abs(bal_all$smd_before) > 0.1), ncol(X)))
write.csv(diag, "results/ps_model_diagnostics.csv", row.names = FALSE)

# 5. Figures: balance before vs after (every feature), and preference-score distribution
pb <- ggplot(bal_all, aes(abs(smd_before), abs(smd_hybrid_ps))) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60") +
  geom_hline(yintercept = 0.1, linetype = "dashed") + geom_vline(xintercept = 0.1, linetype = "dashed") +
  geom_point(alpha = 0.6, size = 1.5) +
  labs(x = "|SMD| before adjustment", y = "|SMD| after hybrid large-scale PS weighting",
       title = sprintf("Balance on all %d baseline features", nrow(bal_all))) +
  theme_minimal(base_size = 10)
ggsave("figures/balance_all_features.png", pb, width = 5.5, height = 5, dpi = 150)

pp <- ggplot(d, aes(pref_ls, fill = factor(treatment, labels = c("Diclofenac", "Celecoxib")))) +
  geom_density(alpha = 0.4) +
  annotate("rect", xmin = 0.3, xmax = 0.7, ymin = -Inf, ymax = Inf, alpha = 0.08) +
  labs(x = "Preference score (large-scale PS)", y = "Density", fill = NULL,
       title = sprintf("Empirical equipoise: %.0f%% of patients between 0.3 and 0.7", 100 * equipoise)) +
  theme_minimal(base_size = 10)
ggsave("figures/preference_score.png", pp, width = 6, height = 4, dpi = 150)

saveRDS(d, "data/analysis_data_ls.rds")
