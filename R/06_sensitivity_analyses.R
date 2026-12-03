# 06_sensitivity_analyses.R
# Primary analysis and sensitivity analyses for GI bleeding within 1 year
# (celecoxib vs diclofenac), plus an E-value for unmeasured confounding.

library(survival)
library(MatchIt)
source("R/00_functions.R")

d <- readRDS("data/analysis_data_ls.rds")
bal <- read.csv("results/balance_all_features.csv")
p1 <- mean(d$treatment)

cox_hr <- function(formula, data, weights = NULL, label) {
  data$.w <- if (is.null(weights)) 1 else weights
  fit <- coxph(formula, data = data, weights = .w, robust = TRUE)
  b <- coef(fit)["treatment"]; se <- sqrt(fit$var[1, 1])
  data.frame(analysis = label, n = nrow(data), events = sum(data$event),
             HR = exp(b), lower95 = exp(b - 1.96 * se), upper95 = exp(b + 1.96 * se),
             p_value = 2 * pnorm(-abs(b / se)), log_hr = b, se = se, row.names = NULL)
}
f_trt <- Surv(time, event) ~ treatment

res <- list()
res$crude  <- cox_hr(f_trt, d, NULL, "Crude (no adjustment)")
res$simple <- cox_hr(f_trt, d, d$iptw, "Simple PS (hand-picked, prior year), IPTW")
res$lasso  <- cox_hr(f_trt, d, d$iptw_lasso, "Large-scale PS (lasso only), IPTW")
res$primary <- cox_hr(f_trt, d, d$iptw_ls, "PRIMARY: large-scale PS (hybrid), IPTW")
# Proportional hazards check for the primary model (Schoenfeld residuals)
print(cox.zph(coxph(f_trt, data = d, weights = iptw_ls, robust = TRUE)))

# Residual imbalance: also adjust the weighted Cox model for features still above |SMD| 0.1
resid_feats <- bal$feature[abs(bal$smd_hybrid_ps) > 0.1]
con <- DBI::dbConnect(RSQLite::SQLite(), "data/cdm.sqlite")
feat <- DBI::dbGetQuery(con, render_sql("sql/03_covariates_large_scale.sql",
                                        list(target_id = 1118084, comparator_id = 1124300)))
DBI::dbDisconnect(con)
for (f in resid_feats) d[[f]] <- as.integer(d$person_id %in% feat$person_id[feat$covariate == f & feat$value != 0])
f_adj <- reformulate(c("treatment", paste0("`", resid_feats, "`")), response = "Surv(time, event)")
res$adjusted <- cox_hr(f_adj, d, d$iptw_ls,
                       sprintf("Hybrid PS IPTW + outcome-model adjustment for %d residually imbalanced features",
                               length(resid_feats)))

# Overlap weights (ATO): emphasise patients in clinical equipoise; no extreme weights
w_ato <- ifelse(d$treatment == 1, 1 - d$ps_ls, d$ps_ls)
res$overlap <- cox_hr(f_trt, d, w_ato, "Hybrid PS, overlap weights")

# Trimming (Crump et al., 2009): keep 0.1 <= PS <= 0.9, recompute stabilized IPTW
dt <- d[d$ps_ls >= 0.1 & d$ps_ls <= 0.9, ]
p1t <- mean(dt$treatment)
w_trim <- ifelse(dt$treatment == 1, p1t / dt$ps_ls, (1 - p1t) / (1 - dt$ps_ls))
res$trim <- cox_hr(f_trt, dt, w_trim, "Hybrid PS, IPTW after trimming to PS 0.1-0.9")

# 1:1 caliper matching on the hybrid PS (own implementation), pair-clustered SE
d$pair_ls <- match_1to1(d$ps_ls, d$treatment)
dm <- d[!is.na(d$pair_ls), ]
fit_m <- coxph(Surv(time, event) ~ treatment + cluster(pair_ls), data = dm)
b <- coef(fit_m)[1]; se <- sqrt(fit_m$var[1, 1])
res$match <- data.frame(analysis = "Hybrid PS, 1:1 caliper matching (own code)", n = nrow(dm),
                        events = sum(dm$event), HR = exp(b), lower95 = exp(b - 1.96 * se),
                        upper95 = exp(b + 1.96 * se), p_value = 2 * pnorm(-abs(b / se)),
                        log_hr = b, se = se, row.names = NULL)

# Cross-check with MatchIt: same PS, nearest neighbour on the logit, 0.2 SD caliper,
# each diclofenac user matched to one celecoxib user (estimand ATC), random order
set.seed(2026)
mi <- matchit(treatment ~ 1, data = d, distance = qlogis(d$ps_ls), method = "nearest",
              estimand = "ATC", caliper = 0.2, std.caliper = TRUE, m.order = "random")
md <- match.data(mi)
fit_mi <- coxph(Surv(time, event) ~ treatment + cluster(subclass), data = md)
b <- coef(fit_mi)[1]; se <- sqrt(fit_mi$var[1, 1])
res$matchit <- data.frame(analysis = "Hybrid PS, 1:1 caliper matching (MatchIt cross-check)", n = nrow(md),
                          events = sum(md$event), HR = exp(b), lower95 = exp(b - 1.96 * se),
                          upper95 = exp(b + 1.96 * se), p_value = 2 * pnorm(-abs(b / se)),
                          log_hr = b, se = se, row.names = NULL)

tab <- do.call(rbind, res)
out <- tab; out[, c("HR", "lower95", "upper95")] <- round(out[, c("HR", "lower95", "upper95")], 2)
out$p_value <- signif(out$p_value, 2)
print(out[, 1:7], row.names = FALSE)
write.csv(out[, 1:7], "results/sensitivity_analyses.csv", row.names = FALSE)
saveRDS(tab, "data/sensitivity_analyses.rds")

# E-value (VanderWeele and Ding, 2017) for the primary hazard ratio. The 1-year GI-bleed risk
# is above 15%, so the HR is first converted to an approximate risk ratio (VanderWeele, 2020).
hr_to_rr <- function(hr) (1 - 0.5^sqrt(hr)) / (1 - 0.5^sqrt(1 / hr))
evalue <- function(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }
pr <- res$primary
risk <- mean(d$event)
ci_near_null <- if (pr$lower95 > 1) pr$lower95 else if (pr$upper95 < 1) pr$upper95 else 1
ev <- data.frame(one_year_risk = round(risk, 3), HR = round(pr$HR, 2),
                 approx_RR = round(hr_to_rr(pr$HR), 2),
                 evalue_point = round(evalue(hr_to_rr(pr$HR)), 2),
                 evalue_ci = if (ci_near_null == 1) 1 else round(evalue(hr_to_rr(ci_near_null)), 2))
print(ev, row.names = FALSE)
write.csv(ev, "results/evalue.csv", row.names = FALSE)

# Kaplan-Meier curves weighted with the primary (hybrid large-scale PS) IPTW
library(ggplot2)
d$group <- factor(d$treatment, levels = c(0, 1), labels = c("Diclofenac", "Celecoxib"))
km <- survfit(Surv(time, event) ~ group, data = d, weights = iptw_ls)
km_df <- data.frame(time = km$time, surv = km$surv,
                    group = rep(sub("group=", "", names(km$strata)), km$strata))
p <- ggplot(km_df, aes(time, 1 - surv, colour = group)) +
  geom_step() +
  labs(x = "Days since treatment start", y = "Cumulative incidence of GI bleed", colour = NULL,
       title = "Kaplan-Meier, weighted by the primary large-scale PS (IPTW)") +
  theme_minimal(base_size = 10)
ggsave("figures/km_primary.png", p, width = 6, height = 4, dpi = 150)
