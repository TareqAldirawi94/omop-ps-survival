# 04_outcome_model.R
# Time-to-GI-bleed analysis: incidence rates, Kaplan-Meier curves, and Cox models
# (crude, IPTW-weighted with robust SE, and matched with pair-clustered SE).

library(survival)
library(ggplot2)

d <- readRDS("data/analysis_data_ps.rds")
d$group <- factor(d$treatment, levels = c(0, 1), labels = c("Diclofenac", "Celecoxib"))

# Incidence rates per 1,000 person-years (within the 1-year risk window)
ir <- aggregate(cbind(event, py = time / 365.25) ~ group, data = d, FUN = sum)
ir$n <- as.vector(table(d$group))
ir$rate_per_1000py <- 1000 * ir$event / ir$py
print(ir)

# Cox models
fit_crude <- coxph(Surv(time, event) ~ treatment, data = d)
fit_iptw  <- coxph(Surv(time, event) ~ treatment, data = d, weights = iptw, robust = TRUE)
dm <- d[!is.na(d$pair_id), ]
fit_match <- coxph(Surv(time, event) ~ treatment + cluster(pair_id), data = dm)

hr_row <- function(fit, label, n) {
  se <- sqrt(fit$var[1, 1])     # robust variance when robust/cluster is used
  b <- coef(fit)[1]
  data.frame(analysis = label, n = n,
             HR = exp(b), lower95 = exp(b - 1.96 * se), upper95 = exp(b + 1.96 * se),
             p_value = 2 * pnorm(-abs(b / se)))
}
hr <- rbind(hr_row(fit_crude, "Crude", nrow(d)),
            hr_row(fit_iptw,  "IPTW (stabilized, truncated), robust SE", nrow(d)),
            hr_row(fit_match, "1:1 PS matched, pair-clustered SE", nrow(dm)))
hr[, 3:6] <- round(hr[, 3:6], 3)
print(hr, row.names = FALSE)
write.csv(hr, "results/hazard_ratios.csv", row.names = FALSE)
write.csv(ir, "results/incidence_rates.csv", row.names = FALSE)

# Proportional hazards check for the IPTW model
print(cox.zph(fit_iptw))

# IPTW-weighted Kaplan-Meier curves
km <- survfit(Surv(time, event) ~ group, data = d, weights = iptw)
km_df <- data.frame(time = km$time, surv = km$surv,
                    group = rep(sub("group=", "", names(km$strata)), km$strata))
p <- ggplot(km_df, aes(time, 1 - surv, colour = group)) +
  geom_step() +
  labs(x = "Days since treatment start", y = "Cumulative incidence of GI bleed",
       colour = NULL, title = "IPTW-weighted Kaplan-Meier: GI bleed") +
  theme_minimal(base_size = 10)
ggsave("figures/km_iptw.png", p, width = 6, height = 4, dpi = 150)
