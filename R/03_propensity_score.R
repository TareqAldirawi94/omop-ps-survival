# 03_propensity_score.R
# Estimate propensity scores, build IPTW weights and a 1:1 matched sample,
# and check covariate balance.

library(ggplot2)
source("R/00_functions.R")

dir.create("figures", showWarnings = FALSE)
d <- readRDS("data/analysis_data.rds")
covs <- setdiff(names(d), c("person_id", "treatment", "index_date", "time", "event"))

# Propensity score model: P(celecoxib | baseline covariates)
ps_formula <- reformulate(covs, response = "treatment")
ps_fit <- glm(ps_formula, data = d, family = binomial())
d$ps <- fitted(ps_fit)

# Stabilized inverse probability of treatment weights (ATE), truncated at the 1st/99th percentiles
p_treat <- mean(d$treatment)
d$iptw <- ifelse(d$treatment == 1, p_treat / d$ps, (1 - p_treat) / (1 - d$ps))
q <- quantile(d$iptw, c(0.01, 0.99))
d$iptw <- pmin(pmax(d$iptw, q[1]), q[2])

# 1:1 nearest-neighbour matching with caliper
d$pair_id <- match_1to1(d$ps, d$treatment)
cat("Matched pairs:", max(d$pair_id, na.rm = TRUE), "(diclofenac users:", sum(d$treatment == 0), ")\n")

# Balance: SMD before weighting, after IPTW, and in the matched sample
m <- !is.na(d$pair_id)
labels <- readRDS("data/covariate_labels.rds")
bal <- data.frame(
  covariate = covs,
  label = unname(labels[covs]),
  smd_before  = sapply(covs, function(v) smd(d[[v]], d$treatment)),
  smd_iptw    = sapply(covs, function(v) smd(d[[v]], d$treatment, d$iptw)),
  smd_matched = sapply(covs, function(v) smd(d[[v]][m], d$treatment[m]))
)
write.csv(bal, "results/balance.csv", row.names = FALSE)
cat(sprintf("Max |SMD|: before %.3f, after IPTW %.3f, matched %.3f\n",
            max(abs(bal$smd_before)), max(abs(bal$smd_iptw)), max(abs(bal$smd_matched))))

# Love plot
long <- rbind(
  data.frame(covariate = bal$label, sample = "Before", smd = abs(bal$smd_before)),
  data.frame(covariate = bal$label, sample = "IPTW",   smd = abs(bal$smd_iptw)),
  data.frame(covariate = bal$label, sample = "Matched", smd = abs(bal$smd_matched)))
long$covariate <- factor(long$covariate, levels = bal$label[order(abs(bal$smd_before))])
p <- ggplot(long, aes(smd, covariate, shape = sample, colour = sample)) +
  geom_vline(xintercept = 0.1, linetype = "dashed") +
  geom_point(size = 2) +
  labs(x = "Absolute standardized mean difference", y = NULL,
       title = "Covariate balance: celecoxib vs diclofenac") +
  theme_minimal(base_size = 10)
ggsave("figures/love_plot.png", p, width = 7, height = max(4, 0.18 * length(covs) + 1.5), dpi = 150)

# Propensity score overlap
p2 <- ggplot(d, aes(ps, fill = factor(treatment, labels = c("Diclofenac", "Celecoxib")))) +
  geom_density(alpha = 0.4) +
  labs(x = "Propensity score", y = "Density", fill = NULL, title = "Propensity score overlap") +
  theme_minimal(base_size = 10)
ggsave("figures/ps_overlap.png", p2, width = 6, height = 4, dpi = 150)

saveRDS(d, "data/analysis_data_ps.rds")
