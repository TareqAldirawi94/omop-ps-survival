# 07_negative_controls.R
# Negative control outcomes and empirical calibration (Schuemie et al., 2014; 2018).
# Each negative control is analysed exactly like the main outcome (same cohort, 1-year
# time at risk, hybrid large-scale PS with IPTW, Cox model with robust SE). Their estimates
# give an empirical null distribution of systematic error, which is used to calibrate the
# p-value and confidence interval of the main estimate.

library(DBI)
library(RSQLite)
library(survival)
library(ggplot2)
source("R/00_functions.R")

# Conditions not caused by either NSAID, with at least 10 new events after a 1-year washout
nc_list <- data.frame(
  concept_id = c(40481087, 4112343, 260139, 28060, 81151, 378001, 4294548, 4218389,
                 257012, 4155034, 78272),
  name = c("Viral sinusitis", "Acute viral pharyngitis", "Acute bronchitis",
           "Streptococcal sore throat", "Sprain of ankle", "Concussion without loss of consciousness",
           "Acute bacterial sinusitis", "Whiplash injury to neck", "Chronic sinusitis",
           "Laceration of forearm", "Sprain of wrist"))

d <- readRDS("data/analysis_data_ls.rds")
con <- dbConnect(SQLite(), "data/cdm.sqlite")
nco <- dbGetQuery(con, render_sql("sql/04_negative_control_outcomes.sql",
                                  list(nc_ids = paste(nc_list$concept_id, collapse = ","))))
dbDisconnect(con)
nco <- merge(nco, d[, c("person_id", "index_date", "treatment", "iptw_ls")], by = "person_id")
# time at risk ends at 365 days or at the end of observation
con <- dbConnect(SQLite(), "data/cdm.sqlite")
oe <- dbGetQuery(con, "SELECT person_id, obs_end FROM study_cohort")
dbDisconnect(con)
nco <- merge(nco, oe, by = "person_id")

fit_nc <- function(dd) {
  dd <- dd[dd$prior_365 == 0, ]
  t_ev  <- as.numeric(as.Date(dd$first_date) - as.Date(dd$index_date))
  t_end <- pmin(as.numeric(as.Date(dd$obs_end) - as.Date(dd$index_date)), 365)
  dd$event <- as.integer(!is.na(t_ev) & t_ev <= t_end)
  dd$time  <- ifelse(dd$event == 1, t_ev, t_end)
  dd <- dd[dd$time > 0, ]
  fit <- coxph(Surv(time, event) ~ treatment, data = dd, weights = iptw_ls, robust = TRUE)
  c(n = nrow(dd), events = sum(dd$event), log_hr = unname(coef(fit)), se = sqrt(fit$var[1, 1]))
}
est <- t(sapply(split(nco, nco$outcome_id), fit_nc))
nc_res <- merge(nc_list, data.frame(concept_id = as.numeric(rownames(est)), est), by = "concept_id")
nc_res$HR <- exp(nc_res$log_hr)
nc_res$lower95 <- exp(nc_res$log_hr - 1.96 * nc_res$se)
nc_res$upper95 <- exp(nc_res$log_hr + 1.96 * nc_res$se)
nc_res <- nc_res[order(-nc_res$events), ]
print(transform(nc_res[, c("name", "events", "HR", "lower95", "upper95")],
                HR = round(HR, 2), lower95 = round(lower95, 2), upper95 = round(upper95, 2)), row.names = FALSE)
write.csv(transform(nc_res, HR = round(HR, 3), lower95 = round(lower95, 3), upper95 = round(upper95, 3),
                    log_hr = round(log_hr, 4), se = round(se, 4)),
          "results/negative_controls.csv", row.names = FALSE)

# Empirical null: log HR_i ~ Normal(mu, sigma^2 + se_i^2), fitted by maximum likelihood
negll <- function(par) {
  mu <- par[1]; sigma <- exp(par[2])
  -sum(dnorm(nc_res$log_hr, mu, sqrt(sigma^2 + nc_res$se^2), log = TRUE))
}
opt <- optim(c(0, log(0.1)), negll)
mu <- opt$par[1]; sigma <- exp(opt$par[2])
# Uncertainty in the estimated null mean (only a few negative controls), added to the calibrated SE
var_mu <- 1 / sum(1 / (sigma^2 + nc_res$se^2))

# Calibrate the primary estimate
prim <- readRDS("data/sensitivity_analyses.rds")["primary", ]
sd_tot <- sqrt(sigma^2 + prim$se^2 + var_mu)
cal <- data.frame(
  null_mean_log_hr = round(mu, 3), null_mean_se = round(sqrt(var_mu), 3), null_sd = round(sigma, 3),
  share_nc_ci_excluding_1 = round(mean(nc_res$lower95 > 1 | nc_res$upper95 < 1), 3),
  HR = round(prim$HR, 2), lower95 = round(prim$lower95, 2), upper95 = round(prim$upper95, 2),
  p_value = signif(prim$p_value, 2),
  calibrated_HR = round(exp(prim$log_hr - mu), 2),
  calibrated_lower95 = round(exp(prim$log_hr - mu - 1.96 * sd_tot), 2),
  calibrated_upper95 = round(exp(prim$log_hr - mu + 1.96 * sd_tot), 2),
  calibrated_p = signif(2 * pnorm(-abs(prim$log_hr - mu) / sd_tot), 2))
print(cal, row.names = FALSE)
write.csv(cal, "results/empirical_calibration.csv", row.names = FALSE)

# Funnel plot: each estimate against its standard error. Dashed lines: nominal p = 0.05;
# shaded area: estimates consistent with the empirical null (calibrated p > 0.05).
se_grid <- seq(0.01, max(c(nc_res$se, prim$se)) * 1.1, length.out = 200)
band <- data.frame(se = se_grid,
                   lo = exp(mu - 1.96 * sqrt(sigma^2 + se_grid^2)),
                   hi = exp(mu + 1.96 * sqrt(sigma^2 + se_grid^2)))
pts <- rbind(data.frame(HR = nc_res$HR, se = nc_res$se, type = "Negative control"),
             data.frame(HR = prim$HR, se = prim$se, type = "GI bleeding (primary)"))
p <- ggplot() +
  geom_ribbon(data = band, aes(y = se, xmin = lo, xmax = hi), fill = "grey85", orientation = "y") +
  geom_line(data = data.frame(se = se_grid, x = exp(-1.96 * se_grid)), aes(x, se), linetype = "dashed") +
  geom_line(data = data.frame(se = se_grid, x = exp(1.96 * se_grid)), aes(x, se), linetype = "dashed") +
  geom_vline(xintercept = 1, colour = "grey40") +
  geom_point(data = pts, aes(HR, se, shape = type, colour = type), size = 2.5) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4)) +
  scale_y_reverse() +
  labs(x = "Hazard ratio (log scale)", y = "Standard error of log HR", shape = NULL, colour = NULL,
       title = "Negative controls and empirical null",
       subtitle = "Dashed: nominal p = 0.05. Shaded: calibrated p > 0.05") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
ggsave("figures/negative_controls_funnel.png", p, width = 6, height = 5, dpi = 150)
