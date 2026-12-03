# run_all.R: reproduces the full analysis from raw data to results.
# Packages: DBI, RSQLite, survival, ggplot2
source("R/01_load_cdm.R")
source("R/02_cohort_and_covariates.R")
source("R/03_propensity_score.R")
source("R/04_outcome_model.R")
