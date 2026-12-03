# run_all.R: reproduces the full analysis from raw data to results.
# Packages: DBI, RSQLite, survival, ggplot2, Matrix, glmnet, MatchIt
source("R/01_load_cdm.R")                # download synthetic OMOP data, load into SQLite
source("R/02_cohort_and_covariates.R")   # SQL cohort, simple covariate set
source("R/03_propensity_score.R")        # simple PS model (hand-picked covariates)
source("R/04_outcome_model.R")           # Cox models with the simple PS
source("R/05_large_scale_ps.R")          # large-scale PS: lasso and hybrid, diagnostics
source("R/06_sensitivity_analyses.R")    # primary analysis, sensitivity analyses, E-value
source("R/07_negative_controls.R")       # negative controls and empirical calibration
