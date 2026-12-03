# 02_cohort_and_covariates.R
# Build the study cohort with SQL on the OMOP CDM and extract baseline covariates.

library(DBI)
library(RSQLite)
source("R/00_functions.R")

params <- list(target_id = 1118084,      # celecoxib (RxNorm ingredient)
               comparator_id = 1124300,  # diclofenac (RxNorm ingredient)
               outcome_id = 192671)      # gastrointestinal hemorrhage (SNOMED)

con <- dbConnect(SQLite(), "data/cdm.sqlite")

# 1. Cohort
run_sql_script(con, render_sql("sql/01_cohort.sql", params))
cohort <- dbGetQuery(con, "SELECT * FROM study_cohort")
# Time-at-risk: days 1 to 365 after the index date (censored earlier if observation ends)
risk_window <- 365
t_event <- as.numeric(as.Date(cohort$outcome_date) - as.Date(cohort$index_date))  # NA if no bleed
t_obs   <- as.numeric(as.Date(cohort$obs_end) - as.Date(cohort$index_date))
cohort$event <- as.integer(!is.na(t_event) & t_event <= pmin(t_obs, risk_window))
cohort$time  <- ifelse(cohort$event == 1, t_event, pmin(t_obs, risk_window))
cohort <- cohort[cohort$time > 0, ]

# Attrition summary
cat("Cohort size:", nrow(cohort), "\n")
print(table(treatment = ifelse(cohort$treatment == 1, "celecoxib", "diclofenac"),
            GI_bleed = cohort$event))

# 2. Covariates (long format) -> wide matrix
cov_long <- dbGetQuery(con, render_sql("sql/02_covariates.sql", params))
dbDisconnect(con)

wide <- reshape(cov_long, idvar = "person_id", timevar = "covariate", direction = "wide")
names(wide) <- sub("^value\\.", "", names(wide))
wide[is.na(wide)] <- 0

# Keep binary covariates present in at least 1% of the cohort (avoids unstable PS terms)
bin_cols <- grep("^(cond_|drug_)", names(wide), value = TRUE)
prev <- colMeans(wide[bin_cols] > 0)
keep <- bin_cols[prev >= 0.01 & prev <= 0.99]
wide <- wide[, c("person_id", "age_at_index", "female", "n_visits_prior_year", keep)]

# Readable labels for the covariates (concept names from the vocabulary)
ids <- as.numeric(sub("^(cond|drug)_", "", keep))
con <- dbConnect(SQLite(), "data/cdm.sqlite")
nm <- dbGetQuery(con, paste0("SELECT concept_id, concept_name FROM concept WHERE concept_id IN (",
                             paste(ids, collapse = ","), ")"))
dbDisconnect(con)
labels <- c(age_at_index = "Age at index", female = "Female",
            n_visits_prior_year = "Visits in prior year")
labels[keep] <- paste0(ifelse(grepl("^cond", keep), "Condition: ", "Drug: "),
                       nm$concept_name[match(ids, nm$concept_id)])
saveRDS(labels, "data/covariate_labels.rds")

analysis <- merge(cohort[, c("person_id", "treatment", "index_date", "time", "event")],
                  wide, by = "person_id")
dir.create("results", showWarnings = FALSE)
saveRDS(analysis, "data/analysis_data.rds")
cat("Covariates kept:", ncol(wide) - 1, "\n")
