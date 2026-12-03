# 01_load_cdm.R
# Download the OHDSI Eunomia "GiBleed" synthetic dataset (OMOP CDM v5.3)
# and load its CSV tables into a local SQLite database.
# The data are synthetic (simulated patients), so results are for practice only.

library(DBI)
library(RSQLite)

zip_url  <- "https://raw.githubusercontent.com/OHDSI/EunomiaDatasets/main/datasets/GiBleed/GiBleed_5.3.zip"
zip_file <- "data/GiBleed_5.3.zip"
csv_dir  <- "data/GiBleed_5.3"
db_file  <- "data/cdm.sqlite"

dir.create("data", showWarnings = FALSE)
if (!file.exists(zip_file)) download.file(zip_url, zip_file, mode = "wb")
if (!dir.exists(csv_dir)) unzip(zip_file, exdir = "data")

# Tables needed for this study
tables <- c("person", "observation_period", "drug_exposure", "drug_era",
            "condition_occurrence", "visit_occurrence", "concept", "concept_ancestor")

con <- dbConnect(SQLite(), db_file)
for (tb in tables) {
  df <- read.csv(file.path(csv_dir, paste0(toupper(tb), ".csv")),
                 colClasses = "character", na.strings = "")
  names(df) <- tolower(names(df))
  # store id and concept columns as numbers; keep dates as ISO text (SQLite reads them with julianday())
  text_ids <- c("vocabulary_id", "domain_id", "concept_class_id")   # these *_id columns are text
  num_cols <- setdiff(grep("(_id|year_of_birth)$", names(df), value = TRUE), text_ids)
  df[num_cols] <- lapply(df[num_cols], as.numeric)
  dbWriteTable(con, tb, df, overwrite = TRUE)
}
cat("Loaded tables:\n")
for (tb in tables) cat(sprintf("  %-22s %7d rows\n", tb, dbGetQuery(con, paste("SELECT COUNT(*) n FROM", tb))$n))
dbDisconnect(con)
