# Propensity-score survival analysis on OMOP CDM data

*Tareq Aldirawi*

A small, fully reproducible comparative cohort study on real-world-data structure, written in **SQL and R**.

**Question:** among new users of NSAIDs, is starting **celecoxib** rather than **diclofenac** associated with a different risk of **gastrointestinal (GI) bleeding** in the first year?

**Data:** the OHDSI [Eunomia](https://github.com/OHDSI/EunomiaDatasets) *GiBleed* dataset, a **synthetic** database of 2,694 patients in the **OMOP Common Data Model v5.3**. The patients are simulated, so the results show the method, not clinical evidence.

## Study design

| Element | Definition |
|---|---|
| Design | New-user, active-comparator cohort study |
| Target | First-ever exposure to celecoxib (RxNorm ingredient 1118084 and its descendants) |
| Comparator | First-ever exposure to diclofenac (RxNorm ingredient 1124300 and its descendants) |
| Inclusion | At least 365 days of prior observation; not started on both drugs the same day; no GI bleed before index |
| Outcome | First GI hemorrhage (SNOMED 192671 and descendants) |
| Time at risk | Days 1 to 365 after index, censored at end of observation |
| Baseline covariates | Age, sex, visits in the prior year, conditions and drug ingredients recorded in the prior year (present in at least 1% of the cohort) |
| Confounding control | Propensity score (logistic regression): stabilized IPTW truncated at the 1st and 99th percentiles, and 1:1 nearest-neighbour matching on the logit PS with a 0.2 SD caliper |
| Outcome model | Cox proportional hazards with robust (IPTW) or pair-clustered (matched) standard errors; Kaplan-Meier curves; PH check with Schoenfeld residuals |

Drug products are mapped to ingredients, and the outcome concept to its descendants, through the `CONCEPT_ANCESTOR` vocabulary table, as in standard OHDSI cohort definitions.

## Results (synthetic data)

Cohort: 2,630 new users (1,800 celecoxib, 830 diclofenac); 479 GI bleeds in the first year.

| Analysis | N | HR | 95% CI |
|---|---|---|---|
| Crude | 2,630 | 1.35 | 1.10 to 1.65 |
| IPTW (stabilized, truncated), robust SE | 2,630 | 1.35 | 1.09 to 1.66 |
| 1:1 PS matched, pair-clustered SE | 1,658 | 1.12 | 0.88 to 1.43 |

* **Balance:** the largest absolute standardized mean difference fell from 0.29 before adjustment to 0.04 after IPTW and 0.05 after matching (all below the usual 0.1 threshold).
* **Proportional hazards:** no evidence against PH for treatment (Schoenfeld test p = 0.11).
* **Why IPTW and matching differ:** they target different populations. IPTW estimates the effect in the whole cohort; matching keeps all diclofenac users and only the celecoxib users who resemble them, so it estimates the effect in a diclofenac-like population, with a smaller sample and a wider interval.

![Covariate balance](figures/love_plot.png)

![IPTW-weighted Kaplan-Meier](figures/km_iptw.png)

## Repository layout

```
sql/01_cohort.sql            cohort definition (new users, washout, exclusions, outcome)
sql/02_covariates.sql        baseline covariates from the prior 365 days
R/00_functions.R             SQL rendering, standardized mean difference, 1:1 caliper matching
R/01_load_cdm.R              downloads the synthetic OMOP data and loads it into SQLite
R/02_cohort_and_covariates.R runs the SQL and builds the analysis dataset
R/03_propensity_score.R      PS model, IPTW, matching, balance diagnostics
R/04_outcome_model.R         incidence rates, Kaplan-Meier, Cox models
results/                     hazard ratios, incidence rates, balance table (CSV)
figures/                     Love plot, PS overlap, weighted Kaplan-Meier curves
```

## How to run

Requires R with `DBI`, `RSQLite`, `survival`, and `ggplot2`.

```r
source("run_all.R")
```

The first run downloads the synthetic dataset (about 7 MB) from the OHDSI GitHub repository.

## Limitations and possible extensions

* Synthetic data: effect sizes are not clinically meaningful.
* Covariates are a small hand-built set; large-scale propensity models (thousands of covariates with L1 regularization, as in OHDSI `CohortMethod`) are a natural next step.
* Possible extensions: negative-control outcomes for residual bias, an on-treatment time-at-risk as a sensitivity analysis, and overlap weights.
