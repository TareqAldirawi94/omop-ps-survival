# Propensity-score survival analysis on OMOP CDM data

*Tareq Aldirawi*

A reproducible comparative cohort study on real-world-data structure, written in **SQL and R**, following the OHDSI way of working: an explicit protocol, a large-scale propensity model, study diagnostics, sensitivity analyses, negative control outcomes with empirical calibration, and an E-value.

**Question:** among new users of NSAIDs, is starting **celecoxib** rather than **diclofenac** associated with a different risk of **gastrointestinal (GI) bleeding** in the first year?

**Data:** the OHDSI [Eunomia](https://github.com/OHDSI/EunomiaDatasets) *GiBleed* dataset, a **synthetic** database of 2,694 patients in the **OMOP Common Data Model v5.3**. The patients are simulated, so the results show the method, not clinical evidence.

**Headline.** Unadjusted, celecoxib users bleed more (HR 1.35). Most of that difference is **channeling bias**: celecoxib was preferentially given to patients with a history of GI disease, such as peptic ulcer. A simple propensity model that looked only at the prior year missed this. After a large-scale propensity model, the hazard ratio is 1.14 (95% CI 0.92 to 1.42), and after empirical calibration with negative controls it is 1.02 (0.77 to 1.36).

## Study protocol (target trial emulation)

| Protocol element | Target trial | Emulation in the OMOP data |
|---|---|---|
| Eligibility | Adults starting an NSAID, no prior GI bleed, no prior use of either drug | First-ever exposure to celecoxib or diclofenac; at least 365 days of prior observation; no GI bleed before index; not started on both drugs the same day |
| Treatment strategies | Initiate celecoxib vs initiate diclofenac | Target: celecoxib (RxNorm ingredient 1118084 and descendants); comparator: diclofenac (1124300 and descendants) |
| Assignment | Randomized | Not randomized: confounding adjusted with a large-scale propensity score (202 baseline features) |
| Time zero | Randomization | Date of first dispensing (index date), so eligibility, treatment start and follow-up start coincide and immortal time is avoided |
| Outcome | GI bleeding | First GI hemorrhage after index (SNOMED 192671 and descendants) |
| Follow-up | 1 year | Days 1 to 365 after index, censored at end of observation |
| Causal contrast | Intention-to-treat effect | Initiation (ITT-like) effect in the whole cohort (IPTW) |
| Primary analysis | Cox model | Cox model weighted by stabilized IPTW from the hybrid large-scale PS (truncated at the 1st/99th percentiles), robust SE |
| Sensitivity analyses | | Simple and lasso-only PS models, outcome-model adjustment for residual imbalance, overlap weights, PS trimming, 1:1 caliper matching (own code and MatchIt) |
| Bias assessment | | 11 negative control outcomes with empirical calibration; E-value for unmeasured confounding |

Drug products are mapped to ingredients, and the outcome concept to its descendants, through the `CONCEPT_ANCESTOR` vocabulary table, as in standard OHDSI cohort definitions.

## Propensity score models

The cohort has 2,630 new users (1,800 celecoxib, 830 diclofenac) and 479 GI bleeds in the first year (241 vs 174 per 1,000 person-years). Three propensity models were compared, and balance was always checked on **all 202 baseline features** (age group, sex, decade of index date, prior-year visits, and every condition and drug ingredient in the prior year or at any time before index):

| Model | Features used | AUC | Equipoise | Max \|SMD\| after weighting | Features with \|SMD\| > 0.1 |
|---|---|---|---|---|---|
| Before adjustment | | | | 0.48 | 10 |
| Simple (13 hand-picked covariates, prior year only) | 13 | 0.59 | 94% | 0.26 | 5 |
| Large-scale, lasso only | 6 of 202 | 0.63 | 100% | 0.13 | 3 |
| **Large-scale, hybrid (primary)** | 37 of 202 | 0.64 | 83% | 0.13 | 3 |

*Equipoise: share of patients with a preference score between 0.3 and 0.7 (Walker et al., 2013).*

* **What the simple model missed:** it balanced its own 13 covariates, but GI history at any time before index stayed imbalanced. History of peptic ulcer, the most imbalanced feature (SMD 0.48), still had SMD 0.26 after weighting.
* **Why the hybrid model:** a lasso tuned for predicting treatment drops confounders that predict treatment only weakly but predict the outcome strongly. The hybrid model therefore leaves known risk factors for NSAID-related GI bleeding **unpenalized**: age group, sex, history of peptic ulcer, angiodysplasia of stomach, esophagitis, ulcerative colitis and colon polyp, and use of aspirin, clopidogrel, heparin, corticosteroids and other NSAIDs. The lasso selects among the remaining features (cross-validated penalty); here it added none. Every pre-specified feature, including all GI-history features, ends below |SMD| 0.07; history of peptic ulcer falls from 0.48 to 0.04. The lasso-only model left peptic ulcer at 0.12.
* **Residual imbalance:** three features remain slightly above 0.1 (prior-year acute viral pharyngitis 0.13, ever ampicillin 0.11, ever ankle fracture 0.10). None is a plausible cause of GI bleeding, and adjusting for them in the outcome model does not change the result (see below).

![Balance on all features](figures/balance_all_features.png)

![Preference score](figures/preference_score.png)

The second hump of celecoxib users at high preference scores is the channeled, high-GI-risk group.

## Primary and sensitivity analyses

| Analysis | N | HR | 95% CI |
|---|---|---|---|
| Crude (no adjustment) | 2,630 | 1.35 | 1.10 to 1.65 |
| Simple PS, IPTW | 2,630 | 1.35 | 1.09 to 1.66 |
| Large-scale PS (lasso only), IPTW | 2,630 | 1.21 | 0.98 to 1.50 |
| **Primary: large-scale PS (hybrid), IPTW** | 2,630 | **1.14** | **0.92 to 1.42** |
| Hybrid PS IPTW + adjustment for the 3 residually imbalanced features | 2,630 | 1.15 | 0.92 to 1.42 |
| Hybrid PS, overlap weights | 2,630 | 0.99 | 0.80 to 1.23 |
| Hybrid PS, IPTW after trimming to PS 0.1 to 0.9 | 2,593 | 1.09 | 0.87 to 1.36 |
| Hybrid PS, 1:1 caliper matching (own code) | 1,658 | 0.91 | 0.71 to 1.17 |
| Hybrid PS, 1:1 caliper matching (MatchIt cross-check) | 1,658 | 0.93 | 0.72 to 1.19 |

* Every analysis built on the hybrid model gives a hazard ratio between 0.91 and 1.15, with a confidence interval that includes 1.
* Overlap weights and matching estimate the effect in different populations (patients in equipoise; a diclofenac-like population) than IPTW (the whole cohort). Their somewhat lower estimates are consistent with the remaining excess risk sitting in the high-GI-risk patients who were channeled to celecoxib.
* My matching code and the MatchIt package agree (0.91 vs 0.93), which checks the implementation.
* No evidence against proportional hazards for the primary model (Schoenfeld test p = 0.23).

![Kaplan-Meier, primary weights](figures/km_primary.png)

## Negative controls and empirical calibration

Negative controls are outcomes that neither drug is believed to cause, so their true hazard ratio is 1. Each was analysed exactly like GI bleeding (same cohort, time at risk, primary PS weights and Cox model). Exact condition concepts were used so the outcomes do not overlap, with a 1-year washout because these are acute, recurring conditions. Eleven conditions had at least 10 new events: viral sinusitis (239 events), acute viral pharyngitis (172), acute bronchitis (103), streptococcal sore throat (30), ankle sprain (24), concussion (18), acute bacterial sinusitis (17), whiplash (16), chronic sinusitis (12), wrist sprain (10) and forearm laceration (10).

* None of the 11 confidence intervals excludes 1.
* The empirical null (log HR ~ Normal(mu, sigma^2 + SE^2), fitted by maximum likelihood) is centred at **HR 1.12**, a small systematic bias that makes celecoxib look worse, with no extra spread detected (sigma close to 0).
* **Calibrated primary estimate: HR 1.02 (95% CI 0.77 to 1.36), p = 0.87**, compared with 1.14 (0.92 to 1.42), p = 0.23, before calibration. The calibrated interval also carries the uncertainty in the estimated null mean.

![Negative controls](figures/negative_controls_funnel.png)

## Unmeasured confounding (E-value)

The 1-year GI-bleed risk is 18%, so the hazard ratio (1.14) was first converted to an approximate risk ratio (1.10; VanderWeele, 2020). The E-value is **1.42**: an unmeasured confounder would need a risk ratio of at least 1.42 with both treatment choice and GI bleeding, beyond the measured covariates, to explain away the point estimate. The confidence interval already includes 1, so its E-value is 1.

## Repository layout

```
sql/01_cohort.sql                    cohort definition (new users, washout, exclusions, outcome)
sql/02_covariates.sql                simple covariate set (prior 365 days)
sql/03_covariates_large_scale.sql    202-feature set for the large-scale PS
sql/04_negative_control_outcomes.sql negative control outcomes
R/00_functions.R                     SQL rendering, standardized mean difference, 1:1 caliper matching
R/01_load_cdm.R                      downloads the synthetic OMOP data and loads it into SQLite
R/02_cohort_and_covariates.R         runs the cohort SQL and builds the analysis dataset
R/03_propensity_score.R              simple PS model, IPTW, matching, balance
R/04_outcome_model.R                 Cox models with the simple PS
R/05_large_scale_ps.R                lasso and hybrid large-scale PS, diagnostics, balance on all features
R/06_sensitivity_analyses.R          primary analysis, sensitivity analyses, PH check, E-value
R/07_negative_controls.R             negative controls, empirical null, calibrated estimate
results/                             CSV tables for every analysis
figures/                             balance, preference score, Kaplan-Meier, negative controls
```

## How to run

Requires R with `DBI`, `RSQLite`, `survival`, `ggplot2`, `Matrix`, `glmnet` and `MatchIt`.

```r
source("run_all.R")   # about 3 minutes
```

The first run downloads the synthetic dataset (about 7 MB) from the OHDSI GitHub repository.

## Limitations

* **Synthetic data:** effect sizes are not clinically meaningful.
* **No on-treatment analysis:** drug exposures in this dataset are single-day records with no days' supply, so treatment duration cannot be defined; only an initiation (ITT-like) analysis is possible.
* **Few negative controls:** OHDSI studies typically use 50 or more. With 11, the empirical null is imprecise, and this simplified calibration assumes the same systematic error for every effect size.
* **Pre-specified confounders** were chosen by clinical knowledge; a different list could change the hybrid model.
* No positive control outcomes, so the coverage of the calibrated intervals was not evaluated.
