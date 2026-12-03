-- 03_covariates_large_scale.sql
-- Broad baseline feature set for a large-scale propensity model, in the spirit of OHDSI
-- FeatureExtraction: demographics, calendar time, and every condition and drug ingredient
-- recorded in the prior 365 days and at any time before the index date.
-- Returns long-format rows (person_id, covariate, value); absent features are 0.

-- Age in 5-year groups, sex, decade of the index date, visits in the prior year
SELECT c.person_id,
       'age_group_' || (((CAST(strftime('%Y', c.index_date) AS INTEGER) - p.year_of_birth) / 5) * 5) AS covariate,
       1 AS value
FROM study_cohort c JOIN person p ON c.person_id = p.person_id

UNION ALL
SELECT c.person_id, 'female', CASE WHEN p.gender_concept_id = 8532 THEN 1 ELSE 0 END
FROM study_cohort c JOIN person p ON c.person_id = p.person_id

UNION ALL
SELECT c.person_id, 'index_decade_' || substr(c.index_date, 1, 3) || '0', 1
FROM study_cohort c

UNION ALL
SELECT c.person_id, 'n_visits_prior_year', COUNT(v.visit_occurrence_id)
FROM study_cohort c
LEFT JOIN visit_occurrence v
  ON v.person_id = c.person_id
 AND julianday(v.visit_start_date) BETWEEN julianday(c.index_date) - 365 AND julianday(c.index_date) - 1
GROUP BY c.person_id

-- Conditions: prior 365 days, and any time before index
UNION ALL
SELECT DISTINCT c.person_id, 'cond365_' || CAST(co.condition_concept_id AS INTEGER), 1
FROM study_cohort c
JOIN condition_occurrence co
  ON co.person_id = c.person_id
 AND julianday(co.condition_start_date) BETWEEN julianday(c.index_date) - 365 AND julianday(c.index_date) - 1

UNION ALL
SELECT DISTINCT c.person_id, 'condany_' || CAST(co.condition_concept_id AS INTEGER), 1
FROM study_cohort c
JOIN condition_occurrence co
  ON co.person_id = c.person_id
 AND julianday(co.condition_start_date) < julianday(c.index_date)

-- Drug ingredients (DRUG_ERA): prior 365 days, and any time before index
UNION ALL
SELECT DISTINCT c.person_id, 'drug365_' || CAST(de.drug_concept_id AS INTEGER), 1
FROM study_cohort c
JOIN drug_era de
  ON de.person_id = c.person_id
 AND julianday(de.drug_era_start_date) BETWEEN julianday(c.index_date) - 365 AND julianday(c.index_date) - 1
WHERE de.drug_concept_id NOT IN (@target_id, @comparator_id)

UNION ALL
SELECT DISTINCT c.person_id, 'drugany_' || CAST(de.drug_concept_id AS INTEGER), 1
FROM study_cohort c
JOIN drug_era de
  ON de.person_id = c.person_id
 AND julianday(de.drug_era_start_date) < julianday(c.index_date)
WHERE de.drug_concept_id NOT IN (@target_id, @comparator_id);
