-- 02_covariates.sql
-- Baseline covariates measured in the 365 days before the index date (index day excluded).
-- Returns long-format rows: one row per person and covariate that is present.

-- Demographics
SELECT c.person_id,
       'age_at_index' AS covariate,
       CAST(strftime('%Y', c.index_date) AS INTEGER) - p.year_of_birth AS value
FROM study_cohort c JOIN person p ON c.person_id = p.person_id

UNION ALL
SELECT c.person_id, 'female', CASE WHEN p.gender_concept_id = 8532 THEN 1 ELSE 0 END
FROM study_cohort c JOIN person p ON c.person_id = p.person_id

-- Number of visits in the prior year
UNION ALL
SELECT c.person_id, 'n_visits_prior_year', COUNT(v.visit_occurrence_id)
FROM study_cohort c
LEFT JOIN visit_occurrence v
  ON v.person_id = c.person_id
 AND julianday(v.visit_start_date) BETWEEN julianday(c.index_date) - 365 AND julianday(c.index_date) - 1
GROUP BY c.person_id

-- Conditions recorded in the prior year (one indicator per condition concept)
UNION ALL
SELECT DISTINCT c.person_id, 'cond_' || CAST(co.condition_concept_id AS INTEGER), 1
FROM study_cohort c
JOIN condition_occurrence co
  ON co.person_id = c.person_id
 AND julianday(co.condition_start_date) BETWEEN julianday(c.index_date) - 365 AND julianday(c.index_date) - 1

-- Drug ingredients used in the prior year (DRUG_ERA is at ingredient level)
UNION ALL
SELECT DISTINCT c.person_id, 'drug_' || CAST(de.drug_concept_id AS INTEGER), 1
FROM study_cohort c
JOIN drug_era de
  ON de.person_id = c.person_id
 AND julianday(de.drug_era_start_date) BETWEEN julianday(c.index_date) - 365 AND julianday(c.index_date) - 1
WHERE de.drug_concept_id NOT IN (@target_id, @comparator_id);
