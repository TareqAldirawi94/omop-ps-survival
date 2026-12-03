-- 01_cohort.sql
-- New-user cohort: first exposure to celecoxib (target) or diclofenac (comparator).
-- Drug products are mapped to their ingredient through CONCEPT_ANCESTOR.
-- Inclusion:
--   * first-ever exposure to either drug (new-user design)
--   * at least 365 days of observation before the index date
--   * not started on both drugs on the same day
--   * no gastrointestinal bleed before the index date
-- Follow-up (intention-to-treat): from index to the first GI bleed or the end of observation;
-- the R script then applies a 1-year risk window (days 1 to 365).

DROP TABLE IF EXISTS study_cohort;

CREATE TABLE study_cohort AS
WITH exposures AS (
  SELECT de.person_id,
         ca.ancestor_concept_id          AS ingredient_id,
         MIN(de.drug_exposure_start_date) AS first_date
  FROM drug_exposure de
  JOIN concept_ancestor ca
    ON de.drug_concept_id = ca.descendant_concept_id
  WHERE ca.ancestor_concept_id IN (@target_id, @comparator_id)
  GROUP BY de.person_id, ca.ancestor_concept_id
),
first_any AS (
  SELECT person_id, MIN(first_date) AS index_date
  FROM exposures
  GROUP BY person_id
),
index_exposure AS (           -- the drug(s) started on the index date
  SELECT e.person_id, e.ingredient_id, f.index_date
  FROM exposures e
  JOIN first_any f
    ON e.person_id = f.person_id AND e.first_date = f.index_date
),
single_drug AS (              -- drop people who started both drugs the same day
  SELECT person_id
  FROM index_exposure
  GROUP BY person_id
  HAVING COUNT(*) = 1
),
outcomes AS (                 -- every GI bleed record (concept and its descendants)
  SELECT co.person_id, co.condition_start_date AS outcome_date
  FROM condition_occurrence co
  JOIN concept_ancestor ca
    ON co.condition_concept_id = ca.descendant_concept_id
  WHERE ca.ancestor_concept_id = @outcome_id
)
SELECT ie.person_id,
       CASE WHEN ie.ingredient_id = @target_id THEN 1 ELSE 0 END AS treatment,
       ie.index_date,
       op.observation_period_end_date AS obs_end,
       (SELECT MIN(o.outcome_date) FROM outcomes o
         WHERE o.person_id = ie.person_id AND o.outcome_date > ie.index_date
           AND o.outcome_date <= op.observation_period_end_date) AS outcome_date
FROM index_exposure ie
JOIN single_drug sd ON ie.person_id = sd.person_id
JOIN observation_period op
  ON ie.person_id = op.person_id
 AND ie.index_date BETWEEN op.observation_period_start_date AND op.observation_period_end_date
WHERE julianday(ie.index_date) - julianday(op.observation_period_start_date) >= 365
  AND NOT EXISTS (SELECT 1 FROM outcomes o
                   WHERE o.person_id = ie.person_id AND o.outcome_date <= ie.index_date);
