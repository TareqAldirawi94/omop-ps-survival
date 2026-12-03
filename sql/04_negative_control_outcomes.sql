-- 04_negative_control_outcomes.sql
-- Negative control outcomes: conditions that neither celecoxib nor diclofenac is believed
-- to cause, so their true hazard ratio is 1. Any departure from 1 reflects systematic error
-- (residual confounding, selection or measurement bias) shared with the main analysis.
-- For each cohort member and negative control, returns:
--   prior_365 = 1 if the condition was recorded in the 365 days up to and including index
--               (such patients are excluded for that outcome: a 1-year washout, because these
--               are acute, recurring conditions)
--   first_date = first occurrence after index (NULL if none)
-- Exact concepts are used (no descendants) so that the outcomes do not overlap.

WITH nc AS (
  SELECT concept_id FROM concept WHERE concept_id IN (@nc_ids)
)
SELECT c.person_id,
       nc.concept_id AS outcome_id,
       CASE WHEN EXISTS (SELECT 1 FROM condition_occurrence p
                          WHERE p.person_id = c.person_id
                            AND p.condition_concept_id = nc.concept_id
                            AND julianday(p.condition_start_date)
                                BETWEEN julianday(c.index_date) - 365 AND julianday(c.index_date))
            THEN 1 ELSE 0 END AS prior_365,
       (SELECT MIN(o.condition_start_date) FROM condition_occurrence o
         WHERE o.person_id = c.person_id
           AND o.condition_concept_id = nc.concept_id
           AND o.condition_start_date > c.index_date) AS first_date
FROM study_cohort c CROSS JOIN nc;
