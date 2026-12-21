# Data guide

Input files, not generated results. `calibration_targets.json` holds the three calibration targets:
2015 age-specific prison seroprevalence with the fixed precision `beta_precision` of its Beta
likelihood (values rebuilt from an earlier NPE run's `x_obs.csv`); `first_arrests`, the CNB 2015
new drug abusers by age (257, 644, 292, 94, 21, 1) times the age-specific share who inject
(`pwid_share_by_age`: 13/410, 56/788 and 46/369 at 30+, Cambodia 2012–13 national survey, Sopheab et al.
2018, Table 1; source in `pwid_share_source`), rounded to 8, 46, 36, 12, 3, 0, of which only the age
composition is fitted (multinomial conditional on the total; `first_arrests_likelihood`); and `community_pwid`, the
Teo et al. 2019 network scale-up estimate of injecting drug users in Singapore (11,000, 95% CI
6,500–17,000, survey year `community_pwid_year` 2017), with log-normal SD `community_pwid_log_sd`
taken from the CI.

- `singstat_new_drug_abusers.csv`: SingStat/CNB new drug abusers by year and age. Only the 2015 row
  is used: `beta` in `setup.R` is these counts times `pwid_share_by_age` (unrounded). Entry into D is `beta` times
  the calibrated entry scales θ7–θ12 (≥ 1), held constant in every model year including 2016–2030.
- `singstat_drug_abusers_by_drug.csv`: SingStat table M891521 (CNB, number of drug abusers by main
  drug abused), 2015 values for all and new abusers, downloaded 2026-10-30 from
  `https://tablebuilder.singstat.gov.sg/api/table/tabledata/M891521`. Used only by a test that checks
  its 2015 total against the age-split file; main drug is not route of use, so it no longer sets the
  injecting share (2026-12-21).
- `scenario_policy_config.json`: 2026 policy and cost parameters, reconstructed from
  `docs/structured_prompt.md` and `output/scenarios_2026/cost_evidence.csv`. `end_year` (2050) is the
  last projection year; the WHO targets are still checked in 2030 (`WHO_YEAR` in `scripts/scenarios_2026.R`).
- `sps.csv` (Singapore Prison Service records; not tracked by git) is read only by
  `scripts/model/preprocess.R` for the rate fits.
