# Data guide

Input files, not generated results. `calibration_targets.json` holds the calibration targets and their
variants:
- 2015 age-specific prison seroprevalence with the fixed precision `beta_precision` of its Beta likelihood
  (values rebuilt from an earlier NPE run's `x_obs.csv`). The stored proportions equal, to machine
  precision, 13/102, 192/1,001, 242/806, 364/754, 296/557 and 63/147. Those denominators are the
  **year-end-age** counts in prison on 31 Dec 2015 (`output/prison_2015_counts.csv`, `n_in_prison`), the
  modelled current-age definition. The current extract gives 6, 195, 237, 366, 296 and 65 positives on the
  same denominators, so the stored numerators come from an earlier extract or positivity definition. The gap
  is mainly at <20 (13 against 6 of 102). Grouping by age at admission (`positive`/`screened`, e.g. 15/122)
  comes within 0.5 points but never exactly (round-4 V3-02, correcting the round-3 V2-06 note). The main fit
  keeps the stored values; the variants `u20_6` and `revised` use 6/102 at <20 (technical audit DAT-02);
- `first_arrests`, the CNB 2015 new drug abusers by age (257, 644, 292, 94, 21, 1) times the share who
  inject (`pwid_share_by_age`, main since 2026-12-23: 8.22% at every age, from `pwid_share_hk2015.csv`;
  source in `pwid_share_source`), rounded to 21, 53, 24, 8, 2, 0 (total 108).
  `first_arrests_mode` `composition_and_total` (main): multinomial age composition plus a negative binomial
  total, mean = model total, size `first_arrests_nb_size` 5 (an assumption); `composition`: composition only;
- `community_pwid`, compared with model D + F + X (everyone in the community who has injected): Teo et al.
  2019 network scale-up for 2017, 11,000 (95% CI 6,500–17,000), log-normal SD `community_pwid_log_sd` 0.2453;
- `relapse_rate` (X -> F per year; 0 in main), `burden_term` (off in main) and the burden check numbers,
  both UNVERIFIED (`burden_note`): chronic viraemic 3,855 (Chaillon 2021, 2019, all ever-PWID; log SD 0.5
  when fitted) and HCC deaths 35–60/yr;
- `variants`: per variant, only the fields it overrides. `main` (none), `quaye3470` (Quaye et al. 2023,
  NSUM 2019, 3,470, log SD 0.414849, against D + F + X), `share_cambodia` (Cambodia 2012–13 share 13/410,
  56/788, 46/369 at 30+, Sopheab et al. 2018; proxy 8, 46, 36, 12, 3, 0), `share_kajang` (Kajang Prison,
  Malaysia, 7.34%; proxy 19, 47, 21, 7, 2, 0), `total_unfitted` (composition only), `burden` (fits the
  chronic viraemic total), `relapse032` and `relapse10` (relapse 0.032 and 0.1/yr, recalibrated). The
  share variants change entry too: `variant_params()` sets `beta` from the variant's share.
  `pi060`, `pi085` (`pi_recid` 0.6/0.85) and `u20_6` (<20 target 6/102) were added on 30 Dec 2026;
  `cess10`, `cess20`, `liver`, `cprior`, `disp`, `jcount` and `revised` on 31 Dec 2026 for the technical
  audit (`model_params` replaces `setup.R` parameters; `prior_c_sd`, `j_antibody_positive_min` and the
  dispersion fields are read by `likelihood.R`; details at the top of `scripts/calibration/targets.R`).
  `comm11000` is retired (11,000 is now main).
  `read_targets(path, variant)` in `scripts/calibration/targets.R` resolves them.

- `singstat_new_drug_abusers.csv`: SingStat/CNB new drug abusers by year and age. Only the 2015 row
  is used: `beta` in `setup.R` is these counts times the main `pwid_share_by_age` (unrounded; a share
  variant resets it). Entry into D is `beta` times
  the calibrated entry scales θ7–θ12 (≥ 1), held constant in every model year including 2016–2030.
- `singstat_drug_abusers_by_drug.csv`: SingStat table M891521 (CNB, number of drug abusers by main
  drug abused), 2015 values for all and new abusers, downloaded 2026-10-30 from
  `https://tablebuilder.singstat.gov.sg/api/table/tabledata/M891521`. Its 2015 new abusers by main drug
  are the weights of the main injecting share (`pwid_share_hk2015.csv`); a test also checks its 2015
  total against the age-split file.
- `pwid_share_hk2015.csv`: main injecting share (2026-12-23). Per Singapore main drug, the 2015 new
  abusers (`sg_new_2015`) and the Hong Kong Central Registry of Drug Abuse 2015 (65th report, Table 3d)
  share of reported users of that drug who injected it (heroin 42.8%, methamphetamine 4.8%, cannabis
  3.0%, ketamine 0.9%, cocaine 2.3%, triazolam/midazolam/zopiclone 46.7% for nimetazepam; ecstasy and
  NPS not tabulated, taken as 0). Weighted share 107.6/1,309 = 8.22%. Source (hand-entered).
- `scenario_policy_config.json`: 2026 policy and cost parameters, reconstructed from
  `docs/structured_prompt.md` and `output/scenarios_2026/cost_evidence.csv`. `end_year` (2050) is the
  last projection year; the WHO targets are still checked in 2030 (`WHO_YEAR` in `scripts/scenarios_2026.R`).
  `money_budget_sgd` is rewritten by `logs/dfx11000_20261223.sh` from the new main run (2026 F + X
  cost of S{K}_F50) before the money-mode run.
- `sps.csv` (Singapore Prison Service records; not tracked by git) is read only by
  `scripts/model/preprocess.R` for the rate fits.
