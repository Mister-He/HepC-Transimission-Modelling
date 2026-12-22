# Calibration output guide

All folders share one posterior target:
- **Parameters (13):** six log contact scales, six log entry scales (entry into D = scale × CNB
  2015 new drug abusers × age-specific injecting share, scale 1–100) and log `c` (first arrest = `c` × re-arrest, 0.5–100).
- **Prior:** fixed independent Normal, truncated to the bounds: contact scales N(0, 1.5), entry
  scales N(0, 2.5) truncated at 0 (half-normal; SD 1 before 21 Dec 2026), log `c` N(0, 0.5) (`prior_spec()` in
  `scripts/calibration/likelihood.R`).
- **Likelihood (`nll_targets()`):** 2015 prison seroprevalence, Beta(p·φ, (1−p)·φ) with φ = 100;
  age composition of the proxy first arrests (CNB 2015 new drug abusers × injecting share, rounded:
  8, 46, 36, 12, 3, 0) against the model shares of `c·λ3·D`, multinomial conditional on the total;
  since 22 Dec 2026 also the total (105) as negative binomial (mean = model total, size 5) and
  Quaye et al. 2023 community PWID 3,470 against model D + F + X, log-normal (SD 0.41485). The
  folders below fitted before that date used the composition only and Teo 2019 11,000 against
  D + F (SD 0.245). Variants (`--variant`, `data/calibration_targets.json`): comm11000,
  total_unfitted, burden, relapse032, relapse10.
- **Restriction:** parameter bounds and the 10-year equilibrium check.
- **Solver:** daily RK4.

See `MANUAL.md` §10 for the commands.

| Folder | Role | Contents | Written by |
| --- | --- | --- | --- |
| `r_20261223_dfx3470/` | production once run (`logs/redesign_20261223.sh`) | Main-variant Nelder–Mead fit to the 22 Dec 2026 targets | `scripts/run_calibration.R` |
| `sens_<variant>/` | sensitivity (once run) | `nm/` (Nelder–Mead) and `mcmc/` (reference MCMC, 2015 predictions and overlap CSV) per calibration variant | `logs/redesign_20261223.sh` |
| `mcmc_reference_<variant>/`, `mcmc_sbc_<variant>/` | default folders only | Where the scripts write a non-main variant when `--out-dir` is not given; the production batch uses `sens_<variant>/` instead | `scripts/run_mcmc_reference.R`, `scripts/sbc_mcmc.R` |
| `r_20261103_agepop/` | production until the redesign batch (pre-variant fit: read as main with a warning) | Nelder–Mead multi-start fit (posterior mode), after the 2026-11-03 mortality fix | `scripts/run_calibration.R` |
| `r_20261030_agepop/` | superseded (old mortality) | Previous Nelder–Mead fit; kept until the authors remove it | `scripts/run_calibration.R` |
| `mcmc_reference/` | **production posterior** | 8 chains × 40,000 retained iterations, stored every 10th (32,000 draws, `mcmc_draws.csv`); diagnostics, trace plots, adaptation and jump records, run config; 2015 stratum predictions (`model_prediction_2015_*`) and a predictive cache for the calibration figure | `scripts/run_mcmc_reference.R`, `scripts/predict_2015_posterior.R` |
| `smr_sensitivity/` | sensitivity only (old 7-parameter design, 2026-10-22; not rerun) | Nelder–Mead fits with the PWID mortality ratios at their CI bounds (predictions, solutions, config) | `scripts/run_calibration.R --smr-viraemic --smr-nonviraemic` |
| `mcmc_sbc/` | check only | Direct SBC of the reference MCMC: true prior draws (`theta_true.csv`, `x_true.csv`), synthetic targets, one chain per dataset, ranks and coverage (`mcmc_sbc_summary.csv`) | `scripts/sbc_mcmc.R` |
| `sens_pwid_kajang/` | sensitivity only (2026-12-21) | Kajang 7.34% injecting share at every age: `nm/` (Nelder–Mead) and `mcmc/` (reference MCMC), copied from `logs/wt_kajang` | `logs/recal_pwid_sens_20261221.sh` |
| `sens_entry_prior_sd1/` | sensitivity only (2026-12-21) | Nelder–Mead posterior mode with the old entry-scale prior (half-normal SD 1) | `scripts/run_calibration.R --entry-prior-sd 1` |
| `r_20261215_prisonpwid/` | historical (S3.5 of the archived draft) | Deterministic fit to the D + F + X and screened-prison-count targets of 15 Dec 2026 | `scripts/run_calibration.R` |
