# Calibration output guide

Posterior target of the current design (older folders differ; see their rows):
- **Parameters (13):** six log contact scales, six log entry scales (entry into D = scale × CNB
  2015 new drug abusers × injecting share, scale 1–100) and log `c` (first arrest = `c` × re-arrest, 0.5–100).
- **Prior:** fixed independent Normal, truncated to the bounds: contact scales N(0, 1.5), entry
  scales N(0, 2.5) truncated at 0 (half-normal; SD 1 before 21 Dec 2026), log `c` N(0, 0.5) (`prior_spec()` in
  `scripts/calibration/likelihood.R`).
- **Likelihood (`nll_targets()`, design of 23 Dec 2026):** 2015 prison seroprevalence,
  Beta(p·φ, (1−p)·φ) with φ = 100; age composition of the proxy first arrests (CNB 2015 new drug
  abusers × injecting share 8.22%, Hong Kong 2015 × Singapore drug mix, rounded: 21, 53, 24, 8, 2, 0)
  against the model shares of `c·λ3·D`, multinomial conditional on the total, plus the total (108)
  as negative binomial (mean = model total, size 5); Teo et al. 2019 community PWID 11,000 (2017)
  against model D + F + X, log-normal (SD 0.2453). Variants (`--variant`,
  `data/calibration_targets.json`): quaye3470 (3,470 on D + F + X, SD 0.41485), share_cambodia,
  share_kajang (entry and proxy from another injecting share), total_unfitted, burden, relapse032,
  relapse10. `comm11000` is retired. Older folders used earlier designs (see their rows).
- **Feasibility tension:** with about 108 first arrests a year the constant-entry 2015 equilibrium
  cannot match every count. The main posterior (4,000 draws) reaches D + F + X 10,272 (6,830–15,617)
  against 11,000, but gives 262 (177–399) first arrests a year against the proxy 108 and holds 1,733
  (1,176–2,631) in prison against 8,725 held (not fitted). Liver deaths 41 (27–65) a year.
- **Natural history:** CC/DC → HCC 0.069 a year since 23 Dec 2026 (0.014 in every older folder).
- **Restriction:** parameter bounds and the 10-year equilibrium check.
- **Solver:** daily RK4.

See `MANUAL.md` §10 for the commands.

| Folder | Role | Contents | Written by |
| --- | --- | --- | --- |
| `r_20261223_dfx11000/` | **production main fit** (`logs/dfx11000_20261223.sh`, 23 Dec 2026) | Main-variant Nelder–Mead fit to the 23 Dec 2026 design: 8 of 8 starts converged, objective 6.8605–6.9063; best `perturb_5`: `c` 1.15, D + F + X 9,190, first arrests 231, entry scales 2.47, 2.40, 1.71, 1.36, 1.00, 1.00 (50–59 and 60+ at the bound) | `scripts/run_calibration.R` |
| `sens_<variant>/` (`quaye3470`, `share_cambodia`, `share_kajang`, `total_unfitted`, `burden`, `relapse032`, `relapse10`) | sensitivity (same batch) | `nm/` (Nelder–Mead, run id `nm`) and `mcmc/` (reference MCMC, 30,000 evaluations per chain with 15,000 warmup; 2015 predictions on 2,000 draws; overlap CSV on 1,000 draws) per variant. Bulk ESS 804–1,070; largest R-hat 1.008–1.015 (above 1.01 in 6 of 7). 2015 D + F + X: `quaye3470` 6,373, others 9,509–11,771 | `logs/dfx11000_20261223.sh` |
| `sens_<variant>/` (`pi060`, `pi085`, `u20_6`) | sensitivity (30 Dec 2026 adversarial review) | `nm/` and `mcmc/` as above: share resuming injecting 0.6 / 0.85; <20 antibody target 6/102 | `logs/adv_refits_20261230.sh` |
| `sens_<variant>/` (`cess10`, `cess20`, `liver`, `cprior`, `revised`, `jcount`, `disp`) | sensitivity (31 Dec 2026 technical audit); pending, written as the batch runs | `nm/` and `mcmc/` as above (MCMC 30,000 evaluations per chain; 2015 predictions 2,000 draws; check 1,000 draws). Variant definitions: top of `scripts/calibration/targets.R` | `logs/audit_refits_20261231.sh` |
| `r_20261223_dfx3470/` | retired (22 Dec design: Quaye 3,470 main, Cambodian share, CC/DC → HCC 0.014); do not use | Nelder–Mead fit from `logs/redesign_20261223.sh` | `scripts/run_calibration.R` |
| `sens_comm11000/` | retired (11,000 on D + F + X is now main) | 22 Dec design variant; not rerun | `logs/redesign_20261223.sh` |
| `mcmc_reference_<variant>/`, `mcmc_sbc_<variant>/` | default folders only | Where the scripts write a non-main variant when `--out-dir` is not given; the production batch uses `sens_<variant>/` instead | `scripts/run_mcmc_reference.R`, `scripts/sbc_mcmc.R` |
| `r_20261103_agepop/` | superseded (pre-variant fit: read as main with a warning) | Nelder–Mead multi-start fit (posterior mode), after the 2026-11-03 mortality fix | `scripts/run_calibration.R` |
| `r_20261030_agepop/` | superseded (old mortality) | Previous Nelder–Mead fit; kept until the authors remove it | `scripts/run_calibration.R` |
| `mcmc_reference/` | **production posterior** (from `r_20261223_dfx11000`; R-hat ≤ 1.004, bulk ESS ≥ 2,121, 2.6 h) | 8 chains × 40,000 retained iterations, stored every 10th (32,000 draws, `mcmc_draws.csv`); diagnostics, trace plots, adaptation and jump records, run config; 2015 stratum predictions (`model_prediction_2015_*`) and a predictive cache for the calibration figure | `scripts/run_mcmc_reference.R`, `scripts/predict_2015_posterior.R` |
| `smr_sensitivity/` | sensitivity only (old 7-parameter design, 2026-10-22; not rerun) | Nelder–Mead fits with the PWID mortality ratios at their CI bounds (predictions, solutions, config) | `scripts/run_calibration.R --smr-viraemic --smr-nonviraemic` |
| `mcmc_sbc/` | check only (main fit; pooled cov95 0.962, cov90 0.913, 104 ranks) | Direct SBC of the reference MCMC: true prior draws (`theta_true.csv`, `x_true.csv`), synthetic targets, one chain per dataset, ranks and coverage (`mcmc_sbc_summary.csv`) | `scripts/sbc_mcmc.R` |
| `sens_pwid_kajang/` | retired, replaced by `sens_share_kajang/` (2026-12-21, old design); do not use | Kajang 7.34% injecting share at every age: `nm/` (Nelder–Mead) and `mcmc/` (reference MCMC), copied from `logs/wt_kajang` | `logs/recal_pwid_sens_20261221.sh` |
| `sens_entry_prior_sd1/` | sensitivity only (2026-12-21, old design; not rerun) | Nelder–Mead posterior mode with the old entry-scale prior (half-normal SD 1) | `scripts/run_calibration.R --entry-prior-sd 1` |
| `r_20261215_prisonpwid/` | historical (S3.5 of the archived draft) | Deterministic fit to the D + F + X and screened-prison-count targets of 15 Dec 2026 | `scripts/run_calibration.R` |
