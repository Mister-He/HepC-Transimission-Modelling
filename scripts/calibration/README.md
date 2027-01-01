# Calibration scripts guide

This folder contains target loading, model summaries, likelihoods, equilibrium
checks, deterministic calibration helpers, and MCMC support. These functions
are sourced by the top-level run scripts. All files are source code.

- `targets.R`: `read_targets(path, variant = "main")` loads
  `data/calibration_targets.json` and applies one variant's overrides
  (`TARGET_VARIANTS`: `main`, `quaye3470`, `share_cambodia`, `share_kajang`, `total_unfitted`,
  `burden`, `relapse032`, `relapse10`, `pi060`, `pi085`, `u20_6`, and the 31 Dec 2026 audit
  variants `cess10`, `cess20`, `liver`, `cprior`, `disp`, `jcount`, `revised`, described at the
  top of the file); `variant_params()` sets `relapse_rate` (X -> F), entry
  (`beta` = CNB 2015 new drug abusers x the variant's injecting share), `pi_recid` and any
  `model_params` (setup.R parameters plus `cessation_rate`, `age_rate`) in the model parameters;
  `fit_variant()` reads a fit's variant (a pre-variant fit is read as main with
  a warning: it was fitted to the retired D + F = 11,000 target);
  `variant_dir()` gives a variant's default output folder.
- `model_metrics.R`: compartment indexing, J summaries, `calib_summary()`
  (first arrests, community PWID = D + F + X, chronic viraemic c + t in
  D + J + F + X, HCC and liver deaths per year, `j_antibody_positive` = a + c + t + r in J),
  `fit_metrics()` and the event
  rates used by the scenarios.
- `likelihood.R`: bounds, fixed prior (`prior_sd()`, `prior_mean()`: the
  variant's `prior_c_sd`/`prior_c_mean` replace the log c prior), `build_params()`
  (contact rows, entry and c scaled by exp(θ)), the likelihood terms
  (Beta seroprevalence; multinomial first-arrest composition plus negative
  binomial total in main; log-normal community; log-normal burden in the
  `burden` variant; one-sided antibody-positive J stock `nll_jcount()` in the
  `jcount` variant), `log_first_error()` (first simulation error per process to
  stderr), `check_clipped()` (rejects a run whose clipped negative mass exceeds
  1e-6 of the population), `active_bounds()`, `simulate_theta()`, `make_objective()`
  `check_fit_current()` (applies the fit's own variant) and
  `synthetic_targets()` (the MCMC SBC's data generator).
- `equilibrium.R`: 10-year equilibrium check and burn-in run settings.
- `calibrate_nm.R`: multi-start Nelder-Mead runner.
- `mcmc.R`: exact log posterior, adaptive Metropolis sampler, posterior
  summaries (with the share of draws at each bound).
- `prior_sampling.R`: truncated-Normal prior draws for the MCMC SBC.

Entry scripts (`scripts/run_calibration.R`, `run_mcmc_reference.R`,
`sbc_mcmc.R`, `predict_2015_posterior.R`, `check_calibration.R`) take
`--variant`; `run_calibration.R` stores it in `fit.rds` (`$variant`, resolved
`$targets`, `$base_params$relapse_rate`) and the downstream scripts default to
the fit's variant. Outside main, the default output folders are
`mcmc_reference_<variant>` and `mcmc_sbc_<variant>` (check_calibration.R
writes its overlap CSV there instead of `figures/`), so a variant run never
overwrites the main results; the check_calibration prediction cache is keyed
on the variant and `relapse_rate`.
