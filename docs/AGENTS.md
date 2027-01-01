# AGENTS.md

## Scope

This repository contains the Singapore PWID HCV transmission model. Keep
changes limited to the repository and avoid running post-calibration analysis
unless explicitly requested.

## File and directory discipline

- Unless the user clearly asks for them, create as few new files and folders as
  possible. Prefer existing files and result directories.
- Every substantive directory has a concise Markdown guide describing its
  contents. Read that guide before traversing the directory; generated
  timestamped log directories are documented by their parent.
- Do not create a new result directory when an existing result directory can be
  overwritten safely.

## Model contract

- Strata are `D`, `J`, `F`, and `X`; liver stages are `NC`, `CC`, `DC`, and
  `HCC`; ages are six groups from `<20` to `60+`.
- HCV states are `u`, `a`, `c`, `t`, and `r`, giving 480 compartments.
- `a -> r` occurs at spontaneous clearance rate `kappa / iota1` and
  `t -> r` at `SVR12 / iota2`.
- `r -> a` uses the same infection force as `u -> a` in active strata D and F.
  Recovered people remain antibody-reactive and are not infectious.
- J and X have no infection force because they are not active injectors.
- X -> F relapse at annual rate `relapse_rate` (eta; rho is the genotype-3
  share) for every age, HCV state
  and liver stage (people keep their state; `t` keeps treating). Main analysis
  `relapse_rate = 0` (permanent cessation, identical to the pre-relapse model);
  sensitivities 0.032 and 0.1, each recalibrated. X survival is unchanged.
- Seroprevalence is always
  `(r + a + c + t) / (u + r + a + c + t)` within the relevant population.
  Viremic prevalence remains `(a + c + t) / N` and is a separate diagnostic.
- `docs/equations.tex` is superseded (banner and list of differences added
  31 Dec 2026: ψ on all-cause DC mortality, one SMR, 3,470 target, no force of
  infection or ageing operator). SI S2.4 and `scripts/model/sim.cpp` are
  authoritative.
- Optional uncapped background hospital care for DC/HCC (`tau_background`,
  `scenarios_2026.R --background-care`); 0 in the main analysis.
- Optional, default-off model terms added 31 Dec 2026 for the technical audit
  (bit-identical to the main model at their defaults): `cessation_rate`
  (D, F -> X injecting cessation outside prison; 0 in main) and `age_rate`
  (length 5, band-specific ageing; 0.1 each in main). `sim.cpp` stops on an
  unstable RK4 step (fastest rate x dt > 2.5) or a non-finite state, and a
  capped run may span at most one year.

## Repository layout

All executable model and calibration code is under `scripts/`:

- `scripts/model/`: `sim.cpp`, `setup.R`, model helpers, and rate files.
- `scripts/calibration/`: JSON target loader, metrics, likelihood, equilibrium,
  deterministic calibration, the exact log posterior and adaptive Metropolis
  sampler, and LHS prior sampling for the MCMC SBC.
- `scripts/run_calibration.R`: deterministic multi-start fit (prior centre).
- `scripts/run_mcmc_reference.R`: reference MCMC, the production posterior.
- `scripts/scenarios_2026.R`: the post-calibration policy analysis (families
  `static`, `static_spill`, `two_phase`, `two_phase_rev`, `static_equal_slot`,
  `greedy`; `--budget-mode tests|money`).
- `scripts/cell_values.R`: out-of-sample posterior-mean cell values for the
  greedy rule (training draws with the evaluation sample removed).
- `tests/`: unit tests for targets, indexing, likelihood, and equilibrium;
  integration tests for compilation, flows, reinfection, and pipeline wiring.

## Targets and likelihood

- Age-specific targets are used unchanged. The supplied values are the
  seroprevalence targets for this calibration round; no `0.74` multiplier is
  applied.
- The calibration observations (`data/calibration_targets.json`) are:
  - the six age-specific prison seroprevalence targets (Beta, phi = 100);
  - first arrests (CNB 2015 x injecting share 8.22% at every age, Hong Kong
    2015 registry shares weighted by Singapore's drug mix, rounded; total
    108): multinomial age composition **and** the total as negative binomial
    with mean = model total and size 5 (an assumption);
  - the community PWID estimate against **D + F + X**: 11,000 (Teo 2019, NSUM
    2017, 95% CI 6,500-17,000), log-normal, log SD 0.2453.
- The previous community target, D + F = 11,000, is retired. The 0.861
  heroin/methamphetamine share is retired; the Cambodian age shares and Kajang
  7.34% are share sensitivities. No halfway-house/release-cohort target is used.
- Calibration variants (`--variant`): `main`; `quaye3470` (D + F + X = 3,470,
  log SD 0.41485, Quaye 2023); `share_cambodia`, `share_kajang`;
  `total_unfitted` (composition only);
  `burden` (adds log-normal total chronic viraemic D + J + F + X vs 3,855, log
  SD 0.5); `relapse032`, `relapse10`; `pi060`, `pi085` (share resuming
  injecting after release, `pi_recid`); `u20_6` (<20 antibody target 6/102).
  Technical-audit variants (31 Dec 2026, sensitivity refits; the main fit is
  kept): `cess10`, `cess20` (cessation 0.1, 0.05 a year); `liver` (NC -> CC
  from infection onset, probabilities converted to hazards, no GT3 HCC
  multiplier); `cprior` (log c prior SD 1.5); `disp` (Beta precision 50, NB
  size 2); `jcount` (one-sided term: model antibody-positive J >= 1,165);
  `revised` (cessation 1/15, `liver`, band-specific ageing, `u20_6`). A
  variant's `model_params` object replaces `setup.R` parameters;
  `prior_c_sd`/`prior_c_mean` replace the log c prior.
  In the main analysis the external burden
  numbers (Chaillon 3,855; 35-60 HCV-attributable HCC deaths a year) are
  posterior predictive checks only; both are derived and unverified.
- The population target uses the log SD stated above (the old
  `sigma_pop = 0.10` is not used).

## Policy contract

- The manuscript reports `static` and `static_spill` side by side (unused slots
  lost vs reassigned) and leads with the 2019 prison history (30 Dec 2026).
- Main policy families of the driver: sequenced two-phase rules (`two_phase`) and the greedy
  cell rule GL(lambda) (`greedy`); static F shares 25/50/75% (`static`,
  `static_spill`) and the nominal equal-F-slot static shares
  (`static_equal_slot`) are comparators. Call allocation rules "sequenced" or
  "phase-dependent", never "adaptive" (the sampler name is exempt).
- Every family except `static` spills unused slots to the other stratum.
  Stratum rules keep one pooled treatment cap per stratum; only `greedy` has
  per-cell tests and caps.
- Greedy cell values must be out of sample and non-oracle: posterior means over
  training draws that exclude the evaluation sample (a different seed alone is
  not enough), computed once by `scripts/cell_values.R`, never per-draw; paired
  pulse-minus-base per draw, outcomes to the greedy horizon discounted 3% to
  2026. The rule ranks value per course (pulse on the J-only path) x expected
  courses per test on the rule's own path (the rule run on all training draws
  in lockstep), never per-test values from a fixed base path. Each prison
  history and recalibrated variant gets its own values.
- Static policies with `relapse_rate = 0` must reproduce the previous per-draw
  scenario numbers exactly for the same theta.
- Decision analysis: events and costs discounted at 3% (base 2026) in every
  rule; WHO 2030 targets are chance constraints (P >= 0.9, also 0.8); no
  `treatment_courses` criterion; no w = 0.28 weight; TOPSIS exploratory only.

## Calibration and uncertainty

- Fit the 13 log-scale parameters (6 contact scales, 6 entry scales, the
  first-arrest multiplier c) with multi-start Nelder-Mead, recording starts, objectives, and equilibrium diagnostics.
  Every objective evaluation runs model years 0--150 and checks the final
  ten-year equilibrium window (years 140 and 150); model year 150 is the 2015
  snapshot.
- The production posterior is the reference MCMC: adaptive random-walk
  Metropolis on the exact posterior with fixed, data-independent zero-centred
  log-scale priors (SD 1.5 contact, 2.5 entry, 0.5 first-arrest ratio, with
  natural-scale bounds; SI S3.2), chains started from prior draws and a
  prior-scaled initial proposal covariance. Report its convergence diagnostics
  (R-hat, bulk/tail ESS, MCSE, acceptance, adaptation drift) with the results.
- Direct MCMC simulation-based calibration (`scripts/sbc_mcmc.R`, LHS prior
  draws) is the only cross-validation. NPE was removed on 2026-10-30; MAP/Hessian
  and pilot proposals are not part of this repository, nor is a Laplace
  approximation.
- Inflow is held at the 2015 level (CNB 2015 age-specific new drug abusers x
  the injecting share, 8.22% at every age (Hong Kong 2015 x Singapore drug
  mix); times the calibrated entry scales) in every
  year, 2015 equilibrium and 2016--2030 projection (main analysis). The observed
  2016--2025 SingStat/CNB series in `data/singstat_new_drug_abusers.csv`, with
  2025 held through 2030, is a sensitivity analysis (`scenarios_2026.R --inflow
  observed`, reported in S1 Text).

## Initial values and references

- `setup.R` seeds D/u and D/a with the existing age-specific PWID totals and
  acute seeds; all new `r` compartments start at zero and are generated by the
  specified flows.
- Deterministic calibration starts use the previous contact/beta anchors as
  deliberately broad model-scale anchors, then log-normal perturbations and
  a population-informed start. They are not treated as literature estimates.
- Natural-history and mortality references are retained in the comments of
  `scripts/model/setup.R` and `docs/equations.tex`: Thein et al. (2008), Lim
  et al. (2018), Kanwal et al. (2014), Mathers et al. (2013), SingStat,
  Micallef et al. (2006), and the treatment/SVR sources already cited there.

## Results and generated files

The protected documentation files are `AGENTS.md`, `equations.tex`, and
`2026-09-18.pptx`. Commands and run notes live in `MANUAL.md` §10; generated
calibration files belong under `output/` and are not part of the protected
documentation contract.

Run tests with:

```bash
Rscript scripts/run_tests.R --scope all
```
