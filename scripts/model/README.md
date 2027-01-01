# Model scripts guide

This folder contains `sim.cpp`, model setup/data preprocessing, and rate
inputs. The C++ simulator implements the five HCV states and 150-year
equilibrium convention described in `docs/AGENTS.md`.

- `sim.cpp`: the ODE right-hand side and RK4 solver.
  - **First-arrest rate:** D -> J at `c_first * lambda3`. The prison records never observe
    the never-arrested, so `c_first` is calibrated (θ13 = log c).
  - **Mortality (one route per cause, 2026-11-03):** non-liver deaths are the general-population
    rate `mu` (60+ = ages 60–74) times `smr_nonviraemic` = 4.73 (HCV-uninfected PWID, van Santen
    2014) for u, r, and `smr_viraemic` = 4.73 × 1.47 (extrahepatic HR, Lee 2012) for a, c, t.
    Liver deaths come only from `mu_DC`/`mu_HCC` in DC and HCC. The WHO outcome counts liver deaths.
  - **Relapse (22 Dec 2026):** X -> F at `relapse_rate` per year (`setup.R`, default 0 = the main model,
    bit-identical to the model without the term). People keep their HCV state and liver stage. The
    sensitivity fits (0.032, 0.1) are recalibrated with it; their fits carry it in `base_params`.
  - **Annual treatment quotas:** `data$treatment_capacity` (length 4, per stratum) and/or
    `data$cell_capacity` (length 24, stratum x age, index `s * 6 + age`; `Inf` = uncapped). The step
    is split by bisection where a quota runs out; a quota too small to resolve in a 1e-12-year step
    is closed instead. Capped runs append 16 event columns (starts, completions, cures and DC/HCC
    starts by stratum); with `cell_capacity` 24 more (starts by cell, columns 498-521). A capped
    run may span at most one year (one run = one quota period).
  - **Background care:** optional `tau_background` (length 16, stratum x stage), an uncapped
    treatment hazard outside the programmes; its starts are returned in the attribute
    `background_starts` (length 4, D/J/F/X), never in the quota event columns. 0 in main.
  - **Optional terms added 31 Dec 2026 (technical audit; defaults give bit-identical output):**
    `cessation_rate` (D, F -> X injecting cessation outside prison, every HCV state and liver stage
    kept; default 0) and `age_rate` (length 5, rate of moving from band i to i + 1; default 0.1
    each). Set per calibration variant through `model_params` in `data/calibration_targets.json`.
  - **Numerical guards:** the run stops if the fastest per-capita rate x `dt` exceeds 2.5 (RK4
    stability) or if a state becomes non-finite; negative mass set to zero is recorded in the
    attributes `clipped_mass` and `max_clipped_share` (checked by `likelihood.R check_clipped()`).
- `setup.R`: parameters and initial state (source). `beta` is the CNB 2015 new drug abuser count
  x the injecting share (8.22% at every age); entry into D is `beta` x the calibrated entry scales
  (θ7–θ12, `build_params()` in `scripts/calibration/likelihood.R`), held at that level in every
  model year (no year-by-year schedule except `scenarios_2026.R --inflow observed`).
- `preprocess.R`, `release_rate.stan`, `rearrest_rate.stan`: clean the prison
  records (`data/sps.csv`, not tracked by git; people ever held for drug consumption)
  and fit release and re-arrest rates (cure-type survival model for `pi` and `lambda3`).
  - Run with `Rscript scripts/model/preprocess.R` from the repository root. It writes
    `output/release_rate_fit.rds` and `output/rearrest_rate_fit.rds`.
- `rearrest_profile.R`: profile fits of the re-arrest model with `pi` held fixed (default 0.6 and
  0.85; `rearrest_rate.stan` data `fix_pi`/`pi_fixed`, `fix_pi = 0` in `preprocess.R`). Rebuilds the
  intervals from `output/cleaned_data.rds` and checks that the free fit reproduces `setup.R`. Writes
  aggregates only to `output/rearrest_profile_pi.csv`; its `lambda3` values feed the `pi060`/`pi085`
  calibration variants (second-round review R2-5, 31 Dec 2026). Compiles without CmdStan's
  precompiled header, which can go stale after an OS update.
- `update_rate_params.R`: copies those fits into the `lambda2`, `lambda3` and `pi_recid`
  entries of `setup.R` after validating them.
- `genotype.R`: SVR12 by genotype and the overrides that move the `setup.R` SVR composites
  with the genotype 3 share (used by `tornado.R` and `gt3_params.R`).
