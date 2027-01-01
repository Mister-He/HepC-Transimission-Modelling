# Scripts guide

Executable model and analysis code. Each script starts with a short description.

- **`model/`**: the simulator (`sim.cpp`), parameters and initial state (`setup.R`), prison-record
  preprocessing (`preprocess.R`) and its Stan models, and the rate-fit handoff into `setup.R`
  (`update_rate_params.R`), and the genotype-dependent SVR composites (`genotype.R`).
- **`calibration/`**: shared functions:
  - targets, J-stratum summaries and the equilibrium check;
  - the likelihood;
  - Nelder–Mead (`calibrate_nm.R`);
  - random prior draws (`prior_sampling.R`; MCMC starts and the MCMC SBC);
  - the exact log posterior and adaptive Metropolis sampler (`mcmc.R`).

Workflow, in order:

1. **Posterior mode:** `run_calibration.R`, a Nelder–Mead multi-start fit run in parallel with `--cores`.
   It and `run_mcmc_reference.R` record `code_md5` and `command_args` in their run configs. For
   batch runs from a frozen copy (`--root logs/frozen_*/`) see `logs/README.md`.
2. **Production posterior:** `run_mcmc_reference.R`, the reference MCMC.
3. **Cross-validation only** (nothing here feeds the production path):
   - `sbc_mcmc.R`: a small direct SBC of the reference MCMC.
4. **Checks:**
   - `predict_2015_posterior.R`: 2015 predictions by stratum.
   - `check_calibration.R`: target-interval overlap check and the prediction cache for the calibration figure.
5. **Scenarios:** `scenarios_2026.R` runs every policy for each posterior draw, to the config's
   `end_year` (2050; `--end-year 2100` for the truncation check), with the WHO check in 2030.
   - Policy families (`family` column): the 17 original strategies (`control`, `static`, `ideal`)
     always; with `--families` (default all) static shares with spillover, sequenced two-phase
     rules with X-first reversals and equal-F-slot static comparators, and the greedy cell rule
     GL(λ). `--budget-mode money` turns each test capacity into an annual S$ cap.
   - `cell_values.R`: the greedy rule's out-of-sample inputs, on training draws (`--training-seed`)
     disjoint from the evaluation draws of the run with the same `--sample-seed`/`--draws-per-seed`:
     the value per course (pulse experiment on the J-only path) and each cell's expected courses
     per test on the rule's own path (the rule run on all training draws in lockstep, per capacity,
     λ and horizon). Writes `cell_values.csv`, read with `--cell-values`; `scenarios_2026.R`
     refuses values trained for another variant, posterior, evaluation sample or J history. Greedy
     ranks value per course × that plan yield (`--greedy-value plan`, main) or, with
     `--greedy-value lagged`, × the courses per test the rule observed in the cell the year before
     (non-oracle; no evaluation-draw state is read).
   - The default posterior is the variant's (`output/calibration/mcmc_reference[_<variant>]`); a
     posterior whose run config records a different `sim.cpp`/`setup.R` md5 gives a warning.
   - Technical-audit options (31 Dec 2026, off by default): `--attendance`, `--x-outreach-sgd`,
     `--screened-hazard` and `--psa-seed` (PSA over fixed inputs, `psa_inputs.csv`). Background-care
     starts and costs are written as `background_starts` and `cost_background_sgd`.
   - Sensitivity: `tornado.R` (one-way, fixed inputs) and `gt3_params.R` (writes the genotype 3
     share inputs for `scenarios_2026.R --param-file`).
   - `decision_analysis.R`: strategy selection from each run's `scenario_cumulative_draws.csv`
     (all families): WHO 2030 chance constraints then minimum cost, λ* flip table by capacity ×
     horizon × prison history, budget rule and efficiency frontier, all discounted 3% to 2026,
     per test and per course / S$; TOPSIS as an exploratory SI output only. Exact ties on the
     frontier keep the first strategy and mark the others `tied`.
6. **Manuscript:**
   - `figures.py`: redraws every figure (manuscript, SI, calibration diagnostics) from the saved
     outputs with the `scientific-visualization` skill, as PNG (300 dpi) plus editable SVG. It is the only figure code;
     the R scripts write data only.
   - The manuscript and supplement are built by `docs/result/build.py` (see `docs/result/README.md`).
7. **Tests:** `run_tests.R` runs everything under `tests/`.

