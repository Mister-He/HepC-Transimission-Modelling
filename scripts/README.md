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
2. **Production posterior:** `run_mcmc_reference.R`, the reference MCMC.
3. **Cross-validation only** (nothing here feeds the production path):
   - `sbc_mcmc.R`: a small direct SBC of the reference MCMC.
4. **Checks:**
   - `predict_2015_posterior.R`: 2015 predictions by stratum.
   - `check_calibration.R`: target-interval overlap check and the prediction cache for the calibration figure.
5. **Scenarios:** `psa_draws.R` writes the 100 probabilistic seeds (posterior row, fixed inputs, prison
   rates, unit prices; `output/psa/`); `scenarios_2026.R --psa-file output/psa/psa_draws.rds` runs every
   policy for each seed, to the config's `end_year` (2050), with the WHO check in 2030.
   - Sensitivity: `tornado.R` (one-way, fixed inputs) and `gt3_params.R` (writes the genotype 3
     share inputs for `scenarios_2026.R --param-file`).
   - `decision_analysis.R`: multi-seed strategy selection following DEMOS-MISCAN-Lung (paired t-test
     Pareto set, per-seed TOPSIS averaged over seeds, single-criterion optima, seed-subset and weight
     stability) over the 65 main scenarios and 259 J-coverage combinations, from each run's
     `scenario_cumulative_draws.csv`.
6. **Manuscript:**
   - `figures.py`: redraws every figure (manuscript, SI, calibration diagnostics) from the saved
     outputs with the `scientific-visualization` skill, as PNG (300 dpi) plus editable SVG. It is the only figure code;
     the R scripts write data only.
   - `build_paper.py` (with `paper/facts.py`, `paper/main_text.py`, `paper/si_text.py`,
     `paper/registry.py`, `paper/fmt.py`): builds the PLOS Medicine manuscript, S1 Text, S1 Checklist,
     TIFF figures and the evidence registries in `docs/paper/` from the saved outputs.
7. **Tests:** `run_tests.R` runs everything under `tests/`.

