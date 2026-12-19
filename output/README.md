# Output guide

Generated results; reruns overwrite these folders. Do not create new run folders unless versioned
parallel results are requested.

- `calibration/`: calibration results. See `calibration/README.md`.
  - `r_20261103_agepop/`: Nelder–Mead fit (posterior mode) after the 2026-11-03 mortality fix (one route per
    cause of death; 60+ background rate for ages 60–74). Current.
  - `r_20261030_agepop/`: previous fit (old mortality). Superseded; kept until the authors remove it.
  - `smr_sensitivity/`: Nelder–Mead fits with the PWID mortality ratios at their CI bounds, from the
    2026-10-22 7-parameter design (historical; not rerun).
  - `mcmc_reference/`: reference MCMC posterior (production).
  - `mcmc_sbc/`: direct MCMC simulation-based calibration on 8 synthetic datasets (check only). NPE was
    removed on 2026-10-30.
- `psa/`: the 100 seeds of the probabilistic analysis (posterior row, fixed inputs, prison rates and unit
  prices per seed; `scripts/psa_draws.R`). Every scenario folder below is run on these seeds
  (`--psa-file output/psa/psa_draws.rds`). See `psa/README.md`.
- `scenarios_2026/`: policy scenarios from 2026 and manuscript figures, run on the 100 PSA seeds: 2030 WHO results, plus cumulative outcomes, cost per outcome averted and trajectories to
  2050 (`scenario_cumulative_*.csv`, `scenario_trajectories_long.csv`). See `scenarios_2026/README.md`.
- `scenarios_2026_jcov/`: the same scenarios at prison (J) treatment coverage 0%, 50% and 90% (main
  analysis has 99.995%), with the coverage heatmap.
- `scenarios_2026_linkage/`: sensitivity analysis in which only 60% (`l060/`) or 80% (`l080/`) of the
  chronic infections found by F/X screening start treatment (`--linkage`; main analysis 100%).
- `scenarios_2026_stages/`: sensitivity analysis in which only early liver stages (NC, CC) are treated in J, F and X
  (`early/`, `--stages early`; main analysis treats every stage). See its README.
- `scenarios_2026_regimen/`: sensitivity analysis of the treatment regimen in DC and HCC: SOF/VEL alone, the status quo
  (`norbv/`, SVR 0.549 in both), or SOF/VEL + RBV (`rbv/`, SVR 0.882 in both, plus a ribavirin course cost). See its README.
- `decision_analysis/`: multi-seed strategy selection (DEMOS-MISCAN-Lung method: paired-test Pareto set,
  per-seed TOPSIS averaged, single-criterion optima, seed-subset and weight stability) over the 17
  scenarios and 259 J-coverage combinations (`scripts/decision_analysis.R`).
  See `decision_analysis/README.md`.
- `scenarios_2026_j2019/`: sensitivity analysis with prison treatment from 2019.
- The j2019, inflow and gt3 runs below were rerun on the PSA seeds to 2050 (2026-12-19). The tornado was not
  rerun: it is a one-way analysis at the posterior mode to 2030.
- `scenarios_2026_inflow/`: sensitivity analysis with the observed 2016–2025 CNB inflow series
  (`--inflow observed`).
- `scenarios_2026_gt3/`: sensitivity analysis with a genotype 3 share of 10% (`rho010/`) and 50% (`rho050/`)
  instead of 78% (`--param-file`; posterior not refitted).
- `tornado/`: one-way sensitivity of the 2030 results to each fixed input at the posterior mode
  (`scripts/tornado.R`). See `tornado/README.md`.
- `prison_2015_counts.csv`: aggregate 2015 prison counts by age (`n_held`: everyone held for drug
  consumption on 31 Dec 2015; `n_in_prison`, `positive`, `screened`: the screened subset), written by
  `scripts/model/preprocess.R`.
- `release_rate_fit.rds`, `rearrest_rate_fit.rds`: Stan fits of prison release and re-arrest
  (survival models only), written by `scripts/model/preprocess.R`. `scripts/model/update_rate_params.R` copies their summaries into
  `scripts/model/setup.R`; the simulator itself does not read them.
