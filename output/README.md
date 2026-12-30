# Output guide

Generated results; reruns overwrite these folders. Do not create new run folders unless versioned
parallel results are requested.

- `calibration/`: calibration results. See `calibration/README.md`.
  - `r_20261223_dfx11000/`: main Nelder–Mead fit of the 23 Dec 2026 design (Teo 11,000 on D + F + X,
    injecting share 8.22% from Hong Kong 2015 × Singapore drug mix, CC/DC → HCC 0.069). Written by
    the batch `logs/dfx11000_20261223.sh` (23–25 Dec 2026).
  - `sens_<variant>/{nm,mcmc}/`: recalibrated variants `quaye3470`, `share_cambodia`, `share_kajang`,
    `total_unfitted`, `burden`, `relapse032`, `relapse10` (same batch). `sens_comm11000/` is retired.
  - `r_20261223_dfx3470/` (22 Dec design, retired), `r_20261103_agepop/`, `r_20261030_agepop/`: superseded fits.
  - `smr_sensitivity/`: Nelder–Mead fits with the PWID mortality ratios at their CI bounds, from the
    2026-10-22 7-parameter design (historical; not rerun).
  - `mcmc_reference/`: reference MCMC posterior (production; from the new main fit).
  - `mcmc_sbc/`: direct MCMC simulation-based calibration on 8 synthetic datasets (check only). NPE was
    removed on 2026-10-30.
- `scenarios_2026/`: policy scenarios from 2026 and manuscript figures, run from the reference MCMC
  posterior: 2030 WHO results, plus cumulative outcomes, cost per outcome averted and trajectories to
  2050 (`scenario_cumulative_*.csv`, `scenario_trajectories_long.csv`). See `scenarios_2026/README.md`.
  Since the 22 Dec 2026 redesign each history folder (main, `_j2019`, `_jcov/j0xx`) also holds the
  greedy rule's `cell_values.csv` / `cell_values_draws.csv` (`scripts/cell_values.R`) and
  `greedy_cell_allocation.csv`.
- `scenarios_2026_money/`: all policy families with each test capacity turned into an annual S$ cap
  (`--budget-mode money`; main cell values). Written by `logs/dfx11000_20261223.sh`.
- `scenarios_2026_end2100/`: main run to 2100 (`--end-year 2100 --greedy-horizon 2100`, 500 draws), the
  truncation check for liver deaths; read by `decision_analysis.R` as `main@2100`.
- `scenarios_2026_<variant>/` (`quaye3470`, `share_cambodia`, `share_kajang`, `total_unfitted`,
  `burden`, `relapse032`, `relapse10`): all families on each recalibrated posterior (500 draws), each
  with its own cell values (50 training draws). Written by `logs/dfx11000_20261223.sh`.
  `scenarios_2026_comm11000/`, if present, is retired.
- `scenarios_2026_jcov/`: the same scenarios at prison (J) treatment coverage 0%, 50% and 90% (main
  analysis has 99.995%), with the coverage heatmap.
- `scenarios_2026_linkage/`: sensitivity analysis in which only 60% (`l060/`) or 80% (`l080/`) of the
  chronic infections found by F/X screening start treatment (`--linkage`; main analysis 100%).
- `scenarios_2026_stages/`: sensitivity analysis in which only early liver stages (NC, CC) are treated in J, F and X
  (`early/`, `--stages early`; main analysis treats every stage). See its README.
- `scenarios_2026_regimen/`: sensitivity analysis of the treatment regimen in DC and HCC: SOF/VEL alone, the status quo
  (`norbv/`, SVR 0.549 in both), or SOF/VEL + RBV (`rbv/`, SVR 0.882 in both, plus a ribavirin course cost). See its README.
- `decision_analysis/`: chance-constrained minimum cost, λ* flip table, budget rule, efficiency
  frontier and per-test / per-course / per-S$ metrics by prison history and horizon; TOPSIS only as
  an exploratory SI output (`scripts/decision_analysis.R`). See `decision_analysis/README.md`.
- `scenarios_2026_j2019/`: sensitivity analysis with prison treatment from 2019.
- Every scenario, decision-analysis and tornado folder was rerun by `logs/dfx11000_20261223.sh` on the
  new main posterior (23–25 Dec 2026). `scenarios_2026_comm11000/` and `scenarios_2026_pwid_kajang/`
  are retired (earlier design; do not use).
  The linkage, stages, regimen, inflow and gt3 runs use the 17 original strategies (`--families legacy`).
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
