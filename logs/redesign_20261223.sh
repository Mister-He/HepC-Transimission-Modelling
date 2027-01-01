#!/bin/bash
# Redesign batch of the 22 Dec 2026 specification (docs/structured_prompt.md, run order 2-5):
# recalibration of main + five variants, MCMC SBC, greedy cell values, all policy families,
# decision analysis and tornado. Not launched by an agent. Launch from the repo root with
#   nohup bash logs/redesign_20261223.sh > logs/redesign_20261223.log 2>&1 &
# 16 cores: lane A (8 cores: main fit, MCMC, SBC, main-posterior cell values and scenarios) and
# lane B (8 cores: the five variants, then two main-posterior histories) run in parallel, so two
# MCMCs share the machine; a final 16-core phase runs the rest. Each lane has its own log
# (logs/redesign_20261223_{A,B,C}.log). Estimated wall clock about 40 h (see the end of the file).
# Do not edit scripts/ while it runs: entry scripts are frozen (Rscript reads lazily), but
# cell_values.R, sbc_mcmc.R and tornado.R call the live scripts/scenarios_2026.R and
# scripts/run_mcmc_reference.R.
set -u
R=/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
cd $R || exit 1
F=logs/frozen_20261223
mkdir -p $F
cp scripts/{run_calibration,run_mcmc_reference,predict_2015_posterior,check_calibration,sbc_mcmc,cell_values,scenarios_2026,decision_analysis,tornado,gt3_params}.R $F/
rm -f logs/.redesign_main_ok logs/.redesign_main_failed logs/.redesign_A_done logs/.redesign_B_done
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }

# Untracked per-draw outputs that this batch overwrites (tracked files stay recoverable from git).
git ls-files -o --exclude-standard output | grep 'scenario_cumulative_draws.csv$' |
  tar -czf logs/archive_pre_redesign_20261223.tar.gz -T - || exit 1

FIT=output/calibration/r_20261223_dfx3470/fit.rds          # main Nelder-Mead fit (new run id)
POST=output/calibration/mcmc_reference/mcmc_draws.csv       # main posterior (overwritten)
VARIANTS="comm11000 total_unfitted burden relapse032 relapse10"
NM="--maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8"
SEED="--sample-seed 20261005"
# Scenario settings on the main posterior. Every greedy run needs cell values trained with exactly
# its --sample-seed, --draws-per-seed, --posterior-files, variant and J history (scenarios_2026.R
# refuses others), so cell_values.R gets the same flags as the run it serves.
MAIN="--root . --fit $FIT --posterior-files $POST $SEED"
CV_MAIN="--cell-values output/scenarios_2026/cell_values.csv"
# The inherited sensitivities (linkage, stages, regimen, inflow, genotype 3) keep the 17 original
# strategies, as before the redesign (set to "all" for every family with the main cell values,
# about 37 core-hours each instead of 3.5).
SENS_FAMILIES=legacy

# One prison history on the main posterior: cell values, then all families (2000 draws).
history_run() {  # <out-dir> [history flags]
  local o=$1; shift
  step Rscript $F/cell_values.R $MAIN --draws-per-seed 2000 --cores 8 "$@" --out-dir $o &&
  step Rscript $F/scenarios_2026.R $MAIN --draws-per-seed 2000 --cores 8 "$@" \
    --cell-values $o/cell_values.csv --out-dir $o
}
wait_main() { until [ -f logs/.redesign_main_ok ] || [ -f logs/.redesign_main_failed ]; do sleep 300; done
  [ -f logs/.redesign_main_ok ]; }

lane_A() {
  step Rscript $F/run_calibration.R --root . --variant main --run-id r_20261223_dfx3470 \
    --out-dir output/calibration $NM &&
  step Rscript $F/run_mcmc_reference.R --root . --fit $FIT --out-dir output/calibration/mcmc_reference --cores 8 ||
    { touch logs/.redesign_main_failed; return 1; }
  touch logs/.redesign_main_ok
  step Rscript $F/predict_2015_posterior.R --root . --fit $FIT --posterior-files $POST \
    --out-dir output/calibration/mcmc_reference --max-draws 4000 --cores 8
  step Rscript $F/check_calibration.R --root . --fit $FIT --mcmc-file $POST --out-dir figures \
    --max-draws 2000 --cores 8
  step Rscript $F/sbc_mcmc.R --root . --fit $FIT --out-dir output/calibration/mcmc_sbc --n-datasets 8 --cores 8
  history_run output/scenarios_2026 &&
  # Money budgets: the 2026 F + X spend of S{K}_F50 (sum of the per-stratum medians) on the new fit.
  step Rscript -e '
    f <- "data/scenario_policy_config.json"; d <- read.csv("output/scenarios_2026/scenario_annual_services_costs.csv")
    d <- d[d$year == 2026 & d$stratum %in% c("F", "X") & grepl("^S[0-9]+_F50$", d$scenario_id), ]
    b <- round(tapply(d$cost_total_sgd, sub("^S([0-9]+)_F50$", "\\1", d$scenario_id), sum))
    K <- c(600, 1000, 2000, 5000, 8000); stopifnot(all(as.character(K) %in% names(b)))
    x <- readLines(f); i <- grep("^  \"money_budget_sgd\":", x); j <- grep("^  \"money_budget_basis\":", x)
    stopifnot(length(i) == 1, length(j) == 1)
    x[i] <- sprintf("  \"money_budget_sgd\": {%s},", paste(sprintf("\"%d\": %.0f", K, b[as.character(K)]), collapse = ", "))
    x[j] <- "  \"money_budget_basis\": \"Annual S$ cap per test capacity for --budget-mode money: F + X cost_total_sgd of S{K}_F50 in 2026 (sum of the two per-stratum posterior medians), output/scenarios_2026/scenario_annual_services_costs.csv of the redesign batch (fit r_20261223_dfx3470; logs/redesign_20261223.sh)\","
    writeLines(x, f); invisible(jsonlite::fromJSON(f)); cat(x[i], "\n")' &&
  step Rscript $F/scenarios_2026.R $MAIN --draws-per-seed 2000 --cores 8 $CV_MAIN --budget-mode money \
    --out-dir output/scenarios_2026_money
  history_run output/scenarios_2026_j2019 --j-start-year 2019
  history_run output/scenarios_2026_jcov/j000 --j-probability 0
  touch logs/.redesign_A_done
}

lane_B() {
  for v in $VARIANTS; do
    local S=output/calibration/sens_$v
    step Rscript $F/run_calibration.R --root . --variant $v --run-id nm --out-dir $S $NM &&
    # shorter MCMC for the sensitivities: 30,000 evaluations per chain, 15,000 warmup
    step Rscript $F/run_mcmc_reference.R --root . --fit $S/nm/fit.rds --out-dir $S/mcmc --cores 8 \
      --max-evals 30000 --n-warmup 15000 --adapt-start 5000 &&
    step Rscript $F/predict_2015_posterior.R --root . --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv \
      --out-dir $S/mcmc --max-draws 2000 --cores 8 &&
    step Rscript $F/check_calibration.R --root . --fit $S/nm/fit.rds --mcmc-file $S/mcmc/mcmc_draws.csv \
      --out-dir $S/mcmc --max-draws 1000 --cores 8
  done
  # Each recalibrated posterior: its own cell values (50 training draws) and all families, 500 draws.
  for v in $VARIANTS; do
    local S=output/calibration/sens_$v o=output/scenarios_2026_$v
    [ -f $S/mcmc/mcmc_draws.csv ] || { echo "SKIP $v: no posterior"; continue; }
    local V="--root . --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv $SEED --draws-per-seed 500 --cores 8"
    step Rscript $F/cell_values.R $V --training-draws 50 --out-dir $o &&
    step Rscript $F/scenarios_2026.R $V --cell-values $o/cell_values.csv --out-dir $o
  done
  wait_main || { echo "main posterior failed: lane B stops"; return 1; }
  history_run output/scenarios_2026_jcov/j050 --j-probability 0.5
  history_run output/scenarios_2026_jcov/j090 --j-probability 0.9
  touch logs/.redesign_B_done
}

lane_A > logs/redesign_20261223_A.log 2>&1 &
lane_B > logs/redesign_20261223_B.log 2>&1 &
wait
[ -f logs/.redesign_main_ok ] || { date; echo "MAIN FIT FAILED: see logs/redesign_20261223_A.log"; exit 1; }

# Final phase on 16 cores: the 2100 truncation check (500 draws, main cell values, which cover
# 2100), the inherited sensitivities on the main posterior, decision analysis, tornado.
{
SC="$MAIN --draws-per-seed 2000 --cores 16"
step Rscript $F/scenarios_2026.R $MAIN --draws-per-seed 500 --cores 16 $CV_MAIN --end-year 2100 \
  --greedy-horizon 2100 --out-dir output/scenarios_2026_end2100
step Rscript $F/scenarios_2026.R $SC --families $SENS_FAMILIES $CV_MAIN --linkage 0.6 --out-dir output/scenarios_2026_linkage/l060
step Rscript $F/scenarios_2026.R $SC --families $SENS_FAMILIES $CV_MAIN --linkage 0.8 --out-dir output/scenarios_2026_linkage/l080
step Rscript $F/scenarios_2026.R $SC --families $SENS_FAMILIES $CV_MAIN --stages early --out-dir output/scenarios_2026_stages/early
step Rscript $F/scenarios_2026.R $SC --families $SENS_FAMILIES $CV_MAIN --regimen norbv --out-dir output/scenarios_2026_regimen/norbv
step Rscript $F/scenarios_2026.R $SC --families $SENS_FAMILIES $CV_MAIN --regimen rbv --out-dir output/scenarios_2026_regimen/rbv
step Rscript $F/scenarios_2026.R $SC --families $SENS_FAMILIES $CV_MAIN --inflow observed --out-dir output/scenarios_2026_inflow
step Rscript $F/gt3_params.R --root . --fit $FIT &&
for g in rho010 rho050; do
  step Rscript $F/scenarios_2026.R $SC --families $SENS_FAMILIES $CV_MAIN \
    --param-file output/scenarios_2026_gt3/$g/gt3_params.rds --out-dir output/scenarios_2026_gt3/$g
done
RUNS="main=output/scenarios_2026,j2019=output/scenarios_2026_j2019"
RUNS="$RUNS,jcov_j000=output/scenarios_2026_jcov/j000,jcov_j050=output/scenarios_2026_jcov/j050"
RUNS="$RUNS,jcov_j090=output/scenarios_2026_jcov/j090,main@2100=output/scenarios_2026_end2100"
RUNS="$RUNS,money=output/scenarios_2026_money"
for v in $VARIANTS; do RUNS="$RUNS,$v=output/scenarios_2026_$v"; done
step Rscript $F/decision_analysis.R --root . --out-dir output/decision_analysis --runs "$RUNS"
step Rscript $F/tornado.R --root . --fit $FIT --out-dir output/tornado --cores 16
date; echo REDESIGN_BATCH_DONE
} > logs/redesign_20261223_C.log 2>&1
date; echo REDESIGN_BATCH_DONE

# Wall-clock estimate (16 cores; 22 Dec 2026 timings: NM ~1.4 h and MCMC 2.6 h on 8 cores, SBC
# 1.8 h, all families ~66 core-s per draw to 2050, cell values ~14 core-s per draw x capacity x
# pulse year):
#   lane A  NM 1.4 + MCMC 2.6 + checks 0.1 + SBC 1.8 + 3 histories x (cell values 1.7 + scenarios
#           4.6) + money 4.6                                                         ~ 29.5 h
#   lane B  5 variants x (NM 1.4 + MCMC 1.3 + checks 0.1) + 5 x (cell values 0.9 + scenarios 1.2)
#           + 2 histories x 6.3                                                      ~ 37 h
#   final   end2100 (500 draws) ~1.5 h + 8 legacy sensitivities ~2 h + decision + tornado ~0.5 h
#   total about 40 h.
