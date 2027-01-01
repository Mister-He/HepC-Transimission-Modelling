#!/bin/bash
# 30 Dec 2026: refits and code-change runs requested by the adversarial reviews (docs/critical_review.md
# M3, M6, moderate 3; .claude/worktrees/adversarial-review/review/adversarial_review.md P1-3, P1-5, P1-8,
# P2-7). Launch from the repo root with
#   nohup bash logs/adv_refits_20261230.sh > logs/adv_refits_20261230.log 2>&1 &
# Lane A (8 cores): refits pi060, pi085 (share resuming injecting 0.6 / 0.85).
# Lane B (8 cores): refit u20_6 (<20 antibody target 6/102); then, on the main posterior, background
#   hospital care for DC/HCC from 2018 (annual probability 0.5, an assumption) and the Western HCC rate
#   0.037/yr (one-way, not refitted), each under both prison histories.
# Each refit: Nelder-Mead, MCMC (30,000 evaluations per chain), 2015 predictions, then 500 scenario draws
# (original strategies + static_spill). Do not edit scripts/model, scripts/calibration or data/ while it runs.
set -u
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling || exit 1
F=logs/frozen_20261230_refits; mkdir -p $F
cp scripts/{run_calibration,run_mcmc_reference,predict_2015_posterior,check_calibration,scenarios_2026}.R $F/
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }
NM="--maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8"
SEED="--sample-seed 20261005"
refit() {  # <variant>
  local v=$1 S=output/calibration/sens_$1 o=output/scenarios_2026_$1
  step Rscript $F/run_calibration.R --root . --variant $v --run-id nm --out-dir $S $NM &&
  step Rscript $F/run_mcmc_reference.R --root . --fit $S/nm/fit.rds --out-dir $S/mcmc --cores 8 \
    --max-evals 30000 --n-warmup 15000 --adapt-start 5000 &&
  step Rscript $F/predict_2015_posterior.R --root . --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv \
    --out-dir $S/mcmc --max-draws 2000 --cores 8 &&
  step Rscript $F/check_calibration.R --root . --fit $S/nm/fit.rds --mcmc-file $S/mcmc/mcmc_draws.csv \
    --out-dir $S/mcmc --max-draws 1000 --cores 8 &&
  step Rscript $F/scenarios_2026.R --root . --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv $SEED \
    --draws-per-seed 500 --cores 8 --families static_spill --out-dir $o
}
MAIN="--root . --fit output/calibration/r_20261223_dfx11000/fit.rds --posterior-files output/calibration/mcmc_reference/mcmc_draws.csv $SEED --draws-per-seed 2000 --cores 8 --families static_spill"
lane_A() { refit pi060; refit pi085; }
lane_B() {
  refit u20_6
  local B=output/scenarios_2026_bgcare P=output/scenarios_2026_postsvr
  step Rscript $F/scenarios_2026.R $MAIN --background-care 0.5 --out-dir $B/p050
  step Rscript $F/scenarios_2026.R $MAIN --background-care 0.5 --j-start-year 2019 --out-dir $B/p050_j2019
  Rscript -e "saveRDS(list(p_CC_HCC = 0.037, p_DC_HCC = 0.037), '$P/hcc037.rds')"
  step Rscript $F/scenarios_2026.R $MAIN --param-file $P/hcc037.rds --out-dir $P/hcc037
  step Rscript $F/scenarios_2026.R $MAIN --param-file $P/hcc037.rds --j-start-year 2019 --out-dir $P/hcc037_j2019
}
lane_A > logs/adv_refits_20261230_A.log 2>&1 &
lane_B > logs/adv_refits_20261230_B.log 2>&1 &
wait
date; echo ADV_REFITS_DONE
