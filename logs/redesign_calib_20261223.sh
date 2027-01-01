#!/bin/bash
# Calibration half of logs/redesign_20261223.sh (lanes A and B up to the posterior checks), launched
# first so the greedy-rule fix can land before any scenario run. The scenario half is launched
# separately afterwards.
#   nohup bash logs/redesign_calib_20261223.sh > logs/redesign_calib_20261223.log 2>&1 &
set -u
R=/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
cd $R || exit 1
F=logs/frozen_calib_20261223
mkdir -p $F
cp scripts/{run_calibration,run_mcmc_reference,predict_2015_posterior,check_calibration,sbc_mcmc}.R $F/
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }
FIT=output/calibration/r_20261223_dfx3470/fit.rds
POST=output/calibration/mcmc_reference/mcmc_draws.csv
VARIANTS="comm11000 total_unfitted burden relapse032 relapse10"
NM="--maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8"

lane_A() {
  step Rscript $F/run_calibration.R --root . --variant main --run-id r_20261223_dfx3470 \
    --out-dir output/calibration $NM &&
  step Rscript $F/run_mcmc_reference.R --root . --fit $FIT --out-dir output/calibration/mcmc_reference --cores 8 || return 1
  touch logs/.redesign_main_ok
  step Rscript $F/predict_2015_posterior.R --root . --fit $FIT --posterior-files $POST \
    --out-dir output/calibration/mcmc_reference --max-draws 4000 --cores 8
  step Rscript $F/check_calibration.R --root . --fit $FIT --mcmc-file $POST --out-dir figures \
    --max-draws 2000 --cores 8
  # sbc_mcmc.R calls the live scripts/run_mcmc_reference.R: do not edit that file while this runs.
  step Rscript $F/sbc_mcmc.R --root . --fit $FIT --out-dir output/calibration/mcmc_sbc --n-datasets 8 --cores 8
  echo LANE_A_DONE
}
lane_B() {
  for v in $VARIANTS; do
    S=output/calibration/sens_$v
    step Rscript $F/run_calibration.R --root . --variant $v --run-id nm --out-dir $S $NM &&
    step Rscript $F/run_mcmc_reference.R --root . --fit $S/nm/fit.rds --out-dir $S/mcmc --cores 8 \
      --max-evals 30000 --n-warmup 15000 --adapt-start 5000 &&
    step Rscript $F/predict_2015_posterior.R --root . --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv \
      --out-dir $S/mcmc --max-draws 2000 --cores 8 &&
    step Rscript $F/check_calibration.R --root . --fit $S/nm/fit.rds --mcmc-file $S/mcmc/mcmc_draws.csv \
      --out-dir $S/mcmc --max-draws 1000 --cores 8
  done
  echo LANE_B_DONE
}
rm -f logs/.redesign_main_ok
lane_A > logs/redesign_calib_20261223_A.log 2>&1 &
lane_B > logs/redesign_calib_20261223_B.log 2>&1 &
wait
date; echo CALIB_DONE
