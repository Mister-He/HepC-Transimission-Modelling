#!/bin/bash
# Sensitivities and SBC for the PWID-share recalibration (docs/structured_prompt.md, run order 3, 5, 6).
R=/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
W=$R/logs/wt_kajang
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }
cd $W
step Rscript scripts/run_calibration.R --root . --run-id r_20261103_agepop --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8
cd $R
step Rscript scripts/run_calibration.R --root . --run-id sens_entry_prior_sd1 --entry-prior-sd 1 --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8
cd $W
step Rscript scripts/run_mcmc_reference.R --root . --cores 8 && {
  step Rscript scripts/predict_2015_posterior.R --root . --max-draws 4000 --cores 8
  step Rscript scripts/scenarios_2026.R --root . --draws-per-seed 2000 --cores 8 --sample-seed 20261005
}
mkdir -p $R/output/calibration/sens_pwid_kajang
cp -R output/calibration/r_20261103_agepop $R/output/calibration/sens_pwid_kajang/nm
cp -R output/calibration/mcmc_reference $R/output/calibration/sens_pwid_kajang/mcmc
rm -rf $R/output/scenarios_2026_pwid_kajang; cp -R output/scenarios_2026 $R/output/scenarios_2026_pwid_kajang
cd $R
until [ -f logs/.main_fit_done ]; do sleep 300; done
step Rscript scripts/sbc_mcmc.R --root . --n-datasets 8 --cores 8
date; echo SENS_PIPELINE_DONE
