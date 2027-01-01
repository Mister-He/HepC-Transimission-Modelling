#!/bin/bash
# Recalibration pipeline after the 2026-11-03 mortality fix (REVIEW_REPORT.md R-01/R-20).
set -e
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
while kill -0 79614 2>/dev/null; do sleep 60; done
test -f output/calibration/r_20261103_agepop/fit.rds
echo "$(date) NM done; tornado"
Rscript scripts/tornado.R --root . --cores 14 > logs/tornado_20261103.log 2>&1 || echo "tornado FAILED"
echo "$(date) tornado done; MCMC + SBC"
Rscript scripts/sbc_mcmc.R --n-datasets 8 --cores 8 > logs/sbc_20261103.log 2>&1 &
SBC=$!
Rscript scripts/run_mcmc_reference.R --cores 8 > logs/mcmc_20261103.log 2>&1
echo "$(date) MCMC done; predictions"
Rscript scripts/predict_2015_posterior.R --max-draws 4000 --cores 8 > logs/pred_20261103.log 2>&1
Rscript scripts/plot_calibration.R --cores 8 --max-draws 2000 > logs/plotcal_20261103.log 2>&1
SC="--root . --draws-per-seed 2000 --cores 8 --sample-seed 20261005"
echo "$(date) scenarios"
Rscript scripts/scenarios_2026.R $SC > logs/scen_main_20261103.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0   --out-dir output/scenarios_2026_jcov/j000 > logs/scen_j000_20261103.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0.5 --out-dir output/scenarios_2026_jcov/j050 > logs/scen_j050_20261103.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0.9 --out-dir output/scenarios_2026_jcov/j090 > logs/scen_j090_20261103.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-start-year 2019 --out-dir output/scenarios_2026_j2019 > logs/scen_j2019_20261103.log 2>&1
Rscript scripts/scenarios_2026.R $SC --inflow observed --out-dir output/scenarios_2026_inflow > logs/scen_inflow_20261103.log 2>&1
echo "$(date) scenarios done; waiting for SBC"
wait $SBC
echo "$(date) ALL DONE"
