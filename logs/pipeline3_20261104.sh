#!/bin/bash
# psi applies to cured people (r) only; psi_DC 0.40 (Pageaux 2022), psi_HCC 0.34 (Dang 2020 liver-related).
# The 2015 fit cannot change (no one is cured before 2015); NM is rerun into the same folder so that
# fit.rds carries the new setup.R, and the result is compared with the previous fit.
set -e
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
echo "$(date) NM"
Rscript scripts/run_calibration.R --run-id r_20261103_agepop \
  --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8 > logs/nm_20261104.log 2>&1
Rscript -e 'a <- read.csv("/private/tmp/claude-503/-Users-yichenhe-Documents-Work-HepC-Transimission-Modelling/6d761c40-e496-48dd-91e8-29b2ddbfee4b/scratchpad/psi_before/solutions.csv"); b <- read.csv("output/calibration/r_20261103_agepop/solutions.csv");
  stopifnot(isTRUE(all.equal(a, b))); cat("NM solutions identical to the previous fit\n")'
echo "$(date) tornado"
Rscript scripts/tornado.R --root . --cores 14 > logs/tornado_20261104b.log 2>&1
SC="--root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005"
echo "$(date) scenarios"
Rscript scripts/scenarios_2026.R $SC > logs/scen_main_20261104b.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0   --out-dir output/scenarios_2026_jcov/j000 > logs/scen_j000_20261104b.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0.5 --out-dir output/scenarios_2026_jcov/j050 > logs/scen_j050_20261104b.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0.9 --out-dir output/scenarios_2026_jcov/j090 > logs/scen_j090_20261104b.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-start-year 2019 --out-dir output/scenarios_2026_j2019 > logs/scen_j2019_20261104b.log 2>&1
Rscript scripts/scenarios_2026.R $SC --inflow observed --out-dir output/scenarios_2026_inflow > logs/scen_inflow_20261104b.log 2>&1
echo "$(date) ALL DONE"
