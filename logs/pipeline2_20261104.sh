#!/bin/bash
# Rerun after pipeline_20261103.sh stopped at the main scenario run (EINTR writing draw_validity.txt).
set -e
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
echo "$(date) tornado"
Rscript scripts/tornado.R --root . --cores 14 > logs/tornado_20261104.log 2>&1
SC="--root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005"
echo "$(date) scenarios"
Rscript scripts/scenarios_2026.R $SC > logs/scen_main_20261104.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0   --out-dir output/scenarios_2026_jcov/j000 > logs/scen_j000_20261104.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0.5 --out-dir output/scenarios_2026_jcov/j050 > logs/scen_j050_20261104.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-probability 0.9 --out-dir output/scenarios_2026_jcov/j090 > logs/scen_j090_20261104.log 2>&1
Rscript scripts/scenarios_2026.R $SC --j-start-year 2019 --out-dir output/scenarios_2026_j2019 > logs/scen_j2019_20261104.log 2>&1
Rscript scripts/scenarios_2026.R $SC --inflow observed --out-dir output/scenarios_2026_inflow > logs/scen_inflow_20261104.log 2>&1
echo "$(date) ALL DONE"
