#!/bin/bash
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
S="logs/frozen_20261219/scenarios_2026.R --root . --psa-file output/psa/psa_draws.rds --cores 14"
run() { date; echo "== $*"; Rscript $S "$@" || echo "FAILED $*"; }
run
run --j-probability 0   --out-dir output/scenarios_2026_jcov/j000
run --j-probability 0.5 --out-dir output/scenarios_2026_jcov/j050
run --j-probability 0.9 --out-dir output/scenarios_2026_jcov/j090
run --linkage 0.6 --out-dir output/scenarios_2026_linkage/l060
run --linkage 0.8 --out-dir output/scenarios_2026_linkage/l080
run --stages early --out-dir output/scenarios_2026_stages/early
run --regimen norbv --out-dir output/scenarios_2026_regimen/norbv
run --regimen rbv --out-dir output/scenarios_2026_regimen/rbv
run --j-start-year 2019 --out-dir output/scenarios_2026_j2019
run --inflow observed --out-dir output/scenarios_2026_inflow
run --param-file output/scenarios_2026_gt3/rho010/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho010
run --param-file output/scenarios_2026_gt3/rho050/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho050
date; echo GRID_RUNS_DONE
