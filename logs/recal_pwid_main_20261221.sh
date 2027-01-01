#!/bin/bash
# Main PWID-share recalibration pipeline (docs/structured_prompt.md, run order 2-4, 7).
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }
step Rscript scripts/run_calibration.R --root . --run-id r_20261103_agepop --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8 || exit 1
touch logs/.main_fit_done
step Rscript scripts/run_mcmc_reference.R --root . --cores 8 || exit 1
step Rscript scripts/predict_2015_posterior.R --root . --max-draws 4000 --cores 8
step Rscript scripts/check_calibration.R --root . --cores 8 --max-draws 2000
SC="--root . --draws-per-seed 2000 --cores 8 --sample-seed 20261005"
S=scripts/scenarios_2026.R
step Rscript $S $SC
step Rscript $S $SC --j-probability 0   --out-dir output/scenarios_2026_jcov/j000
step Rscript $S $SC --j-probability 0.5 --out-dir output/scenarios_2026_jcov/j050
step Rscript $S $SC --j-probability 0.9 --out-dir output/scenarios_2026_jcov/j090
step Rscript scripts/decision_analysis.R --root .
step Rscript $S $SC --linkage 0.6 --out-dir output/scenarios_2026_linkage/l060
step Rscript $S $SC --linkage 0.8 --out-dir output/scenarios_2026_linkage/l080
step Rscript $S $SC --stages early --out-dir output/scenarios_2026_stages/early
step Rscript $S $SC --regimen norbv --out-dir output/scenarios_2026_regimen/norbv
step Rscript $S $SC --regimen rbv --out-dir output/scenarios_2026_regimen/rbv
step Rscript $S $SC --j-start-year 2019 --out-dir output/scenarios_2026_j2019
step Rscript $S $SC --inflow observed --out-dir output/scenarios_2026_inflow
step Rscript scripts/gt3_params.R --root .
step Rscript $S $SC --param-file output/scenarios_2026_gt3/rho010/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho010
step Rscript $S $SC --param-file output/scenarios_2026_gt3/rho050/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho050
step Rscript scripts/tornado.R --root . --cores 8
date; echo MAIN_PIPELINE_DONE
