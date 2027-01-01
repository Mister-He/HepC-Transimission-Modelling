#!/bin/bash
# Queued after logs/dfx11000_20261223.sh: the money-budget run (its inline config step failed at 09:38
# while an old batch was rewriting outputs; config updated by hand from logs/money_budget_step.R),
# then the decision analysis again so it includes the money run.
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling || exit 1
until grep -q DFX11000_BATCH_DONE logs/dfx11000_20261223.log; do sleep 300; done
F=logs/frozen_20261223_dfx11000
FIT=output/calibration/r_20261223_dfx11000/fit.rds; POST=output/calibration/mcmc_reference/mcmc_draws.csv
MAIN="--root . --fit $FIT --posterior-files $POST --sample-seed 20261005"
date; echo "== money"
Rscript $F/scenarios_2026.R $MAIN --draws-per-seed 2000 --cores 16 --cell-values output/scenarios_2026/cell_values.csv \
  --budget-mode money --out-dir output/scenarios_2026_money || echo "FAILED money"
RUNS="main=output/scenarios_2026,j2019=output/scenarios_2026_j2019"
RUNS="$RUNS,jcov_j000=output/scenarios_2026_jcov/j000,jcov_j050=output/scenarios_2026_jcov/j050"
RUNS="$RUNS,jcov_j090=output/scenarios_2026_jcov/j090,main@2100=output/scenarios_2026_end2100"
RUNS="$RUNS,money=output/scenarios_2026_money"
for v in quaye3470 share_cambodia share_kajang total_unfitted burden relapse032 relapse10; do RUNS="$RUNS,$v=output/scenarios_2026_$v"; done
date; echo "== decision"
Rscript $F/decision_analysis.R --root . --out-dir output/decision_analysis --runs "$RUNS" || echo "FAILED decision"
date; echo MONEY_AFTER_DONE
