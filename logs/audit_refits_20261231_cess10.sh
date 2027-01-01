#!/bin/bash
# Follow-up to audit_refits_20261231.sh: the `cess10` MCMC failed at 14:54 (started minutes before the fix) on 31 Dec because
# run_mcmc_reference.R overwrote the likelihood.R functions prior_mean()/prior_sd() (fixed in the repo and in
# the frozen copy, MANIFEST amended). Re-runs cess10 from its saved Nelder-Mead fit after the revised follow-up.
# Same frozen root and settings. Log: logs/audit_refits_20261231_cess10.log; ends with AUDIT_CESS10_DONE.
set -u
R=/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
cd $R || exit 1
F=$R/logs/frozen_20261231_audit
until grep -q AUDIT_REVISED_DONE logs/audit_refits_20261231_revised.log; do sleep 120; done
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }
SEED="--sample-seed 20261005"
v=cess10 S=output/calibration/sens_cess10 o=output/scenarios_2026_cess10
step Rscript $F/scripts/run_mcmc_reference.R --root $F --fit $S/nm/fit.rds --out-dir $S/mcmc --cores 8 \
  --max-evals 30000 --n-warmup 15000 --adapt-start 5000 &&
step Rscript $F/scripts/predict_2015_posterior.R --root $F --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv \
  --out-dir $S/mcmc --max-draws 2000 --cores 8 &&
step Rscript $F/scripts/check_calibration.R --root $F --fit $S/nm/fit.rds --mcmc-file $S/mcmc/mcmc_draws.csv \
  --out-dir $S/mcmc --max-draws 1000 --cores 8 &&
step Rscript $F/scripts/scenarios_2026.R --root $F --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv $SEED \
  --draws-per-seed 500 --cores 8 --families static_spill --out-dir $o &&
step Rscript $F/scripts/scenarios_2026.R --root $F --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv $SEED \
  --draws-per-seed 500 --cores 8 --families static_spill --j-start-year 2019 --out-dir ${o}_j2019
date; echo AUDIT_CESS10_DONE
