#!/bin/bash
# 31 Dec 2026: runs answering the technical audit (review/technical_audit/, stages 1-6 as
# sensitivity analyses; author decision 31 Dec 2026: keep the main fit, add structural refits).
# Launch from the repo root with
#   nohup bash logs/audit_refits_20261231.sh > logs/audit_refits_20261231.log 2>&1 &
# The whole scripts/ and data/ trees (record-level files excluded) are frozen into $F, with
# output/ symlinked back, and every step runs with --root $F, so the live tree can be edited while
# this runs and the code that ran is kept (audit XA-07/REP-04). MANIFEST.txt records the git
# revision, the uncommitted diff and md5 sums at freeze time.
# Lane A (8 cores): refits cess10, cess20 (STR-02/E1), liver (MAT-08/E2), cprior (IDN-01/E7).
# Lane B (8 cores): refits revised (combined structure), jcount (DAT-01/E4), disp (CAL-04/E7); then on
#   the main posterior (1,000 draws): PSA over fixed inputs (E6), psi_DC = 1 (MS-05), screened-share
#   start hazard (STR-07), attendance 0.7 + X outreach S$50 (SCN-06), background care with counted
#   starts (MAT-14). Each refit: NM, MCMC (30,000 evaluations per chain), 2015 predictions, check,
#   then 500 scenario draws under the 2026 and 2019 prison histories.
set -u
R=/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
cd $R || exit 1
F=$R/logs/frozen_20261231_audit; rm -rf $F; mkdir -p $F
rsync -a --exclude 'sps.csv' --exclude '*.rds' --exclude '__pycache__' scripts data $F/
ln -s $R/output $F/output
{ echo "frozen $(date)"; git rev-parse HEAD; git status --porcelain -- scripts data; git diff -- scripts data
  (cd $F && find scripts data -type f \( -name '*.R' -o -name '*.cpp' -o -name '*.json' -o -name '*.stan' \) | sort | xargs md5); } > $F/MANIFEST.txt
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }
NM="--maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8"
SEED="--sample-seed 20261005"
refit() {  # <variant>
  local v=$1 S=output/calibration/sens_$1 o=output/scenarios_2026_$1
  step Rscript $F/scripts/run_calibration.R --root $F --variant $v --run-id nm --out-dir $S $NM &&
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
}
MAIN="--root $F --fit output/calibration/r_20261223_dfx11000/fit.rds --posterior-files output/calibration/mcmc_reference/mcmc_draws.csv $SEED --draws-per-seed 1000 --cores 8 --families static_spill"
A=output/scenarios_2026_audit
lane_A() { refit cess10; refit cess20; refit liver; refit cprior; }
lane_B() {
  refit revised; refit jcount; refit disp
  mkdir -p $A
  step Rscript $F/scripts/scenarios_2026.R $MAIN --psa-seed 20261231 --min-valid-share 0.5 --out-dir $A/psa
  step Rscript $F/scripts/scenarios_2026.R $MAIN --psa-seed 20261231 --min-valid-share 0.5 --j-start-year 2019 --out-dir $A/psa_j2019
  Rscript -e "saveRDS(list(psi_DC = 1), '$A/psidc1.rds')"
  step Rscript $F/scripts/scenarios_2026.R $MAIN --param-file $A/psidc1.rds --out-dir $A/psidc1
  step Rscript $F/scripts/scenarios_2026.R $MAIN --screened-hazard --out-dir $A/screened
  step Rscript $F/scripts/scenarios_2026.R $MAIN --screened-hazard --j-start-year 2019 --out-dir $A/screened_j2019
  step Rscript $F/scripts/scenarios_2026.R $MAIN --attendance 0.7 --x-outreach-sgd 50 --out-dir $A/attend070
  step Rscript $F/scripts/scenarios_2026.R $MAIN --background-care 0.5 --out-dir $A/bgcare_p050
  step Rscript $F/scripts/scenarios_2026.R $MAIN --background-care 0.5 --j-start-year 2019 --out-dir $A/bgcare_p050_j2019
}
lane_A > $R/logs/audit_refits_20261231_A.log 2>&1 &
lane_B > $R/logs/audit_refits_20261231_B.log 2>&1 &
wait
date; echo AUDIT_REFITS_DONE
