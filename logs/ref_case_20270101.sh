#!/bin/bash
# 1 Jan 2027, round 3 -> 4 (T-R4-RB2, V2-01 / STR-01 / STR-02): the manuscript's reference case
# (prison treatment from 2019, hospital care of DC/HCC 0.5 a year from 2018, reassignment via the
# static_spill _sp strategies) on the existing refit posteriors and on the PSA. Scenario runs only,
# no refitting. Launch from the repo root with
#   nohup bash logs/ref_case_20270101.sh > logs/ref_case_20270101.log 2>&1 &
# scripts/ and data/ are frozen into $F (record-level files excluded), output/ symlinked back;
# MANIFEST.txt records the revision, the diff against fc9e8cf and md5 sums.
# Lane A (8 cores): reference case (_ref) on 11 refits, 2019 history without hospital care for the
#   relapse refits, PSA reference case.
# Lane B (8 cores): 2026 start with hospital care (_bg) on the 11 refits and the PSA, for Gamma inside
#   the reference configuration.
set -u
R=/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
cd $R || exit 1
F=$R/logs/frozen_20270101_ref; rm -rf $F; mkdir -p $F
rsync -a --exclude 'sps.csv' --exclude '*.rds' --exclude '__pycache__' scripts data $F/
ln -s $R/output $F/output
{ echo "frozen $(date)"; git rev-parse HEAD; echo "diff against fc9e8cf:"; git diff --stat fc9e8cf -- scripts data
  git status --porcelain -- scripts data
  (cd $F && find scripts data -type f \( -name '*.R' -o -name '*.cpp' -o -name '*.json' -o -name '*.stan' \) | sort | xargs md5); } > $F/MANIFEST.txt
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }
SEED="--sample-seed 20261005"
REFITS="cess10 cess20 revised liver cprior jcount disp pi060 pi085 relapse032 relapse10"
run() {  # <variant> <suffix> <extra flags...>
  local v=$1 sfx=$2; shift 2; local S=output/calibration/sens_$v
  step Rscript $F/scripts/scenarios_2026.R --root $F --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv $SEED \
    --draws-per-seed 500 --cores 8 --families static_spill "$@" --out-dir output/scenarios_2026_${v}_${sfx}
}
MAIN="--root $F --fit output/calibration/r_20261223_dfx11000/fit.rds --posterior-files output/calibration/mcmc_reference/mcmc_draws.csv $SEED --draws-per-seed 1000 --cores 8 --families static_spill"
A=output/scenarios_2026_audit
lane_A() {
  for v in $REFITS; do run $v ref --j-start-year 2019 --background-care 0.5; done
  for v in relapse032 relapse10; do run $v j2019 --j-start-year 2019; done
  step Rscript $F/scripts/scenarios_2026.R $MAIN --psa-seed 20261231 --min-valid-share 0.5 --j-start-year 2019 --background-care 0.5 --out-dir $A/psa_ref
}
lane_B() {
  for v in $REFITS; do run $v bg --background-care 0.5; done
  step Rscript $F/scripts/scenarios_2026.R $MAIN --psa-seed 20261231 --min-valid-share 0.5 --background-care 0.5 --out-dir $A/psa_bg
}
lane_A > logs/ref_case_20270101_A.log 2>&1 &
lane_B > logs/ref_case_20270101_B.log 2>&1 &
wait
grep -h FAILED logs/ref_case_20270101_A.log logs/ref_case_20270101_B.log
date; echo REF_CASE_DONE
