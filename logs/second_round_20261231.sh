#!/bin/bash
# 31 Dec 2026: runs for the second-round review
# (.claude/worktrees/adversarial-review/review/normal_audit/second_round_review.md):
#   R2-2: hospital care for DC/HCC from 2018 at annual probability 0.25 and 0.75 (0.5 is in
#         output/scenarios_2026_bgcare/p050*), main posterior, 2,000 draws, both prison histories;
#   R2-5: refits pi060 / pi085 with re-arrest hazards lambda3 refitted at fixed pi
#         (scripts/model/rearrest_profile.R -> data/calibration_targets.json model_params) and chains as
#         long as the main fit (60,000 evaluations, 20,000 warm-up); 500 scenario draws, both histories.
#         These overwrite the 30 Dec pi060 / pi085 refits, which kept lambda3 fitted at pi = 0.724.
# Waits for the technical-audit batch (logs/audit_refits_20261231.sh) to finish, so the two batches
# never share the 16 cores. Launch from the repo root with
#   nohup bash logs/second_round_20261231.sh > logs/second_round_20261231.log 2>&1 &
# scripts/ and data/ (record-level files excluded) are frozen into $F at launch, with output/ symlinked
# back; every step runs with --root $F, so the live tree can be edited meanwhile.
set -u
R=/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
cd $R || exit 1
F=$R/logs/frozen_20261231_second; rm -rf $F; mkdir -p $F
rsync -a --exclude 'sps.csv' --exclude '*.rds' --exclude '__pycache__' scripts data $F/
ln -s $R/output $F/output
{ echo "frozen $(date)"; git rev-parse HEAD; git status --porcelain -- scripts data; git diff -- scripts data
  (cd $F && find scripts data -type f \( -name '*.R' -o -name '*.cpp' -o -name '*.json' -o -name '*.stan' \) | sort | xargs md5); } > $F/MANIFEST.txt
echo "waiting for AUDIT_REFITS_DONE $(date)"
until grep -q AUDIT_REFITS_DONE logs/audit_refits_20261231.log 2>/dev/null; do sleep 300; done
echo "audit batch done, starting $(date)"
step() { date; echo "== $*"; "$@" || { echo "FAILED $*"; return 1; }; }
NM="--maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8"
SEED="--sample-seed 20261005"
refit() {  # <variant>
  local v=$1 S=output/calibration/sens_$1 o=output/scenarios_2026_$1
  step Rscript $F/scripts/run_calibration.R --root $F --variant $v --run-id nm --out-dir $S $NM &&
  step Rscript $F/scripts/run_mcmc_reference.R --root $F --fit $S/nm/fit.rds --out-dir $S/mcmc --cores 8 \
    --max-evals 60000 --n-warmup 20000 --adapt-start 5000 &&
  step Rscript $F/scripts/predict_2015_posterior.R --root $F --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv \
    --out-dir $S/mcmc --max-draws 2000 --cores 8 &&
  step Rscript $F/scripts/check_calibration.R --root $F --fit $S/nm/fit.rds --mcmc-file $S/mcmc/mcmc_draws.csv \
    --out-dir $S/mcmc --max-draws 1000 --cores 8 &&
  step Rscript $F/scripts/scenarios_2026.R --root $F --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv $SEED \
    --draws-per-seed 500 --cores 8 --families static_spill --out-dir $o &&
  step Rscript $F/scripts/scenarios_2026.R --root $F --fit $S/nm/fit.rds --posterior-files $S/mcmc/mcmc_draws.csv $SEED \
    --draws-per-seed 500 --cores 8 --families static_spill --j-start-year 2019 --out-dir ${o}_j2019
}
MAIN="--root $F --fit output/calibration/r_20261223_dfx11000/fit.rds --posterior-files output/calibration/mcmc_reference/mcmc_draws.csv $SEED --draws-per-seed 2000 --cores 8 --families static_spill"
B=output/scenarios_2026_bgcare
bg() {  # <probability> <folder>
  step Rscript $F/scripts/scenarios_2026.R $MAIN --background-care $1 --out-dir $B/$2
  step Rscript $F/scripts/scenarios_2026.R $MAIN --background-care $1 --j-start-year 2019 --out-dir $B/${2}_j2019
}
lane_A() { bg 0.25 p025; refit pi060; }
lane_B() { bg 0.75 p075; refit pi085; }
lane_A > logs/second_round_20261231_A.log 2>&1 &
lane_B > logs/second_round_20261231_B.log 2>&1 &
wait
date; echo SECOND_ROUND_DONE
