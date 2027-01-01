#!/bin/bash
# 30 Dec 2026: scenario runs requested by the adversarial review (docs/critical_review.md, section 7
# items 2-3). No refit: main posterior, 2000 draws, sample seed 20261005 (paired with the main runs),
# original strategies plus static_spill. Launch from the repo root with
#   nohup bash logs/adv_review_20261230.sh > logs/adv_review_20261230.log 2>&1 &
# M5: 2019 prison history at J coverage 0.5 / 0.9 -> output/scenarios_2026_jcov/j2019_j0xx
# M7: post-SVR HCC mortality RR psi_HCC 0.88 / 1.0 and CC->HCC RR phi_CC_HCC 0.5, under the 2026 and
#     2019 histories -> output/scenarios_2026_postsvr/<run>[_j2019]
set -u
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling || exit 1
F=logs/frozen_20261230_adv; mkdir -p $F; cp scripts/scenarios_2026.R $F/
step() { date; echo "== $*"; "$@" || echo "FAILED $*"; }
FIT=output/calibration/r_20261223_dfx11000/fit.rds
S="--root . --fit $FIT --posterior-files output/calibration/mcmc_reference/mcmc_draws.csv --sample-seed 20261005 --draws-per-seed 2000 --cores 16 --families static_spill"
for p in 5 9; do
  step Rscript $F/scenarios_2026.R $S --j-start-year 2019 --j-probability 0.$p --out-dir output/scenarios_2026_jcov/j2019_j0${p}0
done
P=output/scenarios_2026_postsvr; mkdir -p $P
Rscript -e "o <- '$P'; for (r in list(list('psi088', list(psi_HCC = 0.88)), list('psi100', list(psi_HCC = 1)),
  list('phi050', list(phi_CC_HCC = 0.5)))) saveRDS(r[[2]], file.path(o, paste0(r[[1]], '.rds')))"
for r in psi088 psi100 phi050; do
  step Rscript $F/scenarios_2026.R $S --param-file $P/$r.rds --out-dir $P/$r
  step Rscript $F/scenarios_2026.R $S --param-file $P/$r.rds --j-start-year 2019 --out-dir $P/${r}_j2019
done
date; echo ADV_REVIEW_DONE
