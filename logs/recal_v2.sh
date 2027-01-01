#!/bin/bash
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling/logs/wt_v2
date
Rscript scripts/run_calibration.R --root . --run-id r_20261216_v2_screenedrates   --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 4
date; echo NM_DONE
