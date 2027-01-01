#!/bin/bash
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
date
Rscript logs/frozen_20261215/run_calibration.R --root . --run-id r_20261217_v6_flatshare \
  --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8
date; echo NM_DONE
