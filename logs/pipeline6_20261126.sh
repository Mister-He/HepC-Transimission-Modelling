#!/bin/bash
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
S=logs/frozen_20261126/scenarios_2026.R
A="--root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005"
set -e
date; Rscript $S $A --stages early --out-dir output/scenarios_2026_stages/early
date; Rscript $S $A --regimen norbv --out-dir output/scenarios_2026_regimen/norbv
date; Rscript $S $A --regimen rbv --out-dir output/scenarios_2026_regimen/rbv
date; echo PIPELINE6_DONE
