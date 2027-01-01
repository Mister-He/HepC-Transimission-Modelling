#!/bin/bash
# Long-horizon (to 2050) reruns for the decision analysis, from frozen script copies (Rscript reads lazily).
set -e
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
F=logs/frozen_20261112
SC="--root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005"
echo "$(date) main"
Rscript $F/scenarios_2026.R $SC > logs/scen_main_20261112.log 2>&1
for p in 0 0.5 0.9; do d=$(printf "j%03d" $(echo "$p*100/1" | bc)); echo "$(date) $d"
  Rscript $F/scenarios_2026.R $SC --j-probability $p --out-dir output/scenarios_2026_jcov/$d > logs/scen_${d}_20261112.log 2>&1; done
for l in 0.6 0.8; do d=$(printf "l%03d" $(echo "$l*100/1" | bc)); echo "$(date) $d"
  Rscript $F/scenarios_2026.R $SC --linkage $l --out-dir output/scenarios_2026_linkage/$d > logs/scen_${d}_20261112.log 2>&1; done
echo "$(date) decision"
Rscript $F/decision_analysis.R --root . > logs/decision_20261112.log 2>&1
echo "$(date) ALL DONE"
