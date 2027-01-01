#!/bin/bash
# Genotype 3 share sensitivity (author request 2026-11-04): rho 0.10 and 0.50 (main 0.78), main analysis
# otherwise, posterior not refitted (at the mode rho 0.10 raises the target nll by 0.27). SVR composites
# move with rho as in scripts/tornado.R rho_set(): alpha += (rho - 0.78) * (SVR_GT3 - SVR_other).
set -e
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling
while pgrep -f pipeline3_run.sh > /dev/null; do sleep 60; done
grep -q "ALL DONE" logs/pipeline3_20261104.log
for r in 010 050; do
  mkdir -p output/scenarios_2026_gt3/rho$r
  Rscript -e '
    r <- as.numeric(commandArgs(TRUE)[1]) / 100
    e <- new.env(); old <- setwd("scripts/model"); sys.source("setup.R", e); setwd(old); bp <- e$params
    gt <- list(a3NC = 0.976, aoNC = 0.988, a3DCm = 0.45, aoDCm = 0.90, a3DCp = 0.87, aoDCp = 0.92)
    p <- list(rho = r,
      alpha_NC = bp$alpha_NC + (r - bp$rho) * (gt$a3NC - gt$aoNC),
      alpha_DC_neg = bp$alpha_DC_neg + (r - bp$rho) * (gt$a3DCm - gt$aoDCm),
      alpha_DC_pos = bp$alpha_DC_pos + (r - bp$rho) * (gt$a3DCp - gt$aoDCp),
      alpha_HCC = bp$alpha_HCC + (r - bp$rho) * (gt$a3DCp - gt$aoDCp))
    out <- sprintf("output/scenarios_2026_gt3/rho%s", commandArgs(TRUE)[1])
    saveRDS(p, file.path(out, "gt3_params.rds")); write.csv(as.data.frame(p), file.path(out, "gt3_params.csv"), row.names = FALSE)' $r
  echo "$(date) rho $r"
  Rscript scripts/scenarios_2026.R --root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005 \
    --param-file output/scenarios_2026_gt3/rho$r/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho$r > logs/scen_gt3_rho${r}_20261104.log 2>&1
done
echo "$(date) ALL DONE"
