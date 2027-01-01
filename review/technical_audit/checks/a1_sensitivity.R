# a1_sensitivity.R -- reviewer A1: one-at-a-time structural probes at the posterior-median theta,
# NOT recalibrated (direction/magnitude only). Uses a scratch copy of sim.cpp with a settable
# youngest-band ageing rate (A1_SIM=.../sim_age0.cpp). Also checks S4.3 (X quota does not change
# D/J/F) numerically. Read-only for the repository.
source("/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling/review/technical_audit/checks/a1_common.R")
sys.source(file.path(ROOT, "scripts/calibration/model_metrics.R"), envir = globalenv())
sys.source(file.path(ROOT, "scripts/calibration/targets.R"), envir = globalenv())
targets <- read_targets(file.path(ROOT, "data/calibration_targets.json"))
out <- function(k, v) cat(sprintf("%-46s %s\n", k, paste(format(v, digits = 5), collapse = " ")))
liver <- function(y, P) { Y <- array(y, c(6, 5, 4, 4)); sum(P$mu_DC * (Y[, 1:4, 3, ]) ) + sum(P$mu_DC * P$psi_DC * Y[, 5, 3, ]) +
  sum(P$mu_HCC * Y[, 1:4, 4, ]) + sum(P$mu_HCC * P$psi_HCC * Y[, 5, 4, ]) }
summ <- function(P, lab) { z <- eq_run(P); y <- z[nrow(z), -1]; js <- J_summary_at(z, nrow(z))
  out(lab, c(DFX = st_sum(y, c(1, 3, 4)), DF = st_sum(y, c(1, 3)), X = st_sum(y, 4), liver_deaths = liver(y, P),
             first_arrests = sum(P$c_first * P$lambda3 * apply(array(y, c(6, 5, 4, 4))[, , , 1], 1, sum)),
             Jsero = round(js$p_sero, 3))) ; invisible(y) }
cat("columns: D+F+X, D+F, X, liver deaths/y, first arrests/y, J seroprevalence by age (6)\n")
cat("targets J seroprev:", targets$seroprevalence, "\n")
P <- PM
a1_set_age0(0.1); y0 <- summ(P, "baseline (median theta)")
a1_set_age0(0.2); summ(P, "youngest band ageing 0.2 (15-19 width 5)"); a1_set_age0(0.1)
summ(modifyList(P, list(mu = replace(P$mu, 6, 0.02188))), "60+ mortality incl. 75+ (21.88/1000)")
summ(modifyList(P, list(p_NC_CC = 0.0087 / 1.2808)), "NC->CC so 20y cirrhosis = 16% (Thein)")
summ(modifyList(P, list(mu_DC = 0.139262, mu_HCC = 0.562119)), "liver death p->hazard (0.139, 0.562)")
summ(modifyList(P, list(p_CC_HCC = 0.014, p_DC_HCC = 0.014)), "CC/DC->HCC 0.014 (previous value)")
# S4.3 numerical check: different X quotas, same D/J/F?
Pt <- P; Pt$alpha_DC <- P$alpha_DC_neg; Pt$tau_by_stratum <- rep(0, 16); Pt$tau_by_stratum[5:8] <- -log(5e-5); Pt$tau_by_stratum[9:16] <- -log(.01)
d <- D0; d$y0 <- y0; d$t_start <- 150; d$t_end <- 151
d$treatment_capacity <- c(Inf, Inf, 50, 120); za <- run_sim(Pt, d)[366, 2:481]
d$treatment_capacity <- c(Inf, Inf, 50, 0); zb <- run_sim(Pt, d)[366, 2:481]
d$treatment_capacity <- c(Inf, Inf, 50, Inf); zc <- run_sim(Pt, d)[366, 2:481]
djf <- function(y) array(y, c(6, 5, 4, 4))[, , , 1:3]
out("S4.3: max |D,J,F diff| X cap 120 vs 0 vs Inf", c(max(abs(djf(za) - djf(zb))), max(abs(djf(za) - djf(zc)))))
