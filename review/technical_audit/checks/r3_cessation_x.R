# r3_cessation_x.R -- round-3 reviewer 2. In the cessation refits (posterior mode of sens_cess10/20, sens_revised),
# how much of the inflow into X, and of its viraemic (chronic c) inflow, comes from D -> X, i.e. people never
# imprisoned? Those people are in the X screening pool although a post-release programme could not find them.
# Untreated 2015 equilibrium only (prison treatment after 2019 would make the D share of viraemic inflow larger).
# READ-ONLY. Rscript review/technical_audit/checks/r3_cessation_x.R > review/technical_audit/checks/r3_cessation_x.log
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
suppressMessages(Rcpp::sourceCpp(file.path(ROOT, "scripts/model/sim.cpp"), cacheDir = "/private/tmp/claude-503/s/233213874556/scratchpad/r3/c_cur"))
e <- new.env(); old <- setwd(file.path(ROOT, "scripts/model")); sys.source("setup.R", e); setwd(old)
for (v in c("cess10", "cess20", "revised")) {
  fit <- readRDS(file.path(ROOT, "output/calibration", paste0("sens_", v), "nm", "fit.rds"))
  bp <- fit$base_params; th <- fit$best$theta
  bp$C_contact <- bp$C_contact * exp(th[1:6]); bp$beta <- bp$beta * exp(th[7:12]); bp$c_first <- exp(th[13])
  d <- e$data; d$t_start <- 0; d$t_end <- 150; d$save_every <- 3650
  y <- run_sim(bp, d); y <- y[nrow(y), -1]; Y <- array(y, c(6, 5, 4, 4))  # age, h(u,a,c,t,r), k, s(D,J,F,X)
  cr <- bp$cessation_rate; l2 <- bp$lambda2; pr <- bp$pi_recid
  tot <- function(s, h = 1:5) apply(Y[, h, , s, drop = FALSE], 1, sum)
  fDX <- cr * sum(tot(1)); fFX <- cr * sum(tot(3)); fJX <- sum((1 - pr) * l2 * tot(2))
  vDX <- cr * sum(tot(1, 3)); vFX <- cr * sum(tot(3, 3)); vJX <- sum((1 - pr) * l2 * tot(2, 3))
  cat(sprintf("%-8s cessation %.4f: inflow to X/yr D %.0f F %.0f J %.0f (never imprisoned %.1f%%); chronic viraemic inflow D %.1f F %.1f J %.1f (never imprisoned %.1f%%)\n",
              v, cr, fDX, fFX, fJX, 100 * fDX / (fDX + fFX + fJX), vDX, vFX, vJX, 100 * vDX / (vDX + vFX + vJX)))
}
