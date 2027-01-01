# r4_bit_identity.R -- round-4 reviewer 2. The round-4 sim.cpp (baf7bf7) changed only the RK4 guard (V2-15),
# after the reference-case batch ran on the fc9e8cf sim.cpp (frozen copy). Check (a) bit-identity of the two
# on main-posterior draws, untreated / stratum-capped / cell-capped, with the default options and with
# cessation 0.1 + hospital care 0.5 + return 0.10; (b) the new guard's summed bound on those inputs, i.e.
# that it cannot reject a draw the batch accepted. READ-ONLY.
#   Rscript review/technical_audit/checks/r4_bit_identity.R > review/technical_audit/checks/r4_bit_identity.log
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
SCR <- "/private/tmp/claude-503/s/233213874556/scratchpad/r4"; dir.create(SCR, FALSE, TRUE)
src <- function(rev) { f <- file.path(SCR, paste0("sim_", rev, ".cpp"))
  system2("git", c("-C", ROOT, "show", paste0(rev, ":scripts/model/sim.cpp")), stdout = f); f }
eo <- new.env(); en <- new.env()
suppressMessages(Rcpp::sourceCpp(src("fc9e8cf"), env = eo, cacheDir = file.path(SCR, "c_old")))
suppressMessages(Rcpp::sourceCpp(src("baf7bf7"), env = en, cacheDir = file.path(SCR, "c_new")))
e <- new.env(); old <- setwd(file.path(ROOT, "scripts", "model")); sys.source("setup.R", e); setwd(old)
fit <- readRDS(file.path(ROOT, "output", "calibration", "r_20261223_dfx11000", "fit.rds")); BP <- fit$base_params
dr <- read.csv(file.path(ROOT, "output", "calibration", "mcmc_reference", "mcmc_draws.csv"))
th <- grep("^theta", names(dr), value = TRUE)
build <- function(theta) { bp <- BP; bp$C_contact <- bp$C_contact * exp(theta[1:6]); bp$beta <- bp$beta * exp(theta[7:12])
  bp$c_first <- exp(theta[13]); bp }
D0 <- e$data
set.seed(4); pick <- sample(nrow(dr), 5)
for (opt in c("defaults", "cess0.1+bg0.5+relapse0.1")) for (i in pick) {
  P <- build(as.numeric(dr[i, th]))
  if (opt != "defaults") { P$cessation_rate <- 0.1; P$relapse_rate <- 0.1
    P$tau_background <- rep(c(0, 0, -log1p(-0.5), -log1p(-0.5)), 4); P$alpha_DC <- P$alpha_DC_neg }
  d <- D0; d$t_start <- 0; d$t_end <- 150; d$save_every <- 365 * 10
  zo <- eo$run_sim(P, d); zn <- en$run_sim(P, d); y150 <- zn[nrow(zn), -1]
  r1 <- identical(as.vector(zo), as.vector(zn))
  Pt <- P; Pt$alpha_DC <- P$alpha_DC_neg; Pt$tau_by_stratum <- rep(0, 16)
  Pt$tau_by_stratum[5:8] <- -log(5e-5); Pt$tau_by_stratum[9:16] <- -log(0.01)
  d2 <- D0; d2$y0 <- y150; d2$t_start <- 150; d2$t_end <- 151; d2$treatment_capacity <- c(Inf, Inf, 50, 120)
  r2 <- identical(as.vector(eo$run_sim(Pt, d2)), as.vector(en$run_sim(Pt, d2)))
  d3 <- d2; d3$treatment_capacity <- NULL; d3$cell_capacity <- rep(c(Inf, 30), 12)
  r3 <- identical(as.vector(eo$run_sim(Pt, d3)), as.vector(en$run_sim(Pt, d3)))
  # the guard's summed bound, recomputed in R from the same inputs (prison tau included)
  tot <- max(1 / P$iota1, 1 / P$iota2) + max(Pt$tau_by_stratum) + max(P$tau_background %||% 0) +
    max(P$lambda2 + P$c_first * P$lambda3 + P$lambda3) + max(P$mu * max(P$smr_viraemic, P$smr_nonviraemic)) +
    max(P$mu_DC, P$mu_HCC) + max(P$q * rowSums(P$C_contact)) + with(P, { g <- function(r, b) (rho * r + 1 - rho) * b; max(g(r3_NC_CC, p_NC_CC), g(r3_CC_DC, p_CC_DC) + g(r3_CC_HCC, p_CC_HCC), g(r3_DC_HCC, p_DC_HCC)) }) +
    max(P$age_rate %||% 0.1) + (P$cessation_rate %||% 0) + (P$relapse_rate %||% 0)
  cat(sprintf("%-26s draw %5d  identical untreated=%s capped=%s cell-capped=%s  guard bound %.1f/yr x dt = %.3f (limit 2.5)\n",
              opt, i, r1, r2, r3, tot, tot / 365))
}
