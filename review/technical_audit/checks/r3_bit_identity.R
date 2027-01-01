# r3_bit_identity.R -- round-3 reviewer 2. Is the fc9e8cf sim.cpp, with every new option left at its
# default, bit-identical to the audited acb4c0c sim.cpp? (The repository test compares the new code with
# option = 0 against the new code without the option; it never runs the old code.)
# Also: does cessation into X put never-imprisoned people into X, and how many? READ-ONLY.
#   Rscript review/technical_audit/checks/r3_bit_identity.R > review/technical_audit/checks/r3_bit_identity.log
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
SCR <- "/private/tmp/claude-503/s/233213874556/scratchpad/r3"; dir.create(SCR, FALSE, TRUE)
old_src <- file.path(SCR, "sim_acb4c0c.cpp")
system2("git", c("-C", ROOT, "show", "acb4c0c:scripts/model/sim.cpp"), stdout = old_src)
new_src <- file.path(SCR, "sim_fc9e8cf.cpp")
system2("git", c("-C", ROOT, "show", "fc9e8cf:scripts/model/sim.cpp"), stdout = new_src)
cat("old md5", tools::md5sum(old_src), "\nnew md5", tools::md5sum(new_src), "\n")
eo <- new.env(); en <- new.env()
suppressMessages(Rcpp::sourceCpp(old_src, env = eo, cacheDir = file.path(SCR, "c_old")))
suppressMessages(Rcpp::sourceCpp(new_src, env = en, cacheDir = file.path(SCR, "c_new")))
e <- new.env(); old <- setwd(file.path(ROOT, "scripts", "model")); sys.source("setup.R", e); setwd(old)
fit <- readRDS(file.path(ROOT, "output", "calibration", "r_20261223_dfx11000", "fit.rds"))
BP <- fit$base_params
dr <- read.csv(file.path(ROOT, "output", "calibration", "mcmc_reference", "mcmc_draws.csv"))
th <- grep("^theta", names(dr), value = TRUE)
build <- function(theta, bp = BP) {
  bp$C_contact <- bp$C_contact * exp(theta[1:6]); bp$beta <- bp$beta * exp(theta[7:12])
  bp$c_first <- exp(theta[13]); bp
}
D0 <- e$data
same <- function(a, b) identical(unclass(a)[, , drop = FALSE] + 0, unclass(b)[, , drop = FALSE] + 0)
set.seed(3); pick <- sample(nrow(dr), 5)
for (i in pick) {
  P <- build(as.numeric(dr[i, th]))
  d <- D0; d$t_start <- 0; d$t_end <- 150; d$save_every <- 365 * 10
  zo <- eo$run_sim(P, d); zn <- en$run_sim(P, d)
  y150 <- zn[nrow(zn), -1]
  cat(sprintf("draw %5d untreated 150 y: identical=%s max|diff|=%g clipped new %g\n", i,
              identical(as.vector(zo), as.vector(zn)), max(abs(zo - zn)), attr(zn, "clipped_mass")))
  Pt <- P; Pt$alpha_DC <- P$alpha_DC_neg; Pt$tau_by_stratum <- rep(0, 16)
  Pt$tau_by_stratum[5:8] <- -log(5e-5); Pt$tau_by_stratum[9:16] <- -log(0.01)
  d2 <- D0; d2$y0 <- y150; d2$t_start <- 150; d2$t_end <- 151; d2$treatment_capacity <- c(Inf, Inf, 50, 120)
  zo <- eo$run_sim(Pt, d2); zn <- en$run_sim(Pt, d2)
  cat(sprintf("           capped year:     identical=%s max|diff|=%g\n", identical(as.vector(zo), as.vector(zn)), max(abs(zo - zn))))
  d3 <- d2; d3$treatment_capacity <- NULL; d3$cell_capacity <- rep(c(Inf, 30), 12)
  zo <- eo$run_sim(Pt, d3); zn <- en$run_sim(Pt, d3)
  cat(sprintf("           cell-capped year: identical=%s max|diff|=%g\n", identical(as.vector(zo), as.vector(zn)), max(abs(zo - zn))))
}
# Cessation semantics: at cessation 0.1/yr (cess10 setting, main-posterior draw), what share of X at
# equilibrium has never been in prison (entered X from D directly)? Track with a tagged copy: run the
# new code with cessation from D only vs from D and F is not separable in one run, so compute the flux
# split at equilibrium: flux D->X (cessation) vs J->X ((1-pi) lambda2 J) vs F->X (cessation).
st_sum <- function(y, s = 1:4, h = 1:5, k = 1:4, i = 1:6) sum(array(y, c(6, 5, 4, 4))[i, h, k, s])
cr <- 0.1
P <- build(as.numeric(dr[pick[1], th])); P$cessation_rate <- cr
d <- D0; d$t_start <- 0; d$t_end <- 150; d$save_every <- 365 * 10
y <- en$run_sim(P, d); y <- y[nrow(y), -1]
Y <- array(y, c(6, 5, 4, 4))
Dn <- apply(Y[, , , 1], 1, sum); Jn <- apply(Y[, , , 2], 1, sum); Fn <- apply(Y[, , , 3], 1, sum)
fDX <- cr * sum(Dn); fFX <- cr * sum(Fn); fJX <- sum((1 - P$pi_recid) * P$lambda2 * Jn)
cat(sprintf("\ncessation 0.1/yr (draw %d, not refitted): flux into X per year D->X %.0f, F->X %.0f, J->X %.0f; share never imprisoned %.1f%%\n",
            pick[1], fDX, fFX, fJX, 100 * fDX / (fDX + fFX + fJX)))
