#!/usr/bin/env Rscript
# =============================================================================
# psa_draws.R — the 100 random sequences (seeds) of the probabilistic analysis. Seed s calls
# set.seed(s) and draws one full parameter set:
#   - the 13 calibrated parameters: one joint row of the reference MCMC posterior (no refit);
#   - every fixed input of setup.R from the distribution in DISTRIBUTIONS below (natural history,
#     except q: the force of infection is q times the calibrated contact rows (sim.cpp), so only
#     their product is identified and the contact-scale posterior already carries its uncertainty;
#     genotype, SVR, mortality) and the prison rates as one joint posterior draw of each Stan fit;
#   - cost multipliers (mean 1) for the unit prices.
# The same seed table is used by every scenario run (scenarios_2026.R --psa-file), so all
# strategies and sensitivity analyses are compared within the same seeds, as in DEMOS-MISCAN-Lung.
# A seed whose 2015 snapshot fails the equilibrium check is replaced by the next seed (s = 101, ...)
# until N seeds pass; the replaced seeds are listed.
# Run: Rscript scripts/psa_draws.R --root . --n 100 --cores 14
# Output: output/psa/ (psa_draws.rds, psa_inputs.csv, psa_fit_2015.csv, psa_distributions.csv,
#         psa_rejected.csv).
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) { i <- match(name, args); if (is.na(i)) default else args[i + 1] }
ROOT <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
FIT <- file.path(ROOT, arg("--fit", "output/calibration/r_20261103_agepop/fit.rds"))
MCMC <- file.path(ROOT, arg("--posterior-file", "output/calibration/mcmc_reference/mcmc_draws.csv"))
OUT <- file.path(ROOT, arg("--out-dir", "output/psa"))
N <- as.integer(arg("--n", 100)); N_CORES <- as.integer(arg("--cores", 8))
MAX_FAIL_SHARE <- as.numeric(arg("--max-fail-share", 1 / 3))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

suppressMessages({ library(Rcpp); library(RcppArmadillo) })
old <- setwd(file.path(ROOT, "scripts/model")); setup_env <- new.env(parent = globalenv())
sys.source("setup.R", setup_env); setwd(old)
Rcpp::sourceCpp(file.path(ROOT, "scripts/model/sim.cpp"))
for (f in c("targets.R", "model_metrics.R", "equilibrium.R", "likelihood.R"))
  source(file.path(ROOT, "scripts/calibration", f))
source(file.path(ROOT, "scripts/model/genotype.R"))
targets <- read_targets(file.path(ROOT, "data/calibration_targets.json"))
fit <- readRDS(FIT); check_fit_current(fit, setup_env$params, setup_env$data); bp <- fit$base_params
posterior <- as.matrix(read.csv(MCMC)[, paste0("theta", 1:N_THETA)])

# ---- Distributions ---------------------------------------------------------------------------
# A 95% range (lo, hi) is turned into: log-normal for rates, ratios and durations (median = base,
# log SD = log(hi / lo) / 3.92); Beta with the base as mean and SD (hi - lo) / 3.92 for
# probabilities; Beta(a, b) where the source gives one (Lim 2018); uniform where the base sits
# at a bound. Ranges are those of the one-way analysis (output/tornado/ranges.csv).
lnorm_ci <- function(base, lo, hi) function() exp(rnorm(1, log(base), log(hi / lo) / 3.92))
beta_ms <- function(m, lo, hi) { s <- (hi - lo) / 3.92; k <- m * (1 - m) / s^2 - 1
  function() rbeta(1, m * k, (1 - m) * k) }
beta_ab <- function(a, b) function() rbeta(1, a, b)
DISTRIBUTIONS <- list(
  kappa = list("Beta", 0.26, 0.22, 0.29, beta_ms(0.26, 0.22, 0.29)),
  iota1 = list("log-normal", 180 / 365, 0.25, 1, lnorm_ci(180 / 365, 0.25, 1)),
  rho = list("Beta", 0.78, 0.74, 0.82, beta_ms(0.78, 0.74, 0.82)),
  a3NC = list("Beta", GT_SVR$a3NC, 0.968, 0.982, beta_ms(GT_SVR$a3NC, 0.968, 0.982)),
  aoNC = list("Beta", GT_SVR$aoNC, 0.984, 0.991, beta_ms(GT_SVR$aoNC, 0.984, 0.991)),
  a3DCm = list("Beta", GT_SVR$a3DCm, 0.13, 0.79, beta_ms(GT_SVR$a3DCm, 0.13, 0.79)),
  aoDCm = list("Beta", GT_SVR$aoDCm, 0.82, 0.96, beta_ms(GT_SVR$aoDCm, 0.82, 0.96)),
  a3DCp = list("Beta", GT_SVR$a3DCp, 0.71, 0.98, beta_ms(GT_SVR$a3DCp, 0.71, 0.98)),
  aoDCp = list("Beta", GT_SVR$aoDCp, 0.87, 0.95, beta_ms(GT_SVR$aoDCp, 0.87, 0.95)),
  p_NC_CC = list("normal", 0.027, 0.027 - 1.96 * 0.0008, 0.027 + 1.96 * 0.0008,
                 function() max(rnorm(1, 0.027, 0.0008), 1e-6)),
  p_CC_DC = list("Beta(14.6, 360.2)", 0.039, qbeta(.025, 14.6, 360.2), qbeta(.975, 14.6, 360.2), beta_ab(14.6, 360.2)),
  p_HCC = list("Beta(1.9, 136.1)", 0.014, qbeta(.025, 1.9, 136.1), qbeta(.975, 1.9, 136.1), beta_ab(1.9, 136.1)),
  r3_cirr = list("log-normal", 1.36, 1.27, 1.46, lnorm_ci(1.36, 1.27, 1.46)),
  r3_hcc = list("log-normal", 1.93, 1.71, 2.17, lnorm_ci(1.93, 1.71, 2.17)),
  phi_CC_DC = list("log-normal", 0.07, 0.03, 0.20, lnorm_ci(0.07, 0.03, 0.20)),
  phi_CC_HCC = list("log-normal", 0.23, 0.16, 0.35, lnorm_ci(0.23, 0.16, 0.35)),
  phi_DC_HCC = list("uniform", 1, 0.52, 1, function() runif(1, 0.52, 1)),
  mu_DC = list("Beta(147, 984)", 0.13, qbeta(.025, 147, 984), qbeta(.975, 147, 984), beta_ab(147, 984)),
  mu_HCC = list("Beta(117.1, 155.2)", 0.43, qbeta(.025, 117.1, 155.2), qbeta(.975, 117.1, 155.2), beta_ab(117.1, 155.2)),
  psi_DC = list("log-normal, capped at 1", 0.40, 0.17, 0.96, function() min(lnorm_ci(0.40, 0.17, 0.96)(), 1)),
  psi_HCC = list("log-normal, capped at 1", 0.34, 0.13, 0.88, function() min(lnorm_ci(0.34, 0.13, 0.88)(), 1)),
  smr = list("log-normal", 4.73, 3.47, 6.45, lnorm_ci(4.73, 3.47, 6.45)),
  hr_extrahepatic = list("log-normal", 1.47, 1.23, 1.77, lnorm_ci(1.47, 1.23, 1.77)))
COST_ITEMS <- c("antibody", "rna", "consultation", "sof_vel_course", "ribavirin_course")
COST_SHAPE <- 16  # Gamma(16, 16): mean 1, CV 0.25, 95% range 0.57-1.53 (config: 0.5-1.5)

# Prison rates: one joint posterior draw of each Stan fit (release; re-arrest with pi).
as_draws <- function(f) { d <- readRDS(file.path(ROOT, f))[[2]]
  matrix(d, ncol = dim(d)[3], dimnames = list(NULL, dimnames(d)[[3]])) }
rel <- as_draws("output/release_rate_fit.rds"); rea <- as_draws("output/rearrest_rate_fit.rds")
lam <- function(d) exp(d[, grep("^log_lambda\\[", colnames(d)), drop = FALSE])

draw_seed <- function(s) {
  set.seed(s)
  theta <- posterior[sample.int(nrow(posterior), 1), ]
  v <- lapply(DISTRIBUTIONS, function(d) d[[5]]())
  i_rel <- sample.int(nrow(rel), 1); i_rea <- sample.int(nrow(rea), 1)
  cost <- setNames(rgamma(length(COST_ITEMS), COST_SHAPE, COST_SHAPE), COST_ITEMS)
  rho <- v$rho
  svr <- function(g3, go) rho * v[[g3]] + (1 - rho) * v[[go]]
  ov <- list(kappa = v$kappa, iota1 = v$iota1, rho = rho,
    alpha_NC = svr("a3NC", "aoNC"), alpha_DC_neg = svr("a3DCm", "aoDCm"),
    alpha_DC_pos = svr("a3DCp", "aoDCp"), alpha_HCC = svr("a3DCp", "aoDCp"),
    p_NC_CC = v$p_NC_CC, p_CC_DC = v$p_CC_DC, p_CC_HCC = v$p_HCC, p_DC_HCC = v$p_HCC,
    r3_NC_CC = v$r3_cirr, r3_CC_DC = v$r3_cirr, r3_CC_HCC = v$r3_hcc, r3_DC_HCC = v$r3_hcc,
    phi_CC_DC = v$phi_CC_DC, phi_CC_HCC = v$phi_CC_HCC, phi_DC_HCC = v$phi_DC_HCC,
    mu_DC = v$mu_DC, mu_HCC = v$mu_HCC, psi_DC = v$psi_DC, psi_HCC = v$psi_HCC,
    smr_nonviraemic = v$smr, smr_viraemic = v$smr * v$hr_extrahepatic,
    lambda2 = unname(lam(rel)[i_rel, ]), lambda3 = unname(lam(rea)[i_rea, ]),
    pi_recid = unname(plogis(rea[i_rea, "pi_raw"])))
  stopifnot(all(names(ov) %in% names(bp)))
  list(seed = s, theta = theta, override = ov, cost = cost, raw = unlist(v))
}

# 2015 snapshot of one seed: equilibrium check and the calibration summaries.
check_seed <- function(x) {
  pm <- build_params(x$theta, modifyList(bp, x$override))
  d <- setup_env$data; d$t_start <- 0; d$t_end <- 150; d$save_every <- round(1 / d$dt)
  out <- tryCatch(run_sim(pm, d), error = function(e) NULL)
  if (is.null(out)) return(list(pass = FALSE))
  eq <- tryCatch(check_equilibrium(out), error = function(e) NULL)
  cs <- calib_summary(out, pm)
  list(pass = !is.null(eq) && isTRUE(eq$pass) && all(is.finite(cs$p_sero)),
       p_sero = cs$p_sero, first_arrests = sum(cs$first_arrests), community = cs$community_pwid,
       prison = sum(J_summary_final(out)$N_hat))
}

kept <- list(); rejected <- integer(); s <- 0L
while (length(kept) < N) {
  batch <- s + seq_len(max(N_CORES, N - length(kept))); s <- max(batch)
  xs <- lapply(batch, draw_seed)
  ck <- parallel::mclapply(xs, check_seed, mc.cores = N_CORES)
  for (i in seq_along(xs)) if (length(kept) < N) {
    if (isTRUE(ck[[i]]$pass)) kept[[length(kept) + 1]] <- c(xs[[i]], list(fit2015 = ck[[i]]))
    else rejected <- c(rejected, xs[[i]]$seed)
  }
  if (length(rejected) > MAX_FAIL_SHARE * (length(kept) + length(rejected)) && length(rejected) >= 10)
    stop(length(rejected), " of ", length(kept) + length(rejected),
         " seeds fail the 2015 equilibrium check; above --max-fail-share")
}
cat(N, "seeds kept;", length(rejected), "replaced (no 2015 equilibrium):", rejected, "\n")

seeds <- vapply(kept, `[[`, 0L, "seed")
saveRDS(list(seeds = seeds, theta = do.call(rbind, lapply(kept, `[[`, "theta")),
             override = lapply(kept, `[[`, "override"), cost = do.call(rbind, lapply(kept, `[[`, "cost")),
             fit_file = FIT, posterior_file = MCMC), file.path(OUT, "psa_draws.rds"))
write.csv(data.frame(seed = seeds, do.call(rbind, lapply(kept, `[[`, "raw")),
                     lambda2_mean = vapply(kept, function(x) mean(x$override$lambda2), 0),
                     lambda3_mean = vapply(kept, function(x) mean(x$override$lambda3), 0),
                     pi_recid = vapply(kept, function(x) x$override$pi_recid, 0),
                     cost_mult = do.call(rbind, lapply(kept, `[[`, "cost"))),
          file.path(OUT, "psa_inputs.csv"), row.names = FALSE)
write.csv(data.frame(seed = seeds,
  sero_rmse = vapply(kept, function(x) sqrt(mean((x$fit2015$p_sero - targets$seroprevalence)^2)), 0),
  setNames(as.data.frame(do.call(rbind, lapply(kept, function(x) x$fit2015$p_sero))), paste0("p_sero_", 1:6)),
  first_arrests = vapply(kept, function(x) x$fit2015$first_arrests, 0),
  community_pwid = vapply(kept, function(x) x$fit2015$community, 0),
  prison = vapply(kept, function(x) x$fit2015$prison, 0)), file.path(OUT, "psa_fit_2015.csv"), row.names = FALSE)
write.csv(data.frame(input = names(DISTRIBUTIONS), distribution = vapply(DISTRIBUTIONS, `[[`, "", 1),
                     base = vapply(DISTRIBUTIONS, function(d) d[[2]], 0),
                     lo95 = vapply(DISTRIBUTIONS, function(d) d[[3]], 0),
                     hi95 = vapply(DISTRIBUTIONS, function(d) d[[4]], 0)),
          file.path(OUT, "psa_distributions.csv"), row.names = FALSE)
write.csv(data.frame(seed = rejected), file.path(OUT, "psa_rejected.csv"), row.names = FALSE)
