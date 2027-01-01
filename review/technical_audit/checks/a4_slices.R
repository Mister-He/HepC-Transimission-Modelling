# a4_slices.R -- reviewer 4: slices / profiles of the package's own log posterior. Read-only.
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
OUT <- file.path(ROOT, "review/technical_audit/checks")
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path(ROOT, "scripts/calibration/targets.R"))
targets <- read_targets(file.path(ROOT, "data/calibration_targets.json"), "main")
old <- setwd(file.path(ROOT, "scripts/model")); setup_env <- new.env(parent = globalenv())
sys.source("setup.R", setup_env); setwd(old)
Rcpp::sourceCpp(file.path(ROOT, "scripts/model/sim.cpp"), cacheDir = "/private/tmp/claude-503/s/233213874556/scratchpad/rcpp")
for (f in c("model_metrics.R", "equilibrium.R", "likelihood.R", "mcmc.R"))
  sys.source(file.path(ROOT, "scripts/calibration", f), envir = environment())
base <- variant_params(setup_env$params, targets); data <- setup_env$data
data$dt <- 1/365; data <- equilibrium_data(data)
d <- read.csv(file.path(ROOT, "output/calibration/mcmc_reference/mcmc_draws.csv"))
TH <- paste0("theta", 1:13); X <- as.matrix(d[, TH])
fit <- readRDS(file.path(ROOT, "output/calibration/r_20261223_dfx11000/fit.rds"))
th_nm <- fit$best$theta; th_med <- apply(X, 2, median)
terms <- function(cs, th) c(prev = nll_prev(cs$p_sero), comp = nll_fa_composition(cs$first_arrests),
  total = nll_fa_total(cs$first_arrests), comm = nll_community(cs$community_pwid), prior = nlp(th))
ev <- function(th) { t0 <- proc.time()[[3]]; r <- simulate_theta(th, base, data)
  if (is.null(r)) return(NULL)
  list(cs = r$cs, eq = r$eq$pass, terms = terms(r$cs, th), sec = proc.time()[[3]] - t0) }
show <- function(lbl, r) cat(sprintf("%-28s DFX %7.0f FA %6.1f prevRMSE %.4f eq %s | %s | sum %.3f (%.2fs)\n", lbl,
  r$cs$community_pwid, sum(r$cs$first_arrests), sqrt(mean((r$cs$p_sero - targets$seroprevalence)^2)), r$eq,
  paste(sprintf("%s=%.2f", names(r$terms), r$terms), collapse = " "), sum(r$terms), r$sec))
r_nm <- ev(th_nm); show("NM best (perturb_5)", r_nm)
r_md <- ev(th_med); show("posterior median", r_md)
cat("NM best theta:", round(th_nm, 3), "\nNM best objective stored:", fit$best$objective %||% NA, "\n")
cat("p_sero model (median):", round(r_md$cs$p_sero, 3), "\ntarget:", round(targets$seroprevalence, 3), "\n")
cat("FA shares model:", round(r_md$cs$first_arrests/sum(r_md$cs$first_arrests), 3), " target:", round(targets$first_arrests/108, 3), "\n")

# 1) homogeneity check: common entry shift delta (SI S3 claim)
for (dl in c(-0.5, 0.5)) { th <- th_med; th[7:12] <- th[7:12] + dl; r <- ev(th)
  show(sprintf("entry shift %+.1f", dl), r)
  cat("   DFX ratio", round(r$cs$community_pwid / r_md$cs$community_pwid, 4), "exp(delta)", round(exp(dl), 4),
      " max|dp_sero|", signif(max(abs(r$cs$p_sero - r_md$cs$p_sero)), 3),
      " max|d FA share|", signif(max(abs(r$cs$first_arrests/sum(r$cs$first_arrests) - r_md$cs$first_arrests/sum(r_md$cs$first_arrests))), 3), "\n") }

# 2) slice in log c at fixed everything else, and profile over c with common entry scale
#    optimised analytically (homogeneity: DFX, FA scale by exp(delta); proportions unchanged).
cgrid <- log(c(0.5, 0.75, 1, 1.34, 2, 3, 5, 10, 30))
res <- list()
for (lc in cgrid) { th <- th_med; th[13] <- lc; r <- ev(th); if (is.null(r)) next
  show(sprintf("c = %.2f (slice)", exp(lc)), r)
  # profile out delta (entry common shift), respecting entry bounds approx (ignore bound for delta)
  f <- function(dl) { m <- r$cs$first_arrests * exp(dl); th2 <- th; th2[7:12] <- th2[7:12] + dl
    nll_fa_composition(m) + nll_fa_total(m) + nll_community(r$cs$community_pwid * exp(dl)) + nll_prev(r$cs$p_sero) + nlp(th2) }
  o <- optimize(f, c(-3, 3))
  res[[length(res) + 1]] <- data.frame(c = exp(lc), DFX = r$cs$community_pwid, FA = sum(r$cs$first_arrests),
    ratio_DFX_per_FA = r$cs$community_pwid / sum(r$cs$first_arrests), slice_negLP = sum(r$terms),
    prof_delta = o$minimum, prof_negLP = o$objective, prof_DFX = r$cs$community_pwid*exp(o$minimum),
    prof_FA = sum(r$cs$first_arrests)*exp(o$minimum), prev = r$terms[["prev"]], comp = r$terms[["comp"]], eq = r$eq)
}
res <- do.call(rbind, res); print(res, digits = 4)
write.csv(res, file.path(OUT, "a4_profile_c.csv"), row.names = FALSE)
cat("Target ratio DFX/FA = ", 11000/108, "\n")

# 3) along weakest / strongest prior-unit eigen directions from posterior median
load(file.path(OUT, "a4_posterior_geometry.RData"))
psd <- c(rep(1.49,6), rep(1.19,6), 0.43)
for (k in c(1, 13)) for (s in c(-2, -1, 1, 2)) {
  th <- th_med + s * sqrt(E$values[k]) * psd * E$vectors[, k]
  if (!within_bounds(th)) { cat("eig", k, s, "out of bounds\n"); next }
  r <- ev(th); if (is.null(r)) { cat("eig", k, s, "fail\n"); next }
  show(sprintf("eig%d %+d post-sd", k, s), r) }
