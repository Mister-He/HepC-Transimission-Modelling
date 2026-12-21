#!/usr/bin/env Rscript
# =============================================================================
# check_calibration.R — compares the calibration target intervals (seroprevalence and first
# arrests by age, community PWID) with posterior predictive intervals from the reference MCMC
# posterior. Writes figures/calibration_interval_overlap.csv and the prediction cache
# model_prediction_2015_age_draws.csv; scripts/figures.py draws the calibration figure.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i)) default else args[i + 1]
}
root <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
fit_path <- normalizePath(arg("--fit", file.path(root,
  "output/calibration/r_20261103_agepop/fit.rds")), mustWork = TRUE)
mcmc_file <- normalizePath(arg("--mcmc-file", file.path(root,
  "output/calibration/mcmc_reference/mcmc_draws.csv")), mustWork = TRUE)
out_dir <- file.path(root, arg("--out-dir", "figures"))
cores <- as.integer(arg("--cores", "4"))
max_draws <- as.integer(arg("--max-draws", "2000"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(root, "scripts/calibration/targets.R"))
targets <- read_targets(file.path(root, "data/calibration_targets.json"))
old <- setwd(file.path(root, "scripts/model"))
setup_env <- new.env(parent = globalenv())
sys.source("setup.R", setup_env)
setwd(old)
Rcpp::sourceCpp(file.path(root, "scripts/model/sim.cpp"))
for (f in c("model_metrics.R", "equilibrium.R", "likelihood.R"))
  sys.source(file.path(root, "scripts/calibration", f), envir = environment())
fit <- readRDS(fit_path)
check_fit_current(fit, setup_env$params, setup_env$data)

age_names <- targets$age_groups
theta_names <- paste0("theta", 1:N_THETA)

evaluate_draw <- function(theta) {
  tryCatch({
    pm <- build_params(theta, fit$base_params)
    data <- setup_env$data
    data <- equilibrium_data(data)
    out <- run_sim(pm, data)
    eq <- check_equilibrium(out)
    cs <- calib_summary(out, pm)
    v <- c(setNames(cs$p_sero, paste0("p", seq_along(age_names))),
           setNames(cs$first_arrests, paste0("fa", seq_along(age_names))),
           community = cs$community_pwid)
    if (any(!is.finite(v))) return(NULL)
    c(v, equilibrium_pass = isTRUE(eq$pass))
  }, error = function(e) NULL)
}

load_draws <- function(files) {
  x <- do.call(rbind, lapply(files, function(f) read.csv(f, check.names = FALSE)))
  x <- x[, theta_names, drop = FALSE]
  if (nrow(x) > max_draws) {
    set.seed(20260929)
    x <- x[sample.int(nrow(x), max_draws), , drop = FALSE]
  }
  as.matrix(x)
}

simulate_or_load <- function(theta, cache_file, label, source_files) {
  cache_fresh <- file.exists(cache_file) &&
    file.info(cache_file)$mtime >= max(file.info(source_files)$mtime)
  if (isTRUE(cache_fresh)) {
    cached <- read.csv(cache_file, check.names = FALSE)
    if (identical(cached$n_requested[1], nrow(theta))) return(cached)
  }
  message("Evaluating ", nrow(theta), " ", label, " draws with ", cores, " cores...")
  if (cores > 1 && .Platform$OS.type != "windows") {
    result <- parallel::mclapply(seq_len(nrow(theta)),
      function(i) evaluate_draw(theta[i, ]), mc.cores = cores)
  } else {
    result <- lapply(seq_len(nrow(theta)), function(i) evaluate_draw(theta[i, ]))
  }
  keep <- vapply(result, function(x) is.numeric(x) && length(x) == 2L * length(age_names) + 2L, logical(1))
  if (!any(keep)) stop("No finite ", label, " predictive draws available")
  out <- as.data.frame(do.call(rbind, result[keep])); out$n_requested <- nrow(theta)
  write.csv(out, cache_file, row.names = FALSE)
  out
}

# The cache is fresh only if newer than the draws and every model input and made from the same
# number of draws (n_requested column), so a different --max-draws never reuses it.
model_inputs <- c(file.path(root, c("scripts/model/setup.R", "scripts/model/sim.cpp",
  "data/calibration_targets.json", "scripts/calibration/likelihood.R",
  "scripts/calibration/model_metrics.R", "scripts/calibration/equilibrium.R")), fit_path)
cache_for <- function(f) file.path(dirname(f), "model_prediction_2015_age_draws.csv")
mcmc <- simulate_or_load(load_draws(mcmc_file), cache_for(mcmc_file), "MCMC posterior", c(mcmc_file, model_inputs))
# First arrests are fitted as an age composition (multinomial, conditional on the total): fs1-6 are
# the model's age shares of the D -> J flow; fa_total is the absolute flow, reported but not fitted.
fa_cols <- paste0("fa", seq_along(age_names))
mcmc$fa_total <- rowSums(mcmc[fa_cols])
for (i in seq_along(age_names)) mcmc[[paste0("fs", i)]] <- mcmc[[fa_cols[i]]] / mcmc$fa_total

# One row per target: measure, label, column of the predictive draws, and the target interval.
# Target intervals are the 95% range of each likelihood around the observation: Beta for
# seroprevalence, the binomial margin of the multinomial for each first-arrest age share,
# log-normal for community PWID. The absolute first-arrest total is listed for reporting only
# (no likelihood, so no interval).
target_table <- function() {
  y <- targets$seroprevalence; phi <- targets$beta_precision
  fa <- targets$first_arrests; n <- sum(fa); fs <- fa / n
  m <- targets$community_pwid; sdl <- targets$community_pwid_log_sd
  data.frame(
    measure = c(rep("seroprevalence", 6), rep("first_arrest_share", 6), "community_pwid", "first_arrests_total"),
    group = c(age_names, age_names, "All ages (D + F)", "All ages (not fitted)"),
    column = c(paste0("p", 1:6), paste0("fs", 1:6), "community", "fa_total"),
    target = c(y, fs, m, n),
    target_lower = c(qbeta(0.025, y * phi, (1 - y) * phi), qbinom(0.025, n, fs) / n,
                     m * exp(-1.959964 * sdl), NA),
    target_upper = c(qbeta(0.975, y * phi, (1 - y) * phi), qbinom(0.975, n, fs) / n,
                     m * exp(1.959964 * sdl), NA),
    stringsAsFactors = FALSE)
}

summarise_draws <- function(x, source) {
  x <- x[as.logical(x$equilibrium_pass), , drop = FALSE]
  if (!nrow(x)) stop("No equilibrium-pass ", source, " draws")
  tt <- target_table()
  data.frame(tt[c("measure", "group")], source = source,
             estimate = vapply(tt$column, function(k) median(x[[k]]), numeric(1)),
             lower = vapply(tt$column, function(k) unname(quantile(x[[k]], 0.025)), numeric(1)),
             upper = vapply(tt$column, function(k) unname(quantile(x[[k]], 0.975)), numeric(1)),
             n_draws = nrow(x), row.names = NULL, stringsAsFactors = FALSE)
}

tt <- target_table(); sm <- summarise_draws(mcmc, "MCMC")
check <- data.frame(measure = tt$measure, age_group = tt$group, target = tt$target,
  target_lower = tt$target_lower, target_upper = tt$target_upper,
  MCMC_lower = sm$lower, MCMC_upper = sm$upper)
check$MCMC_overlap <- check$MCMC_upper >= check$target_lower & check$MCMC_lower <= check$target_upper
out_csv <- file.path(out_dir, "calibration_interval_overlap.csv")
write.csv(check, out_csv, row.names = FALSE)
message("Wrote ", out_csv, "; MCMC draws used: ",
        sum(as.logical(mcmc$equilibrium_pass)), "; MCMC overlaps: ", sum(check$MCMC_overlap, na.rm = TRUE), "/",
        sum(!is.na(check$MCMC_overlap)), " fitted targets")
