#!/usr/bin/env Rscript
# =============================================================================
# check_calibration.R — compares the calibration target intervals (seroprevalence and first
# arrests by age, first-arrest total, community PWID = D + F + X) and the external burden checks
# (chronic viraemic vs 3,855, HCC deaths/yr vs 35-60; both UNVERIFIED) with posterior predictive
# intervals from the reference MCMC posterior. --variant (default: the --fit's variant) selects
# the targets and relapse_rate. Writes calibration_interval_overlap.csv (figures/ in main, the
# variant's mcmc_reference_<variant>/ otherwise) and the prediction cache
# model_prediction_2015_age_draws.csv; scripts/figures.py draws the calibration figure.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i)) default else args[i + 1]
}
root <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
fit_path <- normalizePath(arg("--fit", file.path(root,
  "output/calibration/r_20261223_dfx11000/fit.rds")), mustWork = TRUE)
cores <- as.integer(arg("--cores", "4"))
max_draws <- as.integer(arg("--max-draws", "2000"))

source(file.path(root, "scripts/calibration/targets.R"))
fit <- readRDS(fit_path)
variant <- arg("--variant", fit_variant(fit))
targets <- read_targets(file.path(root, "data/calibration_targets.json"), variant)
# Defaults follow the variant: draws from mcmc_reference(_<variant>); the overlap CSV goes to
# figures/ in main and next to the variant's draws otherwise, so main outputs are never overwritten.
mcmc_dir <- variant_dir("output/calibration/mcmc_reference", variant)
mcmc_file <- normalizePath(arg("--mcmc-file", file.path(root, mcmc_dir, "mcmc_draws.csv")), mustWork = TRUE)
out_dir <- arg("--out-dir", if (identical(variant, "main")) "figures" else mcmc_dir)  # relative to --root unless absolute
if (!grepl("^/", out_dir)) out_dir <- file.path(root, out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
old <- setwd(file.path(root, "scripts/model"))
setup_env <- new.env(parent = globalenv())
sys.source("setup.R", setup_env)
setwd(old)
Rcpp::sourceCpp(file.path(root, "scripts/model/sim.cpp"))
for (f in c("model_metrics.R", "equilibrium.R", "likelihood.R"))
  sys.source(file.path(root, "scripts/calibration", f), envir = environment())
check_fit_current(fit, setup_env$params, setup_env$data)
base_params <- variant_params(setup_env$params, targets)

age_names <- targets$age_groups
theta_names <- paste0("theta", 1:N_THETA)

evaluate_draw <- function(theta) {
  tryCatch({
    pm <- build_params(theta, base_params)
    data <- setup_env$data
    data <- equilibrium_data(data)
    out <- run_sim(pm, data)
    eq <- check_equilibrium(out)
    cs <- calib_summary(out, pm)
    v <- c(setNames(cs$p_sero, paste0("p", seq_along(age_names))),
           setNames(cs$first_arrests, paste0("fa", seq_along(age_names))),
           community = cs$community_pwid, chronic_viraemic = cs$chronic_viraemic,
           hcc_deaths = cs$hcc_deaths)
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
    if (identical(cached$n_requested[1], nrow(theta)) && identical(cached$variant[1], variant) &&
        isTRUE(all.equal(cached$relapse_rate[1], base_params$relapse_rate)) &&
        all(c("chronic_viraemic", "hcc_deaths") %in% names(cached)))
      return(cached)
  }
  message("Evaluating ", nrow(theta), " ", label, " draws with ", cores, " cores...")
  if (cores > 1 && .Platform$OS.type != "windows") {
    result <- parallel::mclapply(seq_len(nrow(theta)),
      function(i) evaluate_draw(theta[i, ]), mc.cores = cores)
  } else {
    result <- lapply(seq_len(nrow(theta)), function(i) evaluate_draw(theta[i, ]))
  }
  keep <- vapply(result, function(x) is.numeric(x) && length(x) == 2L * length(age_names) + 4L, logical(1))
  if (!any(keep)) stop("No finite ", label, " predictive draws available")
  out <- as.data.frame(do.call(rbind, result[keep])); out$n_requested <- nrow(theta)
  out$variant <- variant; out$relapse_rate <- base_params$relapse_rate
  write.csv(out, cache_file, row.names = FALSE)
  out
}

# The cache is fresh only if newer than the draws and every model input (targets JSON included) and
# made from the same number of draws, variant and relapse_rate (n_requested, variant, relapse_rate
# columns), so a different --max-draws or --variant on the same draws never reuses it.
model_inputs <- c(file.path(root, c("scripts/model/setup.R", "scripts/model/sim.cpp",
  "data/calibration_targets.json", "scripts/calibration/likelihood.R",
  "scripts/calibration/model_metrics.R", "scripts/calibration/equilibrium.R")), fit_path)
cache_for <- function(f) file.path(dirname(f), "model_prediction_2015_age_draws.csv")
mcmc <- simulate_or_load(load_draws(mcmc_file), cache_for(mcmc_file), "MCMC posterior", c(mcmc_file, model_inputs))
# First arrests: fs1-6 are the model's age shares of the D -> J flow (multinomial composition);
# fa_total is the absolute flow, fitted (negative binomial) in mode composition_and_total.
fa_cols <- paste0("fa", seq_along(age_names))
mcmc$fa_total <- rowSums(mcmc[fa_cols])
for (i in seq_along(age_names)) mcmc[[paste0("fs", i)]] <- mcmc[[fa_cols[i]]] / mcmc$fa_total

# One row per target: measure, label, column of the predictive draws, and the target interval.
# Target intervals are the 95% range of each likelihood around the observation: Beta for
# seroprevalence, the binomial margin of the multinomial for each first-arrest age share,
# log-normal for community PWID, negative binomial (mean 105, size 5) for the first-arrest total
# (no interval when the total is not fitted). The burden rows are posterior predictive checks
# against UNVERIFIED external numbers: chronic viraemic, log-normal range (SD 0.5) around 3,855
# (fitted only in the "burden" variant); HCC deaths/yr, the 35-60 range itself.
target_table <- function() {
  y <- targets$seroprevalence; phi <- targets$beta_precision
  fa <- targets$first_arrests; n <- sum(fa); fs <- fa / n
  m <- targets$community_pwid; sdl <- targets$community_pwid_log_sd
  tot <- targets$first_arrests_mode == "composition_and_total"
  bv <- targets$burden_chronic_viraemic; bsd <- targets$burden_chronic_viraemic_log_sd
  hr <- targets$burden_hcc_deaths_range
  data.frame(
    measure = c(rep("seroprevalence", 6), rep("first_arrest_share", 6), "community_pwid", "first_arrests_total",
                "chronic_viraemic", "hcc_deaths"),
    group = c(age_names, age_names, "All ages (D + F + X)",
              if (tot) "All ages (fitted, NB size 5)" else "All ages (not fitted)",
              if (targets$burden_term) "D + J + F + X, c + t (fitted; unverified)" else "D + J + F + X, c + t (check; unverified)",
              "D + J + F + X, per year (check; unverified)"),
    column = c(paste0("p", 1:6), paste0("fs", 1:6), "community", "fa_total", "chronic_viraemic", "hcc_deaths"),
    target = c(y, fs, m, n, bv, mean(hr)),
    target_lower = c(qbeta(0.025, y * phi, (1 - y) * phi), qbinom(0.025, n, fs) / n,
                     m * exp(-1.959964 * sdl),
                     if (tot) qnbinom(0.025, targets$first_arrests_nb_size, mu = n) else NA,
                     bv * exp(-1.959964 * bsd), hr[1]),
    target_upper = c(qbeta(0.975, y * phi, (1 - y) * phi), qbinom(0.975, n, fs) / n,
                     m * exp(1.959964 * sdl),
                     if (tot) qnbinom(0.975, targets$first_arrests_nb_size, mu = n) else NA,
                     bv * exp(1.959964 * bsd), hr[2]),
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
check$MCMC_median <- sm$estimate; check$variant <- variant
out_csv <- file.path(out_dir, "calibration_interval_overlap.csv")
write.csv(check, out_csv, row.names = FALSE)
message("Wrote ", out_csv, "; MCMC draws used: ",
        sum(as.logical(mcmc$equilibrium_pass)), "; MCMC overlaps: ", sum(check$MCMC_overlap, na.rm = TRUE), "/",
        sum(!is.na(check$MCMC_overlap)), " targets and checks")
