#!/usr/bin/env Rscript
# =============================================================================
# run_calibration.R — deterministic multi-start Nelder-Mead calibration of the 13
# log-scale parameters (six contact scales, six entry scales, first-arrest multiplier c); the
# best fit is the posterior mode (seroprevalence, first-arrest composition and total, community
# PWID = D + F + X, and in the "burden" variant chronic viraemic; + fixed prior, likelihood.R).
# --variant (default main) picks the calibration variant in data/calibration_targets.json
# (quaye3470, share_cambodia, share_kajang, total_unfitted, burden, relapse032, relapse10); fit.rds
# stores it ($variant, resolved $targets, and $base_params with its relapse_rate and entry) for the
# downstream scripts.
#
# Each objective evaluation runs model years 0–150; the final row is the equilibrium-checked
# 2015 snapshot. Starts: uninformative (theta = 0: contact scales 1, entry = CNB counts, c = 1)
# and perturb_1..n
# (theta = 0 plus Normal noise, SD --sd-perturb). --smr-viraemic and
# --smr-nonviraemic override the PWID mortality ratios for sensitivity fits.
# =============================================================================

# Read arguments from CommandLine
args <- commandArgs(trailingOnly = TRUE)
arg  <- function(name, default = NULL) {
  i <- match(name, args); if (is.na(i)) default else args[i + 1]
}
ROOT       <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
RUN_ID     <- arg("--run-id", format(Sys.time(), "%Y%m%dT%H%M%S"))
OUT_DIR    <- arg("--out-dir", "output/calibration")   # relative to --root unless absolute
OUT        <- file.path(if (grepl("^/", OUT_DIR)) OUT_DIR else file.path(ROOT, OUT_DIR), RUN_ID)
SEED       <- as.integer(arg("--seed", "20260929"))
MAXIT      <- as.integer(arg("--maxit", "1000"))
RESTARTS   <- as.integer(arg("--nm-restarts", "0"))     # Nelder-Mead restarts per start
N_STARTS   <- as.integer(arg("--n-starts", "8"))
PERTURB_SD <- as.numeric(arg("--sd-perturb", "0.9"))   # log-scale SD of perturbed starts (was 0.7)
N_CORES    <- as.integer(arg("--cores", "1"))         # starts run in parallel when > 1
VARIANT    <- arg("--variant", "main")

# Read from repo path
source(file.path(ROOT, "scripts", "calibration", "targets.R"))
targets    <- read_targets(file.path(ROOT, "data", "calibration_targets.json"), VARIANT)
old        <- setwd(file.path(ROOT, "scripts", "model"))
setup_env  <- new.env(parent = globalenv()); sys.source("setup.R", setup_env); setwd(old)

# Read simulation logic from cpp
Rcpp::sourceCpp(file.path(ROOT, "scripts", "model", "sim.cpp"))
base_params  <- variant_params(setup_env$params, targets)  # relapse_rate (X -> F) of the variant
for (nm in c("smr_viraemic", "smr_nonviraemic")) {  # sensitivity only: override setup.R
  v <- arg(paste0("--", gsub("_", "-", nm)))
  if (!is.null(v)) base_params[[nm]] <- as.numeric(v)
}
for (f in c("model_metrics.R", "equilibrium.R", "likelihood.R", "calibrate_nm.R"))
  sys.source(file.path(ROOT, "scripts", "calibration", f), envir = environment())
# --entry-prior-sd: prior sensitivity only (S1 Text); overrides the half-normal SD of theta7-12.
ENTRY_PRIOR_SD <- arg("--entry-prior-sd")
if (!is.null(ENTRY_PRIOR_SD)) PRIOR_SD[IDX_ENTRY] <- as.numeric(ENTRY_PRIOR_SD)
data         <- equilibrium_data(setup_env$data)

# Save calibration results insdie output/
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# The resolved targets of this variant (no variants object), so re-reading it cannot re-apply one.
jsonlite::write_json(targets, file.path(OUT, "targets.json"), pretty = TRUE, auto_unbox = TRUE, digits = NA)

starts <- make_start_set(max(0, N_STARTS - 1), PERTURB_SD, SEED)
objective <- make_objective(base_params, data)

cat("== calibration", RUN_ID, "| variant", VARIANT, "==\n")
cat("snapshot: model year", targets$equilibrium_horizon_years,
    "| maxit:", MAXIT, "| starts:", length(starts), "\n")
# Starts are independent, so they can run in parallel (forked workers; not on Windows).
run_start <- function(st) {
  cat("start", st$id, "\n")
  run_nm_start(st$theta0, objective, st$id, MAXIT, seed = st$seed, restarts = RESTARTS)
}
runs <- if (N_CORES > 1 && .Platform$OS.type != "windows") {
  parallel::mclapply(starts, run_start, mc.cores = min(N_CORES, length(starts)),
                     mc.preschedule = FALSE)
} else lapply(starts, run_start)
failed <- vapply(runs, function(r) inherits(r, "try-error") || is.null(r$objective), logical(1))
if (any(failed)) stop("Nelder-Mead start failed: ", paste(which(failed), collapse = ", "))

# Record the best parammeter set with lowest objective values
best         <- runs[[which.min(vapply(runs, `[[`, numeric(1), "objective"))]]
pm_best      <- build_params(best$theta, base_params)
out_best     <- run_sim(pm_best, data)
summary_best <- J_summary_final(out_best)
cs_best      <- calib_summary(out_best, pm_best)
eq_best      <- check_equilibrium(out_best)

# solutions: Summary of model fitting performance
summarise_run <- function(r) {
  pm <- build_params(r$theta, base_params); out <- run_sim(pm, data)
  cs <- calib_summary(out, pm); eq <- check_equilibrium(out); m <- fit_metrics(cs)
  data.frame(start_id = r$start_id, seed = r$seed, objective = r$objective,
             convergence = r$convergence, fn_evaluations = r$fn_evaluations,
             equilibrium_pass = eq$pass, equilibrium_violation = eq$violation,
             bounds_active = active_bounds(r$theta), m,
             setNames(as.list(r$theta), paste0("theta", 1:N_THETA)),
             setNames(as.list(exp(r$theta[IDX_CONTACT])), paste0("contact_scale", 1:6)),
             setNames(as.list(exp(r$theta[IDX_ENTRY])), paste0("entry_scale", 1:6)),
             c_first = exp(r$theta[IDX_C]))
}
solutions <- do.call(rbind, lapply(runs, summarise_run))
write.csv(solutions, file.path(OUT, "solutions.csv"), row.names = FALSE)

# history: Parameter values in each iteration per start points
history <- do.call(rbind, lapply(runs, function(r) {
  					 if (is.null(r$history)) return(NULL)
  					 cbind(data.frame(start_id = r$start_id), r$history)
}))
write.csv(history, file.path(OUT, "optimization_history.csv"), row.names = FALSE)
write.csv(data.frame(start_id = vapply(starts, `[[`, character(1), "id"),
                     seed = vapply(starts, `[[`, numeric(1), "seed")),
          file.path(OUT, "initial_values.csv"), row.names = FALSE)

# predictions: targets against the best fit (and model viraemic prevalence); the community
# PWID target is one number, repeated on every row.
predictions <- data.frame(
  age_group              = summary_best$age_group,
  seroprevalence_target  = targets$seroprevalence,
  seroprevalence_hat     = summary_best$p_sero,
  viremic_prevalence_hat = summary_best$p_viremic,
  first_arrests_target   = targets$first_arrests,
  first_arrests_hat      = cs_best$first_arrests,
  entry_hat              = pm_best$beta,
  community_pwid_target  = targets$community_pwid,   # against model D + F + X
  community_pwid_hat     = cs_best$community_pwid
)
write.csv(predictions, file.path(OUT, "predictions.csv"), row.names = FALSE)
write.csv(eq_best$by_age, file.path(OUT, "equilibrium.csv"), row.names = FALSE)

# Provenance of the code that ran (round-3 V2-05, round-4 V3-07). A frozen copy (logs/frozen_*) sits inside the
# repository but is not its top level, so git status there would describe the live tree instead.
git_provenance <- function(root) {
  top <- tryCatch(suppressWarnings(system2("git", c("-C", root, "rev-parse", "--show-toplevel"),
                                           stdout = TRUE, stderr = FALSE)), error = function(e) character(0))
  if (length(top) != 1 || !nzchar(top) || !is.null(attr(top, "status")))
    return("git unavailable or not a repository: see code_md5")
  if (!identical(normalizePath(top), normalizePath(root)))
    return("frozen copy, not the repository top level: see code_md5 and the batch MANIFEST.txt")
  tryCatch(system2("git", c("-C", root, "status", "--porcelain", "--", "scripts", "data"), stdout = TRUE),
           error = function(e) NA_character_)
}

# config: Config used in current calibration run 
config <- list(
  run_id = RUN_ID,
  variant = VARIANT,
  first_arrests_mode = targets$first_arrests_mode,
  relapse_rate = base_params$relapse_rate,
  burden_term = targets$burden_term,
  seed = SEED, 
  maxit = MAXIT, 
  nm_restarts = RESTARTS,
  sd_perturb = PERTURB_SD,
  convergence = vapply(runs, `[[`, numeric(1), "convergence"),
  n_starts = length(starts),
  horizon = targets$equilibrium_horizon_years, 
  target_year = targets$target_year,
  fitted_parameters = N_THETA, 
  optimizer = "Nelder-Mead",
  target_source = "data/calibration_targets.json",
  inflow_rule = "entry scale (theta7-12) x setup.R beta (CNB 2015 age-specific counts x age-specific share injecting), held constant in every year",
  prior_sd = PRIOR_SD,
  best_objective = best$objective, 
  equilibrium_pass = eq_best$pass,
  viraemic_share_2015 = viraemic_share(out_best),  # reported only; it varies over time
  smr_viraemic = base_params$smr_viraemic,
  smr_nonviraemic = base_params$smr_nonviraemic,
  c_first = exp(best$theta[IDX_C]),
  entry_scales = exp(best$theta[IDX_ENTRY]),
  community_pwid = cs_best$community_pwid,  # D + F + X
  first_arrests_total = sum(cs_best$first_arrests),
  chronic_viraemic_2015 = cs_best$chronic_viraemic,  # vs 3,855 (unverified; likelihood only in "burden")
  hcc_deaths_2015 = cs_best$hcc_deaths,               # vs 35-60/yr (unverified; check only)
  liver_deaths_2015 = cs_best$liver_deaths,
  objective_components = as.list(fit_metrics(cs_best)[grep("^nll_", names(fit_metrics(cs_best)))]),
  bounds_active = active_bounds(best$theta),  # e.g. entry6_lo: an entry scale at s_i = 1
  # NA when git is missing or ROOT is not a repository, so the run is not stopped (round-5 V4-04).
  git_sha = local({
    x <- tryCatch(suppressWarnings(system2("git", c("-C", ROOT, "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)),
                  error = function(e) NA_character_)
    if (length(x) == 1 && is.null(attr(x, "status"))) x else NA_character_
  }),
  # Uncommitted changes under scripts/ and data/ at launch: a non-empty list means git_sha alone
  # does not identify the code that ran (adversarial review P1-6; see also the md5 fields).
  git_dirty_files = I(git_provenance(ROOT)),
  setup_md5 = unname(tools::md5sum(file.path(ROOT, "scripts/model/setup.R"))),
  sim_cpp_md5 = unname(tools::md5sum(file.path(ROOT, "scripts/model/sim.cpp"))),
  # Every sourced model/calibration file and the targets, and the exact command (technical audit
  # REP-04/XA-07): identifies the code that ran even from a frozen copy or an uncommitted tree.
  code_md5 = as.list(tools::md5sum(c(list.files(file.path(ROOT, c("scripts/model", "scripts/calibration")),
    pattern = "[.](R|cpp|stan)$", full.names = TRUE), file.path(ROOT, "data/calibration_targets.json")))),
  command_args = I(commandArgs(trailingOnly = FALSE))
)
jsonlite::write_json(config, file.path(OUT, "run_config.json"), pretty = TRUE,
                     auto_unbox = TRUE)

# fit: Overall summary of solutions, predictions and etc in fit.rds
fit <- list(run_id = RUN_ID,
            variant = VARIANT,
	    best = within(best, rm(history)), 
	    runs = lapply(runs, function(r) { r$history <- NULL; r }),  # history: optimization_history.csv
	    solutions = solutions,
            predictions = predictions, 
            equilibrium = eq_best, 
            targets = targets,
            base_params = base_params, 
            data = data)
saveRDS(fit, file.path(OUT, "fit.rds"))
cat("best objective:", best$objective, "| equilibrium:", eq_best$pass,
    "| c:", round(exp(best$theta[IDX_C]), 4), "| D+F+X:", round(cs_best$community_pwid),
    "| first arrests:", round(sum(cs_best$first_arrests)), "| bounds:", active_bounds(best$theta), "| viraemic share 2015:", round(viraemic_share(out_best), 4), "\n")
