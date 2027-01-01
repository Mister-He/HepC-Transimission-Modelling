#!/usr/bin/env Rscript
# =============================================================================
# predict_2015_posterior.R — posterior predictions of 2015 population and active HCV by
# stratum (D, J, F, X), from the reference MCMC draws unless --posterior-files is given, and the
# posterior predictive checks of spec item 5 (22 Dec 2026): community PWID D + F + X, first-arrest
# total vs 105, chronic viraemic (c + t, D + J + F + X) vs Chaillon 2021 3,855 and HCC deaths/yr
# among PWID vs 35-60/yr. antibody_positive_J (a+c+t+r in J) is compared with the 1,156-1,165
# antibody positives recorded among the 3,367 screened detainees (critical review M2). Both burden numbers are UNVERIFIED (3,855 is a 2019 model-derived
# estimate for all ever-PWID; 35-60 is a derived national HCV-attributable range), so they are
# checks only, except that the "burden" variant also fits the 3,855 (likelihood.R).
# --variant (default: the --fit's variant) selects the targets and relapse_rate. Default --out-dir:
# mcmc_reference, or mcmc_reference_<variant> outside main (where run_mcmc_reference.R writes it).
# =============================================================================
# Active HCV cases are a+c+t (viremic states); recovered r is not active.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  i <- match(name, args); if (is.na(i)) default else args[i + 1]
}
ROOT <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
FIT <- normalizePath(arg("--fit", file.path(ROOT,
  "output/calibration/r_20261223_dfx11000/fit.rds")), mustWork = TRUE)
CORES <- as.integer(arg("--cores", "4"))
MAX_DRAWS <- as.integer(arg("--max-draws", "4000"))   # 0 = use all draws
TARGET_YEAR <- as.integer(arg("--year", "2015"))
if (!TARGET_YEAR %in% c(2015L, 2016L, 2017L))
  stop("--year must be 2015, 2016, or 2017")
FILE_TAG <- as.character(TARGET_YEAR)

source(file.path(ROOT, "scripts/calibration/targets.R"))
fit <- readRDS(FIT)
VARIANT <- arg("--variant", fit_variant(fit))
targets <- read_targets(file.path(ROOT, "data/calibration_targets.json"), VARIANT)
# Default folder is the variant's MCMC folder (mcmc_reference_<variant> outside main).
OUT <- arg("--out-dir", variant_dir("output/calibration/mcmc_reference", VARIANT))
if (!grepl("^/", OUT)) OUT <- file.path(ROOT, OUT)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
MODEL_YEAR <- targets$equilibrium_horizon_years + TARGET_YEAR - 2015L  # model year of the 2015 snapshot = horizon
old <- setwd(file.path(ROOT, "scripts/model")); setup_env <- new.env(parent = globalenv())
sys.source("setup.R", setup_env); setwd(old)
Rcpp::sourceCpp(file.path(ROOT, "scripts/model/sim.cpp"))
for (f in c("model_metrics.R", "equilibrium.R", "likelihood.R"))
  sys.source(file.path(ROOT, "scripts/calibration", f), envir = environment())
check_fit_current(fit, setup_env$params, setup_env$data)
base_params <- variant_params(setup_env$params, targets)

sample_files <- strsplit(arg("--posterior-files", file.path(variant_dir("output/calibration/mcmc_reference", VARIANT),
  "mcmc_draws.csv")), ",")[[1]]
sample_files <- ifelse(grepl("^/", sample_files), sample_files, file.path(ROOT, sample_files))
if (length(sample_files) == 0) stop("No posterior samples found")
# One file at a time: two files in the same folder must not collapse into one name.
draws <- do.call(rbind, lapply(sample_files, function(f) {
  x <- read.csv(f); x$posterior_source <- basename(dirname(f)); x
}))
theta_names <- paste0("theta", 1:N_THETA)
if (MAX_DRAWS > 0 && nrow(draws) > MAX_DRAWS) {
  set.seed(20261011); draws <- draws[sample.int(nrow(draws), MAX_DRAWS), , drop = FALSE]
}

PPC_NAMES <- c("community_pwid_DFX", "first_arrests_total", "chronic_viraemic_ever_PWID",
               "hcc_deaths_per_year", "liver_deaths_per_year", "antibody_positive_J")
N_VALUES <- 12L + length(PPC_NAMES)
population_idx <- lapply(0:3, function(s) state_cols(s) - 1L)  # state = output row without time
active_idx <- lapply(0:3, function(s) state_cols(s, 1:3) - 1L)
antibody_J_idx <- state_cols(1, 1:4) - 1L  # J: a, c, t, r

one_prediction <- function(theta) {
  tryCatch({
    pm <- build_params(theta, base_params)
    data <- equilibrium_data(setup_env$data, MODEL_YEAR)
    out <- run_sim(pm, data)
    eq_out <- out[out[, 1] <= targets$equilibrium_horizon_years + 1e-8, , drop = FALSE]
    eq <- check_equilibrium(eq_out)
    row <- which.min(abs(out[, 1] - MODEL_YEAR)); state <- out[row, -1]
    cs <- calib_summary(out, pm, row)
    total <- vapply(population_idx, function(ii) sum(state[ii]), numeric(1))
    active <- vapply(active_idx, function(ii) sum(state[ii]), numeric(1))
    values <- c(total[1:4], total[1] + total[3], sum(total),
                active[1:4], active[1] + active[3], sum(active),
                cs$community_pwid, sum(cs$first_arrests), cs$chronic_viraemic, cs$hcc_deaths, cs$liver_deaths,
                sum(state[antibody_J_idx]))
    if (any(!is.finite(values))) return(NULL)
    names(values) <- c(paste0("population_", c("D", "J", "F", "X", "current_PWID", "ever_PWID")),
                       paste0("active_hcv_", c("D", "J", "F", "X", "current_PWID", "ever_PWID")),
                       PPC_NAMES)
    list(values = values, equilibrium_pass = isTRUE(eq$pass))
  }, error = function(e) NULL)
}

theta <- as.matrix(draws[, theta_names, drop = FALSE])
cat("Evaluating", nrow(theta), "posterior draws with", CORES, "cores...\n")
if (CORES > 1 && .Platform$OS.type != "windows") {
  res <- parallel::mclapply(seq_len(nrow(theta)), function(i) one_prediction(theta[i, ]),
    mc.cores = CORES)
} else {
  res <- lapply(seq_len(nrow(theta)), function(i) one_prediction(theta[i, ]))
}
keep <- vapply(res, function(x) is.list(x) && is.numeric(x$values) &&
  length(x$values) == N_VALUES, logical(1))
if (!any(keep)) stop("No finite posterior draws available")
valid_res <- res[keep]
all_mat <- do.call(rbind, lapply(valid_res, `[[`, "values"))
equilibrium_flag <- vapply(valid_res, `[[`, logical(1), "equilibrium_pass")
n_equilibrium <- sum(equilibrium_flag)
if (n_equilibrium == 0) stop("No finite posterior draws passed the equilibrium gate")
mat <- all_mat[equilibrium_flag, , drop = FALSE]
write.csv(as.data.frame(mat), file.path(OUT, paste0("model_prediction_", FILE_TAG, "_draws.csv")), row.names = FALSE)

summary_one <- function(x) c(median = median(x), lower_95 = unname(quantile(x, .025)),
                              upper_95 = unname(quantile(x, .975)))
summary <- do.call(rbind, lapply(seq_len(ncol(mat)), function(j) summary_one(mat[, j])))
summary <- data.frame(measure = colnames(mat), summary, row.names = NULL, check.names = FALSE)
summary$n_draws_used <- nrow(mat)
summary$n_finite_draws <- nrow(all_mat)
summary$n_equilibrium_pass <- n_equilibrium
summary$posterior_sources <- paste(basename(dirname(sample_files)), collapse = "+")

point <- one_prediction(fit$best$theta)$values
summary$point_estimate <- unname(point[match(summary$measure, names(point))])
summary$definition <- ifelse(grepl("active_hcv", summary$measure),
  "a+c+t; viremic/active HCV states", "u+a+c+t+r; all model states")
summary$definition[match(PPC_NAMES, summary$measure)] <- c("D+F+X, all states", "c * lambda3 * D per year",
  "c+t in D+J+F+X", "HCC deaths per year, D+J+F+X", "DC + HCC deaths per year, D+J+F+X",
  "a+c+t+r in J")
write.csv(summary, file.path(OUT, paste0("model_prediction_", FILE_TAG, "_strata.csv")), row.names = FALSE)

# Posterior predictive checks (model values, no observation noise) against the external numbers.
# share_in_range = posterior probability that the model value lies in the target's 95% range.
ppc_row <- function(measure, target, lo, hi, note) {
  x <- mat[, measure]
  data.frame(measure = measure, target = target, target_lower = lo, target_upper = hi,
             model_median = median(x), model_lower_95 = unname(quantile(x, .025)),
             model_upper_95 = unname(quantile(x, .975)), share_in_range = mean(x >= lo & x <= hi),
             note = note)
}
fa_n <- sum(targets$first_arrests); fa_k <- targets$first_arrests_nb_size %||% NA
cw <- targets$community_pwid; cw_sd <- targets$community_pwid_log_sd
bv <- targets$burden_chronic_viraemic %||% 3855; bv_sd <- targets$burden_chronic_viraemic_log_sd %||% 0.5
hcc_r <- targets$burden_hcc_deaths_range %||% c(35, 60)
ppc <- rbind(
  ppc_row("community_pwid_DFX", cw, cw * exp(-1.959964 * cw_sd), cw * exp(1.959964 * cw_sd),
          paste("fitted; variant", VARIANT)),
  # NB range around 105 with the model mean set to 105: the spread the likelihood allows.
  ppc_row("first_arrests_total", fa_n, qnbinom(.025, fa_k, mu = fa_n), qnbinom(.975, fa_k, mu = fa_n),
          if (targets$first_arrests_mode == "composition_and_total") "fitted (negative binomial, size 5)" else "not fitted"),
  ppc_row("chronic_viraemic_ever_PWID", bv, bv * exp(-1.959964 * bv_sd), bv * exp(1.959964 * bv_sd),
          paste("UNVERIFIED Chaillon 2021 (2019, model-derived, all ever-PWID);",
                if (targets$burden_term) "fitted (burden variant)" else "check only")),
  ppc_row("hcc_deaths_per_year", mean(hcc_r), hcc_r[1], hcc_r[2],
          "UNVERIFIED derived national HCV-attributable HCC deaths/yr; check only"))
write.csv(ppc, file.path(OUT, paste0("model_prediction_", FILE_TAG, "_ppc.csv")), row.names = FALSE)

pretty <- data.frame(
  group = c("D", "J", "F", "X", "Current PWID (D+F)", "Ever-PWID (D+J+F+X)"),
  total_population = sprintf("%.0f (%.0f–%.0f)", summary$median[1:6],
    summary$lower_95[1:6], summary$upper_95[1:6]),
  active_hcv_cases = sprintf("%.0f (%.0f–%.0f)", summary$median[7:12],
    summary$lower_95[7:12], summary$upper_95[7:12]), stringsAsFactors = FALSE)
write.csv(pretty, file.path(OUT, paste0("model_prediction_", FILE_TAG, "_strata_pretty.csv")), row.names = FALSE)
writeLines(c(
  paste0("# Model prediction at ", TARGET_YEAR), "",
  paste0("Posterior medians and equal-tailed 95% Bayesian credible intervals from ", nrow(draws), " posterior draws (", paste(sample_files, collapse = "; "), ")."),
  "Active HCV cases are a+c+t (viremic states); recovered r is antibody-reactive but not active.", "",
  "| Group | Total population | Active HCV cases |", "|---|---:|---:|",
  apply(pretty, 1, function(z) paste0("| ", z[1], " | ", z[2], " | ", z[3], " |")), "",
  paste0("Finite posterior draws: ", nrow(all_mat), " / ", nrow(draws), "; equilibrium-pass draws used: ", n_equilibrium, "."),
  paste0("Posterior sources: ", paste(basename(dirname(sample_files)), collapse = "+"), ".")
), file.path(OUT, paste0("model_prediction_", FILE_TAG, "_strata.md")))

png(file.path(OUT, paste0("model_prediction_", FILE_TAG, "_strata.png")), width = 2000, height = 1300, res = 180)
par(mar = c(13, 5, 3, 1), las = 2)
groups <- pretty$group; xpos <- seq_along(groups)
pop <- summary[1:6, ]; active <- summary[7:12, ]
ylim <- range(c(pop$lower_95, pop$upper_95, active$lower_95, active$upper_95))
plot(xpos, pop$median, pch = 19, col = "#0072B2", ylim = ylim, xaxt = "n",
  xlab = "", ylab = "People", main = paste0(TARGET_YEAR, " posterior prediction by stratum"))
segments(xpos - .12, pop$lower_95, xpos - .12, pop$upper_95, col = "#0072B2", lwd = 2)
points(xpos - .12, pop$median, pch = 19, col = "#0072B2")
segments(xpos + .12, active$lower_95, xpos + .12, active$upper_95, col = "#D55E00", lwd = 2)
points(xpos + .12, active$median, pch = 17, col = "#D55E00")
axis(1, at = xpos, labels = groups)
legend("topright", c("Total population", "Active HCV cases (a+c+t)"),
  col = c("#0072B2", "#D55E00"), pch = c(19, 17), bty = "n")
dev.off()
cat("Wrote", TARGET_YEAR, "posterior predictions using", nrow(mat), "draws to", OUT, "\n")
