#!/usr/bin/env Rscript
# =============================================================================
# cell_values.R — out-of-sample values per test of F/X screening by year x stratum x age, the cell
# values that the greedy GL(lambda) rules of scenarios_2026.R rank by (--cell-values).
#
# Pulse experiment on a TRAINING set of posterior draws (--training-draws, default 100 per posterior
# file, sampled with --training-seed, default config 1). The rows the evaluation run samples
# (its --sample-seed and --draws-per-seed, read here with the same meaning as in scenarios_2026.R)
# are removed from the pool first, so no evaluation draw trains. The CSV records the variant,
# posterior files and excluded sample; scenarios_2026.R refuses values trained for another run.
# Stated base path, per test capacity K (600-8000): the static F50 rule with spillover, tests spread
# over ages in proportion to the eligible stock, from 2026 to config$cell_values$end_year (2100),
# with the J history and every other setting of the matching scenarios_2026.R run (same flags).
# For each pulse year Y and F/X age cell, +pulse_tests (100) tests are added to the base allocation
# in that cell in year Y only (or, if fewer than 100 eligible people are left untested, the same
# number removed), the base rule then continues from the perturbed state, and the differences in
# liver deaths and new infections (acquisitions, including reinfections) from Y to 2050 and to 2100,
# undiscounted and discounted 3% to 2026, are divided by the test change. Values are posterior
# MEANS over the training draws, linearly interpolated between pulse years (constant after 2050).
#
# Outputs (--out-dir, default output/scenarios_2026): cell_values.csv (one row per capacity x
# year 2026-2050 x stratum x age; *_per_test and *_per_course values) and cell_values_draws.csv
# (per training draw, pulse years only).
# Run: Rscript scripts/cell_values.R --root . --cores 8 [scenarios_2026.R flags, e.g. --j-start-year 2019;
# pass the evaluation run's --sample-seed/--draws-per-seed/--posterior-files if they are not default]
# Runtime: about 13 ms of one core per simulated year, about 10 s per draw x capacity x pulse year
# (100 draws x 5 capacities x 7 pulse years: about 75 min on 8 cores; --capacities and
# --pulse-years shorten it).
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) { i <- match(name, args); if (is.na(i)) default else args[i+1] }
ROOT <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
if (!identical(arg("--budget-mode", "tests"), "tests")) stop("cell values are per test: use --budget-mode tests")
# Library mode: the scenario machinery (fit, posterior, settings and evaluate_draw) with the same flags.
source(file.path(ROOT, "scripts/scenarios_2026.R"))
cv <- config$cell_values
N_TRAIN <- as.integer(arg("--training-draws", cv$training_draws))
TRAIN_SEED <- as.integer(arg("--training-seed", cv$training_seed))
EXCL_SEED <- SAMPLE_SEED; EXCL_N <- DRAWS_PER_SEED  # the evaluation run's sample (scenarios_2026.R flags)
PULSE <- as.numeric(arg("--pulse-tests", cv$pulse_tests))
PULSE_YEARS <- as.integer(strsplit(arg("--pulse-years", paste(cv$pulse_years, collapse = ",")), ",")[[1]])
CAPS <- as.numeric(strsplit(arg("--capacities", paste(config$annual_screening_totals, collapse = ",")), ",")[[1]])
CV_END <- as.integer(cv$end_year)
stopifnot(TRAIN_SEED != EXCL_SEED, PULSE > 0, all(PULSE_YEARS >= Y0 & PULSE_YEARS <= 2050),
          Y0 %in% PULSE_YEARS, CV_END >= 2100, all(CAPS %in% config$annual_screening_totals))

# Training draws: each posterior file minus the rows the evaluation run (same file list) samples.
tr_rows <- training_rows(posterior_all, N_TRAIN, TRAIN_SEED, EXCL_SEED, EXCL_N)
train <- do.call(rbind, lapply(seq_along(posterior_all), function(k)
  data.frame(seed = k, row = tr_rows[[k]], posterior_all[[k]][tr_rows[[k]], theta_cols, drop = FALSE])))

disc <- function(year) (1 + config$discount_rate)^-(year - config$discount_base_year)
pulse_draw <- function(theta) {
  env <- evaluate_draw(theta, setup_only = TRUE)
  if (!is.environment(env)) return(NULL)  # 2015 snapshot not at equilibrium
  years <- Y0:CV_END; out <- list()
  for (k in CAPS) {
    row <- new_rule(sprintf("base_S%d", k), "pulse_base", k, cv$base_f_share, 0, cv$base_f_share,
                    "base", "cell values base path")
    row$cell_mode <- TRUE; row$spillover <- TRUE
    base <- env$run_policy(row, years = years, keep_states = TRUE)
    outcome <- function(run) {  # yearly liver deaths, new infections and F/X courses
      tr <- run$trajectory; pr <- run$process[run$process$stratum %in% c("F", "X"), ]
      data.frame(year = tr$year, ld = tr$mortality, inf = tr$incidence,
                 courses = as.numeric(tapply(pr$treatment_starts, pr$year, sum)[as.character(tr$year)]))
    }
    b <- outcome(base)
    for (Y in PULSE_YEARS) {
      y0 <- base$states[[as.character(Y)]]
      st <- lapply(2:3, cell_stats, y = y0); n <- c(st[[1]]$n, st[[2]]$n)
      bt <- base$cells$tests[base$cells$year == Y]
      for (j in 1:12) {
        delta <- if (n[j] - bt[j] >= PULSE) PULSE else -min(PULSE, bt[j])
        rec <- data.frame(capacity = k, year = Y, stratum = c("F", "X")[(j - 1) %/% 6 + 1],
                          age_group = (j - 1) %% 6 + 1, eligible = n[j], base_tests = bt[j],
                          delta_tests = delta, delta_courses = NA_real_)
        v <- c(deaths_2050 = NA, deaths_2100 = NA, infections_2050 = NA, infections_2100 = NA,
               deaths_2050_discounted = NA, deaths_2100_discounted = NA,
               infections_2050_discounted = NA, infections_2100_discounted = NA)
        if (abs(delta) >= 1e-6) {
          p <- outcome(env$run_policy(row, y = y0, years = Y:CV_END,
                                      tweak = function(year, tests, n) { if (year == Y) tests[j] <- tests[j] + delta; tests }))
          bb <- b[b$year >= Y, ]; stopifnot(identical(bb$year, p$year))
          for (h in c(2050, 2100)) for (d in c(FALSE, TRUE)) {
            w <- (bb$year <= h) * (if (d) disc(bb$year) else 1); sfx <- paste0("_", h, if (d) "_discounted")
            v[paste0("deaths", sfx)] <- sum(w * (bb$ld - p$ld))       # averted by the extra tests
            v[paste0("infections", sfx)] <- sum(w * (bb$inf - p$inf))
          }
          rec$delta_courses <- p$courses[1] - bb$courses[1]
        }
        out[[length(out) + 1]] <- cbind(rec, as.list(v))
      }
    }
  }
  do.call(rbind, out)
}

cat("Cell values:", nrow(train), "training draws x", length(CAPS), "capacities x", length(PULSE_YEARS),
    "pulse years on", N_CORES, "cores\n")
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(train)), function(i)
  tryCatch(pulse_draw(as.numeric(train[i, theta_cols])), error = function(e) e),
  mc.cores = N_CORES, mc.preschedule = FALSE)
err <- vapply(res, function(r) inherits(r, "error"), logical(1))
if (any(err)) stop("Draw failed: ", conditionMessage(res[[which(err)[1]]]))
ok <- !vapply(res, is.null, logical(1))
cat("Valid training draws:", sum(ok), "of", length(ok), "; wall", format(Sys.time() - t0), "\n")
stopifnot(sum(ok) > 0)
draws <- do.call(rbind, lapply(which(ok), function(i) cbind(train_draw = i, seed = train$seed[i],
                                                           posterior_row = train$row[i], res[[i]])))
vcols <- grep("^(deaths|infections)_", names(draws), value = TRUE)
for (v in vcols) {
  draws[[paste0("value_", v, "_per_test")]] <- draws[[v]] / draws$delta_tests
  draws[[paste0("value_", v, "_per_course")]] <-
    ifelse(abs(draws$delta_courses) > 1e-9, draws[[v]] / draws$delta_courses, NA_real_)
}
write.csv(draws, file.path(OUT, "cell_values_draws.csv"), row.names = FALSE)
# Posterior means by capacity x pulse year x cell, then every year 2026-2050 by linear interpolation.
value_cols <- grep("^value_", names(draws), value = TRUE)
m <- aggregate(draws[value_cols], draws[c("capacity", "year", "stratum", "age_group")],
               function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
n_draws <- aggregate(list(n_draws = !is.na(draws$value_deaths_2050_per_test)),
                     draws[c("capacity", "year", "stratum", "age_group")], sum)
m <- merge(m, n_draws)
grid <- expand.grid(age_group = 1:6, stratum = c("F", "X"), year = Y0:2050, capacity = CAPS,
                    stringsAsFactors = FALSE)[, 4:1]
out <- do.call(rbind, lapply(split(grid, list(grid$capacity, grid$stratum, grid$age_group), drop = TRUE), function(g) {
  s <- m[m$capacity == g$capacity[1] & m$stratum == g$stratum[1] & m$age_group == g$age_group[1], ]
  s <- s[order(s$year), ]
  for (v in value_cols) g[[v]] <- if (sum(!is.na(s[[v]])) >= 2)
    approx(s$year, s[[v]], g$year, rule = 2)$y else if (any(!is.na(s[[v]]))) s[[v]][!is.na(s[[v]])][1] else NA_real_
  g$pulsed <- g$year %in% s$year
  g$n_draws <- s$n_draws[match(g$year, s$year)]
  g
}))
out <- out[order(out$capacity, out$year, match(out$stratum, c("F", "X")), out$age_group), ]
out$base_path <- sprintf("static F%d with spillover, tests by eligible stock; J from %d; variant %s",
                         round(100 * cv$base_f_share), J_START, VARIANT)
out$training_draws <- sum(ok); out$training_seed <- TRAIN_SEED; out$pulse_tests <- PULSE
# Provenance checked by scenarios_2026.R (check_cell_values) before a greedy run uses the values.
out$variant <- VARIANT; out$exclude_seed <- EXCL_SEED; out$exclude_draws <- EXCL_N
out$j_start_year <- J_START; out$j_probability <- J_PROB  # values differ by prison history
out$posterior_files <- paste(sub(paste0(ROOT, "/"), "", posterior_files, fixed = TRUE), collapse = ";")
write.csv(out, file.path(OUT, "cell_values.csv"), row.names = FALSE)
cat("Wrote", nrow(out), "cell values to", file.path(OUT, "cell_values.csv"), "\n")
