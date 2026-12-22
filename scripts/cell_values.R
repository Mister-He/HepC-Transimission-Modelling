#!/usr/bin/env Rscript
# =============================================================================
# cell_values.R — out-of-sample inputs of the greedy GL(lambda) rules of scenarios_2026.R
# (--cell-values): a value per treatment course and the rule's own expected yield (courses per test)
# by year x F/X stratum x age cell. The greedy ranks cells by value per course x yield.
#
# Everything is computed on a TRAINING set of posterior draws (--training-draws, default 100 per
# posterior file, sampled with --training-seed, default config 1). The rows the evaluation run samples
# (its --sample-seed and --draws-per-seed, read here with the same meaning as in scenarios_2026.R)
# are removed from the pool first, so no evaluation draw trains. The CSV records the variant,
# posterior files, excluded sample and J history; scenarios_2026.R refuses values trained for another run.
#
# 1. Value per course (capacity-free). On the J-only path (no F/X screening; J history and every
#    other setting of the matching scenarios_2026.R run), +pulse_tests (100; fewer if the cell is
#    smaller) tests in one cell in one pulse year Y. Liver deaths and acquisitions (new infections,
#    including reinfections) from Y to 2050 and to 2100, undiscounted and discounted 3% to 2026,
#    pulse minus base within each draw, divided by the extra courses started in Y. No later screening
#    can find the same case on this path, so a course is credited with the whole benefit of treating
#    it (a screened base path credits only the years it brings treatment forward). Posterior MEANS,
#    linearly interpolated between pulse years; after 2050 the 2050 pulse's 2100-horizon values.
# 2. Yield on the rule's own path. Per test capacity K, lambda and greedy horizon (2050, 2100), the
#    greedy rule is run on ALL training draws in lockstep from 2026 to config$cell_values$end_year:
#    each year the posterior-mean courses per test of every cell (treatable chronic / eligible x
#    linkage, year-start stock), the ranking by value per course x that mean yield, the same
#    allocation rule as scenarios_2026.R in every training draw, one simulated year. The mean yields
#    are what the evaluation run ranks by: they follow the depletion and refilling of the cells
#    the rule itself tests, and use no evaluation-draw state.
#
# Outputs (--out-dir, default output/scenarios_2026): cell_values.csv (one row per capacity x year
# 2026-2100 x stratum x age: *_per_course values and yield_<horizon>_L<lambda>) and
# cell_values_draws.csv (per training draw, pulse years only).
# Run: Rscript scripts/cell_values.R --root . --cores 8 [scenarios_2026.R flags, e.g. --j-start-year 2019;
# pass the evaluation run's --sample-seed/--draws-per-seed/--posterior-files if they are not default]
# Runtime: about 70 s of one core per training draw for the values and about 15 s per training draw
# for the 50 lockstep paths (30 draws on 2 busy cores: 20 + 4 min; 100 draws: about 20 min on 8 cores).
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) { i <- match(name, args); if (is.na(i)) default else args[i+1] }
ROOT <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
if (!identical(arg("--budget-mode", "tests"), "tests")) stop("cell values are per test: use --budget-mode tests")
# Library mode: the scenario machinery (fit, posterior, settings, allocate and evaluate_draw) with the same flags.
source(file.path(ROOT, "scripts/scenarios_2026.R"))
cv <- config$cell_values
N_TRAIN <- as.integer(arg("--training-draws", cv$training_draws))
TRAIN_SEED <- as.integer(arg("--training-seed", cv$training_seed))
EXCL_SEED <- SAMPLE_SEED; EXCL_N <- DRAWS_PER_SEED  # the evaluation run's sample (scenarios_2026.R flags)
PULSE <- as.numeric(arg("--pulse-tests", cv$pulse_tests))
PULSE_YEARS <- as.integer(strsplit(arg("--pulse-years", paste(cv$pulse_years, collapse = ",")), ",")[[1]])
CAPS <- as.numeric(strsplit(arg("--capacities", paste(config$annual_screening_totals, collapse = ",")), ",")[[1]])
LAMBDAS <- as.numeric(pf$greedy$lambda); HORIZONS_G <- c(2050L, 2100L)
CV_END <- as.integer(cv$end_year)
stopifnot(TRAIN_SEED != EXCL_SEED, PULSE > 0, all(PULSE_YEARS >= Y0 & PULSE_YEARS <= 2050),
          Y0 %in% PULSE_YEARS, 2050 %in% PULSE_YEARS, CV_END >= 2100, all(CAPS %in% config$annual_screening_totals))

# Training draws: each posterior file minus the rows the evaluation run (same file list) samples.
tr_rows <- training_rows(posterior_all, N_TRAIN, TRAIN_SEED, EXCL_SEED, EXCL_N)
train <- do.call(rbind, lapply(seq_along(posterior_all), function(k)
  data.frame(seed = k, row = tr_rows[[k]], posterior_all[[k]][tr_rows[[k]], theta_cols, drop = FALSE])))

disc <- function(year) (1 + config$discount_rate)^-(year - config$discount_base_year)
fx_courses <- function(run) { pr <- run$process[run$process$stratum %in% c("F", "X"), ]
  as.numeric(tapply(pr$treatment_starts, pr$year, sum)[as.character(run$trajectory$year)]) }
# A cell rule with no tests of its own: the J-only path, on which tweak() adds the pulse.
jonly_row <- new_rule("pulse_base", "pulse_base", 0, 0.5, 0, 0.5, "base", "J-only base path")
jonly_row$cell_mode <- TRUE

# ---- 1. value per course: pulse experiment on the J-only path ----
pulse_draw <- function(theta) {
  env <- evaluate_draw(theta, setup_only = TRUE)
  if (!is.environment(env)) return(NULL)  # 2015 snapshot not at equilibrium
  base <- env$run_policy(jonly_row, years = Y0:CV_END, keep_states = TRUE)
  b <- data.frame(year = base$trajectory$year, ld = base$trajectory$mortality, inf = base$trajectory$incidence,
                  courses = fx_courses(base))
  out <- list()
  for (Y in PULSE_YEARS) {
    y0 <- base$states[[as.character(Y)]]
    st <- lapply(2:3, cell_stats, y = y0); n <- c(st[[1]]$n, st[[2]]$n)
    for (j in 1:12) {
      delta <- min(PULSE, n[j])
      rec <- data.frame(year = Y, stratum = c("F", "X")[(j - 1) %/% 6 + 1], age_group = (j - 1) %% 6 + 1,
                        eligible = n[j], delta_tests = delta, delta_courses = NA_real_)
      v <- c(deaths_2050 = NA, deaths_2100 = NA, infections_2050 = NA, infections_2100 = NA,
             deaths_2050_discounted = NA, deaths_2100_discounted = NA,
             infections_2050_discounted = NA, infections_2100_discounted = NA)
      if (delta >= 1e-6) {
        p <- env$run_policy(jonly_row, y = y0, years = Y:CV_END,
                            tweak = function(year, tests, n) { if (year == Y) tests[j] <- tests[j] + delta; tests })
        bb <- b[b$year >= Y, ]; stopifnot(identical(bb$year, p$trajectory$year))
        for (h in c(2050, 2100)) for (d in c(FALSE, TRUE)) {
          w <- (bb$year <= h) * (if (d) disc(bb$year) else 1); sfx <- paste0("_", h, if (d) "_discounted")
          v[paste0("deaths", sfx)] <- sum(w * (bb$ld - p$trajectory$mortality))       # averted by the pulse
          v[paste0("infections", sfx)] <- sum(w * (bb$inf - p$trajectory$incidence))
        }
        rec$delta_courses <- fx_courses(p)[1] - bb$courses[1]
      }
      out[[length(out) + 1]] <- cbind(rec, as.list(v))
    }
  }
  do.call(rbind, out)
}

cat("Cell values:", nrow(train), "training draws x", length(PULSE_YEARS), "pulse years; lockstep paths for",
    length(CAPS), "capacities x", length(LAMBDAS), "lambdas x", length(HORIZONS_G), "horizons on", N_CORES, "cores\n")
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(train)), function(i)
  tryCatch(pulse_draw(as.numeric(train[i, theta_cols])), error = function(e) e),
  mc.cores = N_CORES, mc.preschedule = FALSE)
err <- vapply(res, function(r) inherits(r, "error"), logical(1))
if (any(err)) stop("Draw failed: ", conditionMessage(res[[which(err)[1]]]))
ok <- !vapply(res, is.null, logical(1))
cat("Valid training draws:", sum(ok), "of", length(ok), "; values wall", format(Sys.time() - t0), "\n")
stopifnot(sum(ok) > 0)
draws <- do.call(rbind, lapply(which(ok), function(i) cbind(train_draw = i, seed = train$seed[i],
                                                           posterior_row = train$row[i], res[[i]])))
vcols <- grep("^(deaths|infections)_", names(draws), value = TRUE)
for (v in vcols) draws[[paste0("value_", v, "_per_course")]] <-
  ifelse(abs(draws$delta_courses) > 1e-9, draws[[v]] / draws$delta_courses, NA_real_)
write.csv(draws, file.path(OUT, "cell_values_draws.csv"), row.names = FALSE)
# Posterior means by pulse year x cell, then every year 2026-2050 by linear interpolation; after 2050
# the 2050 pulse's values (scenarios_2026.R reads its 2100-horizon values there).
value_cols <- grep("^value_", names(draws), value = TRUE)
m <- aggregate(draws[value_cols], draws[c("year", "stratum", "age_group")],
               function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
n_draws <- aggregate(list(n_draws = !is.na(draws$value_deaths_2050_per_course)), draws[c("year", "stratum", "age_group")], sum)
m <- merge(m, n_draws)
years <- Y0:CV_END
val <- do.call(rbind, lapply(split(m, list(m$stratum, m$age_group), drop = TRUE), function(s) {
  s <- s[order(s$year), ]
  g <- data.frame(year = years, stratum = s$stratum[1], age_group = s$age_group[1])
  for (v in value_cols) g[[v]] <- if (sum(!is.na(s[[v]])) >= 2)
    approx(s$year, s[[v]], pmin(years, 2050), rule = 2)$y else if (any(!is.na(s[[v]]))) s[[v]][!is.na(s[[v]])][1] else NA_real_
  g$pulsed <- g$year %in% s$year; g$n_draws <- s$n_draws[match(g$year, s$year)]
  g
}))
val <- val[order(val$year, match(val$stratum, c("F", "X")), val$age_group), ]

# ---- 2. own-path yield: the greedy rule on all training draws in lockstep ----
envs <- parallel::mclapply(seq_len(nrow(train))[ok], function(i) evaluate_draw(as.numeric(train[i, theta_cols]), setup_only = TRUE),
                           mc.cores = N_CORES)
stopifnot(all(vapply(envs, is.environment, logical(1))))
cell_yield <- function(y) {  # expected courses per test of the 12 cells from the year-start stock
  st <- lapply(2:3, cell_stats, y = y); n <- c(st[[1]]$n, st[[2]]$n)
  ifelse(n > 0, c(st[[1]]$t, st[[2]]$t) / n, 0) * LINKAGE
}
sfx <- if (GREEDY_DISC) "_discounted" else ""
pcv <- function(what, h) matrix(val[[paste0("value_", what, "_", h, sfx, "_per_course")]], ncol = 12, byrow = TRUE)
lockstep <- function(K, l, H) {
  # Ranking values per course at horizon H up to 2050, the 2100 horizon after (as scenarios_2026.R).
  late <- years > 2050
  d <- pcv("deaths", H); d[late, ] <- pcv("deaths", 2100)[late, ]
  i <- pcv("infections", H); i[late, ] <- pcv("infections", 2100)[late, ]
  row <- new_rule("lockstep", "greedy", K, NA_real_, 0, NA_real_, "g", "g", lambda = l)
  ys <- lapply(envs, function(e) e$common_2026_state); Yd <- matrix(NA_real_, length(years), 12)
  for (k in seq_along(years)) {
    Yd[k, ] <- Reduce(`+`, lapply(ys, cell_yield)) / length(ys)
    VALUES[[paste(K, years[k])]] <<- list(d = d[k, ], i = i[k, ], y = setNames(list(Yd[k, ]), format(l)))
    ys <- lapply(seq_along(envs), function(e) { a <- allocate(row, years[k], ys[[e]])
      state_from(run_year(ys[[e]], years[k], envs[[e]]$fx_pm, a$cap, a$cell_cap)) })
  }
  Yd
}
GREEDY_VALUE <- "plan"; VALUES <- list()
grid <- expand.grid(l = LAMBDAS, K = CAPS, H = HORIZONS_G)
t1 <- Sys.time()
paths <- parallel::mclapply(seq_len(nrow(grid)), function(g) tryCatch(lockstep(grid$K[g], grid$l[g], grid$H[g]),
  error = function(e) e), mc.cores = N_CORES, mc.preschedule = FALSE)
err <- vapply(paths, function(r) inherits(r, "error") || is.null(r), logical(1))
if (any(err)) stop("Lockstep path failed: ", paste(format(paths[[which(err)[1]]]), collapse = " "))
cat("Lockstep paths wall", format(Sys.time() - t1), "\n")

out <- do.call(rbind, lapply(CAPS, function(K) {
  o <- cbind(capacity = K, val)
  for (g in which(grid$K == K)) o[[sprintf("yield_%d_L%s", grid$H[g], format(grid$l[g]))]] <- as.vector(t(paths[[g]]))
  o
}))
out$value_basis <- sprintf("per course: pulse on the J-only path (no F/X screening); yield: greedy lockstep on the training draws; J from %d; variant %s",
                           J_START, VARIANT)
out$training_draws <- sum(ok); out$training_seed <- TRAIN_SEED; out$pulse_tests <- PULSE
out$greedy_discounted <- GREEDY_DISC
# Provenance checked by scenarios_2026.R (check_cell_values) before a greedy run uses the values.
out$variant <- VARIANT; out$exclude_seed <- EXCL_SEED; out$exclude_draws <- EXCL_N
out$j_start_year <- J_START; out$j_probability <- J_PROB  # values differ by prison history
out$posterior_files <- paste(sub(paste0(ROOT, "/"), "", posterior_files, fixed = TRUE), collapse = ";")
write.csv(out, file.path(OUT, "cell_values.csv"), row.names = FALSE)
cat("Wrote", nrow(out), "cell values to", file.path(OUT, "cell_values.csv"), "\n")
