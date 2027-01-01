#!/usr/bin/env Rscript
# =============================================================================
# decision_analysis.R — strategy choice from the per-draw cumulative outcomes written by
# scenarios_2026.R (scenario_cumulative_draws.csv), one run per prison-treatment history
# (main = J from 2026; j2019; J coverage j000/j050/j090 when present).
# One discount rule everywhere: events, tests and costs are discounted at 3%/yr to 2026, so every
# rule compares like with like (the old frontier/budget rules mixed undiscounted events with
# discounted costs). Strategy sets are derived from the files (scenario_definitions.csv and an
# `family` column written by scenarios_2026.R: static, static_spill, two_phase, two_phase_rev,
# static_equal_slot, greedy; control = J only; ideal = uncapped), never hard-coded, so new scenario
# families need no change here. Runs without a family column get control/ideal/static from scenario_type.
# Main rules (posterior means, i.e. expected values):
#   1. chance-constrained minimum cost: among strategies with P(meet the WHO 2030 target) >= p
#      (p = 0.9 main, 0.8 reported), the lowest expected discounted programme cost, within each
#      capacity/budget pool and over all strategies;
#   2. lambda* flip table: within a pool, the strategy maximising deaths averted + infections
#      averted / lambda; lambda (infections per death) is an exchange rate the analyst does NOT
#      fix (no w = 0.28 weight), so we report the lambda values where the preferred strategy flips,
#      over all strategies and over the static comparators only (static, static_spill,
#      static_equal_slot: "does sequencing or targeting beat any static share?");
#   3. budget-cap rule and cost-effectiveness frontier on discounted means.
# Per-test (per 1,000 discounted F/X antibody tests), per-course (per 100 discounted F/X treatment
# courses) and per-S$ metrics, all incremental vs J only, are reported in the summary and joined to
# the chance-constrained choice and the lambda flip table. treatment_courses is reported but is not a
# criterion (it double counts the drug spend).
# TOPSIS (with Pareto filter) is kept only as an exploratory SI output (exploratory_*.csv).
# Usage: Rscript scripts/decision_analysis.R [--root .] [--out-dir output/decision_analysis]
#        [--runs label=dir,label=dir] [--weight-draws 1000] [--seed 20261112]
# A label `hist@tag` (e.g. main@2100=output/scenarios_2026_end2100) adds the horizons of an extra
# end-year run (truncation check) to history `hist` without duplicating horizons it already has.
# Old outputs are never deleted here (figures.py, build.py and facts.py may still read them).
# =============================================================================

DISC_RATE <- 0.03; DISC_BASE <- 2026L; WHO_YEAR <- 2030L
P_MEET <- c(0.9, 0.8)                 # chance-constraint levels (0.9 main)
LAMBDAS <- c(1, 2, 5, 10, Inf)        # infections per death; Inf = deaths only
EPS <- 1e-9
STATIC_FAMILIES <- c("static", "static_spill", "static_equal_slot")  # static comparator set
`%||%` <- function(a, b) if (is.null(a)) b else a

disc_factor <- function(year, rate = DISC_RATE, base = DISC_BASE) (1 + rate)^-(year - base)
# Discounted total of an annual series over DISC_BASE..h.
disc_sum <- function(x, year, h) { k <- year >= DISC_BASE & year <= h; sum(x[k] * disc_factor(year[k])) }

# Discounted events averted per draw. Preferred: an explicit *_disc_2026_h column. Otherwise back
# them out of scenarios_2026.R's cost per averted event, which divides the discounted cost by the
# discounted events averted (exact); where that is NA (< 1 discounted event averted) scale the
# undiscounted count by the strategy's median discounted/undiscounted ratio.
disc_averted <- function(undisc, cost, cpa, strategy, explicit = NULL) {
  if (!is.null(explicit)) return(explicit)
  x <- cost / cpa; r <- x / undisc
  med <- tapply(r, strategy, median, na.rm = TRUE); all_med <- median(r, na.rm = TRUE)
  fill <- med[strategy]; fill[is.na(fill)] <- all_med
  ifelse(is.na(x), undisc * fill, x)
}

# Rule 1: the cheapest strategy whose P(meet) reaches p_req (ties: more benefit). NA if none.
chance_min_cost <- function(id, p_meet, cost, benefit, p_req) {
  ok <- which(p_meet >= p_req - EPS)
  if (!length(ok)) return(NA_character_)
  id[ok[order(cost[ok], -benefit[ok])[1]]]
}

# Rule 2: preferred strategy as a function of lambda for score = deaths + infections / lambda.
# Walks the upper envelope of the lines deaths + mu * infections over mu = 1/lambda in [0, Inf).
# Returns one row per segment: the strategy is preferred for lambda in (lambda_min, lambda_max];
# lambda_min of every row but the last is a flip point lambda*.
lambda_flips <- function(id, deaths, infections) {
  ok <- is.finite(deaths) & is.finite(infections); id <- id[ok]; D <- deaths[ok]; I <- infections[ok]
  if (!length(id)) return(NULL)
  cur <- order(-D, -I)[1]; mu <- 0; rows <- list()
  repeat {
    cand <- which(I > I[cur] + EPS)
    if (!length(cand)) { rows[[length(rows) + 1]] <- c(cur, mu, Inf); break }
    m <- pmax((D[cur] - D[cand]) / (I[cand] - I[cur]), mu)
    nxt <- cand[order(m, -I[cand])[1]]; m_next <- min(m)
    rows[[length(rows) + 1]] <- c(cur, mu, m_next); cur <- nxt; mu <- m_next
  }
  s <- do.call(rbind, rows)
  out <- data.frame(segment = seq_len(nrow(s)), strategy = id[s[, 1]], lambda_max = 1 / s[, 2],
                    lambda_min = 1 / s[, 3], deaths_averted = D[s[, 1]], infections_averted = I[s[, 1]],
                    stringsAsFactors = FALSE)
  out <- out[out$lambda_max > out$lambda_min | nrow(out) == 1, , drop = FALSE]  # drop zero-width ties
  out$segment <- seq_len(nrow(out)); out
}

# Pareto efficiency: row i is dominated if another row is at least as good on every criterion
# and strictly better on one. M: numeric matrix (rows strategies); maximise: logical per column.
pareto_efficient <- function(M, maximise) {
  G <- sweep(as.matrix(M), 2, ifelse(maximise, 1, -1), `*`)  # larger is better in every column
  vapply(seq_len(nrow(G)), function(i) {
    gi <- matrix(G[i, ], nrow(G), ncol(G), byrow = TRUE)
    !any(rowSums(G >= gi) == ncol(G) & rowSums(G > gi) > 0)
  }, logical(1))
}

# Min-max normalisation to 0-1 with cost criteria reverse-coded (1 = best). A constant column is 1.
normalise01 <- function(M, maximise) {
  M <- as.matrix(M)
  for (j in seq_len(ncol(M))) {
    r <- range(M[, j]); x <- if (diff(r) > 0) (M[, j] - r[1]) / diff(r) else rep(1, nrow(M))
    M[, j] <- if (maximise[j]) x else 1 - x
  }
  M
}

# TOPSIS closeness on a 0-1 benefit-oriented matrix: weighted distances to the ideal (all 1) and
# the anti-ideal (all 0); weights are rescaled to sum to 1.
topsis <- function(N, w) {
  w <- w / sum(w)
  d_plus <- sqrt(colSums((w * t(1 - N))^2)); d_minus <- sqrt(colSums((w * t(N))^2))
  ifelse(d_plus + d_minus > 0, d_minus / (d_plus + d_minus), 0)
}

# TOPSIS among the Pareto-efficient rows only; returns closeness (NA off the Pareto set).
topsis_pareto <- function(M, maximise, w) {
  N <- normalise01(M, maximise); eff <- pareto_efficient(M, maximise)
  out <- rep(NA_real_, nrow(N)); out[eff] <- topsis(N[eff, , drop = FALSE], w); out
}

# Cost-effectiveness frontier for one benefit: exact ties (same cost and effect within tol, e.g.
# static and spillover rules that never spill) keep the first strategy and mark the others "tied";
# strongly dominated (another strategy costs no more and gains no less, one strictly), extendedly
# dominated (a mix of its neighbours would beat it, i.e. ICERs fall along the frontier), else on the
# frontier with its ICER vs the previous one. Ties used to be neither dominated nor removed, so an ICER
# of 0/0 (NaN) stopped the extended-dominance loop and left dominated rows on the frontier (technical
# audit ECO-03: 43 frontier rows instead of 9).
efficiency_frontier <- function(id, cost, effect, tol = 1e-6) {
  n <- length(id); status <- rep("frontier", n)
  eq <- function(a, b) abs(a - b) <= tol * pmax(1, abs(a), abs(b))
  for (i in seq_len(n)) {
    j <- which(eq(cost, cost[i]) & eq(effect, effect[i]))
    if (length(j) && min(j) < i) status[i] <- "tied"
  }
  live <- status != "tied"
  for (i in which(live)) {
    better <- live & (cost <= cost[i] | eq(cost, cost[i])) & (effect >= effect[i] | eq(effect, effect[i])) &
      !(eq(cost, cost[i]) & eq(effect, effect[i]))
    if (any(better)) status[i] <- "dominated"
  }
  repeat {
    f <- which(status == "frontier"); f <- f[order(cost[f], -effect[f])]
    if (length(f) < 3) break
    icer <- diff(cost[f]) / diff(effect[f])
    stopifnot(all(is.finite(icer)), all(icer >= 0))  # ties and dominance removed above
    bad <- which(head(icer, -1) > tail(icer, -1))
    if (!length(bad)) break
    status[f[bad[1] + 1]] <- "extendedly dominated"
  }
  f <- which(status == "frontier"); f <- f[order(cost[f])]
  icer <- rep(NA_real_, n); icer[f[-1]] <- diff(cost[f]) / diff(effect[f])
  data.frame(strategy = id, cost = cost, effect = effect, status = status, icer_vs_previous = icer,
             stringsAsFactors = FALSE)
}

# Budget rule: the strategy with the most benefit whose cost is within the cap (ties: lower cost).
# `feasible` overrides cost <= cap (used for the chance version P(cost <= cap) >= p).
best_within_budget <- function(id, cost, benefit, cap, feasible = cost <= cap) {
  ok <- which(feasible)
  if (!length(ok)) return(NA_character_)
  id[ok[order(-benefit[ok], cost[ok])[1]]]
}

# Draws x strategies matrix of one column of a long per-draw table (NA where a pair is missing).
wide <- function(cr, col, ids = unique(cr$strategy)) {
  dr <- sort(unique(cr$draw))
  M <- matrix(NA_real_, length(dr), length(ids), dimnames = list(dr, ids))
  M[cbind(match(cr$draw, dr), match(cr$strategy, ids))] <- as.numeric(cr[[col]]); M
}
pmean <- function(cr, col, ids) unname(colMeans(wide(cr, col, ids), na.rm = TRUE))

# Rule 1 on a long per-draw table (columns draw, strategy, pool, family, cost, ld_disc, inf_disc and
# the 0/1 pass column `target`), for the pool "all" and every capacity/budget pool.
chance_choice <- function(cr, target, p_req) {
  do.call(rbind, lapply(c("all", unique(cr$pool)), function(pool) {
    x <- if (pool == "all") cr else cr[cr$pool == pool, ]
    ids <- unique(x$strategy); p <- pmean(x, target, ids)
    cost <- pmean(x, "cost", ids); ld <- pmean(x, "ld_disc", ids); inf <- pmean(x, "inf_disc", ids)
    pick <- chance_min_cost(ids, p, cost, ld, p_req); i <- match(pick, ids); j <- which.max(p)
    # Robustness of the cost ranking: share of draws in which the pick is the cheapest feasible one.
    pc <- if (is.na(pick)) NA_real_ else {
      C <- wide(x, "cost", ids)[, p >= p_req - EPS, drop = FALSE]; mean(C[, pick] <= apply(C, 1, min) + EPS) }
    data.frame(pool = pool, target = target, p_required = p_req, n_strategies = length(ids),
               n_feasible = sum(p >= p_req - EPS), chosen_strategy = pick,
               chosen_family = x$family[match(pick, x$strategy)], p_meet = p[i],
               programme_cost_sgd = cost[i], liver_deaths_averted_disc = ld[i],
               infections_averted_disc = inf[i], p_chosen_cheapest_feasible = pc,
               max_p_strategy = ids[j], max_p_meet = p[j], stringsAsFactors = FALSE)
  }))
}

# Rule 2 per pool: flip segments on posterior means plus the choice on the lambda grid with the
# share of draws agreeing (per-draw argmax). Strategy sets: all, and static only when it differs.
lambda_tables <- function(cr) {
  seg <- list(); grid <- list()
  for (pool in unique(cr$pool)) for (set in c("all", "static")) {
    x <- cr[cr$pool == pool & (set == "all" | cr$family %in% STATIC_FAMILIES), ]
    ids <- unique(x$strategy)
    if (length(ids) < 2 || (set == "static" && all(cr$family[cr$pool == pool] %in% STATIC_FAMILIES))) next
    D <- wide(x, "ld_disc", ids); I <- wide(x, "inf_disc", ids)
    fl <- lambda_flips(ids, colMeans(D, na.rm = TRUE), colMeans(I, na.rm = TRUE))
    # Below lambda_star the preference moves from `strategy` to `to_strategy` (the next segment).
    fl$lambda_star <- ifelse(fl$segment < nrow(fl), fl$lambda_min, NA)
    fl$to_strategy <- c(fl$strategy[-1], NA)
    seg[[length(seg) + 1]] <- cbind(pool = pool, strategy_set = set, fl)
    for (lam in LAMBDAS) {
      S <- D + I / lam; pref <- ids[which.max(colMeans(S, na.rm = TRUE))]
      grid[[length(grid) + 1]] <- data.frame(pool = pool, strategy_set = set, lambda = lam,
        preferred = pref, p_preferred_in_draws = mean(ids[max.col(S, "first")] == pref),
        stringsAsFactors = FALSE)
    }
  }
  list(segments = do.call(rbind, seg), grid = do.call(rbind, grid))
}

# Per-strategy summary of a long per-draw table: means (expected values used by the rules),
# medians and 95% UIs; ratios are ratios of means (per 1,000 discounted tests, per course, per S$).
summarise_strategies <- function(cr) {
  ids <- unique(cr$strategy)
  s <- data.frame(strategy = ids, family = cr$family[match(ids, cr$strategy)],
                  pool = cr$pool[match(ids, cr$strategy)], stringsAsFactors = FALSE)
  for (k in c("inf_disc", "ld_disc", "inf", "ld", "inf_disc_vs_j", "ld_disc_vs_j", "cost",
              "incr_cost", "courses", "tests_disc", "courses_disc")) {
    M <- wide(cr, k, ids); nm <- KEY_NAMES[[k]]
    s[[nm]] <- colMeans(M, na.rm = TRUE); s[[paste0(nm, "_median")]] <- apply(M, 2, median, na.rm = TRUE)
    s[[paste0(nm, "_lo")]] <- apply(M, 2, quantile, .025, na.rm = TRUE, names = FALSE)
    s[[paste0(nm, "_hi")]] <- apply(M, 2, quantile, .975, na.rm = TRUE, names = FALSE)
  }
  for (k in c("pass_joint", "pass_incidence", "pass_mortality"))
    s[[paste0("p_who_", sub("pass_", "", k))]] <- pmean(cr, k, ids)
  ratio <- function(a, b, min_b = 1) ifelse(is.finite(b) & abs(b) >= min_b, a / b, NA_real_)
  s$liver_deaths_averted_vs_j_per_1000_tests <- 1000 * ratio(s$liver_deaths_averted_vs_j_disc, s$fx_tests_disc)
  s$infections_averted_vs_j_per_1000_tests <- 1000 * ratio(s$infections_averted_vs_j_disc, s$fx_tests_disc)
  # Per course: discounted events averted vs J per discounted F/X course (the courses the strategy
  # adds); vs-no-treatment events over all-strata courses would be dominated by J (about 15 for all).
  s$liver_deaths_averted_vs_j_per_100_courses <- 100 * ratio(s$liver_deaths_averted_vs_j_disc, s$fx_courses_disc)
  s$infections_averted_vs_j_per_100_courses <- 100 * ratio(s$infections_averted_vs_j_disc, s$fx_courses_disc)
  s$cost_per_liver_death_averted_vs_j_sgd <- ratio(s$incremental_cost_vs_j_sgd, s$liver_deaths_averted_vs_j_disc)
  s$cost_per_infection_averted_vs_j_sgd <- ratio(s$incremental_cost_vs_j_sgd, s$infections_averted_vs_j_disc)
  s$cost_per_liver_death_averted_vs_no_treatment_sgd <- ratio(s$programme_cost_sgd, s$liver_deaths_averted_disc)
  s$cost_per_infection_averted_vs_no_treatment_sgd <- ratio(s$programme_cost_sgd, s$infections_averted_disc)
  s$tests_source <- cr$tests_source[match(ids, cr$strategy)]
  s$courses_source <- cr$courses_source[match(ids, cr$strategy)]
  s
}
# Per-unit columns joined to the chance-constrained choice and the lambda flip table.
UNIT_COLS <- c("fx_tests_disc", "fx_courses_disc", "liver_deaths_averted_vs_j_per_1000_tests",
  "infections_averted_vs_j_per_1000_tests", "liver_deaths_averted_vs_j_per_100_courses",
  "infections_averted_vs_j_per_100_courses", "cost_per_liver_death_averted_vs_j_sgd",
  "cost_per_infection_averted_vs_j_sgd")
add_units <- function(x, s, by) {
  if (is.null(x) || !nrow(x)) return(x)
  cbind(x, s[match(x[[by]], s$strategy), UNIT_COLS, drop = FALSE], row.names = NULL)
}
KEY_NAMES <- list(inf_disc = "infections_averted_disc", ld_disc = "liver_deaths_averted_disc",
  inf = "infections_averted", ld = "liver_deaths_averted", inf_disc_vs_j = "infections_averted_vs_j_disc",
  ld_disc_vs_j = "liver_deaths_averted_vs_j_disc", cost = "programme_cost_sgd",
  incr_cost = "incremental_cost_vs_j_sgd", courses = "treatment_courses", tests_disc = "fx_tests_disc", courses_disc = "fx_courses_disc")

# ---------------------------------------------------------------- input (one run = one directory)
# Reads one scenario run: per-draw cumulative outcomes, the strategy definitions (family, capacity
# or money budget), the per-draw WHO component passes and the annual services (test fallback).
read_run <- function(dir) {
  d <- read.csv(file.path(dir, "scenario_cumulative_draws.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  key <- paste(d$draw, d$scenario_id)
  if (file.exists(f <- file.path(dir, "scenario_2030_draws.csv"))) {
    w <- read.csv(f, stringsAsFactors = FALSE); i <- match(key, paste(w$draw, w$scenario_id))
    d$who_incidence_pass <- w$who_incidence_pass[i]; d$who_mortality_pass <- w$who_mortality_pass[i]
  }
  defs <- read.csv(file.path(dir, "scenario_definitions.csv"), stringsAsFactors = FALSE)
  i <- match(d$scenario_id, defs$scenario_id)
  fam <- if (!is.null(defs$family)) defs$family[i] else rep(NA_character_, nrow(d))
  # Same labels as scenarios_2026.R (family = scenario_type for the legacy 17, finite -> static).
  fam <- ifelse(is.na(fam) | fam == "", unname(c(control = "control", ideal = "ideal",
                                                 finite = "static")[defs$scenario_type[i]]), fam)
  d$family <- if (is.null(d$family)) fam else ifelse(is.na(d$family) | d$family == "", fam, d$family)
  d$family[d$scenario_id == "J_only"] <- "control"
  d$screening_total <- as.numeric(defs$screening_total[i])
  # Pool = capacity (tests/yr) or, in the money budget mode, the annual S$ cap.
  money <- if (!is.null(defs$budget_mode)) defs$budget_mode[i] %in% "money" else rep(FALSE, nrow(d))
  cap <- if (!is.null(defs$annual_budget_sgd)) as.numeric(defs$annual_budget_sgd[i]) else rep(NA_real_, nrow(d))
  d$money <- money
  d$pool <- ifelse(money & is.finite(cap), paste0("S$", format(cap, scientific = FALSE, trim = TRUE), "/yr"),
                   ifelse(is.finite(d$screening_total),
                          paste0(format(d$screening_total, scientific = FALSE, trim = TRUE), " tests/yr"), "uncapped"))
  d$pool[d$family == "control"] <- "J only"
  v <- read.table(file.path(dir, "draw_validity.txt"), col.names = c("k", "v"), as.is = TRUE)
  ann <- if (file.exists(f <- file.path(dir, "scenario_annual_services_costs.csv")))
    read.csv(f, stringsAsFactors = FALSE) else NULL
  list(d = d, coverage = as.numeric(v$v[v$k == "j_annual_start_probability"]), annual = ann,
       horizons = sort(as.integer(unique(sub(".*_2026_", "", grep("^programme_cost_sgd_2026_[0-9]+$", names(d), value = TRUE))))))
}

# Discounted F/X counts per draw to h: antibody tests (what = "antibody_tests") or treatment
# courses (what = "treatment_starts"). In order of preference:
#   1. a per-draw discounted column (fx_<x>_disc_2026_h or discounted_fx_<x>_2026_h);
#   2. the per-draw undiscounted fx_<x>_2026_h (scenarios_2026.R) x the strategy's discounted/
#      undiscounted ratio of its median annual series (when the services file covers h), else the
#      flat-profile ratio (exact for a constant annual count, approximate for phased/greedy rules);
#   3. old runs: the sum of median annual counts (approximate; covers h only to 2030); then, for
#      tests, nominal capacity x discounted years (finite tests mode only, never money mode), and
#      for courses, incremental all-strata courses vs J x the flat ratio. Otherwise NA.
fx_disc <- function(run, h, what = "antibody_tests") {
  d <- run$d; nm <- c(antibody_tests = "fx_antibody_tests", treatment_starts = "fx_treatment_courses")[[what]]
  ex <- d[[paste0(nm, "_disc_2026_", h)]] %||% d[[paste0("discounted_", nm, "_2026_", h)]]
  if (!is.null(ex)) return(list(x = ex, src = "per-draw discounted column"))
  flat <- sum(disc_factor(DISC_BASE:h)) / (h - DISC_BASE + 1)
  a <- run$annual
  a <- if (!is.null(a) && max(a$year) >= h && !is.null(a[[what]])) a[a$stratum %in% c("F", "X") & a$year <= h, ] else NULL
  und <- d[[paste0(nm, "_2026_", h)]]
  if (!is.null(und)) {
    r <- rep(flat, nrow(d)); src <- "per-draw count x flat discount ratio"
    if (!is.null(a)) {
      ra <- vapply(split(a, a$scenario_id), function(z) disc_sum(z[[what]], z$year, h) / sum(z[[what]]), 1)
      r <- unname(ra[d$scenario_id]); r[!is.finite(r)] <- flat; src <- "per-draw count x median-annual discount ratio"
    }
    return(list(x = und * r, src = src))
  }
  if (!is.null(a)) {
    t <- vapply(split(a, a$scenario_id), function(z) disc_sum(z[[what]], z$year, h), 1)
    return(list(x = unname(t[d$scenario_id]), src = "approximate: sum of median annual"))
  }
  if (what == "antibody_tests") {
    nominal <- ifelse(d$money %in% TRUE, NA_real_, d$screening_total * sum(disc_factor(DISC_BASE:h)))
    return(list(x = ifelse(is.finite(nominal), nominal, NA_real_), src = "approximate: nominal capacity"))
  }
  n <- d[[paste0("treatment_courses_2026_", h)]]; j <- d$family == "control"
  if (is.null(n) || !any(j)) return(list(x = rep(NA_real_, nrow(d)), src = "none"))
  list(x = (n - n[j][match(d$draw, d$draw[j])]) * flat, src = "approximate: incremental courses vs J x flat ratio")
}
tests_disc <- function(run, h) fx_disc(run, h, "antibody_tests")

# Long per-draw table of one run at horizon h (one row per draw x strategy); events, tests and
# costs are all discounted at DISC_RATE to DISC_BASE.
draw_table <- function(run, h, label = function(d) d$scenario_id) {
  d <- run$d; col <- function(k) d[[paste0(k, "_2026_", h)]]
  # Explicit discounted events: our name or scenarios_2026.R's discounted_<k>_2026_<h>.
  dcol <- function(k) d[[paste0(k, "_disc_2026_", h)]] %||% d[[paste0("discounted_", k, "_2026_", h)]]
  cost <- col("programme_cost_sgd")
  inf_d <- disc_averted(col("infections_averted_vs_no_treatment"), cost,
    col("cost_per_infection_averted_vs_no_treatment_sgd"), d$scenario_id, dcol("infections_averted_vs_no_treatment"))
  ld_d <- disc_averted(col("liver_deaths_averted_vs_no_treatment"), cost,
    col("cost_per_liver_death_averted_vs_no_treatment_sgd"), d$scenario_id, dcol("liver_deaths_averted_vs_no_treatment"))
  tt <- tests_disc(run, h); tc <- fx_disc(run, h, "treatment_starts")
  cr <- data.frame(draw = d$draw, strategy = label(d), family = d$family, pool = d$pool,
    inf_disc = inf_d, ld_disc = ld_d, inf = col("infections_averted_vs_no_treatment"),
    ld = col("liver_deaths_averted_vs_no_treatment"), cost = cost, courses = col("treatment_courses"),
    tests_disc = tt$x, tests_source = tt$src, courses_disc = tc$x, courses_source = tc$src,
    pass_joint = as.numeric(as.logical(d$who_joint_pass)),
    pass_incidence = if (is.null(d$who_incidence_pass)) NA_real_ else as.numeric(as.logical(d$who_incidence_pass)),
    pass_mortality = if (is.null(d$who_mortality_pass)) NA_real_ else as.numeric(as.logical(d$who_mortality_pass)),
    stringsAsFactors = FALSE)
  # Versus J only, within the same draw (same theta); NA when the run has no J-only control.
  j <- d$family == "control"; m <- match(cr$draw, cr$draw[j])
  cr$inf_disc_vs_j <- cr$inf_disc - cr$inf_disc[j][m]; cr$ld_disc_vs_j <- cr$ld_disc - cr$ld_disc[j][m]
  cr$incr_cost <- cr$cost - cr$cost[j][m]
  cr
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  arg <- function(name, default = NULL) { i <- match(name, args); if (is.na(i)) default else args[i + 1] }
  ROOT <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
  out_arg <- arg("--out-dir", "output/decision_analysis")
  OUT <- if (grepl("^/", out_arg)) out_arg else file.path(ROOT, out_arg)
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  N_WEIGHTS <- as.integer(arg("--weight-draws", 1000)); set.seed(as.integer(arg("--seed", 20261112)))

  # Prison-treatment histories: main (J from 2026), J from 2019, J coverage 0/50/90%; absent runs
  # are skipped. --runs label=dir,... overrides (e.g. smoke outputs of a new scenario family).
  runs_arg <- arg("--runs", NULL)
  run_dirs <- if (is.null(runs_arg)) c(main = "output/scenarios_2026", j2019 = "output/scenarios_2026_j2019",
    jcov_j000 = "output/scenarios_2026_jcov/j000", jcov_j050 = "output/scenarios_2026_jcov/j050",
    jcov_j090 = "output/scenarios_2026_jcov/j090") else {
    kv <- strsplit(strsplit(runs_arg, ",")[[1]], "="); setNames(vapply(kv, `[`, "", 2), vapply(kv, `[`, "", 1)) }
  run_dirs[] <- ifelse(grepl("^/", run_dirs), run_dirs, file.path(ROOT, run_dirs))
  run_dirs <- run_dirs[file.exists(file.path(run_dirs, "scenario_cumulative_draws.csv"))]
  stopifnot("main" %in% names(run_dirs))
  runs <- lapply(run_dirs, read_run)
  # hist@tag runs (extra end-year runs) report only horizons their history does not already have.
  for (r in grep("@", names(runs), value = TRUE)) {
    base <- sub("@.*", "", r)
    if (!is.null(runs[[base]])) runs[[r]]$horizons <- setdiff(runs[[r]]$horizons, runs[[base]]$horizons)
  }

  summ <- list(); chance <- list(); seg <- list(); grid <- list(); front <- list(); budget <- list()
  for (rn in names(runs)) for (h in runs[[rn]]$horizons) {
    hist <- sub("@.*", "", rn); cr <- draw_table(runs[[rn]], h); hz <- paste0("2026-", h)
    tag <- function(x) if (is.null(x) || !nrow(x)) NULL else cbind(history = hist, horizon = hz, x)
    s <- summarise_strategies(cr); summ[[length(summ) + 1]] <- tag(s)
    for (tg in c("pass_joint", "pass_incidence", "pass_mortality")) for (p in P_MEET)
      if (!all(is.na(cr[[tg]]))) chance[[length(chance) + 1]] <- tag(add_units(chance_choice(cr, tg, p), s, "chosen_strategy"))
    lt <- lambda_tables(cr); seg[[length(seg) + 1]] <- tag(add_units(lt$segments, s, "strategy"))
    grid[[length(grid) + 1]] <- tag(lt$grid)
    for (b in c("infections_averted_disc", "liver_deaths_averted_disc"))
      front[[length(front) + 1]] <- tag(cbind(benefit = b,
        efficiency_frontier(s$strategy, s$programme_cost_sgd, s[[b]]), family = s$family, pool = s$pool))
    # Budget rule on discounted means: expected cost within the cap, or P(cost <= cap) >= p.
    C <- wide(cr, "cost", s$strategy)
    caps <- pretty(range(s$programme_cost_sgd), n = 8); caps <- caps[caps >= min(s$programme_cost_sgd)]
    for (b in c("inf_disc", "ld_disc")) {
      B <- wide(cr, b, s$strategy)
      for (cap in caps) {
        picks <- vapply(seq_len(nrow(C)), function(r) best_within_budget(s$strategy, C[r, ], B[r, ], cap), "")
        for (rule in c("expected", paste0("p", P_MEET))) {
          feas <- if (rule == "expected") s$programme_cost_sgd <= cap else
            colMeans(C <= cap, na.rm = TRUE) >= as.numeric(sub("p", "", rule)) - EPS
          pick <- best_within_budget(s$strategy, s$programme_cost_sgd, colMeans(B, na.rm = TRUE), cap, feas)
          budget[[length(budget) + 1]] <- tag(data.frame(benefit = KEY_NAMES[[b]], budget_cap_sgd = cap,
            rule = rule, best_strategy = pick, p_cost_within_cap = if (is.na(pick)) NA else mean(C[, pick] <= cap),
            p_best_strategy = mean(picks == pick, na.rm = TRUE), stringsAsFactors = FALSE))
        }
      }
    }
  }
  w <- function(x, f) write.csv(do.call(rbind, x), file.path(OUT, f), row.names = FALSE)
  w(summ, "decision_criteria_summary.csv"); w(chance, "chance_constrained_choice.csv")
  w(seg, "lambda_flip_table.csv"); w(grid, "lambda_grid_choice.csv")
  w(front, "efficiency_frontier.csv"); w(budget, "budget_rule.csv")

  # ------------------------------------------------ exploratory TOPSIS (SI only, not a decision rule)
  # Criteria: discounted infections and liver deaths averted, P(joint WHO pass), discounted cost.
  # Sets: main run, and main x J coverage grid (strategy @ coverage) when the coverage runs exist.
  CRIT <- c("infections_averted_disc", "liver_deaths_averted_disc", "p_who_joint", "programme_cost_sgd")
  MAXI <- c(TRUE, TRUE, TRUE, FALSE)
  w_equal <- setNames(rep(1, length(CRIT)), CRIT)
  weight_sets <- c(list(equal = w_equal),
    setNames(lapply(CRIT, function(k) replace(w_equal, k, 2)), paste0("double_", CRIT)),
    setNames(lapply(CRIT, function(k) replace(w_equal, k, 0)), paste0("zero_", CRIT)),
    list(benefits_only = c(1, 1, 1, 0), cost_only = c(0, 0, 0, 1)))
  jg <- intersect(c("jcov_j000", "jcov_j050", "jcov_j090", "main"), names(runs))
  tsets <- list(main = "main"); if (length(jg) > 1) tsets$jgrid <- jg
  tsum <- list(); tw <- list()
  for (set in names(tsets)) for (h in Reduce(intersect, lapply(runs[tsets[[set]]], `[[`, "horizons"))) {
    cr <- do.call(rbind, lapply(tsets[[set]], function(r) draw_table(runs[[r]], h, if (set == "main")
      function(d) d$scenario_id else function(d) sprintf("%s @ J %s%%", d$scenario_id,
        format(100 * runs[[r]]$coverage, drop0trailing = TRUE)))))
    s <- summarise_strategies(cr)[c("strategy", "family", "pool", CRIT, "treatment_courses")]
    ids <- s$strategy; M <- as.matrix(s[CRIT])
    s$pareto_efficient <- pareto_efficient(M, MAXI)
    s$topsis_closeness <- topsis_pareto(M, MAXI, w_equal)
    s$topsis_rank <- rank(-s$topsis_closeness, na.last = "keep", ties.method = "min")
    Wd <- lapply(c("inf_disc", "ld_disc", "pass_joint", "cost"), function(k) wide(cr, k, ids))
    per <- lapply(seq_len(nrow(Wd[[1]])), function(r) {
      Md <- vapply(Wd, function(m) m[r, ], numeric(length(ids)))
      list(eff = pareto_efficient(Md, MAXI), top = ids[which.max(topsis_pareto(Md, MAXI, w_equal))])
    })
    s$p_pareto_efficient <- rowMeans(vapply(per, `[[`, logical(length(ids)), "eff"))
    s$p_topsis_top <- as.numeric(table(factor(vapply(per, `[[`, "", "top"), ids))) / length(per)
    W <- matrix(rexp(N_WEIGHTS * length(CRIT)), ncol = length(CRIT))  # Dirichlet(1) weights
    rtop <- apply(W, 1, function(wv) ids[which.max(topsis_pareto(M, MAXI, wv))])
    s$p_top_random_weights <- as.numeric(table(factor(rtop, ids))) / N_WEIGHTS
    tsum[[length(tsum) + 1]] <- cbind(set = set, horizon = paste0("2026-", h), s)
    for (nm in names(weight_sets)) {
      cl <- topsis_pareto(M, MAXI, weight_sets[[nm]])
      tw[[length(tw) + 1]] <- data.frame(set = set, horizon = paste0("2026-", h), weights = nm,
        weight_vector = paste(weight_sets[[nm]], collapse = "/"), top_strategy = ids[which.max(cl)],
        top_closeness = max(cl, na.rm = TRUE), stringsAsFactors = FALSE)
    }
  }
  w(tsum, "exploratory_topsis_summary.csv"); w(tw, "exploratory_topsis_weight_sensitivity.csv")

  writeLines(c(paste("sources:", paste(sprintf("%s=%s", names(run_dirs), sub(paste0(ROOT, "/"), "", run_dirs, fixed = TRUE)), collapse = "; ")),
               paste("posterior draws (main):", length(unique(runs$main$d$draw))),
               paste("horizons:", paste(sapply(names(runs), function(r) sprintf("%s 2026-%s", r, paste(runs[[r]]$horizons, collapse = "/"))), collapse = "; ")),
               sprintf("discounting: %.0f%%/yr to %d for events, tests and costs", 100 * DISC_RATE, DISC_BASE),
               paste("chance-constraint levels:", paste(P_MEET, collapse = ", "), "(WHO targets in", WHO_YEAR, ")"),
               paste("lambda grid (infections per death):", paste(LAMBDAS, collapse = ", ")),
               paste("random weight draws (exploratory TOPSIS):", N_WEIGHTS)), file.path(OUT, "decision_source.txt"))
  cc <- do.call(rbind, chance)
  print(subset(cc, history == "main" & target == "pass_joint" & pool == "all",
               c(horizon, p_required, n_feasible, chosen_strategy, p_meet, programme_cost_sgd)), row.names = FALSE)
  fl <- do.call(rbind, seg)
  print(subset(fl, history == "main" & strategy_set == "all" & !is.na(lambda_star),
               c(horizon, pool, strategy, lambda_star)), row.names = FALSE)
  cat("Wrote decision analysis to", OUT, "\n")
}
