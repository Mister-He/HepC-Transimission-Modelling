#!/usr/bin/env Rscript
# =============================================================================
# decision_analysis.R — multi-criteria strategy selection across the PSA seeds, following
# DEMOS-MISCAN-Lung (outputs/DEMOS_LC_result/code/functions.R and plot.R). Input: the per-seed
# cumulative outcomes of scenarios_2026.R --psa-file (scenario_cumulative_draws.csv; one row per
# seed x strategy, every strategy evaluated with the same seeds, so comparisons are paired).
# Strategy sets: the main scenarios (main) and the main scenarios x 4 J coverages (jgrid) less no
# treatment (J only at 0% coverage), the comparator of every averted outcome.
# Criteria per horizon (2026-2030, 2026-2040, 2026-end year):
#   benefit: infections averted and liver deaths averted vs no treatment, WHO 2030 joint pass;
#   cost:    discounted programme budget (testing, consultation, DAA) and treatment courses.
# Steps:
#  1. Multi-seed Pareto set: strategy i is dominated if another strategy j is significantly better
#     on at least one criterion and significantly worse on none (one-sided paired t-tests across
#     seeds, p < 0.05). Unlike the DEMOS-MISCAN-Lung loop, every strategy is compared with every
#     other (also with dominated ones), so the result does not depend on the strategy order.
#  2. TOPSIS within each seed among the Pareto set: each criterion min-max scaled within the seed
#     (costs reversed; --scaling log first applies log(max(x + 1, 1)) as DEMOS-MISCAN-Lung does), then
#     vector-normalised TOPSIS closeness (compute_topsis_scores). The selected strategy has the
#     highest mean closeness across seeds.
#  3. Single-criterion optima (find_optim): the strategy that significantly beats (paired t-test)
#     the largest share of the others; ties go to fewer significant losses, then the higher mean.
#  4. Stability: the selection is repeated on 100 random subsets of 50 and of 75 seeds, and under
#     fixed and random TOPSIS weights.
# Usage: Rscript scripts/decision_analysis.R [--root .] [--out-dir output/decision_analysis] [--cores 8]
# =============================================================================

CRITERIA <- c("infections_averted", "liver_deaths_averted", "who_joint_pass",
              "programme_cost", "treatment_courses")
MAXIMISE <- c(TRUE, TRUE, TRUE, FALSE, FALSE)
ALPHA <- 0.05
SCALING <- "linear"  # main: min-max on the raw values (user decision 2026-12-19); "log" = DEMOS-MISCAN-Lung; --scaling

# One-sided paired t-tests of x - y > 0 and x - y < 0 at level ALPHA, over the seeds where both are
# observed. Constant differences (zero SD, e.g. a binary criterion equal in every seed) are
# significant when their mean differs from 0. Returns c(greater, less).
paired_sig <- function(x, y) {
  d <- x - y; d <- d[is.finite(d)]; n <- length(d)
  if (n < 2) return(c(greater = FALSE, less = FALSE))
  m <- mean(d); s <- sd(d)
  if (s == 0) return(c(greater = m > 0, less = m < 0))
  t <- m / (s / sqrt(n)); crit <- qt(1 - ALPHA, n - 1)
  c(greater = t > crit, less = t < -crit)
}

# All pairwise paired tests at once for a complete matrix M [seed, strategy]: the paired difference
# of columns j and i has mean m_j - m_i and variance S_jj + S_ii - 2 S_ij (S = covariance of the
# columns), so the t statistics follow without looping. Returns list(greater, less) of m x m logical
# matrices; greater[j, i] = column j significantly larger than column i. Same tests as paired_sig().
pairwise_sig <- function(M) {
  n <- nrow(M); m <- colMeans(M); S <- cov(M); v <- diag(S)
  D <- outer(m, m, "-"); V <- outer(v, v, "+") - 2 * S
  zero <- V <= 1e-12 * max(1, max(abs(v)))  # constant differences (incl. identical columns)
  t <- D / sqrt(pmax(V, 0) / n); crit <- qt(1 - ALPHA, n - 1)
  g <- ifelse(zero, D > 0, t > crit); l <- ifelse(zero, D < 0, t < -crit)
  diag(g) <- diag(l) <- FALSE
  list(greater = g, less = l)
}

# A: array [seed, strategy, criterion], oriented so that larger is better in every criterion.
# Returns a logical vector: TRUE = on the multi-seed Pareto set.
pareto_multi_seed <- function(A) {
  m <- dim(A)[2]
  better <- worse <- matrix(FALSE, m, m)  # [j, i]: j better / worse than i on some criterion
  for (c in seq_len(dim(A)[3])) {
    p <- pairwise_sig(matrix(A[, , c], dim(A)[1], m))
    better <- better | p$greater; worse <- worse | p$less
  }
  !apply(better & !worse, 2, any)
}

# Per-seed scaling of one seed's strategy x criterion matrix (DEMOS-MISCAN-Lung proj_clean,
# 'lognormal'): log(max(x + 1, 1)), then min-max to 0-1 with costs reversed; a constant column is 1.
scale_seed <- function(M, maximise, scaling = SCALING) {
  M <- as.matrix(M); if (scaling == "log") M <- log(pmax(M + 1, 1))
  for (j in seq_len(ncol(M))) {
    r <- range(M[, j]); x <- if (diff(r) > 0) (M[, j] - r[1]) / diff(r) else rep(1, nrow(M))
    M[, j] <- if (maximise[j]) x else 1 - x
  }
  M
}

# TOPSIS closeness (DEMOS-MISCAN-Lung compute_topsis_scores) on a benefit-oriented matrix:
# columns divided by their Euclidean norm and weighted; distances to the best and worst values.
topsis_scores <- function(M, w = rep(1, ncol(M))) {
  den <- sqrt(colSums(M^2)); den[den == 0] <- 1
  V <- sweep(sweep(M, 2, den, "/"), 2, w, "*")
  best <- apply(V, 2, max); worst <- apply(V, 2, min)
  d_pos <- sqrt(rowSums(sweep(V, 2, best)^2)); d_neg <- sqrt(rowSums(sweep(V, 2, worst)^2))
  d_neg / pmax(0.001, d_pos + d_neg)
}

# Strategy x criterion matrix of seed s for the strategies in keep (stays a matrix for one strategy).
seed_matrix <- function(X, s, keep) matrix(X[s, keep, , drop = FALSE], sum(keep), dim(X)[3])

# Selection on array X [seed, strategy, criterion] (raw values): Pareto set, then per-seed TOPSIS.
# Returns list(eff, closeness [seed, strategy] (NA off the Pareto set), winner index).
select_strategy <- function(X, maximise = MAXIMISE, w = rep(1, length(maximise))) {
  A <- sweep(X, 3, ifelse(maximise, 1, -1), `*`)
  eff <- pareto_multi_seed(A)
  cl <- matrix(NA_real_, dim(X)[1], dim(X)[2])
  for (s in seq_len(dim(X)[1]))
    cl[s, eff] <- topsis_scores(scale_seed(seed_matrix(X, s, eff), maximise), w)
  list(eff = eff, closeness = cl, winner = which.max(colMeans(cl)))
}

# Single-criterion optimum (DEMOS-MISCAN-Lung find_optim / pair_ttest): mat [seed, strategy],
# larger is better. Returns the index plus each strategy's share of significant wins and losses.
find_optim <- function(mat) {
  n <- ncol(mat); win <- loss <- matrix(NA, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) if (i != j) {
    p <- paired_sig(mat[, i], mat[, j]); win[i, j] <- p[["greater"]]; loss[i, j] <- p[["less"]]
  }
  w <- rowMeans(win, na.rm = TRUE); l <- rowMeans(loss, na.rm = TRUE)
  best <- which(w == max(w)); if (length(best) > 1) best <- best[l[best] == min(l[best])]
  if (length(best) > 1) best <- best[which.max(colMeans(mat[, best, drop = FALSE], na.rm = TRUE))]
  list(index = best, share_wins = w, share_losses = l)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  arg <- function(name, default = NULL) { i <- match(name, args); if (is.na(i)) default else args[i + 1] }
  ROOT <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
  OUT <- file.path(ROOT, arg("--out-dir", "output/decision_analysis"))
  CORES <- as.integer(arg("--cores", 8)); N_SUBSETS <- as.integer(arg("--subsets", 100))
  N_RANDOM_W <- as.integer(arg("--random-weights", 10)); SCALING <- arg("--scaling", SCALING)
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  set.seed(as.integer(arg("--seed", 20261219)))

  coverage_of <- function(dir) {
    v <- read.table(file.path(dir, "draw_validity.txt"), col.names = c("k", "v"), as.is = TRUE)
    stopifnot("decision analysis needs --psa-file runs" = "psa_file" %in% v$k)
    as.numeric(v$v[v$k == "j_annual_start_probability"])
  }
  read_run <- function(dir) {
    d <- read.csv(file.path(dir, "scenario_cumulative_draws.csv"), check.names = FALSE)
    d$coverage <- coverage_of(dir); d
  }
  main_dir <- file.path(ROOT, "output/scenarios_2026")
  jcov_dirs <- file.path(ROOT, "output/scenarios_2026_jcov", c("j000", "j050", "j090"))
  main <- read_run(main_dir)
  grid <- do.call(rbind, c(lapply(jcov_dirs, read_run), list(main)))
  stopifnot(length(unique(grid$coverage)) == 4)
  # J only at 0% prison coverage is no treatment, the comparator of every "averted" criterion; it is
  # not a candidate (with zero cost it would sit at the ideal of both cost criteria after log scaling).
  grid <- grid[!(grid$scenario_id == "J_only" & grid$coverage == 0), ]
  horizons <- sort(as.integer(unique(sub(".*_2026_", "", grep("^programme_cost_sgd_2026_", names(main), value = TRUE)))))
  stopifnot(2030L %in% horizons)

  criteria_at <- function(d, h, label) {
    col <- function(k) d[[paste0(k, "_2026_", h)]]
    data.frame(seed = d$seed, strategy = label(d),
               infections_averted = col("infections_averted_vs_no_treatment"),
               liver_deaths_averted = col("liver_deaths_averted_vs_no_treatment"),
               who_joint_pass = as.numeric(as.logical(d$who_joint_pass)),
               programme_cost = col("programme_cost_sgd"), treatment_courses = col("treatment_courses"),
               cpa_infection = col("cost_per_infection_averted_vs_no_treatment_sgd"),
               cpa_liver_death = col("cost_per_liver_death_averted_vs_no_treatment_sgd"),
               stringsAsFactors = FALSE)
  }
  sets <- list(
    main = list(data = main, label = function(d) d$scenario_id),
    jgrid = list(data = grid, label = function(d) sprintf("%s @ J %s%%", d$scenario_id,
                                                        format(100 * d$coverage, drop0trailing = TRUE))))
  # Array [seed, strategy, column] from the long table; every seed has every strategy.
  to_array <- function(cr, ids, cols) {
    seeds <- sort(unique(cr$seed))
    stopifnot(nrow(cr) == length(seeds) * length(ids), !anyDuplicated(cr[c("seed", "strategy")]))
    X <- array(NA_real_, c(length(seeds), length(ids), length(cols)), list(seeds, ids, cols))
    si <- match(cr$seed, seeds); ji <- match(cr$strategy, ids)
    for (k in seq_along(cols)) X[cbind(si, ji, k)] <- cr[[cols[k]]]
    X
  }
  q <- function(x, p) unname(quantile(x, p, na.rm = TRUE, names = FALSE))
  w_equal <- setNames(rep(1, length(CRITERIA)), CRITERIA)
  weight_sets <- c(list(equal = w_equal),
    setNames(lapply(CRITERIA, function(k) replace(w_equal, k, 2)), paste0("double_", CRITERIA)),
    setNames(lapply(CRITERIA, function(k) replace(w_equal, k, 0)), paste0("zero_", CRITERIA)),
    list(benefits_only = c(1, 1, 1, 0, 0), costs_only = c(0, 0, 0, 1, 1)),
    setNames(lapply(seq_len(N_RANDOM_W), function(i) { w <- rexp(length(CRITERIA)); w / sum(w) * length(w) }),
             paste0("random_", seq_len(N_RANDOM_W))))

  summary_rows <- list(); optim_rows <- list(); subset_rows <- list(); freq_rows <- list(); weight_rows <- list()
  for (set in names(sets)) for (h in horizons) {
    cr <- criteria_at(sets[[set]]$data, h, sets[[set]]$label); hz <- paste0("2026-", h)
    ids <- unique(cr$strategy)
    X <- to_array(cr, ids, CRITERIA); n_seed <- dim(X)[1]
    sel <- select_strategy(X)
    s <- data.frame(set = set, horizon = hz, strategy = ids, n_seeds = n_seed, stringsAsFactors = FALSE)
    for (k in c(CRITERIA[-3], "cpa_infection", "cpa_liver_death")) {
      v <- split(cr[[k]], factor(cr$strategy, ids))
      s[[k]] <- vapply(v, median, numeric(1), na.rm = TRUE)
      s[[paste0(k, "_lo")]] <- vapply(v, q, numeric(1), .025); s[[paste0(k, "_hi")]] <- vapply(v, q, numeric(1), .975)
    }
    s$who_joint_pass <- as.numeric(tapply(cr$who_joint_pass, factor(cr$strategy, ids), mean))
    s$pareto_efficient <- sel$eff
    s$topsis_closeness <- colMeans(sel$closeness)
    s$topsis_closeness_sd <- apply(sel$closeness, 2, sd)
    s$topsis_rank <- rank(-s$topsis_closeness, na.last = "keep", ties.method = "min")
    top_seed <- apply(sel$closeness, 1, which.max)
    s$p_topsis_top <- tabulate(top_seed, length(ids)) / n_seed
    s$selected <- seq_along(ids) == sel$winner
    # Single-criterion optima (find_optim): larger is better, so costs per outcome are negated.
    for (k in c("infections_averted", "liver_deaths_averted", "cpa_infection", "cpa_liver_death")) {
      mat <- to_array(cr, ids, k)[, , 1]; if (startsWith(k, "cpa")) mat <- -mat
      fo <- find_optim(mat)
      s[[paste0("share_beaten_", k)]] <- fo$share_wins
      optim_rows[[length(optim_rows) + 1]] <- data.frame(set = set, horizon = hz, criterion = k,
        best_strategy = ids[fo$index], share_beaten = fo$share_wins[fo$index], stringsAsFactors = FALSE)
    }
    summary_rows[[length(summary_rows) + 1]] <- s
    # Stability over random subsets of seeds.
    for (size in c(50, 75)) {
      picks <- unlist(parallel::mclapply(seq_len(N_SUBSETS), function(r) {
        set.seed(20261219 + 1000 * size + r)
        ids[select_strategy(X[sample.int(n_seed, size), , , drop = FALSE])$winner]
      }, mc.cores = CORES))
      subset_rows[[length(subset_rows) + 1]] <- data.frame(set = set, horizon = hz, subset_size = size,
        n_subsets = N_SUBSETS, selected_all_seeds = ids[sel$winner],
        pct_same = 100 * mean(picks == ids[sel$winner]), stringsAsFactors = FALSE)
      tb <- table(picks)
      freq_rows[[length(freq_rows) + 1]] <- data.frame(set = set, horizon = hz, subset_size = size,
        strategy = names(tb), times_selected = as.integer(tb), stringsAsFactors = FALSE)
    }
    # TOPSIS weights: the Pareto set does not depend on weights; per-seed TOPSIS is redone.
    for (nm in names(weight_sets)) {
      w <- weight_sets[[nm]]
      cl <- matrix(NA_real_, n_seed, length(ids))
      for (si in seq_len(n_seed)) cl[si, sel$eff] <- topsis_scores(scale_seed(seed_matrix(X, si, sel$eff), MAXIMISE), w)
      mc <- colMeans(cl)
      weight_rows[[length(weight_rows) + 1]] <- data.frame(set = set, horizon = hz, weights = nm,
        weight_vector = paste(round(w, 3), collapse = "/"), top_strategy = ids[which.max(mc)],
        top_closeness = max(mc, na.rm = TRUE), stringsAsFactors = FALSE)
    }
    cat(set, hz, ": Pareto", sum(sel$eff), "of", length(ids), "| selected", ids[sel$winner], "\n")
  }
  # Median-based outputs of the earlier version are not produced any more.
  unlink(file.path(OUT, c("efficiency_frontier.csv", "budget_rule.csv")))
  summ <- do.call(rbind, summary_rows)
  write.csv(summ, file.path(OUT, "decision_criteria_summary.csv"), row.names = FALSE)
  write.csv(do.call(rbind, optim_rows), file.path(OUT, "single_criterion_optimum.csv"), row.names = FALSE)
  write.csv(do.call(rbind, subset_rows), file.path(OUT, "subset_stability.csv"), row.names = FALSE)
  write.csv(do.call(rbind, freq_rows), file.path(OUT, "subset_selection_frequency.csv"), row.names = FALSE)
  write.csv(do.call(rbind, weight_rows), file.path(OUT, "topsis_weight_sensitivity.csv"), row.names = FALSE)
  writeLines(c(paste("sources:", paste(sub(paste0(ROOT, "/"), "", c(main_dir, jcov_dirs), fixed = TRUE), collapse = "; ")),
               paste("PSA seeds:", length(unique(main$seed))), paste("horizons: 2026-", horizons, sep = ""),
               paste("seed subsets:", N_SUBSETS, "of 50 and of 75 seeds"),
               paste("random TOPSIS weight sets:", N_RANDOM_W), paste("paired t-test level:", ALPHA),
               paste("TOPSIS scaling:", SCALING)),
             file.path(OUT, "decision_source.txt"))
  print(subset(summ, selected, c(set, horizon, strategy, topsis_closeness, p_topsis_top)), row.names = FALSE)
  cat("Wrote decision analysis to", OUT, "\n")
}
