# =============================================================================
# tests/unit/test_decision.R — unit tests for the multi-seed strategy selection in
# scripts/decision_analysis.R (paired tests, multi-seed Pareto set, per-seed scaling, TOPSIS,
# single-criterion optimum).
# =============================================================================

args0 <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", args0[grepl("^--file=", args0)])
root <- normalizePath(file.path(dirname(normalizePath(file_arg)), "..", ".."))
source(file.path(root, "tests/helper.R"))
source(file.path(root, "scripts/decision_analysis.R"))  # functions only; main block runs under Rscript

set.seed(1)
n <- 40; e <- rnorm(n, 0, 0.1)
check_identical(paired_sig(1 + e, e), c(greater = TRUE, less = FALSE), "paired test: a clear gain is significant")
check_identical(paired_sig(e + rnorm(n, 0, 1e-3), e), c(greater = FALSE, less = FALSE),
                "paired test: a negligible difference is not significant")
check_identical(paired_sig(rep(1, n), rep(0, n)), c(greater = TRUE, less = FALSE),
                "paired test: a constant non-zero difference is significant")
check_identical(paired_sig(rep(1, n), rep(1, n)), c(greater = FALSE, less = FALSE),
                "paired test: identical values are not significant")

# Vectorised pairwise tests agree with paired_sig on every pair (random, constant and identical columns).
set.seed(2); Mx <- cbind(matrix(rnorm(n * 5), n), rep(1, n), rep(1, n), rnorm(n) + 0.3)
Mx[, 2] <- Mx[, 1] + 1; pw <- pairwise_sig(Mx)
ok <- TRUE
for (i in seq_len(ncol(Mx))) for (j in seq_len(ncol(Mx))) if (i != j) {
  p <- paired_sig(Mx[, j], Mx[, i]); ok <- ok && pw$greater[j, i] == p[["greater"]] && pw$less[j, i] == p[["less"]]
}
check_true(ok, "pairwise_sig matches paired_sig on every pair")

# Three strategies, two criteria (larger is better). B beats A on both; C trades off against B.
A <- array(NA_real_, c(n, 3, 2))
A[, 1, ] <- cbind(1 + e, 1 + e); A[, 2, ] <- cbind(2 + e, 2 + e); A[, 3, ] <- cbind(3 + e, 0 + e)
check_identical(pareto_multi_seed(A), c(FALSE, TRUE, TRUE), "multi-seed Pareto: dominated strategy removed, trade-off kept")
A2 <- A; A2[, 1, ] <- A[, 2, ] + rep(c(-1, 1), n)  # A equal to B on average (mean difference 0), noisy
check_true(pareto_multi_seed(A2)[1], "multi-seed Pareto: a non-significant difference does not dominate")

M <- cbind(benefit = c(0, 9, 99), cost = c(0, 9, 99))
S <- scale_seed(M, c(TRUE, FALSE), "log")
check_equal(S[, "benefit"], c(0, log(10) / log(100), 1), "scale_seed: log(x + 1) then min-max")
check_equal(S[, "cost"], 1 - S[, "benefit"], "scale_seed: costs reversed")
check_equal(scale_seed(cbind(c(2, 2)), TRUE)[, 1], c(1, 1), "scale_seed: constant column is 1")
check_equal(scale_seed(cbind(c(0, 5, 10)), TRUE)[, 1], c(0, .5, 1), "scale_seed: linear min-max by default")
cl <- topsis_scores(rbind(c(1, 1), c(0, 0), c(.5, .5)))
check_equal(cl, c(1, 0, .5), "TOPSIS: best 1, worst 0, midpoint 0.5")
check_true(topsis_scores(rbind(c(1, 0), c(0, 1)), c(3, 1))[1] > .5, "TOPSIS: weights favour the heavier criterion")

# Selection: B is dominated by C; per-seed TOPSIS among A and C.
X <- array(NA_real_, c(n, 3, 2))
X[, 1, ] <- cbind(5 + e, 1 + e); X[, 2, ] <- cbind(4 + e, 3 + e); X[, 3, ] <- cbind(6 + e, 2 + e)
sel <- select_strategy(X, maximise = c(TRUE, FALSE))
check_identical(sel$eff, c(TRUE, FALSE, TRUE), "selection: Pareto set excludes the dominated strategy")
check_true(all(is.na(sel$closeness[, 2])) && all(!is.na(sel$closeness[, c(1, 3)])),
           "selection: TOPSIS only on the Pareto set")
one <- select_strategy(X[, 1, , drop = FALSE], maximise = c(TRUE, FALSE))
check_identical(one$winner, 1L, "selection works with a single strategy")

mat <- cbind(1 + e, 2 + e, 3 + e, 3 + e)
fo <- find_optim(mat)
check_identical(fo$index, 3L, "find_optim: most significant wins, tie broken by fewest losses then mean")
check_equal(fo$share_wins, c(0, 1 / 3, 2 / 3, 2 / 3), "find_optim: share of strategies beaten")

n_fail <- test_report("test_decision.R")
if (n_fail > 0) quit(status = 1)
