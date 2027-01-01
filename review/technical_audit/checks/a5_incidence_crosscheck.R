# a5_incidence_crosscheck.R — reviewer A5: does R's event_rates() incidence (used for every reported
# acquisition count) equal the infection flow inside sim.cpp? Total acute a in D + F over one tiny step:
# d/dt sum(a_DF) = incidence + pi*lambda2*a_J - sum((exit + mu_a + 1/iota1) * a_DF); ageing cancels in the sum.
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
commandArgs <- function(trailingOnly = FALSE) c("--root", ROOT, "--families", "legacy", "--out-dir", "/private/tmp/claude-503/s/233213874556/scratchpad/a5_scen")
suppressWarnings(sys.source(file.path(ROOT, "scripts/scenarios_2026.R"), envir = globalenv())); rm(commandArgs)
env <- evaluate_draw(as.numeric(draw_table[1, theta_cols]), setup_only = TRUE)
y <- env$common_2026_state; pm <- env$fx_pm
h <- 1e-7; d <- setup_env$data; d$y0 <- y; d$t_start <- 0; d$t_end <- h; d$dt <- h
z <- run_sim(pm, d); y1 <- z[2, 2:481]
A <- function(v, s) sum(v[state_cols(s, 1) - 1L])
lhs <- (A(y1, 0) + A(y1, 2) - A(y, 0) - A(y, 2)) / h
mu_a <- pm$mu * pm$smr_viraemic
out <- 0; jin <- 0
for (i in 0:5) {
  aD <- sum(y[idx(0, 1:4, 1, i) - 1L]); aF <- sum(y[idx(2, 1:4, 1, i) - 1L]); aJ <- sum(y[idx(1, 1:4, 1, i) - 1L])
  # liver stage-specific deaths: a in DC/HCC also die of liver disease
  ld <- function(s) sum(y[idx(s, 3, 1, i) - 1L]) * pm$mu_DC + sum(y[idx(s, 4, 1, i) - 1L]) * pm$mu_HCC
  out <- out + (pm$c_first * pm$lambda3[i + 1] + mu_a[i + 1] + 1 / pm$iota1) * aD + ld(0) +
               (pm$lambda3[i + 1] + mu_a[i + 1] + 1 / pm$iota1) * aF + ld(2)
  jin <- jin + pm$pi_recid * pm$lambda2[i + 1] * aJ
}
inc_cpp <- lhs - jin + out
inc_r <- rate_components(y, 0, pm)[["incidence"]]
cat(sprintf("incidence implied by sim.cpp: %.6f /yr; event_rates(): %.6f /yr; rel diff %.2e\n",
            inc_cpp, inc_r, abs(inc_cpp / inc_r - 1)))
