# a5_invariants.R — reviewer A5. Invariant / extreme-condition checks of sim.cpp and the scenario
# machinery on one posterior draw's 2026 state, and an independent-integrator check (deSolve lsoda
# on the test suite's independent RHS + continuous ageing) against run_sim's RK4 + split ageing.
# READ-ONLY for research files; writes review/technical_audit/checks/a5_invariants.log via stdout.
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
SCR <- "/private/tmp/claude-503/s/233213874556/scratchpad/a5_scen"
commandArgs <- function(trailingOnly = FALSE) c("--root", ROOT, "--families", "legacy", "--out-dir", SCR)
suppressWarnings(sys.source(file.path(ROOT, "scripts/scenarios_2026.R"), envir = globalenv()))
rm(commandArgs)
res <- data.frame(check = character(), value = numeric(), pass = logical())
rec <- function(check, value, pass) { res[nrow(res) + 1, ] <<- list(check, value, pass)
  cat(sprintf("[%s] %s: %.4g\n", if (pass) "PASS" else "FAIL", check, value)) }
env <- evaluate_draw(as.numeric(draw_table[1, theta_cols]), setup_only = TRUE)
y26 <- env$common_2026_state; j_pm <- env$j_pm; fx_pm <- env$fx_pm; pre_pm <- env$pre_pm

# 1. Hazard conversions of the annual start probabilities.
rec("tau_j = -log(1-0.99995) per year", tau_j, abs(tau_j - 9.9035) < 1e-3)
rec("tau_fx = -log(1-0.99) per year", tau_fx, abs(tau_fx - 4.6052) < 1e-3)
rec("RK4 stability: tau_j * dt (bound ~2.78)", tau_j * setup_env$data$dt, tau_j * setup_env$data$dt < 2.78)

# 2. Mass balance over one policy year with binding quotas: N(end) - N(start) = entry - deaths.
all_cause <- function(pm) {  # per-compartment death rate, comp order (model_metrics.R)
  smr <- ifelse(comp$h %in% 1:3, pm$smr_viraemic, pm$smr_nonviraemic)
  pm$mu[comp$age + 1] * smr + liver_death_rates(pm)
}
row <- scenario_table[scenario_table$scenario_id == "S2000_F75", ]
al <- allocate(row, 2026, y26)
z <- run_year(y26, 2026, fx_pm, al$cap)
Y <- z[, 2:481]; tt <- z[, 1]
deaths_t <- as.vector(Y[, comp$pos] %*% all_cause(fx_pm))
deaths <- sum((head(deaths_t, -1) + tail(deaths_t, -1)) * diff(tt) / 2)
dN <- sum(Y[nrow(Y), ]) - sum(Y[1, ])
gap <- dN - (sum(fx_pm$beta) - deaths)
rec("mass balance gap / annual deaths (trapezoid quadrature)", abs(gap) / deaths, abs(gap) / deaths < 1e-4)
rec("clipped mass, capped policy year", attr(z, "clipped_mass"), attr(z, "clipped_mass") == 0)

# 3. Quotas: starts never exceed capacity, and equal it when binding.
st <- z[nrow(z), 482:497]
rec("F starts - F capacity (binding quota, courses)", st[3] - al$cap[3], abs(st[3] - al$cap[3]) < 1e-6)
rec("X starts - X capacity (binding quota, courses)", st[4] - al$cap[4], abs(st[4] - al$cap[4]) < 1e-6)
set.seed(5); worst <- -Inf
for (i in 1:20) {
  cap <- c(Inf, Inf, runif(2, 0, 400))
  zz <- run_year(y26, 2026, fx_pm, cap); worst <- max(worst, max(zz[nrow(zz), 484:485] - cap[3:4]))
}
rec("max(starts - random capacity), 20 runs", worst, worst <= 1e-6)
z0 <- run_year(y26, 2026, fx_pm, c(Inf, Inf, 0, 0)); zj <- run_year(y26, 2026, j_pm, rep(Inf, 4))
rec("capacity 0 in F/X == no F/X treatment (max abs state diff)", max(abs(z0[, 2:481] - zj[, 2:481])),
    max(abs(z0[, 2:481] - zj[, 2:481])) < 1e-9)
# 4. Zero transmission: no new infections; acute compartments only decay.
pq <- fx_pm; pq$q <- 0
zq <- run_year(y26, 2026, pq, rep(Inf, 4))
inc <- annual_events(zq, pq)[["incidence"]]
acute <- rowSums(zq[, state_cols(0:3, 1)])  # state_cols() already returns output columns
rec("q = 0: annual new infections", inc, inc == 0)
rec("q = 0: max increase of total acute between days", max(diff(acute)), max(diff(acute)) <= 0)
# 5. Event counters vs state flows: completions counted = integral of t / iota2 (trapezoid on daily rows).
tcols <- state_cols(0:3, 3)
fin_t <- rowSums(z[, tcols]) / fx_pm$iota2
fin <- sum((head(fin_t, -1) + tail(fin_t, -1)) * diff(tt) / 2)
cnt <- sum(z[nrow(z), 482 + 4:7])
rec("completions counter vs trapezoid of t/iota2 (rel diff)", abs(cnt / fin - 1), abs(cnt / fin - 1) < 1e-3)
# 6. Pairing: the 2026 state is policy-independent (same theta, same history) — check two calls agree.
env2 <- evaluate_draw(as.numeric(draw_table[1, theta_cols]), setup_only = TRUE)
rec("common 2026 state deterministic across calls (max abs diff)", max(abs(env2$common_2026_state - y26)),
    identical(env2$common_2026_state, y26))

# 7. Independent integrator: lsoda (rtol 1e-10) on the test suite's independent RHS + continuous ageing,
# one uncapped year from the 2026 state with J and F/X treatment hazards (tau_j 9.9, tau_fx 4.6).
ex <- parse(file.path(ROOT, "tests/integration/test_independent_rhs.R"))
eval(ex[[which(vapply(ex, function(e) identical(deparse(e[[2]])[1], "indep_rhs"), TRUE))[1]]])
if (requireNamespace("deSolve", quietly = TRUE)) {
  P <- fx_pm
  f <- function(t, y, parms) {
    d <- indep_rhs(y, P); Y <- array(y, c(6, 5, 4, 4)); A <- array(0, dim(Y))
    A[1:5, , , ] <- A[1:5, , , ] - 0.1 * Y[1:5, , , ]; A[2:6, , , ] <- A[2:6, , , ] + 0.1 * Y[1:5, , , ]
    list(d + as.vector(A))
  }
  times <- seq(0, 1, length.out = 366)
  t0 <- proc.time()[[3]]
  ls <- deSolve::lsoda(y26, times, f, NULL, rtol = 1e-10, atol = 1e-8)
  cat(sprintf("lsoda: %.1f s\n", proc.time()[[3]] - t0))
  zr <- run_year(y26, 2026, P, rep(Inf, 4))
  zl <- cbind(zr[, 1], ls[, -1])
  ev_r <- annual_events(zr, P); ev_l <- annual_events(zl, P)
  for (m in c("incidence", "mortality")) rec(sprintf("RK4 (dt=1/365) vs lsoda: annual %s rel diff", m),
    abs(ev_r[[m]] / ev_l[[m]] - 1), abs(ev_r[[m]] / ev_l[[m]] - 1) < 1e-3)
  fin_l <- ls[nrow(ls), -1]; fin_r <- zr[nrow(zr), 2:481]
  big <- fin_l > 1
  rec("RK4 vs lsoda: max rel diff of end-of-year compartments > 1 person", max(abs(fin_r[big] / fin_l[big] - 1)),
      max(abs(fin_r[big] / fin_l[big] - 1)) < 1e-3)
  for (agg in list(list("chronic c", 2), list("cured r", 4), list("on treatment t", 3))) {
    cr <- state_cols(0:3, agg[[2]]); a1 <- sum(zr[nrow(zr), cr]); a2 <- sum(zl[nrow(zl), cr])
    rec(sprintf("RK4 vs lsoda: end-of-year %s rel diff", agg[[1]]), abs(a1 / a2 - 1), abs(a1 / a2 - 1) < 1e-3)
  }
}
write.csv(res, file.path(ROOT, "review/technical_audit/checks/a5_invariants.csv"), row.names = FALSE)
