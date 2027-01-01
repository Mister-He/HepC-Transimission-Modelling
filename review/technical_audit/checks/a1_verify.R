# a1_verify.R -- bounded verification of sim.cpp (reviewer A1). Run:
#   A1_SIM=<frozen copy of sim.cpp> Rscript review/technical_audit/checks/a1_verify.R
source("/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling/review/technical_audit/checks/a1_common.R")
res <- list(); rep_ <- function(k, v) { res[[k]] <<- v; cat(sprintf("%-58s %s\n", k, paste(format(v, digits = 6), collapse = " "))) }
P <- PM
# 1. 150-year burn-in at the posterior-median theta
t0 <- Sys.time(); z <- eq_run(P); rep_("1 burn-in wall time (s)", as.numeric(Sys.time() - t0, units = "secs"))
y150 <- z[nrow(z), -1]; y140 <- z[nrow(z) - 10, -1]
rep_("1 clipped_mass / max_clipped_share", c(attr(z, "clipped_mass"), attr(z, "max_clipped_share")))
rep_("1 min state over stored rows", min(z[, -1]))
rep_("1 D J F X at year 150", sapply(1:4, function(s) st_sum(y150, s)))
rep_("1 X share of D+F+X", st_sum(y150, 4) / st_sum(y150, c(1, 3, 4)))
rep_("1 total |log(W150/W140)|", abs(log(sum(y150) / sum(y140))))
# empty structural compartments: u at k>1
rep_("1 max u at stages 2-4 (structurally empty)", max(array(y150, c(6, 5, 4, 4))[, 1, 2:4, ]))
# 2. continuation to 300 years: is year 150 the equilibrium?
z3 <- eq_run(P, t_end = 300, save_every = 365 * 10); y300 <- z3[nrow(z3), -1]
rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-3))
rep_("2 max rel diff cell (y150 vs y300), floor 1e-3", rel(y150, y300))
rep_("2 total 150 / 300", c(sum(y150), sum(y300)))
rep_("2 seropos share J 150 / 300", c(1 - st_sum(y150, 2, 1) / st_sum(y150, 2), 1 - st_sum(y300, 2, 1) / st_sum(y300, 2)))
rep_("2 DC+HCC 150 / 300", c(st_sum(y150, k = 3:4), st_sum(y300, k = 3:4)))
# 3. alternative initial condition (uniqueness probe): everyone chronic in F, cirrhotic, old
y_alt <- rep(0, 480); Ya <- array(y_alt, c(6, 5, 4, 4)); Ya[, 3, 2, 3] <- 2000; Ya[, 1, 1, 4] <- 5000; y_alt <- as.vector(Ya)
za <- eq_run(P, y0 = y_alt); ya150 <- za[nrow(za), -1]
rep_("3 alt IC: max rel diff vs standard at 150", rel(ya150, y150))
za3 <- eq_run(P, y0 = y_alt, t_end = 300, save_every = 3650); rep_("3 alt IC: max rel diff vs standard at 300", rel(za3[nrow(za3), -1], y300))
y_low <- D0$y0; Yl <- array(y_low, c(6, 5, 4, 4)); Yl[, 1, 1, 1] <- Yl[, 1, 1, 1] + Yl[, 2, 1, 1] - 0.01; Yl[, 2, 1, 1] <- 0.01
zl <- eq_run(P, y0 = as.vector(Yl)); rep_("3 tiny seed (0.06 acute): max rel diff at 150", rel(zl[nrow(zl), -1], y150))
# 4. mass balance over one daily-resolved year from y150 (entry - deaths), untreated and capped-treated
mb <- function(P, d) {
  zz <- run_sim(P, d); n <- nrow(zz); W <- rowSums(zz[, 2:481])
  dth <- apply(zz[, 2:481], 1, deaths_a1, P = P); tt <- zz[, 1]
  flow <- sum(P$beta) * (tt[n] - tt[1]) - sum((head(dth, -1) + tail(dth, -1)) / 2 * diff(tt))
  c(dW = W[n] - W[1], entry_minus_deaths = flow, rel_err = (W[n] - W[1] - flow) / W[1], clipped = attr(zz, "clipped_mass"))
}
d1 <- D0; d1$y0 <- y150; d1$t_start <- 150; d1$t_end <- 151
rep_("4 untreated: dW, entry-deaths, rel err, clipped", mb(P, d1))
Pt <- P; Pt$alpha_DC <- P$alpha_DC_neg; Pt$tau_by_stratum <- rep(0, 16)
Pt$tau_by_stratum[5:8] <- -log(5e-5); Pt$tau_by_stratum[9:16] <- -log(0.01)
d2 <- d1; d2$treatment_capacity <- c(Inf, Inf, 50, 120)
rep_("4 capped (J 9.9/yr; F,X 4.6/yr, caps 50/120)", mb(Pt, d2))
zc <- run_sim(Pt, d2); ev <- zc[nrow(zc), 482:497]
rep_("4 capped starts by stratum D J F X", ev[1:4])
# 5. limits
d5 <- D0; d5$y0 <- y150; d5$t_start <- 150; d5$t_end <- 200; d5$save_every <- 365
P0 <- P; P0$q <- 0; zq <- run_sim(P0, d5)
rep_("5 q=0: acute after 1 y / 50 y", c(st_sum(zq[2, -1], h = 2), st_sum(zq[nrow(zq), -1], h = 2)))
rep_("5 q=0: viraemic (a+c) y150 -> y200", c(st_sum(y150, h = 2:3), st_sum(zq[nrow(zq), -1], h = 2:3)))
Pb <- P; Pb$beta <- rep(0, 6); zb <- run_sim(Pb, d5); Wb <- rowSums(zb[, 2:481])
rep_("5 beta=0: W monotone non-increasing", all(diff(Wb) <= 1e-9)); rep_("5 beta=0: W150, W200", c(Wb[1], tail(Wb, 1)))
rep_("5 no treatment: max t over run", max(array(t(zq[, -1]), c(6, 5, 4, 4, nrow(zq)))[, 4, , , ]))
Pz <- P; Pz$q <- 0; Pz$beta <- rep(0, 6); d0 <- D0; d0$y0 <- rep(0, 480); d0$t_end <- 5
rep_("5 empty state stays empty (q=0 irrelevant)", max(abs(run_sim(P, d0)[, -1][-1, ]) - 0) > 0)
# 6. independent RHS: one day with treatment (RK4 + split ageing) vs sim.cpp
set.seed(1); yr <- runif(480, 0, 50); Pr <- Pt; Pr$tau_by_stratum <- runif(16, 0, 10); Pr$tau_min_age <- 2L; Pr$tau_max_age <- 5L
d6 <- D0; d6$y0 <- yr; d6$t_end <- 1 / 365; cpp <- run_sim(Pr, d6)[2, -1]
h <- 1 / 365; f <- function(x) rhs_a1(x, Pr)
k1 <- f(yr); k2 <- f(yr + h / 2 * k1); k3 <- f(yr + h / 2 * k2); k4 <- f(yr + h * k3)
Y <- pmax(yr + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0); A <- array(Y, c(6, 5, 4, 4)); mv <- 0.1 * h * A[1:5, , , , drop = FALSE]
A[1:5, , , ] <- A[1:5, , , ] - mv; A[2:6, , , ] <- A[2:6, , , ] + mv
rep_("6 max rel diff indep RHS vs sim.cpp (1 day)", max(abs(cpp - as.vector(A)) / pmax(abs(cpp), 1e-8)))
rep_("6 sum(rhs) = entry - deaths (indep, no ageing)", sum(f(yr)) - (sum(Pr$beta) - deaths_a1(yr, Pr)))
# 7. splitting error: 1 year with ageing inside the ODE (deSolve lsoda, tight tol) vs sim.cpp daily split
sol <- deSolve::lsoda(y150, c(0, 1), function(t, y, p) list(rhs_a1(y, Pt, ageing = TRUE)), rtol = 1e-10, atol = 1e-8)
d7 <- D0; d7$y0 <- y150; d7$t_start <- 0; d7$t_end <- 1; zs <- run_sim(Pt, d7)[366, -1]
rep_("7 split vs coupled after 1 y (treated): max rel / total rel", c(rel(zs, sol[2, -1]), sum(zs) / sum(sol[2, -1]) - 1))
rep_("7 chronic c: split vs coupled", c(st_sum(zs, h = 3), st_sum(sol[2, -1], h = 3)))
# 8. extreme hazards: RK4 stability limit with daily step
for (tauJ in c(-log(5e-5), 100, 500, 1000, 1100, 2000)) {
  Pe <- P; Pe$alpha_DC <- P$alpha_DC_neg; Pe$tau_by_stratum <- rep(0, 16); Pe$tau_by_stratum[5:8] <- tauJ
  de <- D0; de$y0 <- y150; de$t_start <- 150; de$t_end <- 151; ze <- run_sim(Pe, de)
  rep_(sprintf("8 J tau=%g: clipped_mass, max share, finite", tauJ), c(attr(ze, "clipped_mass"), attr(ze, "max_clipped_share"), all(is.finite(ze))))
}
Pq <- P; Pq$q <- P$q * 100; zq2 <- eq_run(Pq, t_end = 30); rep_("8 q x100: clipped share, seroprev D+F", c(attr(zq2, "max_clipped_share"), 1 - st_sum(zq2[nrow(zq2), -1], c(1, 3), 1) / st_sum(zq2[nrow(zq2), -1], c(1, 3))))
saveRDS(list(res = res, y150 = y150, y300 = y300, P = P), file.path(tempdir(), "a1_verify.rds"))
saveRDS(y150, "/private/tmp/claude-503/s/233213874556/scratchpad/a1/y150.rds")
