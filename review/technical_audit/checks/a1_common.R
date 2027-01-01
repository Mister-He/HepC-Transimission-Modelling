# a1_common.R -- reviewer A1 (structural/mathematical audit). READ-ONLY use of the repository:
# compiles a frozen copy of scripts/model/sim.cpp (hash recorded below) into the R temp dir, loads
# setup.R parameters and the main fit's base_params, and defines an independently written R
# right-hand side (rhs_a1) from SI S2.4 / equations.tex notation. Writes nothing into the repo
# outside review/technical_audit/checks/.
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
SIM <- Sys.getenv("A1_SIM", file.path(ROOT, "scripts", "model", "sim.cpp"))
cat("sim.cpp used:", SIM, "\nsha256:", system2("shasum", c("-a", "256", shQuote(SIM)), stdout = TRUE), "\n")
suppressMessages(Rcpp::sourceCpp(SIM, cacheDir = file.path(tempdir(), "a1cpp")))
e <- new.env(); old <- setwd(file.path(ROOT, "scripts", "model")); sys.source("setup.R", e); setwd(old)
fit <- readRDS(file.path(ROOT, "output", "calibration", "r_20261223_dfx11000", "fit.rds"))
BP <- fit$base_params
ps <- read.csv(file.path(ROOT, "output", "calibration", "mcmc_reference", "mcmc_parameter_summary.csv"))
THETA_MED <- setNames(ps$median, ps$parameter)
build <- function(theta, bp = BP) {
  bp$C_contact <- bp$C_contact * exp(theta[1:6]); bp$beta <- bp$beta * exp(theta[7:12])
  bp$c_first <- exp(theta[13]); bp
}
PM <- build(THETA_MED)
D0 <- e$data
# --- independent RHS (array Y[age, h, k, s]; h = u,a,c,t,r; k = NC,CC,DC,HCC; s = D,J,F,X) ---
rhs_a1 <- function(y, P, ageing = FALSE) {
  Y <- array(y, c(6, 5, 4, 4)); dY <- array(0, dim(Y))
  smr <- c(P$smr_nonviraemic, rep(P$smr_viraemic, 3), P$smr_nonviraemic)
  L <- c(0, 0, P$mu_DC, P$mu_HCC); psi <- c(1, 1, P$psi_DC, P$psi_HCC)
  d <- array(0, c(6, 5, 4))
  for (h in 1:5) for (k in 1:4) d[, h, k] <- P$mu * smr[h] + L[k] * (if (h == 5) psi[k] else 1)
  # force of infection: D and F at each partner age
  N <- apply(Y[, , , c(1, 3)], 1, sum); I <- apply(Y[, 2:3, , c(1, 3)], 1, sum)
  g <- P$q * as.vector(P$C_contact %*% ifelse(N > 0, I / N, 0))
  l1 <- P$c_first * P$lambda3; l2 <- P$lambda2; l3 <- P$lambda3; pr <- P$pi_recid
  eta <- if (is.null(P$relapse_rate)) 0 else P$relapse_rate
  w <- P$rho * c(P$r3_NC_CC, P$r3_CC_DC, P$r3_CC_HCC, P$r3_DC_HCC) + (1 - P$rho)
  pc <- w * c(P$p_NC_CC, P$p_CC_DC, P$p_CC_HCC, P$p_DC_HCC)
  edges <- rbind(c(1, 2), c(2, 3), c(2, 4), c(3, 4)); prr <- pc * c(0, P$phi_CC_DC, P$phi_CC_HCC, P$phi_DC_HCC)
  alpha <- c(P$alpha_NC, P$alpha_NC, if (is.null(P$alpha_DC)) P$alpha_DC_pos else P$alpha_DC, P$alpha_HCC)
  tb <- if (is.null(P$tau_by_stratum)) rep(P$tau, 4) * rep(P$tau_stratum, each = 4) else P$tau_by_stratum
  win <- as.numeric(1:6 >= P$tau_min_age & 1:6 <= P$tau_max_age)
  for (h in 1:5) for (k in 1:4) {
    D <- Y[, h, k, 1]; J <- Y[, h, k, 2]; F <- Y[, h, k, 3]; X <- Y[, h, k, 4]
    dY[, h, k, 1] <- dY[, h, k, 1] - l1 * D
    dY[, h, k, 2] <- dY[, h, k, 2] + l1 * D + l3 * F - l2 * J
    dY[, h, k, 3] <- dY[, h, k, 3] - l3 * F + pr * l2 * J + eta * X
    dY[, h, k, 4] <- dY[, h, k, 4] + (1 - pr) * l2 * J - eta * X
    for (s in 1:4) dY[, h, k, s] <- dY[, h, k, s] - d[, h, k] * Y[, h, k, s]
  }
  dY[, 1, 1, 1] <- dY[, 1, 1, 1] + P$beta
  for (s in 1:4) for (k in 1:4) {
    if (s %in% c(1, 3)) { inf <- g * (Y[, 1, k, s] + Y[, 5, k, s])
      dY[, 1, k, s] <- dY[, 1, k, s] - g * Y[, 1, k, s]; dY[, 5, k, s] <- dY[, 5, k, s] - g * Y[, 5, k, s]
      dY[, 2, k, s] <- dY[, 2, k, s] + inf }
    ex <- Y[, 2, k, s] / P$iota1
    dY[, 2, k, s] <- dY[, 2, k, s] - ex; dY[, 3, k, s] <- dY[, 3, k, s] + (1 - P$kappa) * ex
    dY[, 5, k, s] <- dY[, 5, k, s] + P$kappa * ex
    st <- tb[(s - 1) * 4 + k] * win * Y[, 3, k, s]; fin <- Y[, 4, k, s] / P$iota2
    dY[, 3, k, s] <- dY[, 3, k, s] - st + (1 - alpha[k]) * fin; dY[, 4, k, s] <- dY[, 4, k, s] + st - fin
    dY[, 5, k, s] <- dY[, 5, k, s] + alpha[k] * fin
  }
  for (s in 1:4) for (m in 1:4) { a <- edges[m, 1]; b <- edges[m, 2]
    fc <- pc[m] * Y[, 3, a, s]; fr <- prr[m] * Y[, 5, a, s]
    dY[, 3, a, s] <- dY[, 3, a, s] - fc; dY[, 3, b, s] <- dY[, 3, b, s] + fc
    dY[, 5, a, s] <- dY[, 5, a, s] - fr; dY[, 5, b, s] <- dY[, 5, b, s] + fr }
  if (ageing) { mv <- 0.1 * Y[1:5, , , , drop = FALSE]
    dY[1:5, , , ] <- dY[1:5, , , ] - mv; dY[2:6, , , ] <- dY[2:6, , , ] + mv }
  as.vector(dY)
}
deaths_a1 <- function(y, P) {  # total death flux (per year)
  Y <- array(y, c(6, 5, 4, 4)); smr <- c(P$smr_nonviraemic, rep(P$smr_viraemic, 3), P$smr_nonviraemic)
  L <- c(0, 0, P$mu_DC, P$mu_HCC); psi <- c(1, 1, P$psi_DC, P$psi_HCC); tot <- 0
  for (h in 1:5) for (k in 1:4) tot <- tot + sum((P$mu * smr[h] + L[k] * (if (h == 5) psi[k] else 1)) * Y[, h, k, ])
  tot
}
st_sum <- function(y, s = 1:4, h = 1:5, k = 1:4, i = 1:6) sum(array(y, c(6, 5, 4, 4))[i, h, k, s])
eq_run <- function(P, y0 = D0$y0, t_end = 150, save_every = 365) {
  d <- D0; d$y0 <- y0; d$t_start <- 0; d$t_end <- t_end; d$save_every <- save_every; run_sim(P, d)
}
