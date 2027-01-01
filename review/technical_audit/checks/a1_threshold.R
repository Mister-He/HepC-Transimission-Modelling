# a1_threshold.R -- reviewer A1: next-generation R0 at the disease-free state, R at the endemic
# state (must be 1), sojourn/structure implications, natural-history cumulative risks implied by the
# fixed hazards, and the equilibrium check applied to a tiny-seed burn-in. Read-only.
source("/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling/review/technical_audit/checks/a1_common.R")
sys.source(file.path(ROOT, "scripts/calibration/model_metrics.R"), envir = globalenv())
sys.source(file.path(ROOT, "scripts/calibration/targets.R"), envir = globalenv())
targets <- read_targets(file.path(ROOT, "data/calibration_targets.json"))
sys.source(file.path(ROOT, "scripts/calibration/equilibrium.R"), envir = globalenv())
out <- function(k, v) cat(sprintf("%-62s %s\n", k, paste(format(v, digits = 5), collapse = " ")))
ngm_R <- function(P, ystate, use_ur = TRUE) {
  # infected = a, c (untreated) in every s, k, i; index in the 480 vector
  ix <- function(s, k, h, i) s * 120 + (k - 1) * 30 + h * 6 + i + 1
  inf <- which(((0:479) %% 30) %/% 6 %in% c(1, 2))
  P0 <- P; P0$q <- 0; P0$beta <- rep(0, 6); P0$tau_by_stratum <- rep(0, 16)
  n <- length(inf); Jm <- matrix(0, n, n)
  for (m in seq_len(n)) { e1 <- rep(0, 480); e1[inf[m]] <- 1; Jm[, m] <- rhs_a1(e1, P0, ageing = TRUE)[inf] }
  V <- -Jm
  Y <- array(ystate, c(6, 5, 4, 4)); N <- apply(Y[, , , c(1, 3)], 1, sum)
  S <- Y[, 1, , ] + if (use_ur) Y[, 5, , ] else 0  # susceptible u (+ r) by age, k, s
  Fm <- matrix(0, n, n)
  for (r in seq_len(n)) { s <- (inf[r] - 1) %/% 120; k <- ((inf[r] - 1) %% 120) %/% 30 + 1; h <- ((inf[r] - 1) %% 30) %/% 6; i <- (inf[r] - 1) %% 6 + 1
    if (h != 1 || !(s %in% c(0, 2))) next
    for (m in seq_len(n)) { s2 <- (inf[m] - 1) %/% 120; j <- (inf[m] - 1) %% 6 + 1
      if (s2 %in% c(0, 2)) Fm[r, m] <- P$q * P$C_contact[i, j] / N[j] * S[i, k, s + 1] } }
  max(Mod(eigen(Fm %*% solve(V), only.values = TRUE)$values))
}
P <- PM
y150 <- eq_run(P)[151, -1]
Pq0 <- P; Pq0$q <- 0; ydfe <- eq_run(Pq0, t_end = 400, save_every = 3650); ydfe <- ydfe[nrow(ydfe), -1]
out("R0 (NGM at disease-free equilibrium), posterior median theta", ngm_R(P, ydfe))
out("R at endemic 2015 state (u+r susceptible) -- should be 1", ngm_R(P, y150))
out("R at endemic 2015 state counting u only", ngm_R(P, y150, use_ur = FALSE))
Y <- array(y150, c(6, 5, 4, 4))
out("FOI share of acquisitions that are reinfections (r)", {
  N <- apply(Y[, , , c(1, 3)], 1, sum); I <- apply(Y[, 2:3, , c(1, 3)], 1, sum); g <- P$q * as.vector(P$C_contact %*% (I / N))
  ru <- sum(g * apply(Y[, 5, , c(1, 3)], 1, sum)); uu <- sum(g * apply(Y[, 1, , c(1, 3)], 1, sum)); ru / (ru + uu) })
out("annual FOI by age (per susceptible-year)", { N <- apply(Y[, , , c(1, 3)], 1, sum); I <- apply(Y[, 2:3, , c(1, 3)], 1, sum); P$q * as.vector(P$C_contact %*% (I / N)) })
out("D+F by age", apply(Y[, , , c(1, 3)], 1, sum))
out("X by age", apply(Y[, , , 4], 1, sum)); out("X share aged 60+", sum(Y[6, , , 4]) / sum(Y[, , , 4]))
out("J / (D+F)", sum(Y[, , , 2]) / sum(Y[, , , c(1, 3)]))
# sojourns (rates at age band 3, u state)
i <- 3; m <- P$mu[i] * P$smr_nonviraemic
out("mean time in D before arrest (y), bands 1..6", 1 / (P$c_first * P$lambda3 + P$mu * P$smr_nonviraemic + c(rep(.1, 5), 0)))
out("expected F episodes per entrant pi/(1-pi)", P$pi_recid / (1 - P$pi_recid))
out("mean F spell / J spell (y), band 3", c(1 / P$lambda3[i], 1 / P$lambda2[i]))
out("X death hazard u, by band", P$mu * P$smr_nonviraemic)
out("<20 band: mean residence (ageing 0.1) vs width-5 band", c(1 / (0.1 + P$c_first * P$lambda3[1]), "band 15-19 => ageing rate 0.2"))
# natural history: chronic NC at entry to band 2, untreated, no reinfection, X-like (no moves), with ageing
nh <- function(P, years, death = TRUE, k_from = 1) {
  w <- P$rho * c(P$r3_NC_CC, P$r3_CC_DC, P$r3_CC_HCC, P$r3_DC_HCC) + 1 - P$rho
  pc <- w * c(P$p_NC_CC, P$p_CC_DC, P$p_CC_HCC, P$p_DC_HCC)
  f <- function(t, x, p) { X <- matrix(x[1:24], 4, 6); dX <- 0 * X
    bg <- if (death) P$mu * P$smr_viraemic else 0 * P$mu; L <- c(0, 0, P$mu_DC, P$mu_HCC)
    out <- rbind(pc[1], pc[2] + pc[3], pc[4], 0)
    for (a in 1:6) { dX[, a] <- dX[, a] - (as.vector(out) + bg[a] + L) * X[, a]
      dX[2, a] <- dX[2, a] + pc[1] * X[1, a]; dX[3, a] <- dX[3, a] + pc[2] * X[2, a]; dX[4, a] <- dX[4, a] + pc[3] * X[2, a] + pc[4] * X[3, a] }
    dX[, 1:5] <- dX[, 1:5] - 0.1 * X[, 1:5]; dX[, 2:6] <- dX[, 2:6] + 0.1 * X[, 1:5]
    list(c(as.vector(dX), sum(L * rowSums(X)), pc[1] * sum(X[1, ]), (pc[3]) * sum(X[2, ]) + pc[4] * sum(X[3, ]))) }
  x0 <- matrix(0, 4, 6); x0[k_from, 2] <- 1
  s <- deSolve::lsoda(c(as.vector(x0), 0, 0, 0), c(0, years), f, rtol = 1e-9)
  s[nrow(s), 26:28] }
out("cum P(cirrhosis) at 20y from chronic NC, no death [Thein 2008: ~16%]", nh(e$params, 20, death = FALSE)[2])
out("cum P(cirrhosis) at 20y, with background death", nh(e$params, 20)[2])
out("cum liver deaths, cirrhosis, HCC by 30y from chronic NC age 20s", nh(e$params, 30))
out("lifetime (80y) liver death prob from chronic NC age 20s", nh(e$params, 80)[1])
out("cum HCC incidence 5y from CC (no death) [Fattovich 2004 untreated: 30%]", nh(e$params, 5, death = FALSE, k_from = 2)[3])
out("cum P(HCC) 5y from CC, other genotype only (rho=0), no death", nh(modifyList(e$params, list(rho = 0)), 5, death = FALSE, k_from = 2)[3])
w <- 0.78 * c(1.36, 1.36, 1.93, 1.93) + 0.22
out("effective chronic hazards NC>CC, CC>DC, CC>HCC, DC>HCC", w * c(.027, .039, .069, .069))
out("hazard equivalents -log(1-p) of 0.13, 0.43, 0.069", -log(1 - c(.13, .43, .069)))
out("prison start hazard -log(5e-5), F/X -log(0.01)", c(-log(5e-5), -log(.01)))
# tiny-seed burn-in: does the repository's own equilibrium criterion catch non-convergence?
y_low <- D0$y0; Yl <- array(y_low, c(6, 5, 4, 4)); Yl[, 1, 1, 1] <- Yl[, 1, 1, 1] + Yl[, 2, 1, 1] - 0.01; Yl[, 2, 1, 1] <- 0.01
zl <- eq_run(P, y0 = as.vector(Yl)); ce <- check_equilibrium(zl)
out("tiny seed: check_equilibrium pass / max_comp_log_ratio", c(ce$pass, ce$max_comp_log_ratio))
zs <- eq_run(P); ce2 <- check_equilibrium(zs); out("standard seed: pass / max_comp_log_ratio", c(ce2$pass, ce2$max_comp_log_ratio))
# a few posterior draws: X share and R0
dr <- read.csv(file.path(ROOT, "output/calibration/mcmc_reference/mcmc_draws.csv")); set.seed(7); rr <- dr[sample(nrow(dr), 5), paste0("theta", 1:13)]
for (r in 1:5) { Pd <- build(unlist(rr[r, ])); yd <- eq_run(Pd)[151, -1]; Pd0 <- Pd; Pd0$q <- 0; yd0 <- eq_run(Pd0, t_end = 400, save_every = 3650); yd0 <- yd0[nrow(yd0), -1]
  out(sprintf("draw %d: R0, X/(D+F+X), D+F, c_first", r), c(ngm_R(Pd, yd0), st_sum(yd, 4) / st_sum(yd, c(1, 3, 4)), st_sum(yd, c(1, 3)), Pd$c_first)) }
