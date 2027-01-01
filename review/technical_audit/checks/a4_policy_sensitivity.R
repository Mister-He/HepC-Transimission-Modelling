# a4_policy_sensitivity.R -- reviewer 4: how the 2030 policy contrasts (S1000 F25 vs F75) move with
# prior-dominated log c and the common population scale. Read-only.
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
d <- read.csv(file.path(ROOT, "output/calibration/mcmc_reference/mcmc_draws.csv")); X <- as.matrix(d[, paste0("theta", 1:13)])
set.seed(20261005); rowsS <- sample.int(nrow(d), 2000)
s <- read.csv(file.path(ROOT, "output/scenarios_2026/scenario_2030_draws.csv"))
w <- function(id, v) { z <- s[s$scenario_id == id, ]; z[order(z$draw), v] }
dinc <- w("S1000_F25", "incidence_reduction") - w("S1000_F75", "incidence_reduction")
dmort <- w("S1000_F75", "mortality_reduction") - w("S1000_F25", "mortality_reduction")
XS <- X[rowsS, ]; lc <- XS[, 13]; sc <- rowMeans(XS[, 7:12])
# sanity: does the join reproduce the stored parameter columns? (scenario file has no thetas; check summary instead)
summ <- read.csv(file.path(ROOT, "output/scenarios_2026/scenario_2030_summary.csv"))
cat("stored summary row S1000_F25 incidence median:", summ$incidence_reduction_median[summ$scenario_id=="S1000_F25"] %||% NA, "\n")
for (v in list(list("dinc", dinc), list("dmort", dmort))) {
  m <- lm(v[[2]] ~ lc + sc); cf <- coef(m)
  cat(v[[1]], ": slope per unit log c", round(cf[2]*100, 2), "pts; x prior SD 0.5 =", round(cf[2]*50, 2),
      "pts; slope per unit log scale", round(cf[3]*100, 2), "pts; x log(11000/3470)=", round(cf[3]*log(11000/3470)*100, 2), "pts; R2", round(summary(m)$r.squared, 3), "\n") }
q <- quantile(lc, c(.1, .9)); cat("dinc median for log c <q10 / >q90:", round(median(dinc[lc < q[1]])*100, 1), round(median(dinc[lc > q[2]])*100, 1), "pts\n")
