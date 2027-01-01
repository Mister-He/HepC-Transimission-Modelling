# a4_posterior_geometry.R -- reviewer 4 (statistical inference). READ-ONLY on research files.
# Posterior correlation, eigen-structure, prior-to-posterior contraction, joins to 2015
# predictions and 2030 scenario draws. Writes only to review/technical_audit/checks/a4_*.
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
OUT <- file.path(ROOT, "review/technical_audit/checks")
d <- read.csv(file.path(ROOT, "output/calibration/mcmc_reference/mcmc_draws.csv"))
TH <- paste0("theta", 1:13)
X <- as.matrix(d[, TH])
nm <- c(paste0("contact_", c("u20","20s","30s","40s","50s","60p")), paste0("entry_", c("u20","20s","30s","40s","50s","60p")), "log_c")
colnames(X) <- nm
lo <- log(c(rep(0.01,6), rep(1,6), 0.5)); hi <- log(c(rep(1000,6), rep(100,6), 100))
psd <- c(rep(1.5,6), rep(2.5,6), 0.5)
# truncated-normal prior moments (mean 0)
tn <- function(s, a, b) { al <- a/s; be <- b/s; Z <- pnorm(be)-pnorm(al)
  m <- s*(dnorm(al)-dnorm(be))/Z
  v <- s^2*(1 + (al*dnorm(al)-be*dnorm(be))/Z - ((dnorm(al)-dnorm(be))/Z)^2); c(m, v) }
pm <- t(mapply(tn, psd, lo, hi))
prior_sd_tr <- sqrt(pm[,2])
post_sd <- apply(X, 2, sd)
q <- apply(X, 2, quantile, c(.025,.5,.975))
contr <- data.frame(param = nm, prior_mean_tr = pm[,1], prior_sd_tr = prior_sd_tr,
  post_median = q[2,], post_q025 = q[1,], post_q975 = q[3,], post_sd = post_sd,
  sd_ratio = post_sd/prior_sd_tr, contraction = 1 - post_sd^2/prior_sd_tr^2,
  z_shift = (colMeans(X) - pm[,1])/prior_sd_tr)
write.csv(contr, file.path(OUT, "a4_contraction.csv"), row.names = FALSE)
print(contr, digits = 3)

R <- cor(X); write.csv(round(R, 3), file.path(OUT, "a4_posterior_correlation.csv"))
cat("\nLargest |correlations|:\n")
ut <- which(upper.tri(R), arr.ind = TRUE); o <- order(-abs(R[ut]))
print(data.frame(a = nm[ut[o,1]], b = nm[ut[o,2]], r = round(R[ut][o],3))[1:15,])

# eigen-structure in prior-standardised coordinates: eigenvalues of posterior cov / prior var
Z <- sweep(X, 2, prior_sd_tr, "/")
E <- eigen(cov(Z), symmetric = TRUE)
cat("\nEigenvalues of posterior cov in prior-SD units (1 = no information):\n"); print(round(E$values, 4))
ev <- data.frame(k = 1:13, eigenvalue = E$values, sd_ratio = sqrt(E$values), round(t(E$vectors), 3))
names(ev)[-(1:3)] <- nm
write.csv(ev, file.path(OUT, "a4_eigen_prior_units.csv"), row.names = FALSE)
cat("Effective number of data-informed directions (sum 1 - lambda, lambda<1):", round(sum(pmax(0, 1 - E$values)), 2), "\n")
E2 <- eigen(cor(X), symmetric = TRUE); cat("Eigenvalues of posterior correlation:\n"); print(round(E2$values, 4))
cat("Condition number of posterior covariance (raw theta):", signif(kappa(cov(X), exact = TRUE), 3), "\n")

# chain-level: per-chain medians in posterior SD units, lp
cat("\nPer-chain mean lp:\n"); print(tapply(d$lp, d$chain, mean))
cat("Max |chain median - pooled median|/sd over params:\n")
print(round(sapply(nm, function(p) max(abs(tapply(X[,p], d$chain, median) - median(X[,p])))/sd(X[,p])), 3))
# first vs second half within chain
h <- d$iteration <= 20000
cat("first-half vs second-half mean diff / sd:\n"); print(round((colMeans(X[h,]) - colMeans(X[!h,]))/post_sd, 3))

# derived combinations
cat("\nCombos: sd of mean entry log-scale, and of mean entry + log_c (first-arrest scale):\n")
me <- rowMeans(X[, 7:12]); print(c(sd_mean_entry = sd(me), sd_entry_plus_c = sd(me + X[,13]), cor_meanentry_c = cor(me, X[,13])))

# ---- join 2015 predictions (predict_2015_posterior.R: set.seed(20261011); sample.int(nrow, 4000)) ----
set.seed(20261011); rows15 <- sample.int(nrow(d), 4000)
p15 <- read.csv(file.path(ROOT, "output/calibration/mcmc_reference/model_prediction_2015_draws.csv"))
J <- cbind(X[rows15, ], p15)
outs <- c("community_pwid_DFX","first_arrests_total","population_J","antibody_positive_J","liver_deaths_per_year","chronic_viraemic_ever_PWID")
cat("\nCorrelation of 2015 outputs with parameters (rows15 join):\n")
print(round(cor(J[, nm], log(J[, outs])), 2))
cat("log first arrests vs mean entry + log c:", round(cor(log(J$first_arrests_total), rowMeans(J[,7:12]) + J$log_c), 3), "\n")
cat("log DFX vs mean entry:", round(cor(log(J$community_pwid_DFX), rowMeans(J[,7:12])), 3), "\n")
cat("cor(log DFX, log FA):", round(cor(log(J$community_pwid_DFX), log(J$first_arrests_total)), 3), "\n")
cat("ratio FA/108 quantiles:"); print(round(quantile(J$first_arrests_total/108, c(.025,.5,.975)), 2))
cat("P(NB size 5, mu=FA) of y<=108 at posterior median FA:", round(pnbinom(108, size = 5, mu = median(J$first_arrests_total)), 3), "\n")
cat("posterior predictive p-value P(y_rep <= 108):", round(mean(pnbinom(108, size=5, mu=J$first_arrests_total)), 3), "\n")
cat("prison ratio J/8725:"); print(round(quantile(J$population_J/8725, c(.025,.5,.975)), 3))
cat("P(antibody_positive_J >= 1165):", mean(J$antibody_positive_J >= 1165), "\n")
cat("P(liver deaths in 35-60):", mean(J$liver_deaths_per_year >= 35 & J$liver_deaths_per_year <= 60), "\n")

# ---- join scenario draws (scenarios_2026.R: set.seed(20261005); sample.int(nrow, 2000)) ----
set.seed(20261005); rowsS <- sample.int(nrow(d), 2000)
s <- read.csv(file.path(ROOT, "output/scenarios_2026/scenario_2030_draws.csv"))
w <- function(id, v) { z <- s[s$scenario_id == id, ]; z[order(z$draw), v] }
dinc <- w("S1000_F25", "incidence_reduction") - w("S1000_F75", "incidence_reduction")
dmort <- w("S1000_F75", "mortality_reduction") - w("S1000_F25", "mortality_reduction")
jinc <- w("J_only", "incidence_reduction")
Y <- data.frame(dinc = dinc, dmort = dmort, jinc = jinc)
XS <- X[rowsS, ]
cat("\n2030 policy contrasts S1000 F25 vs F75 (2000 draws): quantiles\n")
print(round(sapply(Y, quantile, c(.025,.5,.975)), 4))
cat("Monte Carlo SE of medians (approx 1.253*sd/sqrt(n)):"); print(round(sapply(Y, function(v) 1.253*sd(v)/sqrt(length(v))), 5))
r2 <- sapply(Y, function(v) summary(lm(v ~ XS))$r.squared)
cat("R^2 of contrasts on 13 params (linear):"); print(round(r2, 3))
cat("Correlation of contrasts with params:\n"); print(round(cor(XS, as.matrix(Y)), 2))
# split-by-key-parameter halves: does the contrast depend on weakly identified params?
for (p in c("contact_50s","contact_60p","entry_60p","log_c")) {
  hi_ <- XS[, p] > median(XS[, p])
  cat(p, ": median dinc low/high half", round(median(dinc[!hi_]),4), round(median(dinc[hi_]),4),
      " dmort", round(median(dmort[!hi_]),4), round(median(dmort[hi_]),4), "\n") }
save(contr, R, E, file = file.path(OUT, "a4_posterior_geometry.RData"))
