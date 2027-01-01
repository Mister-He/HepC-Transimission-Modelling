# a4_ppc.R -- reviewer 4: proper posterior predictive checks (replicated data under the fitted
# observation model) from the stored 2015 age-level draws. Read-only.
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
a <- read.csv(file.path(ROOT, "output/calibration/mcmc_reference/model_prediction_2015_age_draws.csv"))
tg <- jsonlite::fromJSON(file.path(ROOT, "data/calibration_targets.json"))
pc <- read.csv(file.path(ROOT, "output/prison_2015_counts.csv"))
set.seed(1); y <- tg$seroprevalence; phi <- 100; P <- as.matrix(a[, paste0("p", 1:6)])
cat("n draws", nrow(a), "\n")
ppp <- sapply(1:6, function(i) { yr <- rbeta(nrow(P), P[, i]*phi, (1-P[, i])*phi); mean(yr >= y[i]) })
n <- pc$n_in_prison; nscr <- pc$screened
pbin <- sapply(1:6, function(i) { yr <- rbinom(nrow(P), n[i], P[, i]) / n[i]; mean(yr >= y[i]) })
out <- data.frame(age = tg$age_groups, target = round(y, 4), model_med = round(apply(P, 2, median), 4),
  q025 = round(apply(P, 2, quantile, .025), 4), q975 = round(apply(P, 2, quantile, .975), 4),
  n_target_denominator = n, positives_csv = pc$positive, screened_csv = nscr,
  pos_over_screened = round(pc$positive/nscr, 4),
  beta_sd_at_target = round(sqrt(y*(1-y)/(phi+1)), 4), binom_sd_at_target = round(sqrt(y*(1-y)/n), 4),
  info_ratio_binom_over_beta = round((phi+1)/n, 2)^-1,
  ppp_beta = round(ppp, 3), ppp_binomial_n = round(pbin, 3))
print(out)
FA <- as.matrix(a[, paste0("fa", 1:6)]); yo <- tg$first_arrests; N <- sum(yo)
dev <- function(yv, pr) { e <- sum(yv)*pr; 2*sum(ifelse(yv > 0, yv*log(yv/e), 0)) }
pc_comp <- mean(sapply(seq_len(nrow(FA)), function(k) { pr <- FA[k, ]/sum(FA[k, ]); yr <- rmultinom(1, N, pr)
  dev(yr, pr) >= dev(yo, pr) }))
cat("composition PPC p (multinomial deviance):", round(pc_comp, 3), "\n")
tot <- rowSums(FA); cat("total PPC P(NB rep <= 108):", round(mean(rnbinom(length(tot), size = 5, mu = tot) <= N), 3), "\n")
cat("total model/108 median:", round(median(tot)/N, 2), "\n")
cr <- a$community * exp(rnorm(nrow(a), 0, tg$community_pwid_log_sd))
cat("community PPC P(rep >= 11000):", round(mean(cr >= 11000), 3), "\n")
cat("NB(size 5) implied log-scale SD of total (sqrt(trigamma(5)+1/mu)) at mu=108:", round(sqrt(trigamma(5) + 1/108), 3),
    " vs community log SD", tg$community_pwid_log_sd, "\n")
cat("NB size 5 95% range at mu=108:", qnbinom(c(.025,.975), 5, mu = 108), "\n")
