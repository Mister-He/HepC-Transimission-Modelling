#!/usr/bin/env Rscript
# =============================================================================
# rearrest_profile.R — profile fits of the re-arrest cure model (rearrest_rate.stan) with the
# share who return to injecting (pi) held fixed, for the pi060 / pi085 refits (second-round review
# R2-5: lambda3 is estimated conditional on pi, so a refit that changes pi needs its own lambda3).
#
# Rebuilds the re-arrest intervals exactly as scripts/model/preprocess.R does, from
# output/cleaned_data.rds (record-level, restricted: never leaves this machine). A free-pi fit is
# run first as a check: it must reproduce setup.R (pi_recid 0.724, lambda3) to 3 significant figures.
# Writes aggregates only:
#   output/rearrest_profile_pi.csv  — pi, lambda3 (posterior mean of exp(log_lambda), as
#     update_rate_params.R), log likelihood at those means, and the cumulative re-arrest share at
#     1, 2 and 5 years implied by the fit against the Kaplan-Meier estimate from the records.
# Usage: Rscript scripts/model/rearrest_profile.R [--root .] [--pi 0.6,0.85]
# =============================================================================

suppressPackageStartupMessages({ library(cmdstanr) })
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) { i <- match(name, args); if (is.na(i)) default else args[i + 1] }
ROOT <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
PIS <- as.numeric(strsplit(arg("--pi", "0.6,0.85"), ",")[[1]])
setwd(ROOT)

data <- readRDS("output/cleaned_data.rds")
data$t_injail <- data$t_injail / 365.25  # preprocess.R converts to years before the rate fits

# --- identical to preprocess.R (Lexis split and re-arrest intervals) ---
ageint <- c(0, 2:6) * 10
n_age <- length(ageint)
split_by_age <- function(t_tot, age_s, obs) {
  idx <- findInterval(age_s, ageint); pieces <- list()
  repeat {
    act <- which(t_tot > 0 & idx <= n_age)
    if (!length(act)) break
    last <- idx[act] == n_age
    t0 <- ifelse(last, t_tot[act],
                 pmin(t_tot[act], ageint[pmin(idx[act] + 1, n_age)] - pmax(age_s[act], ageint[idx[act]])))
    event <- ifelse(last | t0 >= t_tot[act], obs[act], 0)
    pieces[[length(pieces) + 1]] <- data.frame(row = act, step = length(pieces) + 1, age = idx[act],
                                               t = t0, event = event)
    idx[act] <- idx[act] + 1; t_tot[act] <- t_tot[act] - t0
  }
  out <- do.call(rbind, pieces)
  out[order(out$row, out$step), ]
}
cutoff <- as.Date("2017-12-31")
by_id <- split(seq_len(nrow(data)), factor(data$IDENTIFER, levels = unique(data$IDENTIFER)))
gaps <- do.call(rbind, lapply(by_id, function(ix) {
  if (length(ix) < 2) return(NULL)
  k <- ix[-1]; p <- ix[-length(ix)]
  data.frame(t = as.numeric(data$start[k] - data$end[p]) / 365.25,
             age_rel = data$adm_age[p] + data$t_injail[p], rearrest = 1, idx = seq_along(k))
}))
tails <- do.call(rbind, lapply(by_id, function(ix) {
  l <- ix[length(ix)]
  if (is.na(data$end[l]) || data$end[l] >= cutoff) return(NULL)
  data.frame(t = as.numeric(cutoff - data$end[l]) / 365.25,
             age_rel = data$adm_age[l] + data$t_injail[l], rearrest = 0, idx = length(ix))
}))
gaps$id <- rep(names(by_id), vapply(by_id, function(ix) max(0, length(ix) - 1), 1))
tails$id <- names(by_id)[vapply(by_id, function(ix) { l <- ix[length(ix)]
  !is.na(data$end[l]) && data$end[l] < cutoff }, TRUE)]
rd <- rbind(gaps, tails)
rd <- rd[order(match(rd$id, names(by_id)), rd$idx), ]
pieces <- split_by_age(rd$t, rd$age_rel, rd$rearrest)
stopifnot(all(seq_len(nrow(rd)) %in% pieces$row))
t_mat <- matrix(0, nrow(rd), n_age); t_mat[cbind(pieces$row, round(pieces$age))] <- pieces$t
age_r <- cbind(tapply(pieces$age, pieces$row, min), tapply(pieces$age, pieces$row, max))

# PRECOMPILED_HEADERS=false: the CmdStan header cache can go stale after an OS update.
model <- cmdstan_model("scripts/model/rearrest_rate.stan", cpp_options = list(PRECOMPILED_HEADERS = "false"))
fit_one <- function(fix, p) {
  f <- model$sample(data = list(n_age = n_age, N = nrow(rd), t = t_mat, age_r = age_r, event = rd$rearrest,
                                fix_pi = fix, pi_fixed = p),
                    seed = 114514, chains = 4, iter_warmup = 1000, iter_sampling = 4000,
                    parallel_chains = 4, refresh = 0, show_messages = FALSE)
  d <- f$draws(c("pi", "log_lambda"), format = "draws_matrix")
  lam <- colMeans(exp(d[, grep("^log_lambda", colnames(d))]))
  list(pi = mean(d[, "pi"]), lambda = unname(lam),
       rhat = max(f$summary(c("pi", "log_lambda"))$rhat, na.rm = TRUE))
}
loglik <- function(p, lam) {
  h <- as.vector(t_mat %*% lam)  # dot product over the age bands crossed (bands outside age_r are 0)
  last <- lam[age_r[, 2]]
  sum(ifelse(rd$rearrest == 1, log(p) + log(last) - h, log(1 - p + p * exp(-h))))
}
# Implied cumulative re-arrest by year y after release, averaged over all release intervals
# (ages advance through the bands), and the Kaplan-Meier estimate from the same intervals.
implied <- function(p, lam, y) {
  pc <- split_by_age(rep(y, nrow(rd)), rd$age_rel, rep(0, nrow(rd)))
  H <- tapply(pc$t * lam[round(pc$age)], pc$row, sum)
  mean(p * (1 - exp(-H)))
}
km <- function(y) {
  o <- order(rd$t); tt <- rd$t[o]; ev <- rd$rearrest[o]
  n <- length(tt); at_risk <- n - seq_len(n) + 1
  s <- cumprod(ifelse(ev == 1, 1 - 1 / at_risk, 1))
  1 - (if (any(tt <= y)) s[max(which(tt <= y))] else 1)
}

res <- list()
for (cfg in c(list(c(0, NA)), lapply(PIS, function(p) c(1, p)))) {
  r <- fit_one(cfg[1], if (is.na(cfg[2])) 0.5 else cfg[2])
  res[[length(res) + 1]] <- data.frame(
    pi_mode = if (cfg[1] == 0) "estimated" else "fixed", pi = signif(r$pi, 3),
    t(setNames(signif(r$lambda, 3), paste0("lambda3_", 1:6))),
    loglik = round(loglik(r$pi, r$lambda), 1), max_rhat = round(r$rhat, 4),
    implied_1y = round(implied(r$pi, r$lambda, 1), 4), observed_1y = round(km(1), 4),
    implied_2y = round(implied(r$pi, r$lambda, 2), 4), observed_2y = round(km(2), 4),
    implied_5y = round(implied(r$pi, r$lambda, 5), 4), observed_5y = round(km(5), 4))
  print(res[[length(res)]])
}
out <- do.call(rbind, res)
free <- out[out$pi_mode == "estimated", ]
if (abs(free$pi - 0.724) > 0.001)
  warning("free-pi fit gives pi = ", free$pi, ", not setup.R's 0.724: check the reconstruction")
write.csv(out, "output/rearrest_profile_pi.csv", row.names = FALSE)
cat("written output/rearrest_profile_pi.csv\n")
