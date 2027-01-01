# =============================================================================
# likelihood.R — likelihood, prior, parameter bounds and parameterisation for the six
# contact scales, the six entry scales and the first-arrest multiplier c used by every
# calibration method. The likelihood terms follow the targets' variant (targets.R); the
# model-side variant setting (relapse_rate) is already in base_params (variant_params()).
# =============================================================================

N_THETA <- 13L
IDX_CONTACT <- 1:6; IDX_ENTRY <- 7:12; IDX_C <- 13L
EPS <- 1e-10
EQ_PENALTY_FACTOR <- 1e6
BOUND_PENALTY_FACTOR <- 1e6
CONTACT_LO <- rep(0.01, 6); CONTACT_HI <- rep(1000, 6)
# theta7-12 = log entry scales: entry into D_i = s_i * setup.R beta_i (CNB 2015 new drug abusers_i x
# the age-specific share who inject). s_i >= 1 (user decision: these counts are a lower bound on
# entry into injecting). Kept with the D + F + X = 11,000 target and the fitted first-arrest total
# (22 Dec 2026), which pull entry down so the lower bound may bind: active_bounds() reports it in
# the calibration outputs.
ENTRY_LO <- rep(1, 6); ENTRY_HI <- rep(100, 6)
# theta13 = log c: first arrest lambda1_i = c * lambda3_i. c >= 0.5 (user decision: first arrest
# at least half the re-arrest rate).
C_LO <- 0.5; C_HI <- 100
THETA_LO <- log(c(CONTACT_LO, ENTRY_LO, C_LO)); THETA_HI <- log(c(CONTACT_HI, ENTRY_HI, C_HI))

# Fixed prior, shared by Nelder-Mead (posterior mode), the reference MCMC and the MCMC SBC. It does not
# depend on the data: independent Normal on theta, truncated to the bounds.
# - theta1-6 (log contact scales relative to setup.R's C_contact): Normal(0, 1.5); 95% range
#   of a scale 0.05-19.
# - theta7-12 (log entry scales): Normal(0, 2.5) truncated at 0, i.e. half-normal; median scale
#   5.4, 95% below 134 (so the 1-100 bounds bind first). Widened from SD 1 on 2026-12-21 (user
#   decision) because beta now counts only the share who inject (about 108/yr rather than 1,127/yr),
#   so the community PWID target, not the prior, sets the entry scale.
# - theta13 (log c): Normal(0, 0.5), centred on first arrest as fast as re-arrest.
PRIOR_MEAN <- rep(0, N_THETA)
PRIOR_SD <- c(rep(1.5, 6), rep(2.5, 6), 0.5)
# Variant prior on log c (technical audit IDN-01: c is prior-determined): targets$prior_c_sd and
# targets$prior_c_mean replace the defaults when the loaded targets carry them (variant cprior).
prior_sd <- function() { s <- PRIOR_SD
  if (exists("targets", inherits = TRUE) && !is.null(targets$prior_c_sd)) s[IDX_C] <- targets$prior_c_sd; s }
prior_mean <- function() { m <- PRIOR_MEAN
  if (exists("targets", inherits = TRUE) && !is.null(targets$prior_c_mean)) m[IDX_C] <- targets$prior_c_mean; m }
prior_spec <- function() list(mean = prior_mean(), sd = prior_sd(), lo = THETA_LO, hi = THETA_HI)
nlp <- function(theta) 0.5 * sum(((theta - prior_mean()) / prior_sd())^2)  # -log prior + const

within_bounds <- function(theta) all(theta >= THETA_LO & theta <= THETA_HI)

# Names of the parameters within 1e-3 (log scale) of a bound; "" when none. The lower
# entry-scale bound (s_i >= 1, user decision) can bind now that the community target is smaller.
active_bounds <- function(theta, tol = 1e-3) {
  nm <- c(paste0("contact", 1:6), paste0("entry", 1:6), "c")
  paste(c(sprintf("%s_lo", nm[theta - THETA_LO < tol]), sprintf("%s_hi", nm[THETA_HI - theta < tol])),
        collapse = ";")
}

# First simulation error of this process, written once to stderr (COD-03).
.first_error <- new.env()
log_first_error <- function(e) {
  if (is.null(.first_error$msg)) {
    .first_error$msg <- conditionMessage(e)
    message("[simulate_theta] first simulation error in process ", Sys.getpid(), ": ", .first_error$msg)
  }
  invisible(NULL)
}
# Negative mass set to zero by sim.cpp must stay negligible (technical audit NUM-02, MAT-11).
CLIP_TOL <- 1e-6
check_clipped <- function(out, tol = CLIP_TOL) {
  s <- attr(out, "max_clipped_share")
  if (!is.null(s) && is.finite(s) && s > tol) stop(sprintf("clipped negative mass share %.3g > %g", s, tol))
  invisible(TRUE)
}

bound_barrier <- function(theta) sum(pmax(THETA_LO - theta, 0)^2 + pmax(theta - THETA_HI, 0)^2)

build_params <- function(theta, base_params) {
  stopifnot(length(theta) == N_THETA)
  pm <- base_params
  pm$C_contact <- base_params$C_contact * exp(theta[IDX_CONTACT])
  pm$beta <- base_params$beta * exp(theta[IDX_ENTRY])
  pm$c_first <- exp(theta[IDX_C])
  pm
}

# Likelihood terms (targets in data/calibration_targets.json, resolved for the variant by
# read_targets()):
# - seroprevalence: each age group's observed value y_i is Beta(p_i * phi, (1 - p_i) * phi)
#   around the model value p_i, with fixed precision phi (variance p(1 - p) / (phi + 1));
# - first arrests: the AGE COMPOSITION of the proxy first-arrest counts (CNB 2015 new drug abusers
#   x the age-specific share who inject, rounded) is multinomial, conditional on their total, with
#   probabilities equal to the model's D -> J flow shares c * lambda3_i * D_i / sum. In mode
#   "composition_and_total" (main, 22 Dec 2026) the total (108 since 23 Dec 2026; was 105) is also fitted: negative binomial,
#   mean = model total, size first_arrests_nb_size = 5 (an assumption: CV >= 0.45 allows for the
#   proxy's injecting share and arrest under-ascertainment). Mode "composition" (sensitivity
#   total_unfitted) is the former likelihood;
# - community PWID: log(estimate) is Normal around log(model D + F + X), SD from the 95% interval
#   (main: Teo 2019 NSUM 2017, 11,000; quaye3470: Quaye 2023 NSUM 2019, 3,470);
# - burden (variant "burden" only; UNVERIFIED target): log(3,855) is Normal around log(model chronic
#   viraemic D + J + F + X), SD burden_chronic_viraemic_log_sd = 0.5. Otherwise 0 and the number is
#   a posterior predictive check only.
nll_prev <- function(p_hat) {
  p <- pmin(pmax(p_hat, EPS), 1 - EPS); phi <- targets$beta_precision
  -sum(dbeta(targets$seroprevalence, p * phi, (1 - p) * phi, log = TRUE))
}
nll_fa_composition <- function(m) {
  m <- pmax(m, EPS)
  -dmultinom(targets$first_arrests, prob = m / sum(m), log = TRUE)
}
nll_fa_total <- function(m) {
  if (targets$first_arrests_mode != "composition_and_total") return(0)
  -dnbinom(sum(targets$first_arrests), size = targets$first_arrests_nb_size, mu = max(sum(m), EPS), log = TRUE)
}
nll_first_arrests <- function(m) nll_fa_composition(m) + nll_fa_total(m)
nll_community <- function(m)
  -dnorm(log(targets$community_pwid), log(max(m, EPS)), targets$community_pwid_log_sd, log = TRUE)
nll_burden <- function(v) {
  if (!isTRUE(targets$burden_term)) return(0)
  -dnorm(log(targets$burden_chronic_viraemic), log(max(v, EPS)), targets$burden_chronic_viraemic_log_sd, log = TRUE)
}
# - prison antibody-positive stock (variant jcount only; technical audit DAT-01/CAL-01): one-sided
#   log-normal, 0 when model antibody-positive J (a, c, t, r) >= j_antibody_positive_min (1,165
#   recorded among the 3,367 screened, a lower bound on the stock), otherwise
#   0.5 * (log(min / model) / sd)^2. Otherwise 0.
nll_jcount <- function(m) {
  if (is.null(targets$j_antibody_positive_min) || is.null(m)) return(0)
  z <- log(targets$j_antibody_positive_min / max(m, EPS)) / targets$j_antibody_positive_log_sd
  if (z <= 0) 0 else 0.5 * z^2
}
nll_targets <- function(cs)
  nll_prev(cs$p_sero) + nll_first_arrests(cs$first_arrests) + nll_community(cs$community_pwid) +
    nll_burden(cs$chronic_viraemic) + nll_jcount(cs$j_antibody_positive)

# One synthetic dataset for the MCMC SBC, drawn from the same likelihood as nll_targets():
# x = noise-free summaries (6 seroprevalences, 6 first arrests, community, chronic viraemic).
# The NB total is redrawn while 0 because read_targets() needs a positive total (negligible
# truncation at model totals near 100). Draw order is fixed so a seed reproduces old datasets.
synthetic_targets <- function(base, x) {
  phi <- base$beta_precision; fa <- x[7:12]
  tg <- base; tg$seroprevalence <- rbeta(6, x[1:6] * phi, (1 - x[1:6]) * phi)
  n <- sum(base$first_arrests)
  if (base$first_arrests_mode == "composition_and_total")
    repeat { n <- rnbinom(1, size = base$first_arrests_nb_size, mu = sum(fa)); if (n > 0) break }
  tg$first_arrests <- as.vector(rmultinom(1, n, fa / sum(fa)))
  tg$community_pwid <- x[[13]] * exp(rnorm(1, 0, base$community_pwid_log_sd))
  if (base$burden_term)
    tg$burden_chronic_viraemic <- x[[14]] * exp(rnorm(1, 0, base$burden_chronic_viraemic_log_sd))
  tg
}

# Finite, positive model summaries (otherwise the parameter set is outside the support).
summary_ok <- function(out, cs) {
  s <- J_summary_final(out)
  all(is.finite(s$N_hat)) && all(s$N_hat > 0) && all(is.finite(cs$p_sero)) &&
    all(is.finite(cs$first_arrests)) && is.finite(cs$community_pwid) && cs$community_pwid > 0 &&
    (!isTRUE(targets$burden_term) || is.finite(cs$chronic_viraemic) && cs$chronic_viraemic > 0)
}

# One 2015 snapshot for theta, shared by Nelder-Mead, the MCMC and the MCMC SBC: list(cs = target
# summaries, eq = equilibrium check, NULL if the check errors), or NULL when the simulation fails
# or its summaries are not finite and positive (outside the support).
simulate_theta <- function(theta, base_params, data) {
  pm <- tryCatch(build_params(theta, base_params), error = function(e) NULL)
  # A failed simulation is outside the support; the first error message per process is logged
  # (technical audit COD-03) so a coding error cannot pass silently as -Inf.
  out <- if (!is.null(pm)) tryCatch(run_sim(pm, data), error = function(e) { log_first_error(e); NULL })
  if (is.null(out) || nrow(out) < 2) return(NULL)
  # Clipped mass above tolerance: outside the support here (logged); scenarios stop instead.
  if (!tryCatch(check_clipped(out), error = function(e) { log_first_error(e); FALSE })) return(NULL)
  cs <- calib_summary(out, pm)
  if (!summary_ok(out, cs)) return(NULL)
  list(cs = cs, eq = tryCatch(check_equilibrium(out), error = function(e) NULL))
}

# Nelder-Mead objective: negative log posterior (likelihood + prior), so the best fit is the
# posterior mode; failed equilibrium adds a large penalty.
make_objective <- function(base_params, data) {
  function(theta) {
    if (!within_bounds(theta)) return(1e12 + BOUND_PENALTY_FACTOR * bound_barrier(theta))
    r <- simulate_theta(theta, base_params, data)
    if (is.null(r) || is.null(r$eq)) return(1e12)
    nll_targets(r$cs) + nlp(theta) + if (r$eq$pass) 0 else EQ_PENALTY_FACTOR * r$eq$violation
  }
}

# Stop if a stored Nelder-Mead fit no longer matches the current model: the parameters must equal
# setup.R's (with the fit's own variant applied: relapse_rate, 0 for fits made before it existed)
# and re-simulating the best fit must reproduce its stored seroprevalence, which catches changes
# to sim.cpp as well as to setup.R.
check_fit_current <- function(fit, base_params, data) {
  expected <- variant_params(base_params, fit$targets %||% list())
  stored <- fit$base_params; stored$relapse_rate <- stored$relapse_rate %||% 0
  stopifnot("fit made with different setup.R parameters" =
              isTRUE(all.equal(stored[sort(names(stored))], expected[sort(names(expected))])))
  d <- data; d$dt <- fit$data$dt; d <- equilibrium_data(d)  # the fit's own step, whatever the caller uses
  p <- J_summary_final(run_sim(build_params(fit$best$theta, expected), d))$p_sero
  stopifnot("fit made with a different model (sim.cpp)" =
              isTRUE(all.equal(p, fit$predictions$seroprevalence_hat, tolerance = 1e-8)))
  invisible(TRUE)
}
