# =============================================================================
# model_metrics.R — J-stratum summaries (model prison size, seroprevalence, viraemic
# prevalence) at the 2015 snapshot, the count targets (first arrests by age, community PWID =
# D + F + X), the burden summaries (chronic viraemic D + J + F + X, HCC and liver deaths per year;
# posterior predictive checks, or a likelihood term in the "burden" variant) and fit metrics
# against all calibration targets.
# =============================================================================

idx <- function(s, k, h, i)
  s * 4 * 5 * 6 + (k - 1) * 5 * 6 + h * 6 + i + 2L

# Columns of the run output (time is column 1) for strata s, HCV states h, liver stages k and ages
# i (0-5), age varying fastest, then h, k and s. Callers' sums depend on this order; keep it.
state_cols <- function(s, h = 0:4, k = 1:4, i = 0:5) {
  g <- expand.grid(i = i, h = h, k = k, s = s)
  idx(g$s, g$k, g$h, g$i)
}

J_summary_at <- function(out, row) {
  age     <- seq_along(targets$age_groups)
  N       <- vapply(age, function(i) sum(out[row, state_cols(1, 0:4, i = i - 1L)]), numeric(1))
  sero    <- vapply(age, function(i) sum(out[row, state_cols(1, 1:4, i = i - 1L)]), numeric(1))
  viremic <- vapply(age, function(i) sum(out[row, state_cols(1, 1:3, i = i - 1L)]), numeric(1))
  data.frame(age_group = targets$age_groups,
  	     N_hat     = N,
             p_sero    = sero / N,
             p_viremic = viremic / N)
}

# Viraemic (states a, c, t) share of all PWID (D, J, F, X; every stage and age) at a row.
# Reported only: mortality is set per state, so the share varies over time.
viraemic_share <- function(out, row = nrow(out)) {
  y <- out[row, 2:481]
  h <- outer((0:3) * 30, (1:3) * 6, `+`)
  sum(y[as.vector(outer(0:3 * 120, outer(as.vector(h), 1:6, `+`), `+`))]) / sum(y)
}

summary_row <- function(out, time = tail(out[, 1], 1))
  which.min(abs(out[, 1] - time))

J_summary_final <- function(out) J_summary_at(out, summary_row(out))

# Calibration summaries at a row (default: the final, 2015, row):
# - p_sero: J seroprevalence by age;
# - first_arrests: D -> J flow per year by age, c_first * lambda3_i * D_i (pm = the run's params);
# - community_pwid: D + F + X, all ages (everyone not in prison who has injected; the 2019 NSUM
#   estimate counts people who injected, not only those injecting now; 22 Dec 2026). Entry is
#   constant and nobody in the community is treated before 2019 in any analysis, so the 2015
#   equilibrium value also stands for the 2017/2019 survey years (J from 2019 is a prison-only
#   sensitivity);
# - chronic_viraemic: c + t in D + J + F + X (acute a excluded), for the Chaillon 2021 comparison;
# - hcc_deaths, liver_deaths: HCC (and DC + HCC) deaths per year, as event_rates() counts them; NA
#   when pm lacks the liver mortality rates (unit tests).
calib_summary <- function(out, pm, row = summary_row(out)) {
  age <- seq_along(targets$age_groups)
  D <- vapply(age, function(i) sum(out[row, state_cols(0, i = i - 1L)]), numeric(1))
  y <- out[row, comp$pos + 1L]
  hcc <- if (is.null(pm$mu_HCC)) NA_real_ else sum(y * liver_death_rates(pm) * (comp$k == 4))
  list(p_sero = J_summary_at(out, row)$p_sero,
       first_arrests = pm$c_first * pm$lambda3 * D,
       community_pwid = sum(out[row, state_cols(c(0, 2, 3))]),
       chronic_viraemic = sum(out[row, state_cols(0:3, 2:3)]),
       j_antibody_positive = sum(out[row, state_cols(1, 1:4)]),
       hcc_deaths = hcc,
       liver_deaths = if (is.null(pm$mu_HCC)) NA_real_ else sum(y * liver_death_rates(pm)))
}

fit_metrics <- function(cs) {
  p <- cs$p_sero; y <- targets$seroprevalence
  data.frame(
    prevalence_rmse = sqrt(mean((p - y)^2)),
    prevalence_max_abs_err = max(abs(p - y)),
    first_arrest_share_max_abs_err = max(abs(cs$first_arrests / sum(cs$first_arrests) -
                                               targets$first_arrests / sum(targets$first_arrests))),
    first_arrests_total = sum(cs$first_arrests),
    first_arrests_total_target = sum(targets$first_arrests),
    community_pwid = cs$community_pwid,
    chronic_viraemic = cs$chronic_viraemic,
    hcc_deaths = cs$hcc_deaths,
    liver_deaths = cs$liver_deaths,
    nll_prev = nll_prev(p),
    nll_first_arrests = nll_first_arrests(cs$first_arrests),
    nll_first_arrests_composition = nll_fa_composition(cs$first_arrests),
    nll_first_arrests_total = nll_fa_total(cs$first_arrests),
    nll_community = nll_community(cs$community_pwid),
    nll_burden = nll_burden(cs$chronic_viraemic),
    j_antibody_positive = cs$j_antibody_positive,
    nll_jcount = if (exists("nll_jcount")) nll_jcount(cs$j_antibody_positive) else 0
  )
}

# Used by scenarios_2026.R; tests/integration/test_sim_and_pipeline.R checks the deaths against sim.cpp.
# Compartment table (position in the 480-state vector), built once for event_rates().
comp <- expand.grid(age = 0:5, h = 0:4, k = 1:4, s = 0:3)
comp$pos <- idx(comp$s, comp$k, comp$h, comp$age) - 1L
inj <- comp$s %in% c(0, 2)  # D and F inject
age_ind <- outer(comp$age, 0:5, "==") + 0

# New infections (u, r -> a in D and F) and HCV deaths per year, as sim.cpp computes them, at each
# row of Y (rows = times, columns = the 480 states).
event_rates <- function(Y, pm) {
  Y <- Y[, comp$pos, drop = FALSE]
  active <- Y %*% (age_ind * inj)
  infectious <- Y %*% (age_ind * (inj & comp$h %in% 1:2))
  share <- ifelse(active > 0, infectious / active, 0)
  gam <- t(pm$q * (pm$C_contact %*% t(share)))  # force of infection by age
  sus <- inj & comp$h %in% c(0, 4)
  inc <- gam[, comp$age + 1, drop = FALSE] * Y * rep(sus, each = nrow(Y))
  # HCV deaths for the WHO target (mortality, fx_mortality): liver deaths in DC/HCC only, the
  # deaths from HCV-related cirrhosis and liver cancer that the WHO indicator counts.
  # hcv_mortality (secondary) adds the extrahepatic excess of viraemic people (a, c, t),
  # mu * (smr_viraemic - smr_nonviraemic).
  liver <- liver_death_rates(pm)
  excess <- ifelse(comp$h %in% 1:3, pm$mu[comp$age + 1] * (pm$smr_viraemic - pm$smr_nonviraemic), 0)
  cbind(incidence = rowSums(inc), mortality = as.vector(Y %*% liver),
        fx_incidence = rowSums(inc[, comp$s == 2, drop = FALSE]), fx_mortality = as.vector(Y %*% (liver * (comp$s >= 2))),
        hcv_mortality = as.vector(Y %*% (liver + excess)))
}

# Per-compartment liver death rate (comp order): DC and HCC only; psi applies after SVR only (r),
# not during treatment (t).
liver_death_rates <- function(pm) {
  cured <- comp$h == 4
  ifelse(comp$k == 3, pm$mu_DC * ifelse(cured, pm$psi_DC, 1),
         ifelse(comp$k == 4, pm$mu_HCC * ifelse(cured, pm$psi_HCC, 1), 0))
}

# Instantaneous rates at one state.
rate_components <- function(state, time, pm) event_rates(matrix(as.numeric(state), 1), pm)[1, ]

# Events summed over a run's output z (time in column 1), trapezoid rule over the stored rows.
annual_events <- function(z, pm) {
  r <- event_rates(z[, 2:481, drop = FALSE], pm)
  colSums((head(r, -1) + tail(r, -1)) * diff(z[, 1]) / 2)
}
