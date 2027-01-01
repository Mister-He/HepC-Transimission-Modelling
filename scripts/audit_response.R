#!/usr/bin/env Rscript
# =============================================================================
# audit_response.R — derived analyses answering the 30 Dec 2026 technical audit
# (review/technical_audit/), from saved outputs only (no simulation). Writes CSVs to
# output/scenarios_2026_audit/ (see its README.md). Parts whose inputs do not exist yet are skipped
# with a message, so the script can be rerun as the batch logs/audit_refits_20261231.sh finishes.
#   ppc_replicated.csv        replicated-data posterior predictive checks of the 2015 targets, main
#                             fit and every refit (CAL-06): Beta seroprevalence, multinomial
#                             first-arrest composition (deviance), NB total, log-normal community
#   contrast_relative.csv     F25 - F75 contrast in points and relative to the acquisitions or
#                             liver deaths remaining under prison only, both histories (SCN-03)
#   contrast_cumulative.csv   cumulative acquisitions and liver deaths, F25 minus F75, 2026-2030 and
#                             2026-2050, absolute events (SCN-11, UNC-06)
#   distance_to_threshold.csv 2030 reduction minus the WHO threshold (pp), median and 95% range, and
#                             the share of draws meeting it with its Monte Carlo SE (UNC-03, UNC-05)
#   refit_summary.csv         every refit: 2015 fit, injecting-career diagnostics at the posterior
#                             mode, MCMC diagnostics, headline contrasts and target attainment
#   run_summary.csv           the same contrasts for the main-posterior audit runs (PSA, psi_DC = 1,
#                             screened-share starts, attendance, background care)
#   psa_input_rank_correlation.csv  Spearman correlation of each PSA input with key outcomes (E6)
#   reference_case_summary.csv     reference case (2019, hospital care 0.5, reassignment) on every posterior:
#                             contrasts at 1,000/5,000/8,000, smallest attainment at >=5,000 with N and MCSE,
#                             cumulative events, Gamma and ratio of ratios against a 2026 start with hospital care (V2-01)
#   reference_case_attainment.csv  per run and allocation: joint, acquisition-only and liver-only attainment, gaps
# Run from the repository root: Rscript scripts/audit_response.R
# =============================================================================
suppressMessages(library(data.table))
ROOT <- normalizePath(".", mustWork = TRUE)
OUT <- file.path(ROOT, "output/scenarios_2026_audit"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
SIZES <- c(600, 1000, 2000, 5000, 8000)
tg_all <- jsonlite::fromJSON(file.path(ROOT, "data/calibration_targets.json"))
q3 <- function(x) { x <- x[is.finite(x)]; c(median = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975))) }
fmt3 <- function(v, d = 1) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), v[1], v[2], v[3])
scen_dir <- function(s) file.path(ROOT, paste0("output/scenarios_2026", s))
exists_run <- function(s) file.exists(file.path(scen_dir(s), "scenario_2030_draws.csv"))

# ---- 1. Replicated-data posterior predictive checks (CAL-06) ---------------------------------------
fits <- c("main", "quaye3470", "share_cambodia", "share_kajang", "total_unfitted", "burden", "relapse032", "relapse10",
          "pi060", "pi085", "u20_6", "cess10", "cess20", "liver", "cprior", "revised", "jcount", "disp")
fit_dir <- function(v) file.path(ROOT, "output/calibration", if (v == "main") "mcmc_reference" else file.path(paste0("sens_", v), "mcmc"))
resolve_targets <- function(v) { x <- tg_all; for (nm in names(x$variants[[v]])) x[[nm]] <- x$variants[[v]][[nm]]; x }
ppc <- rbindlist(lapply(fits, function(v) {
  set.seed(20261231)  # per fit, so p-values do not depend on which other fits exist
  f <- file.path(fit_dir(v), "model_prediction_2015_age_draws.csv")
  if (!file.exists(f)) { message("ppc: missing ", f); return(NULL) }
  a <- fread(f); a <- a[equilibrium_pass == 1]; tg <- resolve_targets(v); n <- nrow(a)
  P <- as.matrix(a[, paste0("p", 1:6), with = FALSE]); FA <- as.matrix(a[, paste0("fa", 1:6), with = FALSE])
  phi <- tg$beta_precision; y <- tg$seroprevalence; yo <- tg$first_arrests; N <- sum(yo)
  two <- function(rep, obs) { p <- mean(rep >= obs); min(1, 2 * min(p, 1 - p + mean(rep == obs))) }
  sero <- sapply(1:6, function(i) two(rbeta(n, P[, i] * phi, (1 - P[, i]) * phi), y[i]))
  dev <- function(yv, pr) { e <- sum(yv) * pr; 2 * sum(ifelse(yv > 0, yv * log(yv / e), 0)) }
  comp <- mean(sapply(seq_len(n), function(k) { pr <- FA[k, ] / sum(FA[k, ]); dev(rmultinom(1, N, pr), pr) >= dev(yo, pr) }))
  size <- if (tg$first_arrests_mode == "composition_and_total") tg$first_arrests_nb_size else NA
  tot <- if (is.na(size)) NA else two(rnbinom(n, size = size, mu = rowSums(FA)), N)
  comm <- two(a$community * exp(rnorm(n, 0, tg$community_pwid_log_sd)), tg$community_pwid)
  data.table(variant = v, draws = n, target = c(paste0("seroprevalence_", tg$age_groups), "first_arrest_composition",
             "first_arrest_total", "community_pwid"), observed = c(y, NA, N, tg$community_pwid),
             model_median = c(apply(P, 2, median), NA, median(rowSums(FA)), median(a$community)),
             ppp = c(sero, comp, tot, comm),
             note = c(rep("two-sided, Beta(p phi, (1-p) phi)", 6), "P(deviance_rep >= deviance_obs), multinomial",
                      if (is.na(size)) "not fitted" else paste0("two-sided, NB size ", size), "two-sided, log-normal"))
}))
fwrite(ppc, file.path(OUT, "ppc_replicated.csv"))

# ---- 2. Allocation contrasts on the points, residual and absolute scales (SCN-03, SCN-11, UNC-06) ----
endpoint <- function(s) { d <- fread(file.path(scen_dir(s), "scenario_2030_draws.csv")); d[, key := paste(seed, draw)]; d }
contrast_rows <- function(s, label) {
  d <- endpoint(s); w <- function(col) dcast(d, key ~ scenario_id, value.var = col)
  I <- w("incidence_reduction"); M <- w("mortality_reduction")
  rbindlist(lapply(SIZES, function(n) {
    a <- sprintf("S%d_F25", n); b <- sprintf("S%d_F75", n)
    rI <- 1 - I$J_only; rM <- 1 - M$J_only  # share of 2015 events remaining in 2030 under prison only
    rbind(data.table(run = label, capacity = n, outcome = "acquisitions", scale = c("points", "share_of_prison_only_residual"),
                     t(sapply(list(100 * (I[[a]] - I[[b]]), (I[[a]] - I[[b]]) / rI), q3))),
          data.table(run = label, capacity = n, outcome = "liver_deaths", scale = c("points", "share_of_prison_only_residual"),
                     t(sapply(list(100 * (M[[a]] - M[[b]]), (M[[a]] - M[[b]]) / rM), q3))))
  }))
}
rel <- rbindlist(lapply(list(c("", "2026"), c("_j2019", "2019")), function(x) if (exists_run(x[1])) contrast_rows(x[1], x[2])))
fwrite(rel, file.path(OUT, "contrast_relative.csv"))

cum_cols <- c("seed", "draw", "scenario_id", paste0(rep(c("new_infections_2026_", "liver_deaths_2026_"), 2), rep(c(2030, 2050), each = 2)))
cum <- rbindlist(lapply(list(c("", "2026"), c("_j2019", "2019")), function(x) {
  f <- file.path(scen_dir(x[1]), "scenario_cumulative_draws.csv")
  if (!file.exists(f)) { message("cumulative: missing ", f); return(NULL) }
  d <- fread(f, select = cum_cols)[scenario_id %in% c("J_only", sprintf("S%d_F%d", rep(SIZES, 2), rep(c(25, 75), each = 5)))]
  d[, key := paste(seed, draw)]
  rbindlist(lapply(SIZES, function(n) rbindlist(lapply(c(2030, 2050), function(h) {
    w <- function(col) dcast(d, key ~ scenario_id, value.var = col)
    inf <- w(paste0("new_infections_2026_", h)); ld <- w(paste0("liver_deaths_2026_", h))
    a <- sprintf("S%d_F25", n); b <- sprintf("S%d_F75", n)
    data.table(run = x[2], capacity = n, horizon = paste0("2026-", h),
               outcome = c("acquisitions_F25_minus_F75", "liver_deaths_F25_minus_F75", "acquisitions_prison_only", "liver_deaths_prison_only"),
               t(sapply(list(inf[[a]] - inf[[b]], ld[[a]] - ld[[b]], inf$J_only, ld$J_only), q3)))
  }))))
}))
fwrite(cum, file.path(OUT, "contrast_cumulative.csv"))

# ---- 3. Distance to the WHO thresholds and Monte Carlo error of shares (UNC-03, UNC-05) ---------------
dist <- rbindlist(lapply(list(c("", "2026"), c("_j2019", "2019")), function(x) {
  if (!exists_run(x[1])) return(NULL); d <- endpoint(x[1])
  d[, .(run = x[2], draws = .N,
        incidence_gap_pp_median = median(100 * (incidence_reduction - .8)), incidence_gap_pp_lo = quantile(100 * (incidence_reduction - .8), .025),
        incidence_gap_pp_hi = quantile(100 * (incidence_reduction - .8), .975),
        mortality_gap_pp_median = median(100 * (mortality_reduction - .65)), mortality_gap_pp_lo = quantile(100 * (mortality_reduction - .65), .025),
        mortality_gap_pp_hi = quantile(100 * (mortality_reduction - .65), .975),
        joint_share = mean(who_joint_pass), joint_share_mcse = sqrt(mean(who_joint_pass) * (1 - mean(who_joint_pass)) / .N)),
    by = scenario_id][scenario_id %in% c("J_only", sprintf("S%d_F%d", rep(SIZES, 3), rep(c(25, 50, 75), each = 5)), "SInf")]
}))
fwrite(dist, file.path(OUT, "distance_to_threshold.csv"))

# ---- 4. Headline contrasts of any run (used for refits and audit runs) --------------------------------
run_contrasts <- function(s) {
  d <- endpoint(s); w <- function(col) dcast(d, key ~ scenario_id, value.var = col)
  I <- w("incidence_reduction"); M <- w("mortality_reduction"); P <- d[, .(joint = mean(who_joint_pass)), by = scenario_id]
  pj <- function(id) { v <- P[scenario_id == id, joint]; if (length(v)) 100 * v else NA_real_ }
  list(draws = nrow(I), I = I, M = M,
       row = data.table(draws = nrow(I), prison_only_acq_reduction = fmt3(100 * q3(I$J_only)),
                        prison_only_ld_reduction = fmt3(100 * q3(M$J_only)),
                        S1000_contrast_acq_pp = fmt3(100 * q3(I$S1000_F25 - I$S1000_F75), 1),
                        S1000_contrast_ld_pp = fmt3(100 * q3(M$S1000_F25 - M$S1000_F75), 1),
                        S8000_F25_both_pct = pj("S8000_F25"), SInf_both_pct = pj("SInf"),
                        SInf_ld_reduction = fmt3(100 * q3(M$SInf))))
}
gamma_row <- function(c26, c19) {  # 2019 minus 2026 history, paired by (seed, draw)
  k <- intersect(c26$I$key, c19$I$key); g <- function(X, Y, a, b) { X <- X[match(k, X$key)]; Y <- Y[match(k, Y$key)]
    100 * ((Y[[a]] - Y[[b]]) - (X[[a]] - X[[b]])) }
  r <- function(X, Y, a, b) { X <- X[match(k, X$key)]; Y <- Y[match(k, Y$key)]  # remaining acquisitions F25/F75, 2019 over 2026
    ((1 - Y[[a]]) / (1 - Y[[b]])) / ((1 - X[[a]]) / (1 - X[[b]])) }
  data.table(gamma_S1000_acq_pp = fmt3(q3(g(c26$I, c19$I, "S1000_F25", "S1000_F75"))),
             gamma_S1000_ld_pp = fmt3(q3(g(c26$M, c19$M, "S1000_F25", "S1000_F75"))),
             ratio_of_ratios_S1000_acq = fmt3(q3(r(c26$I, c19$I, "S1000_F25", "S1000_F75")), 2))
}

# ---- 5. Refits: 2015 fit, injecting career, diagnostics, contrasts -------------------------------------
suppressMessages({ old <- setwd(file.path(ROOT, "scripts/model")); e <- new.env(); sys.source("setup.R", e); setwd(old) })
source(file.path(ROOT, "scripts/calibration/targets.R"))
career <- function(v) {  # at the posterior mode: per age band, D entrants' chance of arrest before death or cessation
  f <- file.path(ROOT, "output/calibration", if (v == "main") "r_20261223_dfx11000" else file.path(paste0("sens_", v), "nm"), "fit.rds")
  if (!file.exists(f)) return(data.table(p_arrest_before_exit_D = NA_real_, mean_years_injecting_D = NA_real_))
  fit <- readRDS(f); bp <- fit$base_params; cfirst <- exp(fit$best$theta[13])
  ar <- bp$age_rate %||% rep(0.1, 5); cess <- bp$cessation_rate %||% 0
  l1 <- cfirst * bp$lambda3; out <- bp$mu * bp$smr_nonviraemic + cess
  w <- bp$beta * exp(fit$best$theta[7:12])  # entry weights by age
  data.table(p_arrest_before_exit_D = sum(w * l1 / (l1 + out)) / sum(w),
             mean_years_injecting_D = sum(w / (l1 + out)) / sum(w), cessation_rate = cess)
}
refits <- rbindlist(lapply(fits, function(v) {
  dg <- file.path(fit_dir(v), "mcmc_diagnostics.csv"); pr <- file.path(fit_dir(v), "model_prediction_2015_draws.csv")
  if (!file.exists(pr)) return(NULL)
  p <- fread(pr); d <- if (file.exists(dg)) fread(dg)[subset == "all_retained"] else NULL
  s <- if (v == "main") "" else paste0("_", v)
  base <- data.table(variant = v, draws_2015 = nrow(p),
    community_DFX = fmt3(q3(p$community_pwid_DFX), 0), current_DF = fmt3(q3(p$population_D + p$population_F), 0),
    X_share_pct = fmt3(100 * q3(p$population_X / p$community_pwid_DFX)), prison_J = fmt3(q3(p$population_J), 0),
    antibody_positive_J = if ("antibody_positive_J" %in% names(p)) fmt3(q3(p$antibody_positive_J), 0) else NA_character_,
    first_arrests = fmt3(q3(p$first_arrests_total), 0), liver_deaths_2015 = fmt3(q3(p$liver_deaths_per_year)),
    max_rhat = if (is.null(d)) NA else max(d$rhat), min_ess_bulk = if (is.null(d)) NA else min(d$ess_bulk))
  base <- cbind(base, career(v))
  c26 <- if (exists_run(s)) run_contrasts(s); c19 <- if (exists_run(paste0(s, "_j2019"))) run_contrasts(paste0(s, "_j2019"))
  if (v == "main" && is.null(c19) && exists_run("_j2019")) c19 <- run_contrasts("_j2019")
  cbind(base, if (!is.null(c26)) setnames(copy(c26$row), function(x) paste0(x, "_2026")),
        if (!is.null(c19)) setnames(copy(c19$row), function(x) paste0(x, "_2019")),
        if (!is.null(c26) && !is.null(c19)) gamma_row(c26, c19))
}), fill = TRUE)
fwrite(refits, file.path(OUT, "refit_summary.csv"))

# ---- 6. Main-posterior audit runs -------------------------------------------------------------------
runs <- list(c("main", "", "_j2019"), c("psa", "_audit/psa", "_audit/psa_j2019"), c("psi_DC 1", "_audit/psidc1", NA),
             c("screened-share starts", "_audit/screened", "_audit/screened_j2019"), c("attendance 0.7 + X outreach", "_audit/attend070", NA),
             c("background care 0.5 (counted)", "_audit/bgcare_p050", "_audit/bgcare_p050_j2019"))
rs <- rbindlist(lapply(runs, function(r) {
  if (!exists_run(r[2])) { message("run: missing ", r[2]); return(NULL) }
  c26 <- run_contrasts(r[2]); c19 <- if (!is.na(r[3]) && exists_run(r[3])) run_contrasts(r[3])
  bg <- NULL
  f <- file.path(scen_dir(r[2]), "scenario_cumulative_summary.csv")
  if (grepl("bgcare", r[2]) && file.exists(f)) { x <- fread(f)
    bg <- data.table(background_courses_2026_2050_J_only = x[scenario_id == "J_only", background_courses_2026_2050],
                     background_cost_disc_2026_2050_J_only_sgd_m = x[scenario_id == "J_only", discounted_background_cost_sgd_2026_2050] / 1e6) }
  cbind(data.table(run = r[1]), setnames(copy(c26$row), function(x) paste0(x, "_2026")),
        if (!is.null(c19)) setnames(copy(c19$row), function(x) paste0(x, "_2019")), if (!is.null(c19)) gamma_row(c26, c19), bg)
}), fill = TRUE)
fwrite(rs, file.path(OUT, "run_summary.csv"))

# ---- 7. PSA: which fixed inputs drive the outcomes (E6) -----------------------------------------------
pf <- file.path(scen_dir("_audit/psa"), "psa_inputs.csv")
if (file.exists(pf) && exists_run("_audit/psa")) {
  inp <- fread(pf); inp[, key := paste(seed, draw)]; cc <- run_contrasts("_audit/psa")
  y <- data.table(id = cc$I$key, contrast_S1000_acq = cc$I$S1000_F25 - cc$I$S1000_F75,
                  contrast_S1000_ld = cc$M$S1000_F25 - cc$M$S1000_F75, SInf_ld_reduction = cc$M$SInf,
                  S8000_F25_ld_reduction = cc$M$S8000_F25)
  setnames(y, "id", "key")  # data.table(key = ...) would set a sort key, not a column
  m <- merge(inp, y, by = "key"); xs <- setdiff(names(inp), c("seed", "draw", "key"))
  xs <- xs[vapply(xs, function(x) sd(m[[x]]) > 0, logical(1))]
  rc <- rbindlist(lapply(xs, function(x) data.table(input = x, t(sapply(names(y)[-1], function(o)
    cor(m[[x]], m[[o]], method = "spearman"))))))
  fwrite(rc[order(-abs(SInf_ld_reduction))], file.path(OUT, "psa_input_rank_correlation.csv"))
} else message("psa: not yet run")
# ---- 8. Identifiability: posterior contraction against the truncated prior, and correlations (IDN-*) ----
source(file.path(ROOT, "scripts/calibration/likelihood.R"))
trunc_sd <- function(m, s, lo, hi) { x <- seq(lo, hi, length.out = 20001); w <- dnorm(x, m, s); w <- w / sum(w)
  mu <- sum(w * x); sqrt(sum(w * (x - mu)^2)) }
nm <- c(paste0("contact", 1:6), paste0("entry", 1:6), "c")
idn <- rbindlist(lapply(c("main", fits[-1]), function(v) {
  f <- file.path(fit_dir(v), "mcmc_draws.csv"); if (!file.exists(f)) return(NULL)
  th <- as.matrix(fread(f, select = paste0("theta", 1:13)))
  csd <- if (v == "cprior") 1.5 else 0.5
  psd <- mapply(trunc_sd, PRIOR_MEAN, c(PRIOR_SD[1:12], csd), THETA_LO, THETA_HI)
  data.table(variant = v, parameter = nm, posterior_median = apply(th, 2, median), posterior_sd = apply(th, 2, sd),
             prior_sd_truncated = psd, contraction = 1 - apply(th, 2, sd) / psd)
}))
fwrite(idn, file.path(OUT, "identifiability_contraction.csv"))
f <- file.path(fit_dir("main"), "mcmc_draws.csv")
if (file.exists(f)) { cr <- cor(as.matrix(fread(f, select = paste0("theta", 1:13)))); dimnames(cr) <- list(nm, nm)
  ut <- which(upper.tri(cr), arr.ind = TRUE)
  fwrite(data.table(a = nm[ut[, 1]], b = nm[ut[, 2]], correlation = cr[ut])[order(-abs(correlation))][1:20],
         file.path(OUT, "identifiability_top_correlations.csv")) }
# ---- 9. Reference case (2019 history, hospital care 0.5 from 2018, reassignment) on every posterior (V2-01) ----
# Runs from logs/ref_case_20270101.sh: <v>_ref (2019) and <v>_bg (2026 start, for Gamma). Main = scenarios_2026_bgcare.
ref_dirs <- function(v) switch(v, main = c("_bgcare/p050_j2019", "_bgcare/p050"), psa = c("_audit/psa_ref", "_audit/psa_bg"),
                               c(paste0("_", v, "_ref"), paste0("_", v, "_bg")))
ATT <- c("J_only", sprintf("S%d_F%d_sp", rep(c(2000, 5000, 8000), each = 3), c(25, 50, 75)), "SInf")
cumw <- function(s, col) { c <- fread(file.path(scen_dir(s), "scenario_cumulative_draws.csv")); c[, key := paste(seed, draw)]
  dcast(c, key ~ scenario_id, value.var = col) }
ref_att <- list()
ref <- rbindlist(lapply(c("main", setdiff(fits[-1], c("quaye3470", "share_cambodia", "share_kajang", "total_unfitted", "burden", "u20_6")), "psa"), function(v) {
  s <- ref_dirs(v); if (!exists_run(s[1])) { message("reference case: missing ", s[1]); return(NULL) }
  d <- endpoint(s[1]); w <- function(col) dcast(d, key ~ scenario_id, value.var = col)
  I <- w("incidence_reduction"); M <- w("mortality_reduction"); N <- nrow(I)
  ct <- function(X, a, b) fmt3(100 * q3(X[[a]] - X[[b]]), 1)
  a <- d[scenario_id %in% ATT, .(N = .N, joint_k = sum(who_joint_pass), joint_pct = 100 * mean(who_joint_pass),
         joint_mcse_pct = 100 * sqrt(mean(who_joint_pass) * (1 - mean(who_joint_pass)) / .N),
         acq_pass_pct = 100 * mean(who_incidence_pass), ld_pass_pct = 100 * mean(who_mortality_pass),
         ld_gap_pp = fmt3(100 * q3(mortality_reduction - .65)), acq_gap_pp = fmt3(100 * q3(incidence_reduction - .8))), by = scenario_id]
  ref_att[[v]] <<- cbind(variant = v, a)
  big <- a[grepl("^S(5000|8000)_", scenario_id)][which.min(joint_pct)]
  L30 <- cumw(s[1], "liver_deaths_2026_2030"); L50 <- cumw(s[1], "liver_deaths_2026_2050")
  N30 <- cumw(s[1], "new_infections_2026_2030"); N50 <- cumw(s[1], "new_infections_2026_2050")
  row <- data.table(variant = v, draws = N,
    S1000_contrast_acq_pp = ct(I, "S1000_F25_sp", "S1000_F75_sp"), S1000_contrast_ld_pp = ct(M, "S1000_F25_sp", "S1000_F75_sp"),
    S5000_sp_contrast_acq_pp = ct(I, "S5000_F25_sp", "S5000_F75_sp"), S5000_sp_contrast_ld_pp = ct(M, "S5000_F25_sp", "S5000_F75_sp"),
    S8000_sp_contrast_acq_pp = ct(I, "S8000_F25_sp", "S8000_F75_sp"), S8000_sp_contrast_ld_pp = ct(M, "S8000_F25_sp", "S8000_F75_sp"),
    min_joint_5000plus = sprintf("%s: %d/%d (%.1f%%, MCSE %.1f)", big$scenario_id, big$joint_k, big$N, big$joint_pct, big$joint_mcse_pct),
    S1000_ld_fewer_2026_2030 = fmt3(q3(L30$S1000_F75_sp - L30$S1000_F25_sp)), S1000_ld_fewer_2026_2050 = fmt3(q3(L50$S1000_F75_sp - L50$S1000_F25_sp)),
    S1000_acq_more_2026_2030 = fmt3(q3(N30$S1000_F25_sp - N30$S1000_F75_sp), 0), S1000_acq_more_2026_2050 = fmt3(q3(N50$S1000_F25_sp - N50$S1000_F75_sp), 0))
  if (exists_run(s[2])) { cb <- run_contrasts(s[2]); cr <- run_contrasts(s[1])
    gr <- gamma_row(cb, cr); row <- cbind(row, setnames(gr, function(x) paste0(x, "_ref"))) }
  row
}), fill = TRUE)
if (nrow(ref)) { fwrite(ref, file.path(OUT, "reference_case_summary.csv"))
  fwrite(rbindlist(ref_att), file.path(OUT, "reference_case_attainment.csv")) }
cat("Wrote derived audit tables to", OUT, "\n")
