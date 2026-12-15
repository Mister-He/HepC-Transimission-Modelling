# =============================================================================
# tests/integration/test_sim_and_pipeline.R — integration tests for the 480-compartment simulator
# (compilation, flows, reinfection, treatment, entry, thinning) and calibration wiring.
# =============================================================================

args0 <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", args0[grepl("^--file=", args0)])
root <- normalizePath(file.path(dirname(normalizePath(file_arg)), "..", ".."))
source(file.path(root, "tests", "helper.R"))
suppressMessages({ library(Rcpp); library(RcppArmadillo) })

old <- setwd(file.path(root, "scripts", "model"))
e <- new.env(parent = globalenv()); sys.source("setup.R", e); setwd(old)
if (!exists("run_sim", envir = globalenv(), inherits = FALSE))
  Rcpp::sourceCpp(file.path(root, "scripts", "model", "sim.cpp"))
run_sim <- get("run_sim", envir = globalenv(), inherits = FALSE)
for (f in c("targets.R", "model_metrics.R", "equilibrium.R", "likelihood.R"))
  sys.source(file.path(root, "scripts", "calibration", f), envir = environment())
targets <- read_targets(file.path(root, "data", "calibration_targets.json"))

short_data <- e$data; short_data$t_end <- 0.1; short_data$dt <- 1 / 365
out <- run_sim(e$params, short_data)
check_equal(dim(out)[2], 481, "simulator returns time plus 480 states")
check_true(all(is.finite(out)) && all(out[, -1] >= -1e-8),
           "short simulation has finite non-negative compartments")
check_true(all(J_summary_at(out, nrow(out))$p_sero >= 0 &
               J_summary_at(out, nrow(out))$p_sero <= 1),
           "J seroprevalence remains in [0,1]")

# First arrest: run_sim moves D to J at c_first * lambda3.
fa_data <- short_data; fa_data$t_end <- 1; fa_data$y0 <- rep(0, 480); fa_data$y0[idx(0, 1, 0, 2) - 1L] <- 100
fa <- modifyList(e$params, list(q = 0, beta = rep(0, 6)))
fa1 <- run_sim(fa, fa_data); fa2 <- run_sim(modifyList(fa, list(c_first = 2 * fa$c_first)), fa_data)
check_true(fa2[nrow(fa2), idx(0, 1, 0, 2)] < fa1[nrow(fa1), idx(0, 1, 0, 2)] &&
             fa2[nrow(fa2), idx(1, 1, 0, 2)] > fa1[nrow(fa1), idx(1, 1, 0, 2)],
           "doubling c_first moves more of D into J")
check_equal(fa1[nrow(fa1), idx(0, 1, 0, 2)], 100 * exp(-(fa$c_first * fa$lambda3[3] + fa$mu[3] * fa$smr_nonviraemic + 0.1)),
            tol = 1e-4, "D leaves at c * lambda3 + mu * SMR + ageing")
check_error(run_sim(modifyList(fa, list(c_first = -1)), fa_data), "a negative c_first is rejected")
# PWID mortality: in J (no injecting, no release, no progression) an uninfected person leaves
# at mu * smr_nonviraemic + ageing and a chronic one at mu * smr_viraemic + ageing.
md <- fa_data; md$y0 <- rep(0, 480); md$y0[idx(1, 1, 0, 2) - 1L] <- 100; md$y0[idx(1, 1, 2, 3) - 1L] <- 100
mp <- modifyList(fa, list(lambda2 = rep(0, 6), p_NC_CC = 0, mu = rep(0.01, 6)))
mo <- run_sim(mp, md); last <- nrow(mo)
check_equal(c(mo[last, idx(1, 1, 0, 2)], mo[last, idx(1, 1, 2, 3)]),
            100 * exp(-0.01 * c(mp$smr_nonviraemic, mp$smr_viraemic) - 0.1),
            tol = 1e-4, "J deaths follow mu * SMR by viraemic status")
check_true(mp$smr_viraemic > mp$smr_nonviraemic, "viraemic people die faster than non-viraemic")
# HCV deaths (liver + extrahepatic, rate_components, R) must match sim.cpp's mortality: in X
# (no infection, no exits) the population falls at total deaths, which are the HCV deaths plus
# mu * smr_nonviraemic for everyone. One tiny step, so the fall is the instantaneous death rate.
xd <- fa_data; xd$dt <- 1e-6; xd$t_end <- 1e-6; xd$y0 <- rep(0, 480)
xd$y0[idx(3, rep(1:4, each = 30), rep(rep(0:4, each = 6), 4), rep(0:5, 20)) - 1L] <- 10
x1 <- run_sim(fa, xd)
total_deaths <- -(sum(x1[2, -1]) - sum(xd$y0)) / xd$dt
background <- sum(10 * 20 * fa$mu * fa$smr_nonviraemic)
check_equal(rate_components(xd$y0, 0, fa)[["hcv_mortality"]], total_deaths - background, tol = 1e-5,
            "rate_components HCV deaths (liver + extrahepatic) match the sim.cpp mortality terms")
# Yearly counts (annual_events) integrate the same rates over the run: a constant state gives
# rate x duration, and a falling population gives fewer deaths than the start-of-year rate.
ys <- runif(480) * 100
check_equal(annual_events(rbind(c(0, ys), c(0.5, ys), c(2, ys)), e$params), 2 * rate_components(ys, 0, e$params),
            tol = 1e-12, "annual_events of a constant state is rate x duration")
xd$t_end <- 1; xd$dt <- 1 / 365; x1 <- run_sim(fa, xd)  # daily steps; dt 1e-6 over a year needs ~4 GB
check_true(annual_events(x1, fa)[["mortality"]] < rate_components(xd$y0, 0, fa)[["mortality"]],
           "annual_events counts deaths over the year, below the start rate as people die")

simulate_seed <- function(state, scale = 1) {
  d <- short_data; d$y0 <- rep(0, 480)
  d$y0[idx(0, 1, state, 2) - 1L] <- 100 * scale
  run_sim(e$params, d)
}
a_out <- simulate_seed(1)
t_out <- simulate_seed(3)
check_true(a_out[nrow(a_out), idx(0, 1, 4, 2)] > 0,
           "acute infection flows to recovered")
check_true(t_out[nrow(t_out), idx(0, 1, 4, 2)] > 0,
           "treatment flows to recovered through SVR12")

# Age-specific treatment eligibility uses both bounds: with ages 20--39
# enabled, the 20--29 compartment recovers while the 40--49 compartment does
# not receive the treatment flow.
age_data <- short_data; age_data$y0 <- rep(0, 480); age_data$y0[idx(0, 1, 2, 1) - 1L] <- 100
age_data$y0[idx(0, 1, 2, 3) - 1L] <- 100
age_params <- e$params
age_params$q <- 0; age_params$beta <- rep(0, 6)
age_params$p_NC_CC <- 0; age_params$tau <- rep(1, 4); age_params$tau_stratum <- rep(1, 4)
age_params$tau_min_age <- 2; age_params$tau_max_age <- 3
age_params$tau_by_stratum <- as.vector(t(outer(age_params$tau_stratum, age_params$tau)))
age_out <- run_sim(age_params, age_data)
check_true(age_out[nrow(age_out), idx(0, 1, 4, 1)] > 0,
           "lower eligible age receives treatment")
check_true(age_out[nrow(age_out), idx(0, 1, 4, 3)] < 1e-3,
           "upper age bound excludes older compartment")
recovered_stage <- short_data; recovered_stage$y0 <- rep(0, 480)
recovered_stage$y0[idx(0, 2, 4, 2) - 1L] <- 100
stage_out <- run_sim(e$params, recovered_stage)
check_true(stage_out[nrow(stage_out), idx(0, 3, 4, 2)] > 0 &&
             stage_out[nrow(stage_out), idx(0, 4, 4, 2)] > 0,
           "recovered post-SVR progression enters later stages")

# Add an infectious active PWID and verify recovered people can be reinfected.
reinfection <- short_data; reinfection$y0 <- rep(0, 480)
reinfection$y0[idx(0, 1, 4, 2) - 1L] <- 100
reinfection$y0[idx(0, 1, 1, 2) - 1L] <- 100
reinfection_params <- e$params; reinfection_params$q <- 1
reinfection_params$C_contact <- matrix(100, 6, 6)
reinf_out <- run_sim(reinfection_params, reinfection)
recovered_only <- reinfection; recovered_only$y0[idx(0, 1, 1, 2) - 1L] <- 0
reinf_base <- run_sim(reinfection_params, recovered_only)
check_true(reinf_out[nrow(reinf_out), idx(0, 1, 1, 2)] >
             reinf_base[nrow(reinf_base), idx(0, 1, 1, 2)],
           "recovered people are susceptible to reinfection")

# save_every stores every k-th step plus the last one, with the same values as the full output.
thin_data <- short_data; thin_data$t_end <- 1
full <- run_sim(e$params, thin_data); thin_data$save_every <- 100L; thin <- run_sim(e$params, thin_data)
check_equal(thin, full[c(1, seq(101, nrow(full), 100), nrow(full)), ], tol = 0, "save_every keeps every k-th row and the last row unchanged")

# Entry is beta in every year: one year of entry adds the same people in 2016 (t 150) and 2025
# (t 159), and nothing else enters.
entry_data <- e$data; entry_data$y0 <- rep(0, 480)
entry_params <- modifyList(e$params, list(q = 0, beta = c(100, rep(0, 5))))
one_year <- function(t0) { entry_data$t_start <- t0; entry_data$t_end <- t0 + 1
  out <- run_sim(entry_params, entry_data); sum(out[nrow(out), 2:481]) }
check_true(one_year(150) > 99 && one_year(150) <= 100, "one year of entry adds beta people (minus a few deaths)")
check_equal(one_year(159), one_year(150), tol = 1e-12, "entry is the same in every projection year")

# Event-located annual quotas: F and X stop independently; existing courses
# finish after the cap, and restarting the solver resets the annual counter.
cap_data <- e$data; cap_data$t_start <- 160; cap_data$t_end <- 161
cap_data$y0 <- rep(0,480)
for (s in 1:3) cap_data$y0[idx(s,1,2,2)-1L] <- 100
cap_data$treatment_capacity <- c(Inf,Inf,5,10)
cap_pm <- e$params; cap_pm$q <- 0; cap_pm$beta <- rep(0,6)
cap_pm$lambda2 <- cap_pm$lambda3 <- rep(0,6)
cap_pm$tau_by_stratum <- c(rep(0,4),rep(10,12))
cap_pm$tau_min_age <- 1; cap_pm$tau_max_age <- 6
cap_out <- run_sim(cap_pm,cap_data)
cap_events <- cap_out[nrow(cap_out),482:493]
check_true(abs(cap_events[3]-5)<1e-6 && abs(cap_events[4]-10)<1e-6 &&
             cap_events[2]>10,"F/X independent quotas stop exactly; J continues")
check_true(cap_events[7]>0 && cap_events[8]>0 &&
             cap_events[11]>0 && cap_events[12]>0,
           "completion and cure continue after quota exhaustion")
cap_data$y0 <- cap_out[nrow(cap_out),2:481]
cap_data$t_start <- 161; cap_data$t_end <- 162
reset_out <- run_sim(cap_pm,cap_data)
check_true(abs(reset_out[nrow(reset_out),484]-5)<1e-6,
           "annual F quota resets with retained disease state")
cap_data$treatment_capacity <- c(Inf,Inf,0,0)
zero_out <- run_sim(cap_pm,cap_data)
check_true(all(abs(zero_out[nrow(zero_out),484:485])<1e-8) &&
             zero_out[nrow(zero_out),483]>0,
           "zero F/X quota leaves J treatment active")
balance_pm <- cap_pm; balance_pm$mu <- rep(0,6)
balance_pm$mu_DC <- 0; balance_pm$mu_HCC <- 0
balance_pm$p_NC_CC <- 0; balance_pm$p_CC_DC <- 0
balance_pm$p_CC_HCC <- 0; balance_pm$p_DC_HCC <- 0
balance_data <- cap_data; balance_data$t_start <- 160; balance_data$t_end <- 160.2
balance_data$y0 <- rep(0,480); balance_data$y0[idx(2,1,2,2)-1L] <- 100
balance_data$treatment_capacity <- c(Inf,Inf,5,Inf)
balance_out <- run_sim(balance_pm,balance_data)
balance_events <- balance_out[nrow(balance_out),482:493]
f_t <- sum(balance_out[nrow(balance_out),sapply(0:5,function(a) idx(2,1,3,a))])
check_true(abs(f_t-(balance_events[3]-balance_events[7]))<1e-5,
           "c-to-t start flow matches t inflow before treatment completions")

# Columns 494-497 count starts in DC/HCC (stages 3-4) by stratum D, J, F, X (all starts: 482-485).
check_true(ncol(cap_out) == 497, "capped runs append 16 event columns")
adv_data <- cap_data; adv_data$t_start <- 160; adv_data$t_end <- 160.5
adv_data$treatment_capacity <- c(Inf,Inf,Inf,Inf); adv_data$y0 <- rep(0,480)
for (s in 1:3) { adv_data$y0[idx(s,1,2,2)-1L] <- 100; adv_data$y0[idx(s,3,2,2)-1L] <- 50
  adv_data$y0[idx(s,4,2,2)-1L] <- 20 }
adv_pm <- cap_pm; adv_pm$tau_by_stratum <- c(rep(0,4),rep(c(0,0,10,10),3))
adv_end <- run_sim(adv_pm,adv_data); adv_end <- adv_end[nrow(adv_end),]
check_true(all(adv_end[483:485]>0) && max(abs(adv_end[495:497]-adv_end[483:485]))<1e-8,
           "DC/HCC starts equal all starts when only DC/HCC are treated")
adv_pm$tau_by_stratum <- c(rep(0,4),rep(c(10,10,0,0),3))
early_end <- run_sim(adv_pm,adv_data); early_end <- early_end[nrow(early_end),]
check_true(all(early_end[483:485]>0) && all(abs(early_end[495:497])<1e-12),
           "no DC/HCC starts when only NC/CC are treated")

# The equilibrium gate compares the final state with T-10
# (scripts/calibration/equilibrium.R), so a horizon shorter than 10 years
# compares against the t = 0 seed, where the DC/HCC compartments are still zero
# and the penalty becomes non-finite. Calibration always runs model years 0--150
# (year 150 is the 2015 snapshot), so evaluate the objective on that horizon.
cal_data <- e$data
cal_data$t_end <- targets$equilibrium_horizon_years
obj <- make_objective(e$params, cal_data)
check_true(is.finite(obj(rep(0, N_THETA))), "likelihood is finite at theta zero")

cal_out <- run_sim(build_params(rep(0, N_THETA), e$params), cal_data)
check_true(check_equilibrium(cal_out)$pass,
           "base parameters satisfy the 10-year equilibrium gate")

# The MCMC target is the likelihood.R prior + the four likelihood terms (no other terms).
sys.source(file.path(root, "scripts", "calibration", "mcmc.R"), envir = environment())
lp0 <- log_posterior_exact(rep(0, N_THETA), e$params, cal_data)$lp
pm_cal <- build_params(rep(0, N_THETA), e$params)
cs0 <- calib_summary(cal_out, pm_cal)
check_equal(lp0, -nlp(rep(0, N_THETA)) - nll_prev(cs0$p_sero) - nll_first_arrests(cs0$first_arrests) -
              nll_community(cs0$community_pwid) - nll_prison(cs0$prison_pwid),
            tol = 1e-8, "the MCMC log posterior is prior + seroprevalence + first arrests + community + prison")
# A run that is not at equilibrium (30 model years) is penalised by Nelder-Mead and outside the MCMC support.
short_data <- cal_data; short_data$t_end <- 30
short_eq <- simulate_theta(rep(0, N_THETA), e$params, short_data)$eq
check_true(!short_eq$pass, "a 30-year run fails the equilibrium check")
check_true(make_objective(e$params, short_data)(rep(0, N_THETA)) > 1e3, "Nelder-Mead penalises a failed equilibrium")
check_identical(log_posterior_exact(rep(0, N_THETA), e$params, short_data)$lp, -Inf,
                "the MCMC rejects a failed equilibrium")

# Entry scales: doubling every entry scale doubles first arrests and community PWID and leaves
# seroprevalence unchanged (transmission depends on the infectious share only).
pm_x2 <- build_params(c(rep(0, 6), rep(log(2), 6), 0), e$params)
cs_x2 <- calib_summary(run_sim(pm_x2, cal_data), pm_x2)
check_equal(cs_x2$first_arrests, 2 * cs0$first_arrests, tol = 1e-6, "doubling entry doubles first arrests")
# X (released, stopped injecting) is long-lived and keeps a trace of the year-0 seed after 150 years.
check_equal(cs_x2$community_pwid / cs0$community_pwid, 2, tol = 1e-4, "doubling entry doubles community PWID")
check_equal(cs_x2$prison_pwid, 2 * cs0$prison_pwid, tol = 1e-6, "doubling entry doubles prison PWID")
check_equal(cs_x2$p_sero, cs0$p_sero, tol = 1e-6, "doubling entry leaves seroprevalence unchanged")

# The stored fit matches the current model, and a model change is detected.
fit_path <- file.path(root, "output/calibration/r_20261103_agepop/fit.rds")
if (file.exists(fit_path)) {
  fit <- readRDS(fit_path)
  check_true(isTRUE(check_fit_current(fit, e$params, e$data)), "stored fit matches setup.R and sim.cpp")
  monthly <- e$data; monthly$dt <- 1 / 12
  check_true(isTRUE(check_fit_current(fit, e$params, monthly)), "the check uses the fit's time step, not the caller's")
  changed <- e$params; changed$q <- changed$q * 1.01
  check_error(check_fit_current(fit, changed, e$data), "a changed model parameter is detected")
  fit_sim <- fit; fit_sim$base_params <- changed  # same parameters as the 'model', different simulation
  check_error(check_fit_current(fit_sim, changed, e$data), "a changed simulation result is detected")
} else cat("SKIP: no stored fit\n")

n_fail <- test_report("tests/integration/test_sim_and_pipeline.R")
if (n_fail > 0) quit(status = 1)
