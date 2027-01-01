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
age_params$alpha_DC <- age_params$alpha_DC_pos  # explicit: sim.cpp no longer defaults it when DC is treated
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
cap_pm$alpha_DC <- cap_pm$alpha_DC_pos  # explicit: sim.cpp no longer defaults it when DC is treated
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

# Per-cell quotas (data$cell_capacity, 24 = stratum x age, index s*6+age): cells stop
# independently, starts per cell are appended (columns 498-521) and sum to the stratum starts,
# and a tiny positive quota against a fast start rate closes instead of failing (the scratch
# version stopped with "did not advance").
cell_data <- cap_data; cell_data$t_start <- 160; cell_data$t_end <- 161; cell_data$y0 <- rep(0,480)
for (a in 0:5) for (s in 2:3) cell_data$y0[idx(s,1,2,a)-1L] <- 100
cell_data$treatment_capacity <- NULL
cc <- rep(Inf,24); cc[2*6+1:6] <- c(5,10,0,Inf,1e3,2); cc[3*6+1:6] <- c(0,0,7,0,0,0)
cell_data$cell_capacity <- cc
cell_out <- run_sim(cap_pm,cell_data); cell_end <- cell_out[nrow(cell_out),]
check_true(ncol(cell_out) == 521, "cell-capped runs append 16 + 24 event columns")
check_true(max(abs(cell_end[498+12:17]-c(5,10,0,NA,NA,2))[-(4:5)])<1e-6 && cell_end[498+15]>10 &&
             cell_end[498+16]<1e3 && abs(cell_end[498+20]-7)<1e-6 && all(abs(cell_end[498+c(18,19,21:23)])<1e-8),
           "cell quotas stop exactly and independently; uncapped and unbinding cells continue")
check_true(max(abs(sapply(0:3,function(s) sum(cell_end[498+s*6+0:5]))-cell_end[482:485]))<1e-8,
           "cell starts sum to the stratum starts")
fast_pm <- cap_pm; fast_pm$tau_by_stratum <- c(rep(0,8),rep(100,8))
fast_data <- cell_data; fast_data$y0 <- rep(0,480); fast_data$y0[idx(2,1,2,1)-1L] <- 1000
fast_data$cell_capacity <- rep(Inf,24); fast_data$cell_capacity[2*6+2] <- 5e-9
fast_out <- tryCatch(run_sim(fast_pm,fast_data),error=function(err) err)
check_true(!inherits(fast_out,"error") && fast_out[nrow(fast_out),498+13] <= 5e-9+1e-12,
           "a tiny positive cell quota against a fast start rate closes without error")
fast_data$cell_capacity <- NULL; fast_data$treatment_capacity <- c(Inf,Inf,5e-9,Inf)
fast_s <- tryCatch(run_sim(fast_pm,fast_data),error=function(err) err)
check_true(!inherits(fast_s,"error") && fast_s[nrow(fast_s),484] <= 5e-9+1e-12,
           "the same holds for a per-stratum quota")
same_data <- cap_data; same_data$t_start <- 160; same_data$t_end <- 161
cell_same <- same_data; cell_same$cell_capacity <- rep(Inf,24)
check_identical(run_sim(cap_pm,cell_same)[,1:497],run_sim(cap_pm,same_data)[,1:497],
                "uncapped cells leave the per-stratum quota path unchanged")

# Relapse X -> F: with no other X exits, deaths or ageing out of the top band, X falls at
# relapse_rate and F gains the same people in the same HCV state and stage.
rel_pm <- balance_pm; rel_pm$relapse_rate <- 0.2; rel_pm$tau_by_stratum <- rep(0,16)
rel_pm$smr_viraemic <- rel_pm$smr_nonviraemic <- 1
rel_data <- e$data; rel_data$t_start <- 160; rel_data$t_end <- 161; rel_data$y0 <- rep(0,480)
rel_data$y0[idx(3,2,2,5)-1L] <- 100
rel_end <- run_sim(rel_pm,rel_data); rel_end <- rel_end[nrow(rel_end),]
check_equal(rel_end[idx(3,2,2,5)], 100*exp(-0.2), tol = 1e-6, "X falls at the relapse rate")
check_equal(rel_end[idx(2,2,2,5)], 100*(1-exp(-0.2)), tol = 1e-6, "relapsed people enter F in the same state and stage")
check_error(run_sim(modifyList(rel_pm,list(relapse_rate=-0.1)),rel_data), "a negative relapse rate is rejected")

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

# The MCMC target is the likelihood.R prior + the three likelihood terms (no other terms).
sys.source(file.path(root, "scripts", "calibration", "mcmc.R"), envir = environment())
lp0 <- log_posterior_exact(rep(0, N_THETA), e$params, cal_data)$lp
pm_cal <- build_params(rep(0, N_THETA), e$params)
cs0 <- calib_summary(cal_out, pm_cal)
check_equal(lp0, -nlp(rep(0, N_THETA)) - nll_prev(cs0$p_sero) - nll_first_arrests(cs0$first_arrests) -
              nll_community(cs0$community_pwid),
            tol = 1e-8, "the MCMC log posterior is prior + seroprevalence + first arrests + community")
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
# Community PWID is D + F + X: a few of the (undoubled) year-0 seed still survive in X at year 150.
check_equal(cs_x2$community_pwid, 2 * cs0$community_pwid, tol = 1e-3, "doubling entry doubles community PWID (up to seed survivors in X)")
check_equal(cs_x2$p_sero, cs0$p_sero, tol = 1e-6, "doubling entry leaves seroprevalence unchanged")

# The stored fit matches the current model, and a model change is detected.
fit_path <- file.path(root, "output/calibration/r_20261223_dfx11000/fit.rds")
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

# Policy machinery of scenarios_2026.R (library mode: tables and functions, no draw loop) on one
# posterior draw's 2026 state: spillover, the cell representation of a stratum rule, two-phase
# shares, greedy allocation, money budgets and the unchanged path of the 17 original strategies.
post_path <- file.path(root, "output/calibration/mcmc_reference/mcmc_draws.csv")
if (file.exists(fit_path) && file.exists(post_path)) {
  sc <- new.env(parent = globalenv())
  sc$commandArgs <- function(trailingOnly = FALSE) c("--root", root, "--families", "static_spill,two_phase",
                                                     "--out-dir", file.path(tempdir(), "scen"))
  suppressWarnings(sys.source(file.path(root, "scripts/scenarios_2026.R"), envir = sc))
  tab <- sc$scenario_table
  check_identical(tab$scenario_id[1:17], c("J_only", sprintf("S%d_F%02d", rep(c(600,1000,2000,5000,8000), 3),
                                                     rep(c(25,50,75), each = 5)), "SInf"),
                  "the 17 original scenario ids and their order are unchanged")
  check_true(all(table(tab$family)[c("static_spill","two_phase","two_phase_rev")] == c(15, 80, 80)) &&
               !anyDuplicated(tab$scenario_id), "static spillover, two-phase and reversed rules are added once")
  check_equal(sc$stratum_tests(c(100,100), c(1,1), c(30,500), TRUE), c(30,170), "spillover moves unusable F slots to X")
  check_equal(sc$stratum_tests(c(100,100), c(1,1), c(30,500), FALSE), c(30,100), "without spillover unusable slots are lost")
  check_equal(sc$stratum_tests(c(100,100), c(2,1), c(500,30), TRUE), c(85,30), "spillover in money converts at the receiving unit cost")
  tp <- tab[tab$scenario_id == "S2000_TP100_3y_010", ]
  check_equal(c(sc$f_share_in(tp, 2026), sc$f_share_in(tp, 2028), sc$f_share_in(tp, 2029)), c(1, 1, 0.1),
              "two-phase: F share s1 for T years from 2026, then s2")
  eq <- tab[tab$family == "static_equal_slot" & grepl("S2000_TP100_3y_010", tab$equal_slot_of), ]
  check_equal(eq$f_share, (3 * 1 + 22 * 0.1) / 25, "equal-F-slot comparator has the two-phase rule's 2026-2050 F slots")
  env <- sc$evaluate_draw(as.numeric(sc$draw_table[1, sc$theta_cols]), setup_only = TRUE)
  y26 <- env$common_2026_state
  leg <- tab[tab$scenario_id == "S2000_F25", ]; a_leg <- sc$allocate(leg, 2026, y26)
  check_identical(a_leg$f, sc$screen_plan(y26, 2, 500), "original strategies keep the original allocation path")
  cellrow <- leg; cellrow$cell_mode <- TRUE; cellrow$family <- "pulse_base"
  a_cell <- sc$allocate(cellrow, 2026, y26)
  check_true(abs(a_cell$f$treatment_capacity - a_leg$f$treatment_capacity) < 1e-8 &&
               abs(a_cell$x$rna_tests - a_leg$x$rna_tests) < 1e-8,
             "a stratum rule spread over ages by eligible stock equals the per-stratum plan")
  # VALUES: per-course values d, i and the plan yield y by format(lambda), here 1 everywhere.
  sc$VALUES <- setNames(list(list(d = c(rep(0, 6), 6:1), i = c(1:6, rep(0, 6)),
                                  y = list(`Inf` = rep(1, 12), `1e-06` = rep(1, 12)))), "2000 2026")
  g <- tab[tab$scenario_id == "S2000_F25", ]; g$family <- "greedy"; g$cell_mode <- TRUE
  g$lambda <- Inf; a_g <- sc$allocate(g, 2026, y26)
  n12 <- c(sc$cell_stats(y26, 2)$n, sc$cell_stats(y26, 3)$n)
  check_true(abs(sum(a_g$tests) - 2000) < 1e-8 && abs(a_g$tests[7] - min(n12[7], 2000)) < 1e-8 &&
               all(a_g$tests[1:6] == 0), "greedy GL(Inf) fills the highest-value cells first, within stock")
  g$lambda <- 1e-6; a_g1 <- sc$allocate(g, 2026, y26)
  check_true(a_g1$tests[6] == min(n12[6], 2000), "greedy with small lambda ranks by acquisitions")
  sc$VALUES[["2000 2026"]]$y[["Inf"]] <- c(rep(1, 6), 1:6); g$lambda <- Inf; a_gy <- sc$allocate(g, 2026, y26)
  check_true(a_gy$tests[9] == min(n12[9], 2000) && a_gy$tests[7] <= a_gy$tests[9],
             "greedy ranks by value per course x yield, not by value per course alone")
  sc$VALUES[["2000 2026"]]$y[["Inf"]] <- rep(1, 12); g$lambda <- 1e-6
  r_g <- env$run_policy(g, years = 2026)
  check_true(all(r_g$cells$treatment_starts <= a_g1$cell_cap[13:24] + 1e-6) &&
               abs(sum(r_g$cells$tests) - 2000) < 1e-8, "a greedy year respects every cell quota")
  # Cell values file: read in F-then-X age order whatever the row order; years after the last pulse
  # year (2050) take the 2100-horizon values; value per test = value per course x the plan yield;
  # values trained for another run are refused.
  cv <- expand.grid(age_group = 1:6, stratum = c("F", "X"), year = 2026:2060, capacity = sc$K, stringsAsFactors = FALSE)
  key <- (cv$stratum == "X") * 6 + cv$age_group + 100 * (cv$year == 2027) + 1000 * match(cv$capacity, sc$K)
  for (h in c(2050, 2100)) {
    cv[[sprintf("value_deaths_%d_discounted_per_course", h)]] <- key + (h == 2100) * 0.5
    cv[[sprintf("value_infections_%d_discounted_per_course", h)]] <- 0
    for (l in vapply(as.numeric(sc$pf$greedy$lambda), format, "")) cv[[sprintf("yield_%d_L%s", h, l)]] <- if (l == "Inf") 2 else 1
  }
  cv$variant <- sc$VARIANT; cv$exclude_seed <- sc$SAMPLE_SEED; cv$exclude_draws <- sc$DRAWS_PER_SEED
  cv$posterior_files <- paste(sub(paste0(sc$ROOT, "/"), "", sc$posterior_files, fixed = TRUE), collapse = ";")
  cv$j_start_year <- sc$J_START; cv$j_probability <- sc$J_PROB; cv$greedy_discounted <- sc$GREEDY_DISC
  cvf <- file.path(tempdir(), "cell_values.csv"); write.csv(cv[sample(nrow(cv)), ], cvf, row.names = FALSE)
  sc$check_cell_values(cvf)
  sc$VALUES <- sc$read_cell_values(cvf); g$lambda <- Inf
  check_equal(sc$cell_value(g, 2027), 2 * (3000 + 100 + 1:12), "cell values are read in F ages 1-6 then X order, x the plan yield")
  check_equal(sc$cell_value(g, 2060), 2 * (3000 + 1:12 + 0.5), "after 2050 the 2100-horizon values per course apply")
  cv$exclude_seed <- 1L; write.csv(cv, cvf, row.names = FALSE)
  check_error(sc$check_cell_values(cvf), "cell values trained with another evaluation sample are refused")
  cv$exclude_seed <- sc$SAMPLE_SEED; cv$j_start_year <- 2019L; write.csv(cv, cvf, row.names = FALSE)
  check_error(sc$check_cell_values(cvf), "cell values trained under another J history are refused")
  sc$GREEDY_VALUE <- "lagged"
  yv <- sc$cell_value(g, 2027, list(tests = c(100, rep(0, 11)), starts = c(50, rep(0, 11))))
  check_equal(yv, c(3101 * 0.5, 2 * (3100 + 2:12)), "lagged: last year's observed courses per test where tested, else the plan yield")
  sc$GREEDY_VALUE <- "plan"
  # Training rows never include an evaluation row, and the evaluation draws are those rows.
  post <- list(data.frame(a = 1:50), data.frame(a = 1:40))
  ev <- sc$sample_rows(post, 7, 20); tr <- sc$training_rows(post, 15, 1, 7, 20)
  check_true(all(mapply(function(a, b) !length(intersect(a, b)), ev, tr)) && all(lengths(tr) == 15),
             "training rows are disjoint from the evaluation sample")
  check_identical(as.matrix(sc$draw_table[sc$draw_table$seed == 1, sc$theta_cols]),
                  as.matrix(sc$posterior_all[[1]][sc$sample_rows(sc$posterior_all, sc$SAMPLE_SEED, sc$DRAWS_PER_SEED)[[1]], sc$theta_cols]),
                  "the evaluation draws are the rows sample_rows excludes")
  sc$BUDGET_MODE <- "money"; m <- leg; m$annual_budget_sgd <- 2e7
  # Money-mode greedy ranks by value per S$: equal value per test, the cheaper cell first.
  sc$VALUES <- setNames(list(list(d = rep(1, 12), i = rep(0, 12), y = list(`Inf` = rep(1, 12)))), "2000 2026")
  gm <- g; gm$annual_budget_sgd <- 1e3
  st <- lapply(2:3, sc$cell_stats, y = y26); n <- c(st[[1]]$n, st[[2]]$n)
  u <- sc$unit_cost(n, c(st[[1]]$ab, st[[2]]$ab), c(st[[1]]$t, st[[2]]$t), c(st[[1]]$adv, st[[2]]$adv))
  a_gm <- sc$allocate(gm, 2026, y26)
  o <- order(u); o <- o[n[o] > 0]; filled <- a_gm$tests[o] > 0
  check_true(filled[1] && !is.unsorted(rev(filled)) && abs(sum(a_gm$tests * u) - 1e3) < 1e-6,
             "money-mode greedy fills cells cheapest first when value per test is equal")
  a_m <- sc$allocate(m, 2026, y26)
  spent <- sum(sapply(list(a_m$f, a_m$x), function(p) p$antibody_tests * sc$price["antibody"] + p$rna_tests * sc$price["rna"] +
                        p$treatment_capacity * sc$course_sgd()))
  check_equal(spent, 2e7, tol = 1e-8, "money mode buys tests whose expected cost is the annual cap")
}

n_fail <- test_report("tests/integration/test_sim_and_pipeline.R")
if (n_fail > 0) quit(status = 1)
