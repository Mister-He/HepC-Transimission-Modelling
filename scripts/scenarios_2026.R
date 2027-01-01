#!/usr/bin/env Rscript
# =============================================================================
# scenarios_2026.R — policy analysis from 2026 (J treatment from --j-start-year, default the
# config's 2026, at annual start probability --j-probability; F/X screening quotas from 2026): runs
# every scenario per posterior draw to the config's end_year (--end-year) and reports medians and
# 95% UIs. WHO pass/fail and all 2026-2030 outputs use WHO_YEAR (2030); cumulative outcomes averted
# and cost per outcome averted are reported to 2030 and to the end year. --inflow observed is a
# sensitivity analysis with the observed 2016-2025 entry series; --linkage < 1 a sensitivity
# analysis in which only that share of chronic infections found by F/X screening start treatment;
# --stages early treats only NC/CC (no DC/HCC treatment in J, F or X); --regimen norbv/rbv gives DC
# and HCC the RBV-free or RBV-containing SVR (rbv also adds a ribavirin course to DC/HCC starts).
# Policy families (scenario_definitions.csv column `family`): the 17 original strategies (control,
# static, ideal; ids unchanged) plus, selected by --families, static shares with spillover of unused
# slots, sequenced two-phase F shares (with X-first reversals and equal-F-slot static comparators)
# and the greedy cell rule GL(lambda), which reads out-of-sample cell values (--cell-values, written
# by scripts/cell_values.R). --budget-mode money turns each test capacity into an annual S$ cap.
# --variant names the calibration variant of the fit (relapse_rate comes with fit$base_params).
# Sourced by scripts/cell_values.R (library mode: everything up to the draw loop, no outputs).
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) { i <- match(name, args); if (is.na(i)) default else args[i+1] }
ROOT <- normalizePath(arg("--root", getwd()), mustWork = TRUE)
FIT <- normalizePath(arg("--fit", file.path(ROOT, "output/calibration/r_20261223_dfx11000/fit.rds")), mustWork = TRUE)
config <- jsonlite::fromJSON(file.path(ROOT, "data/scenario_policy_config.json"))
# Main analysis: J from 2026; sensitivity: --j-start-year 2019. --j-probability sets J coverage.
J_START <- as.integer(arg("--j-start-year", config$j_start_year))
J_PROB <- as.numeric(arg("--j-probability", config$j_annual_start_probability))
# --inflow: "constant" (main analysis; entry held at the 2015 CNB counts) or "observed" (sensitivity:
# entry_i(year) = entry_i(2015) x CNB new drug abusers_i(year) / 2015 count, 2016-2025 from
# data/singstat_new_drug_abusers.csv, 2025 held to the end year). The 2015 equilibrium is unchanged.
INFLOW <- arg("--inflow", "constant")
WHO_YEAR <- 2030L  # year of the WHO targets (pass/fail and the *_2026_2030 outputs)
END_YEAR <- as.integer(arg("--end-year", config$end_year))
# --linkage: share of the chronic infections found by F/X screening who start treatment (1 = ideal).
LINKAGE <- as.numeric(arg("--linkage", 1))
# --stages: "all" (main; every liver stage treated) or "early" (sensitivity; NC and CC only, so F/X
# treatment capacity counts only the NC/CC chronic infections found).
STAGES <- arg("--stages", "all")
# --regimen: "main" (DC RBV-free SVR, HCC the RBV SVR, SOF/VEL cost only), "norbv" (DC and HCC both
# RBV-free) or "rbv" (DC and HCC both with RBV, plus config$ribavirin_course_sgd per DC/HCC start).
REGIMEN <- arg("--regimen", "main")
# --background-care: annual probability of hospital treatment for chronic infection in DC or HCC,
# in every stratum from --background-year (default 2018, when DAAs became subsidised), outside the
# programmes: uncapped, not counted as programme starts and not in the programme cost (sim.cpp tau_background).
# Main analysis 0 (no care outside the programmes). The 2015 reference is unchanged.
# Background starts are counted (sim.cpp attribute background_starts) and costed at the DAA course
# price in the separate columns background_starts / cost_background_sgd (technical audit MAT-14).
BG_PROB <- as.numeric(arg("--background-care", 0)); BG_YEAR <- as.integer(arg("--background-year", 2018))
stopifnot(BG_PROB >= 0, BG_PROB < 1, BG_YEAR >= 2017)  # 2016 is the equilibrium check
tau_background <- rep(c(0, 0, -log1p(-BG_PROB), -log1p(-BG_PROB)), 4)  # stratum x (NC, CC, DC, HCC)
stopifnot(INFLOW %in% c("constant", "observed"), STAGES %in% c("all", "early"),
          REGIMEN %in% c("main", "norbv", "rbv"))
TREATED_STAGES <- if (STAGES == "all") 1:4 else 1:2
# Technical-audit sensitivities (added 31 Dec 2026), all off by default:
# --attendance a: share of F/X screening appointments attended (SCN-06); the tests done are a x the
#   appointments (capped by the eligible stock), so a < 1 lowers the people screened at the same capacity.
# --x-outreach-sgd c: cost per X antibody test of finding and inviting people who stopped injecting
#   (SCN-06), added to the X antibody-test cost.
# --screened-hazard: the F/X start rate is scaled each year by the share of the stratum screened
#   (screened / eligible), so courses reach only about the screened share of the chronic pool instead
#   of anyone in it up to the quota (STR-07 bound).
# --psa-seed S: probabilistic analysis over fixed inputs (E6, UNC-01): each posterior draw also gets
#   one draw of the natural-history, post-SVR, mortality, prison-rate and pi inputs and unit-price
#   multipliers (psa_fixed_inputs() below; not refitted, so each draw's 2015 state is its own
#   equilibrium). Inputs per draw are written to psa_inputs.csv.
ATTEND <- as.numeric(arg("--attendance", 1)); X_OUTREACH <- as.numeric(arg("--x-outreach-sgd", 0))
SCREENED_HAZARD <- "--screened-hazard" %in% args
PSA_SEED <- arg("--psa-seed"); if (!is.null(PSA_SEED)) PSA_SEED <- as.integer(PSA_SEED)
stopifnot(ATTEND > 0, ATTEND <= 1, X_OUTREACH >= 0)
# --budget-mode: "tests" (main; capacity = antibody tests a year) or "money" (sensitivity; each test
# capacity becomes an annual S$ cap on F/X antibody and RNA tests, consultations and DAA courses,
# config$money_budget_sgd, the 2026 F + X spend of the static F50 policy at that capacity).
BUDGET_MODE <- arg("--budget-mode", "tests")
# --families: new policy families to run besides the 17 original strategies (always run: J_only is
# every comparison's control). "all" = static_spill,two_phase,greedy; "legacy" = none of them.
FAMILIES <- strsplit(arg("--families", "all"), ",")[[1]]
if (identical(FAMILIES, "all")) FAMILIES <- c("static_spill", "two_phase", "greedy")
if (identical(FAMILIES, "legacy")) FAMILIES <- character()
stopifnot(BUDGET_MODE %in% c("tests", "money"), all(FAMILIES %in% c("static_spill", "two_phase", "greedy")))
inflow_factor <- local({
  x <- read.csv(file.path(ROOT, "data/singstat_new_drug_abusers.csv"))
  m <- xtabs(new_drug_abusers ~ year + age_group, x)[, c("<20", "20-29", "30-39", "40-49", "50-59", "60+")]
  stopifnot(all(as.character(2015:2025) %in% rownames(m)), all(m > 0))
  function(year) if (INFLOW == "constant") rep(1, 6) else
    as.numeric(m[as.character(min(year, 2025)), ] / m["2015", ])
})
stopifnot(config$policy_start_year == 2026, J_START >= 2017, J_START <= config$policy_start_year,  # 2016 is the equilibrium check
          J_PROB >= 0, J_PROB < 1,
          END_YEAR >= WHO_YEAR, LINKAGE > 0, LINKAGE <= 1,
          identical(as.numeric(config$annual_screening_totals),c(600,1000,2000,5000,8000)),
          identical(names(config$money_budget_sgd),as.character(config$annual_screening_totals)),
          config$discount_base_year==2026,config$discount_rate==0.03)
old <- setwd(file.path(ROOT, "scripts/model")); setup_env <- new.env(parent = globalenv())
sys.source("setup.R", setup_env); setwd(old)
Rcpp::sourceCpp(file.path(ROOT, "scripts/model/sim.cpp"))
source(file.path(ROOT, "scripts/calibration/targets.R"))
source(file.path(ROOT, "scripts/calibration/model_metrics.R"))
source(file.path(ROOT, "scripts/calibration/equilibrium.R"))
source(file.path(ROOT, "scripts/calibration/likelihood.R"))
fit <- readRDS(FIT)
# --variant: the fit's calibration variant (default: the one stored with the fit; main, with a
# warning, for fits made before variants). A mismatch means the wrong fit was passed. The variant's
# model setting (relapse_rate) comes with fit$base_params.
FIT_VARIANT <- fit_variant(fit); VARIANT <- arg("--variant", FIT_VARIANT)
if (!identical(FIT_VARIANT, VARIANT)) stop("--variant ", VARIANT, " but the fit is ", FIT_VARIANT)
targets <- read_targets(file.path(ROOT, "data/calibration_targets.json"), VARIANT)
check_fit_current(fit, setup_env$params, setup_env$data)
# Fits made before the relapse option are the no-relapse model (and --param-file may override it).
if (is.null(fit$base_params$relapse_rate)) fit$base_params$relapse_rate <- 0
# Outputs: --out-dir (relative to --root unless absolute); default output/scenarios_2026, with a
# _<variant> suffix outside main.
OUT <- arg("--out-dir", variant_dir("output/scenarios_2026", VARIANT)); if (!grepl("^/", OUT)) OUT <- file.path(ROOT, OUT)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# --param-file: an .rds named list replacing fixed inputs of the fitted model (one-way sensitivity,
# scripts/tornado.R). The 13 calibrated parameters are kept, not refitted.
PARAM_FILE <- arg("--param-file")
if (!is.null(PARAM_FILE)) {
  override <- readRDS(PARAM_FILE)
  stopifnot(length(override) > 0, all(names(override) %in% names(fit$base_params)))
  fit$base_params <- modifyList(fit$base_params, override)
}
# --posterior-files: comma-separated CSVs with columns theta1..theta13; each file is one
# sampling group. Default: the variant's reference MCMC posterior (mcmc_reference, or
# mcmc_reference_<variant> outside main), so a sensitivity fit never runs on the main posterior.
posterior_files <- strsplit(arg("--posterior-files", file.path(variant_dir("output/calibration/mcmc_reference",
  VARIANT), "mcmc_draws.csv")), ",")[[1]]
posterior_files <- ifelse(grepl("^/", posterior_files), posterior_files, file.path(ROOT, posterior_files))
posterior_files <- normalizePath(posterior_files, mustWork = TRUE)
# A posterior whose MCMC run recorded a variant must be this run's variant (older runs record none).
for (f in posterior_files) local({
  rc <- file.path(dirname(f), "mcmc_run_config.json"); v <- if (file.exists(rc)) jsonlite::fromJSON(rc)$variant
  if (!is.null(v) && !identical(v, VARIANT)) stop("posterior ", f, " is variant ", v, ", run is ", VARIANT)
})
# The posterior's recorded sim.cpp/setup.R must match the code running now; a mismatch is a warning
# (check_fit_current() already re-simulates the fit) (technical audit REP-05).
for (f in posterior_files) local({
  rc <- file.path(dirname(f), "mcmc_run_config.json"); if (!file.exists(rc)) return()
  cfg <- jsonlite::fromJSON(rc)
  for (nm in c("sim_cpp_md5", "setup_md5")) if (!is.null(cfg[[nm]])) {
    cur <- unname(tools::md5sum(file.path(ROOT, "scripts/model", if (nm == "sim_cpp_md5") "sim.cpp" else "setup.R")))
    if (!identical(cfg[[nm]], cur)) warning("posterior ", f, ": ", nm, " differs from the current file", call. = FALSE)
  }
})
# Equal numbers of draws are taken from every posterior file.
DRAWS_PER_SEED <- as.integer(arg("--draws-per-seed", 2000)); N_CORES <- as.integer(arg("--cores", 8))
SAMPLE_SEED <- as.integer(arg("--sample-seed", 20261005))
theta_cols <- paste0("theta", 1:N_THETA)
posterior_all <- lapply(posterior_files, function(f) read.csv(f)[, theta_cols, drop = FALSE])
# Rows of each posterior file sampled by seed (one RNG stream over the files in order): the
# evaluation draws here, and the rows scripts/cell_values.R excludes from its training pool.
sample_rows <- function(post, seed, n) { set.seed(seed); lapply(post, function(d) sample.int(nrow(d), min(n, nrow(d)))) }
# Training rows for the greedy cell values: n per file from the rows the evaluation sample leaves.
training_rows <- function(post, n, train_seed, eval_seed, eval_n) {
  used <- sample_rows(post, eval_seed, eval_n); set.seed(train_seed)
  lapply(seq_along(post), function(k) {
    pool <- setdiff(seq_len(nrow(post[[k]])), used[[k]]); stopifnot(length(pool) >= n)
    pool[sample.int(length(pool), n)]
  })
}
draw_rows <- sample_rows(posterior_all, SAMPLE_SEED, DRAWS_PER_SEED)
draw_table <- do.call(rbind, lapply(seq_along(posterior_all), function(k) {
  d <- posterior_all[[k]][draw_rows[[k]], , drop = FALSE]
  data.frame(seed = k, draw = seq_len(nrow(d)), d)
}))

# annual_events() (yearly new infections and HCV deaths) lives in model_metrics.R.

strata <- c("D", "J", "F", "X")
sum_state <- function(y, s, h=0:4, k=1:4) sum(y[unlist(lapply(h, function(x) state_cols(s,x,k)-1L))])  # h outer: keeps the sum order
state_from <- function(z) as.numeric(z[nrow(z),2:481])
set_tau <- function(pm, s, rate) { pm$tau_by_stratum[s*4+TREATED_STAGES] <- rate; pm }
tau_j <- -log1p(-J_PROB)
tau_fx <- -log1p(-config$fx_annual_start_probability)
run_year <- function(y0, year, pm, cap=rep(Inf,4), cell_cap=NULL) {
  d <- setup_env$data
  d$y0 <- y0; d$t_start <- 150+year-2016; d$t_end <- d$t_start+1
  d$treatment_capacity <- cap
  if (!is.null(cell_cap)) d$cell_capacity <- cell_cap  # 24 = stratum x age, index s*6+age
  pm$beta <- pm$beta * inflow_factor(year)
  if (BG_PROB > 0 && year >= BG_YEAR) pm$tau_background <- tau_background
  z <- run_sim(pm,d)
  if (abs(z[nrow(z),1]-d$t_end)>1e-6) stop("Annual simulation lost endpoint")
  check_clipped(z)  # negative mass set to zero must stay negligible (technical audit NUM-02)
  z
}
# Prison entries over a simulated year, by HCV state h: first arrests from D and re-arrests from F
# (trapezoid rule over the daily output). Re-entries can recur.
j_entries <- function(z, pm, h) {
  g <- expand.grid(age = 0:5, k = 1:4, h = h, s = c(0, 2))
  w <- ifelse(g$s == 0, pm$c_first, 1) * pm$lambda3[g$age + 1]
  x <- as.vector(z[, idx(g$s, g$k, g$h, g$age), drop = FALSE] %*% w)
  sum((head(x,-1)+tail(x,-1))*diff(z[,1])/2)
}
# Prison testing, the same rule as F/X screening: every entrant not on treatment (u, a, c, r)
# has an antibody test, and every antibody-positive one (a, c, r) an RNA test.
j_tests <- function(z, pm) list(antibody = j_entries(z, pm, c(0, 1, 2, 4)), rna = j_entries(z, pm, c(1, 2, 4)),
                               rna_positive = j_entries(z, pm, c(1, 2)))
# Screening quotas are one fixed year-start snapshot. No queue is tracked.
screen_plan <- function(y, s, quota) {
  n <- sum_state(y,s,c(0,1,2,4))
  ab <- sum_state(y,s,c(1,2,4)); rna <- sum_state(y,s,c(1,2)); chronic <- sum_state(y,s,2)
  treatable <- if (STAGES == "all") chronic else sum_state(y,s,2,TREATED_STAGES)
  tested <- (if (is.infinite(quota)) n else min(quota,n))*ATTEND
  p_ab <- if (n>0) ab/n else 0
  p_rna <- if (n>0) rna/n else 0
  p_c <- if (n>0) chronic/n else 0
  p_t <- if (n>0) treatable/n else 0
  list(eligible=n, chronic_stock=chronic, screening_quota=quota, screened=tested,
       antibody_tests=tested, rna_tests=tested*p_ab, rna_positive=tested*p_rna,
       chronic_identified=tested*p_c, treatment_capacity=tested*p_t*LINKAGE,
       p_ab=p_ab,p_rna=p_rna,p_c=p_c)
}
stopifnot(screen_plan(rep(0,480),2,Inf)$treatment_capacity==0,
          screen_plan(rep(0,480),3,100)$antibody_tests==0)
# Year-start stock of stratum s by age (vectors of 6): eligible (u, a, c, r), antibody-positive,
# RNA-positive, chronic, treatable chronic and treatable chronic in DC/HCC.
cell_stats <- function(y, s) {
  Y <- array(y, c(6, 5, 4, 4))[, , , s + 1]  # age, h (u a c t r), k, stratum
  a <- function(h, k = 1:4) apply(Y[, h, k, drop = FALSE], 1, sum)
  list(n = a(c(1, 2, 3, 5)), ab = a(c(2, 3, 5)), rna = a(2:3), c = a(3), t = a(3, TREATED_STAGES),
       adv = a(3, intersect(TREATED_STAGES, 3:4)))
}
# screen_plan for tests given by age (random within each age cell); cap6 is the treatment capacity
# of each cell. With tests proportional to the eligible stock it equals screen_plan.
cell_plan <- function(st, tests) {
  t <- pmin(tests, st$n)*ATTEND; r <- function(x) sum(ifelse(st$n > 0, t * x / st$n, 0))
  cap6 <- ifelse(st$n > 0, t * st$t / st$n, 0) * LINKAGE
  list(eligible=sum(st$n), chronic_stock=sum(st$c), screening_quota=sum(tests), screened=sum(t),
       antibody_tests=sum(t), rna_tests=r(st$ab), rna_positive=r(st$rna), chronic_identified=r(st$c),
       treatment_capacity=sum(cap6), cap6=cap6)
}
process_row <- function(id, year, s, plan, z, jt=NULL) {
  events <- z[nrow(z),482:497]
  if (s==1) {
    ab <- jt$antibody; rna <- jt$rna; identified <- events[2]
    quota <- NA_real_; eligible <- NA_real_; chronic <- NA_real_
    capacity <- Inf; screened <- ab; rnapos <- jt$rna_positive
  } else {
    ab <- plan$antibody_tests; rna <- plan$rna_tests
    identified <- plan$chronic_identified; quota <- plan$screening_quota
    eligible <- plan$eligible; chronic <- plan$chronic_stock
    capacity <- plan$treatment_capacity; screened <- plan$screened
    rnapos <- plan$rna_positive
  }
  starts <- events[s+1]
  bg <- attr(z,"background_starts"); bg <- if (is.null(bg)) 0 else bg[s+1]
  if (is.finite(capacity) && starts>capacity+1e-6) stop("Treatment capacity exceeded")
  data.frame(scenario_id=id,year=year,stratum=strata[s+1],
    screening_quota=quota,screening_eligible=eligible,actual_screened=screened,
    antibody_tests=ab,rna_tests=rna,rna_positive=rnapos,
    chronic_stock_start=chronic,chronic_identified=identified,
    treatment_capacity=capacity,treatment_starts=starts,advanced_stage_starts=events[12+s+1],
    treatment_completions=events[4+s+1],treatment_cures=events[8+s+1],
    on_treatment_end=sum_state(state_from(z),s,3),
    unused_treatment_capacity=if (is.finite(capacity)) max(0,capacity-starts) else NA_real_,
    identified_chronic_start_ratio=if (identified>0) starts/identified else NA_real_,
    screened_chronic_stock_fraction=if (is.finite(chronic) && chronic>0) identified/chronic else NA_real_,
    screening_quota_use=if (is.finite(quota) && quota>0) screened/quota else NA_real_,
    background_starts=bg,
    stringsAsFactors=FALSE)
}
price <- unlist(config$unit_cost_sgd)
price["sof_vel_course"] <- config$sof_vel_usd_per_week*config$sof_vel_weeks*config$usd_to_sgd
stopifnot(config$sof_vel_usd_per_week*config$sof_vel_weeks==30924,
          abs(price["sof_vel_course"]-40405.2984)<1e-6)
price["ribavirin_course"] <- if (REGIMEN == "rbv") config$ribavirin_course_sgd else 0
stopifnot(length(price["ribavirin_course"]) == 1, is.finite(price["ribavirin_course"]))
base_price <- price
# Probabilistic analysis over fixed inputs (--psa-seed; technical audit E6/UNC-01). 95% ranges from
# the sources in setup.R: log-normal for rates and ratios (median = base, log SD = log(hi/lo)/3.92),
# Beta for probabilities, uniform where the range is structural: NC -> CC from the onset-derived
# 0.0087 to the stage-collapsed 0.027 (MAT-08), the GT3 HCC multiplier from 1 (double count, PAR-02)
# to 1.93, pi 0.60-0.85 (the pi060/pi085 refit range, PAR-04) and the DAA price 25-100% of the 2019
# list price (ECO-01). Prison rates: one joint posterior draw of each Stan fit (release, re-arrest).
psa_fixed_inputs <- function() {
  ln <- function(m, lo, hi) exp(rnorm(1, log(m), log(hi/lo)/3.92))
  bms <- function(m, lo, hi) { s <- (hi-lo)/3.92; k <- m*(1-m)/s^2-1; rbeta(1, m*k, (1-m)*k) }
  lam <- function(f) { d <- readRDS(file.path(ROOT, f))[[2]]
    d <- matrix(d, ncol=dim(d)[3], dimnames=list(NULL, dimnames(d)[[3]]))
    exp(d[sample.int(nrow(d),1), grep("^log_lambda\\[", colnames(d))]) }
  smr <- ln(4.73,3.47,6.45); p_hcc <- ln(0.069,0.045,0.094); r3h <- runif(1,1,1.93); r3c <- ln(1.36,1.27,1.46)
  ov <- list(kappa=bms(0.26,0.22,0.29), iota1=ln(180/365,0.25,1), rho=bms(0.78,0.74,0.82),
    p_NC_CC=runif(1,0.0087,0.027), p_CC_DC=rbeta(1,14.6,360.2), p_CC_HCC=p_hcc, p_DC_HCC=p_hcc,
    r3_NC_CC=r3c, r3_CC_DC=r3c, r3_CC_HCC=r3h, r3_DC_HCC=r3h,
    phi_CC_DC=ln(0.07,0.03,0.20), phi_CC_HCC=ln(0.23,0.16,0.35), phi_DC_HCC=runif(1,0.52,1),
    mu_DC=rbeta(1,147,984), mu_HCC=rbeta(1,117.1,155.2),
    psi_DC=min(ln(0.40,0.17,0.96),1), psi_HCC=min(ln(0.34,0.13,0.88),1),
    smr_nonviraemic=smr, smr_viraemic=smr*ln(1.47,1.23,1.77),
    lambda2=unname(lam("output/release_rate_fit.rds")), lambda3=unname(lam("output/rearrest_rate_fit.rds")),
    pi_recid=runif(1,0.60,0.85))
  cost <- setNames(rgamma(length(base_price),16,16), names(base_price))
  cost["sof_vel_course"] <- runif(1,0.25,1)
  list(override=ov, cost=cost)
}
add_cost <- function(d) {
  d$consultation_visits <- d$treatment_starts*config$consultations_per_start
  d$cost_antibody_sgd <- d$antibody_tests*(price["antibody"]+ifelse(d$stratum=="X",X_OUTREACH,0))
  # Background (hospital) care courses: costed apart, never part of the programme total (MAT-14).
  d$cost_background_sgd <- d$background_starts*(price["sof_vel_course"]+config$consultations_per_start*price["consultation"])
  d$cost_rna_sgd <- d$rna_tests*price["rna"]
  d$cost_consultation_sgd <- d$consultation_visits*price["consultation"]
  d$cost_daa_sgd <- d$treatment_starts*price["sof_vel_course"]+d$advanced_stage_starts*price["ribavirin_course"]
  d$cost_total_sgd <- rowSums(d[,c("cost_antibody_sgd","cost_rna_sgd",
    "cost_consultation_sgd","cost_daa_sgd")])
  if (any(d$year>=config$policy_start_year)) {
    d$discount_factor <- (1+config$discount_rate)^-(d$year-config$discount_base_year)
    for (item in c("antibody","rna","consultation","daa","total"))
      d[[paste0("discounted_cost_",item,"_sgd")]] <-
        d[[paste0("cost_",item,"_sgd")]]*d$discount_factor
  }
  d
}

scenario_table <- expand.grid(screening_total=config$annual_screening_totals,
                              f_share=config$f_allocation_fractions,
                              KEEP.OUT.ATTRS=FALSE)
scenario_table$scenario_id <- sprintf("S%d_F%02d",scenario_table$screening_total,
                                      round(100*scenario_table$f_share))
scenario_table$scenario_type <- "finite"
scenario_table$f_screening_quota <- scenario_table$screening_total*scenario_table$f_share
scenario_table$x_screening_quota <- scenario_table$screening_total*(1-scenario_table$f_share)
scenario_table <- rbind(data.frame(screening_total=0,f_share=NA_real_,scenario_id="J_only",
                                   scenario_type="control",f_screening_quota=0,x_screening_quota=0),
                        scenario_table,
                        data.frame(screening_total=Inf,f_share=NA_real_,scenario_id="SInf",
                                   scenario_type="ideal",f_screening_quota=Inf,x_screening_quota=Inf))
scenario_table$description <- ifelse(scenario_table$scenario_type=="control","J background only",
  ifelse(scenario_table$scenario_type=="ideal","Unconstrained annual F/X screening",
    paste0("Annual screening ",scenario_table$screening_total,", F/X ",
           scenario_table$f_share,"/",1-scenario_table$f_share)))
scenario_table$scenario_label <- ifelse(scenario_table$scenario_type=="control","J only",
  ifelse(scenario_table$scenario_type=="ideal","No screening cap",
    sprintf("%s / F %s%%",format(scenario_table$screening_total,trim=TRUE),
      round(100*scenario_table$f_share))))
stopifnot(nrow(scenario_table)==17,sum(scenario_table$scenario_type=="finite")==15,
          !any(scenario_table$screening_total==800))
# Rule columns. Every finite rule gives F the share phase1_f_share for phase_years years from 2026
# and phase2_f_share after (static rules: phase_years 0); spillover moves slots one stratum cannot
# use (fewer eligible people than slots) to the other (always for static_spill; for the other new
# families per config policy_families.spillover); cell_mode rules allocate by stratum x age.
scenario_table$family <- ifelse(scenario_table$scenario_type=="finite","static",scenario_table$scenario_type)
scenario_table$phase1_f_share <- scenario_table$phase2_f_share <- scenario_table$f_share
scenario_table$phase_years <- 0; scenario_table$spillover <- FALSE; scenario_table$cell_mode <- FALSE
scenario_table$lambda <- NA_real_; scenario_table$equal_slot_of <- NA_character_
pf <- config$policy_families; K <- config$annual_screening_totals; Y0 <- config$policy_start_year
new_rule <- function(id, family, K, p1, T, p2, label, description, lambda=NA_real_, eq=NA_character_)
  data.frame(screening_total=K, f_share=if (T==0) p1 else NA_real_, scenario_id=id, scenario_type="finite",
    f_screening_quota=if (T==0) K*p1 else NA_real_, x_screening_quota=if (T==0) K*(1-p1) else NA_real_,
    description=description, scenario_label=label, family=family, phase2_f_share=p2, phase1_f_share=p1,
    phase_years=T, spillover=family=="static_spill" || isTRUE(pf$spillover), cell_mode=family=="greedy", lambda=lambda,
    equal_slot_of=eq, stringsAsFactors=FALSE)
pct <- function(x) round(100*x)
extra <- list()
if ("static_spill" %in% FAMILIES) for (k in K) for (f in config$f_allocation_fractions)
  extra[[length(extra)+1]] <- new_rule(sprintf("S%d_F%02d_sp",k,pct(f)),"static_spill",k,f,0,f,
    sprintf("%d / F %d%% + spill",k,pct(f)),paste0("Annual screening ",k,", F/X ",f,"/",1-f,", unused slots spill over"))
if ("two_phase" %in% FAMILIES) {
  # Equal-F-slot comparator: the static share with the same NOMINAL F slots over 2026 to
  # slot_window_end as each forward two-phase rule (TP). The X-first reversals (TR) are themselves
  # comparators and get none. With spillover the realised F slots can differ (F share 1.0 at large
  # capacities exceeds the F stock): f_test_share_2026_<h> in the cumulative outputs shows it.
  W <- pf$two_phase$slot_window_end - Y0 + 1
  g <- expand.grid(s1=pf$two_phase$s1, T=pf$two_phase$years, s2=pf$two_phase$s2)
  g$eq <- (g$s1*g$T + g$s2*(W-g$T))/W
  for (k in K) {
    for (i in seq_len(nrow(g))) {
      s1 <- g$s1[i]; yrs <- g$T[i]; s2 <- g$s2[i]; tag <- sprintf("%03d_%dy_%03d",pct(s1),yrs,pct(s2))
      extra[[length(extra)+1]] <- new_rule(sprintf("S%d_TP%s",k,tag),"two_phase",k,s1,yrs,s2,
        sprintf("%d / F %d%% %dy then %d%%",k,pct(s1),yrs,pct(s2)),
        paste0("Annual screening ",k,", F share ",s1," for ",yrs," years from ",Y0,", then ",s2))
      extra[[length(extra)+1]] <- new_rule(sprintf("S%d_TR%s",k,tag),"two_phase_rev",k,s2,yrs,s1,
        sprintf("%d / F %d%% %dy then %d%% (X first)",k,pct(s2),yrs,pct(s1)),
        paste0("Annual screening ",k,", X-first reversal: F share ",s2," for ",yrs," years, then ",s1))
    }
    for (e in unique(round(g$eq,4))) {
      src <- with(g[abs(round(g$eq,4)-e)<1e-12,],sprintf("S%d_TP%03d_%dy_%03d",k,pct(s1),T,pct(s2)))
      extra[[length(extra)+1]] <- new_rule(sprintf("S%d_EQ%04d",k,round(1e4*e)),"static_equal_slot",k,e,0,e,
        sprintf("%d / F %.1f%% (equal slots)",k,100*e),
        paste0("Annual screening ",k,", static F share ",e," (F slots of ",paste(src,collapse=", "),")"),
        eq=paste(src,collapse=";"))
    }
  }
}
# Greedy GL(lambda): each year the capacity fills stratum x age cells in descending value per test,
# (deaths averted + acquisitions averted / lambda) per course x expected courses per test (lambda
# Inf: deaths only), from --cell-values (scripts/cell_values.R).
CELL_VALUES <- arg("--cell-values", file.path(OUT, "cell_values.csv"))
# Library mode (cell_values.R, which writes the values) never reads them.
if (sys.nframe() > 0L) FAMILIES <- setdiff(FAMILIES, "greedy")
if ("greedy" %in% FAMILIES && !file.exists(CELL_VALUES)) {
  if (identical(arg("--families", "all"), "all")) {
    message("No cell values at ", CELL_VALUES, ": greedy rules skipped (run scripts/cell_values.R)")
    FAMILIES <- setdiff(FAMILIES, "greedy")
  } else stop("--families greedy needs --cell-values (scripts/cell_values.R)")
}
if ("greedy" %in% FAMILIES) for (k in K) for (l in as.numeric(pf$greedy$lambda))
  extra[[length(extra)+1]] <- new_rule(sprintf("S%d_GL%s",k,format(l)),"greedy",k,NA_real_,0,NA_real_,
    sprintf("%d / greedy GL(%s)",k,format(l)),
    paste0("Annual screening ",k,", greedy stratum x age cells, deaths + acquisitions/",format(l)),lambda=l)
scenario_table <- rbind(scenario_table, do.call(rbind, extra))
# Money mode: each finite rule spends the annual S$ cap matched to its test capacity.
scenario_table$budget_mode <- BUDGET_MODE
scenario_table$annual_budget_sgd <- if (BUDGET_MODE=="money")
  as.numeric(unlist(config$money_budget_sgd)[as.character(scenario_table$screening_total)]) else NA_real_
LEGACY_IDS <- scenario_table$scenario_id[scenario_table$family %in% c("control","static","ideal")]
stopifnot(!anyDuplicated(scenario_table$scenario_id), length(LEGACY_IDS)==17,
          BUDGET_MODE=="tests" || all(is.finite(scenario_table$annual_budget_sgd[scenario_table$scenario_type=="finite"])))
# --greedy-horizon: the cell values' horizon (2050 or 2100). Years after the last pulse year (2050)
# use that pulse's 2100-horizon values whatever the horizon: a 2050-horizon value of a 2050 test
# counts one year of deaths, near noise, and the allocation up to 2050 stays that of a 2050 run.
# Events are discounted 3% to 2026 like the decision analysis (config greedy.discounted).
# Value per test of a cell = value per course x expected courses per test (yield). --greedy-value:
# "plan" (main): the yield is the posterior-mean yield of the cell on the rule's own path, from the
# training draws run in lockstep under the same rule (cell_values.R); "lagged" (sensitivity): the
# courses per test the rule observed in the cell the year before (cells it did not test last year,
# and 2026, use the plan yield). Both are non-oracle: neither reads the evaluation draw's state.
# A yield taken from a fixed base path is not used: the greedy empties the cells it tests (it
# keeps no record of who was tested), so base-path yields kept it testing swept cells.
GREEDY_HORIZON <- as.integer(arg("--greedy-horizon", pf$greedy$horizon))
GREEDY_VALUE <- arg("--greedy-value", pf$greedy$value)
GREEDY_DISC <- isTRUE(pf$greedy$discounted)
stopifnot(GREEDY_VALUE %in% c("plan", "lagged"), GREEDY_HORIZON %in% c(2050L, 2100L))
# Cell values by "capacity year" (F ages 1-6, then X 1-6): d/i per course (GREEDY_HORIZON values to
# 2050, 2100 after) and y, the plan yield by format(lambda). The file must be trained for this run:
# same variant, posterior files, J history (start year, coverage) and discounting, and its excluded
# rows the evaluation sample of this run (so no evaluation draw trained it).
read_cell_values <- function(path) {
  v <- read.csv(path, stringsAsFactors = FALSE); sfx <- if (GREEDY_DISC) "_discounted" else ""
  col <- function(what, h) paste0("value_", what, "_", h, sfx, "_per_course")
  lam <- vapply(as.numeric(pf$greedy$lambda), format, "")  # one at a time: format() pads a vector
  ycol <- sprintf("yield_%d_L%s", GREEDY_HORIZON, lam)
  need <- c(col("deaths", GREEDY_HORIZON), col("infections", GREEDY_HORIZON), col("deaths", 2100), col("infections", 2100))
  stopifnot(all(c("capacity","year","stratum","age_group",need,ycol) %in% names(v)),
            all(K %in% v$capacity), !anyDuplicated(v[c("capacity","year","stratum","age_group")]),
            all(table(v$capacity, v$year) == 12), all(Y0:END_YEAR %in% v$year))
  v <- v[order(v$capacity,v$year,match(v$stratum,c("F","X")),v$age_group),]
  late <- v$year > 2050
  v$d <- ifelse(late, v[[need[3]]], v[[need[1]]]); v$i <- ifelse(late, v[[need[4]]], v[[need[2]]])
  lapply(split(v, paste(v$capacity,v$year)), function(x)
    list(d = x$d, i = x$i, y = setNames(lapply(ycol, function(k) x[[k]]), lam)))
}
check_cell_values <- function(path) {
  v <- read.csv(path, stringsAsFactors = FALSE)
  rel <- function(f) sub(paste0(ROOT,"/"), "", f, fixed = TRUE)
  ok <- c(variant = identical(unique(v$variant), VARIANT),
          posterior = identical(unique(v$posterior_files), paste(rel(posterior_files), collapse = ";")),
          eval_seed = identical(unique(v$exclude_seed), SAMPLE_SEED),
          eval_draws = length(unique(v$exclude_draws)) == 1 && unique(v$exclude_draws) >= DRAWS_PER_SEED,
          j_history = identical(unique(v$j_start_year), J_START) && isTRUE(all.equal(unique(v$j_probability), J_PROB)),
          discounting = identical(unique(v$greedy_discounted), GREEDY_DISC))
  if (!all(ok)) stop("cell values ", path, " not trained for this run (", paste(names(ok)[!ok], collapse = ", "),
                     "): rerun scripts/cell_values.R with this run's flags")
}
VALUES <- if ("greedy" %in% FAMILIES) { check_cell_values(CELL_VALUES); read_cell_values(CELL_VALUES) }
# Value per test of the 12 F/X cells (F ages 1-6, then X) for a greedy rule: (deaths + acquisitions
# / lambda) per course x yield. prev: last year's list(tests, starts) by cell on the rule's own path.
cell_value <- function(row, year, prev=NULL) {
  v <- VALUES[[paste(row$screening_total, year)]]
  y <- v$y[[format(row$lambda)]]
  stopifnot(!is.null(v), length(v$d) == 12, length(y) == 12)
  if (GREEDY_VALUE=="lagged" && !is.null(prev)) {
    seen <- prev$tests >= 1  # a cell tested last year: its observed courses per test
    y[seen] <- (prev$starts/prev$tests)[seen]
  }
  x <- (v$d + if (is.finite(row$lambda)) v$i/row$lambda else 0) * y
  ifelse(is.finite(x), x, -Inf)
}
# Expected programme cost of one test (S$; 1 in tests mode) from year-start stock: antibody test,
# RNA test if antibody-positive, and a course (consultations, DAA, RBV in DC/HCC) if found treatable.
course_sgd <- function() price["sof_vel_course"]+config$consultations_per_start*price["consultation"]
unit_cost <- function(n, ab, t, adv) if (BUDGET_MODE=="tests") rep(1,length(n)) else
  as.numeric(price["antibody"] + ifelse(n>0, ab/n, 0)*price["rna"] +
    ifelse(n>0, t/n, 0)*LINKAGE*(course_sgd() + ifelse(t>0, adv/t, 0)*price["ribavirin_course"]))
f_share_in <- function(row, year) if (year-Y0 < row$phase_years) row$phase1_f_share else row$phase2_f_share
# Tests bought by budgets b (F, X) at unit costs u with eligible stocks n; with spillover the budget a
# stratum cannot spend goes to the other.
stratum_tests <- function(b, u, n, spill) {
  if (spill) b <- b + rev(pmax(0, b - n*u))
  pmin(b/u, n)
}
# One year's allocation: F and X plans, per-stratum capacities and, for cell rules, 24 cell capacities.
# The 17 original strategies in tests mode take the original path unchanged.
allocate <- function(row, year, y, tweak=NULL, prev=NULL) {
  if (row$scenario_type!="finite" || (row$family=="static" && BUDGET_MODE=="tests")) {
    f <- screen_plan(y,2,row$f_screening_quota); x <- screen_plan(y,3,row$x_screening_quota)
    return(list(f=f,x=x,cap=c(Inf,Inf,f$treatment_capacity,x$treatment_capacity)))
  }
  B <- if (BUDGET_MODE=="money") row$annual_budget_sgd else row$screening_total
  st <- lapply(2:3, cell_stats, y=y)
  tot <- function(field) vapply(st, function(z) sum(z[[field]]), 0)
  if (!row$cell_mode && is.null(tweak)) {
    sh <- f_share_in(row, year)
    t <- stratum_tests(B*c(sh,1-sh), unit_cost(tot("n"),tot("ab"),tot("t"),tot("adv")), tot("n"), row$spillover)
    f <- screen_plan(y,2,t[1]); x <- screen_plan(y,3,t[2])
    return(list(f=f,x=x,cap=c(Inf,Inf,f$treatment_capacity,x$treatment_capacity)))
  }
  n <- c(st[[1]]$n, st[[2]]$n)
  u <- unit_cost(n, c(st[[1]]$ab,st[[2]]$ab), c(st[[1]]$t,st[[2]]$t), c(st[[1]]$adv,st[[2]]$adv))
  if (row$family=="greedy") {
    # Value per budget unit: per test, or per S$ in money mode (u = 1 in tests mode).
    tests <- numeric(12); left <- B
    for (j in order(-cell_value(row, year, prev)/u)) {
      if (left <= 0) break
      tests[j] <- min(n[j], left/u[j]); left <- left - tests[j]*u[j]
    }
  } else {  # stratum rule spread over ages in proportion to the eligible stock (cell_values.R pulses)
    sh <- f_share_in(row, year)
    t <- stratum_tests(B*c(sh,1-sh), unit_cost(tot("n"),tot("ab"),tot("t"),tot("adv")), tot("n"), row$spillover)
    tests <- c(ifelse(n[1:6]>0, t[1]*n[1:6]/sum(n[1:6]), 0), ifelse(n[7:12]>0, t[2]*n[7:12]/sum(n[7:12]), 0))
  }
  if (!is.null(tweak)) tests <- tweak(year, tests, n)
  f <- cell_plan(st[[1]], tests[1:6]); x <- cell_plan(st[[2]], tests[7:12])
  list(f=f, x=x, cap=rep(Inf,4), cell_cap=c(rep(Inf,12), f$cap6, x$cap6), tests=pmin(tests, n))
}

known_pass <- function(ratio,threshold) ifelse(is.finite(ratio),ratio<=threshold,NA)
join_pass <- function(a,b) ifelse(is.na(a)|is.na(b),NA,a & b)
# WHO 2030 targets: incidence at most 20% and HCV deaths at most 35% of 2015 (whole model and F/X).
add_pass <- function(x) {
  x$who_incidence_pass <- known_pass(x$incidence_ratio_2015,.2)
  x$who_mortality_pass <- known_pass(x$mortality_ratio_2015,.35)
  x$who_joint_pass <- join_pass(x$who_incidence_pass,x$who_mortality_pass)
  x$fx_incidence_pass <- known_pass(x$fx_incidence_ratio_2015,.2)
  x$fx_mortality_pass <- known_pass(x$fx_mortality_ratio_2015,.35)
  x$fx_joint_pass <- join_pass(x$fx_incidence_pass,x$fx_mortality_pass)
  x
}

# Cumulative outcomes from 2026 to each horizon (2030, 2040 and END_YEAR), one row per scenario:
# new infections and liver deaths (the WHO mortality outcome), events averted against J only and
# against no treatment, discounted programme cost (testing, consultation, DAA; no downstream care)
# and treatment courses. Cost per event averted divides discounted cost by events averted
# discounted at the same rate to 2026; it is NA when fewer than MIN_AVERTED events are averted.
MIN_AVERTED <- 1
HORIZONS <- sort(unique(c(WHO_YEAR,intersect(c(2040L,2050L),WHO_YEAR:END_YEAR),END_YEAR)))
per_averted <- function(cost,averted) ifelse(averted>=MIN_AVERTED,cost/averted,NA_real_)
cumulative_outcomes <- function(traj,no_tx,process,endpoint) {
  ids <- endpoint$scenario_id
  disc <- function(year) (1+config$discount_rate)^-(year-config$discount_base_year)
  out <- data.frame(scenario_id=ids,who_joint_pass=endpoint$who_joint_pass,stringsAsFactors=FALSE)
  added <- list()
  for (h in HORIZONS) {
    tr <- traj[traj$year>=config$policy_start_year & traj$year<=h,]
    nt <- no_tx[no_tx$year>=config$policy_start_year & no_tx$year<=h,]
    pr <- process[process$year<=h,]
    tot <- function(d,col,w=1) as.numeric(tapply(d[[col]]*w,d$scenario_id,sum)[ids])
    inf <- tot(tr,"incidence"); ld <- tot(tr,"mortality"); hd <- tot(tr,"hcv_mortality")
    dinf <- tot(tr,"incidence",disc(tr$year)); dld <- tot(tr,"mortality",disc(tr$year))
    nt_inf <- sum(nt$incidence); nt_ld <- sum(nt$mortality)
    nt_dinf <- sum(nt$incidence*disc(nt$year)); nt_dld <- sum(nt$mortality*disc(nt$year))
    cost <- tot(pr,"discounted_cost_total_sgd"); courses <- tot(pr,"treatment_starts")
    j <- ids=="J_only"; incr <- cost-cost[j]
    v <- list(new_infections=inf,liver_deaths=ld,hcv_deaths=hd,
      infections_averted_vs_no_treatment=nt_inf-inf,liver_deaths_averted_vs_no_treatment=nt_ld-ld,
      infections_averted_vs_j_only=inf[j]-inf,liver_deaths_averted_vs_j_only=ld[j]-ld,
      programme_cost_sgd=cost,incremental_programme_cost_vs_j_only_sgd=incr,treatment_courses=courses,
      cost_per_infection_averted_vs_no_treatment_sgd=per_averted(cost,nt_dinf-dinf),
      cost_per_liver_death_averted_vs_no_treatment_sgd=per_averted(cost,nt_dld-dld),
      cost_per_infection_averted_vs_j_only_sgd=per_averted(incr,dinf[j]-dinf),
      cost_per_liver_death_averted_vs_j_only_sgd=per_averted(incr,dld[j]-dld))
    for (k in names(v)) out[[paste0(k,"_2026_",h)]] <- v[[k]]
    # Added columns (appended after all original ones below): F/X tests and courses, events averted
    # discounted like the costs (3% to 2026), and events averted per 1,000 F/X antibody tests and
    # per incremental treatment course (all strata) against J only.
    fx <- pr[pr$stratum %in% c("F","X"),]
    tests <- tot(fx,"antibody_tests"); dcourses <- courses-courses[j]
    per <- function(x,n,k=1) ifelse(n>1e-9,k*x/n,NA_real_)
    added[[as.character(h)]] <- list(fx_antibody_tests=tests,fx_treatment_courses=tot(fx,"treatment_starts"),
      # discounted like events and costs, so decision_analysis.R needs no annual-series ratio
      discounted_fx_antibody_tests=tot(fx,"antibody_tests",disc(fx$year)),
      discounted_fx_treatment_courses=tot(fx,"treatment_starts",disc(fx$year)),
      discounted_infections_averted_vs_no_treatment=nt_dinf-dinf,discounted_liver_deaths_averted_vs_no_treatment=nt_dld-dld,
      discounted_infections_averted_vs_j_only=dinf[j]-dinf,discounted_liver_deaths_averted_vs_j_only=dld[j]-dld,
      liver_deaths_averted_vs_j_only_per_1000_tests=per(ld[j]-ld,tests,1000),
      infections_averted_vs_j_only_per_1000_tests=per(inf[j]-inf,tests,1000),
      liver_deaths_averted_vs_j_only_per_course=per(ld[j]-ld,dcourses),
      infections_averted_vs_j_only_per_course=per(inf[j]-inf,dcourses),
      f_test_share=per(tot(fx[fx$stratum=="F",],"antibody_tests"),tests),  # realised F share of F/X tests
      background_courses=tot(pr,"background_starts"),  # hospital care outside the programmes (MAT-14)
      discounted_background_cost_sgd=tot(pr,"cost_background_sgd",(1+config$discount_rate)^-(pr$year-config$discount_base_year)))
  }
  for (h in names(added)) for (k in names(added[[h]])) out[[paste0(k,"_2026_",h)]] <- added[[h]][[k]]
  stopifnot(all(is.finite(out[[paste0("programme_cost_sgd_2026_",END_YEAR)]])),
            all(abs(out$programme_cost_sgd_2026_2030-endpoint$total_discounted_cost_2026_2030_sgd)<1e-5))
  out
}

# One full policy analysis for one posterior parameter vector. Returns list(invalid = TRUE) if the
# 2015 snapshot is not at equilibrium (NULL is reserved for a worker that died).
evaluate_draw <- function(theta, setup_only=FALSE, psa=NULL) {
if (!is.null(psa)) price <<- base_price * psa$cost  # forked worker: this draw's unit prices
base <- build_params(theta, if (is.null(psa)) fit$base_params else modifyList(fit$base_params, psa$override))
snapshot_data <- setup_env$data; snapshot_data$t_start <- 0; snapshot_data$t_end <- 150
snapshot_data$save_every <- round(1 / snapshot_data$dt)  # yearly rows: all the equilibrium check and the end state need
snapshot <- run_sim(base, snapshot_data)
if (!check_equilibrium(snapshot)$pass) return(list(invalid = TRUE))
policy_params <- base
# Costed regimen is SOF/VEL alone. Use the model's RBV-free DC SVR branch.
policy_params$alpha_DC <- policy_params$alpha_DC_neg
# Regimen sensitivity: DC and HCC share one SVR, RBV-free or with RBV (NC/CC unchanged).
if (REGIMEN != "main") policy_params$alpha_DC <- policy_params$alpha_HCC <-
  if (REGIMEN == "rbv") policy_params$alpha_DC_pos else policy_params$alpha_DC_neg
policy_params$tau_min_age <- 1L; policy_params$tau_max_age <- 6L
policy_params$tau_by_stratum <- rep(0, 16)
pre_pm <- policy_params
j_pm <- set_tau(policy_params, 1, tau_j)
fx_pm <- set_tau(set_tau(j_pm, 2, tau_fx), 3, tau_fx)
# Annual new infections and HCV deaths are events summed over the simulated calendar year (the WHO
# targets compare yearly counts); population columns are end-of-year stocks.
rate_row <- function(z, year, id) {
  r <- annual_events(z,j_pm); y <- state_from(z)
  data.frame(scenario_id=id, year=year, incidence=r["incidence"], mortality=r["mortality"],
    fx_incidence=r["fx_incidence"], fx_mortality=r["fx_mortality"], hcv_mortality=r["hcv_mortality"],
    viremic=sum(sapply(0:3,function(s) sum_state(y,s,1:3))),
    total=sum(y), fx_viremic=sum(sapply(2:3,function(s) sum_state(y,s,1:3))),
    fx_population=sum(sapply(2:3,function(s) sum_state(y,s))),
    stringsAsFactors=FALSE)
}
# Same calibrated 2015 state and same 2016--2025 history (J treated from J_START) for every policy.
initial <- state_from(snapshot)
base_rates <- rate_row(rbind(c(149,initial),c(150,initial)),2015,"common_history")  # 2015 is at equilibrium: one year at the snapshot's rate
history <- list(); hist_j_starts <- numeric(); y <- initial
for (year in 2016:2025) {
  z <- run_year(y,year,if (year<J_START) pre_pm else j_pm)
  y <- state_from(z)
  history[[as.character(year)]] <- rate_row(z,year,"common_history")
  if (year>=J_START) hist_j_starts <- c(hist_j_starts,z[nrow(z),483])
}
common_2026_state <- y
history_trajectory <- do.call(rbind,c(list(base_rates),history))
stopifnot(INFLOW!="constant" ||  # equilibrium check of the 2015 base (observed inflow moves 2016 by design)
          (abs(history$`2016`$incidence/base_rates$incidence-1)<1e-3 &&
           abs(history$`2016`$mortality/base_rates$mortality-1)<1e-3))
stopifnot(length(hist_j_starts)==config$policy_start_year-J_START,J_PROB==0 || all(hist_j_starts>0))
# One policy from state y over `years`. tweak(year, tests, n) may change a cell rule's 12 F/X cell
# tests (scripts/cell_values.R pulses); keep_states stores each year-start state.
run_policy <- function(row, y=common_2026_state, years=config$policy_start_year:END_YEAR,
                       tweak=NULL, keep_states=FALSE) {
  id <- row$scenario_id
  rows <- list(); trajectories <- list(); cells <- list(); states <- list(); prev <- NULL
  for (year in years) {
    if (keep_states) states[[as.character(year)]] <- y
    a <- allocate(row,year,y,tweak,prev); f <- a$f; x <- a$x
    pm <- if (row$scenario_type=="control") j_pm else fx_pm
    if (SCREENED_HAZARD && row$scenario_type!="control")  # STR-07 bound: starts scale with the screened share
      for (k in 2:3) { pl <- if (k==2) f else x
        sh <- if (is.finite(pl$eligible) && pl$eligible>0) min(1,pl$screened/pl$eligible) else 0
        pm$tau_by_stratum[k*4+TREATED_STAGES] <- pm$tau_by_stratum[k*4+TREATED_STAGES]*sh }
    z <- run_year(y,year,pm,a$cap,a$cell_cap)
    if (year==WHO_YEAR) stopifnot(abs(z[nrow(z),1]-(150+WHO_YEAR-2015))<1e-8)
    if (!is.null(a$cell_cap))  # starts per cell within the cell quotas (columns 498-521)
      stopifnot(all(z[nrow(z),498:521] <= a$cell_cap+1e-6))
    y <- state_from(z)
    rows[[paste0(year,"J")]] <- process_row(id,year,1,NULL,z,j_tests(z,pm))
    rows[[paste0(year,"F")]] <- process_row(id,year,2,f,z)
    rows[[paste0(year,"X")]] <- process_row(id,year,3,x,z)
    trajectories[[as.character(year)]] <- rate_row(z,year,id)
    if (!is.null(a$tests)) cells[[as.character(year)]] <- data.frame(scenario_id=id,year=year,
      stratum=rep(c("F","X"),each=6),age_group=rep(1:6,2),tests=a$tests,
      treatment_starts=z[nrow(z),498+12:23],stringsAsFactors=FALSE)
    if (!is.null(a$tests)) prev <- list(tests=a$tests, starts=z[nrow(z),498+12:23])  # observed by the programme
  }
  list(process=add_cost(do.call(rbind,rows)),trajectory=do.call(rbind,trajectories),
       cells=if (length(cells)) do.call(rbind,cells),states=states)
}
if (setup_only) return(environment())  # scripts/cell_values.R: the draw's 2026 state and functions
# Counterfactual with no treatment in any stratum, 2015 to END_YEAR (shows the effect of J treatment).
no_tx <- list(base_rates); y <- initial
for (year in 2016:END_YEAR) {
  z <- run_year(y,year,pre_pm); y <- state_from(z)
  no_tx[[as.character(year)]] <- rate_row(z,year,"no_treatment")
}
no_tx <- do.call(rbind,no_tx); no_tx$scenario_id <- "no_treatment"; rownames(no_tx) <- NULL
for (metric in c("incidence","mortality","fx_incidence","fx_mortality","hcv_mortality"))
  no_tx[[paste0(metric,"_ratio_2015")]] <- no_tx[[metric]]/base_rates[[metric]]
runs <- lapply(seq_len(nrow(scenario_table)),function(i) run_policy(scenario_table[i,]))
process <- do.call(rbind,lapply(runs,`[[`,"process"))
process_all <- process; process <- process[process$year<=WHO_YEAR,]
trajectories <- do.call(rbind,lapply(seq_along(runs),function(i) {
  h <- history_trajectory; h$scenario_id <- scenario_table$scenario_id[i]
  rbind(h,runs[[i]]$trajectory)
}))
rownames(process)<-NULL;rownames(trajectories)<-NULL
stopifnot(all(is.finite(process$cost_total_sgd)),all(process$cost_total_sgd>=0),
          nrow(process)==nrow(scenario_table)*(WHO_YEAR-config$policy_start_year+1)*3,
          all(table(process$scenario_id,process$year,process$stratum)==1),
          all(abs(process$cost_total_sgd-rowSums(process[,c("cost_antibody_sgd",
            "cost_rna_sgd","cost_consultation_sgd","cost_daa_sgd")]))<1e-7),
          X_OUTREACH>0 || all(abs(process$cost_antibody_sgd-process$antibody_tests*price["antibody"])<1e-7),
          all(abs(process$cost_daa_sgd-process$treatment_starts*price["sof_vel_course"]-
                    process$advanced_stage_starts*price["ribavirin_course"])<1e-7),
          STAGES=="all" || all(process$advanced_stage_starts<1e-8),
          all(abs(process$consultation_visits-process$treatment_starts)<1e-7),
          all(process$treatment_starts[process$stratum %in% c("F","X")] <=
                process$treatment_capacity[process$stratum %in% c("F","X")]+1e-6),
          all(process$treatment_starts[process$scenario_id=="J_only" &
                                         process$stratum %in% c("F","X")]<1e-8))
b <- base_rates[1,]
safe_ratio <- function(x,denominator) if (is.finite(denominator) && denominator>0)
  x/denominator else rep(NA_real_,length(x))
for (metric in c("incidence","mortality","fx_incidence","fx_mortality","hcv_mortality"))
  trajectories[[paste0(metric,"_ratio_2015")]] <- safe_ratio(trajectories[[metric]],as.numeric(b[[metric]]))
trajectories <- add_pass(trajectories)
# Full horizon (policies and no treatment) for the long trajectories; 2026-2030 outputs below as before.
long_cols <- c("scenario_id","year","incidence","mortality","hcv_mortality",
  paste0(c("incidence","mortality","hcv_mortality"),"_ratio_2015"))
long_trajectories <- rbind(trajectories[long_cols],no_tx[long_cols])
trajectories_all <- trajectories
trajectories <- trajectories[trajectories$year<=WHO_YEAR,]; rownames(trajectories) <- NULL
no_tx_all <- no_tx; no_tx <- no_tx[no_tx$year<=WHO_YEAR,]; rownames(no_tx) <- NULL
endpoint <- subset(trajectories,year==WHO_YEAR)
endpoint <- endpoint[match(scenario_table$scenario_id,endpoint$scenario_id),]
fxsum <- aggregate(cbind(actual_screened,antibody_tests,rna_tests,rna_positive,
  chronic_identified,treatment_capacity,treatment_starts,treatment_completions,
  treatment_cures,discounted_cost_total_sgd)~scenario_id,subset(process,stratum %in% c("F","X")),sum)
names(fxsum)[-1] <- paste0("fx_",names(fxsum)[-1])
endpoint <- merge(endpoint,fxsum,by="scenario_id",sort=FALSE)
jtotal <- aggregate(discounted_cost_total_sgd~scenario_id,subset(process,stratum=="J"),sum)
names(jtotal)[2] <- "j_discounted_cost_2026_2030_sgd"
endpoint <- merge(endpoint,jtotal,by="scenario_id",sort=FALSE)
endpoint <- endpoint[match(scenario_table$scenario_id,endpoint$scenario_id),]
endpoint$total_discounted_cost_2026_2030_sgd <- endpoint$j_discounted_cost_2026_2030_sgd+
  endpoint$fx_discounted_cost_total_sgd
control_cost <- endpoint$total_discounted_cost_2026_2030_sgd[endpoint$scenario_id=="J_only"]
endpoint$incremental_discounted_cost_vs_j_only_sgd <- endpoint$total_discounted_cost_2026_2030_sgd-control_cost
endpoint$incidence_reduction <- 1-endpoint$incidence_ratio_2015
endpoint$mortality_reduction <- 1-endpoint$mortality_ratio_2015
endpoint$fx_incidence_reduction <- 1-endpoint$fx_incidence_ratio_2015
endpoint$fx_mortality_reduction <- 1-endpoint$fx_mortality_ratio_2015
endpoint$hcv_mortality_reduction <- 1-endpoint$hcv_mortality_ratio_2015  # secondary: liver + extrahepatic deaths
# Model outputs count expected courses, not distinct people.
treatment <- aggregate(cbind(treatment_starts,treatment_completions,treatment_cures)~scenario_id+stratum,
                       process,sum)
annual <- process
annual <- annual[order(annual$scenario_id,annual$year,annual$stratum),]
for (item in c("actual_screened","antibody_tests","rna_tests","rna_positive",
               "chronic_identified","treatment_starts","treatment_completions",
               "treatment_cures","consultation_visits","discounted_cost_antibody_sgd",
               "discounted_cost_rna_sgd","discounted_cost_consultation_sgd",
               "discounted_cost_daa_sgd","discounted_cost_total_sgd")) {
  annual[[paste0("cumulative_",item)]] <- ave(annual[[item]],
    interaction(annual$scenario_id,annual$stratum,drop=TRUE),FUN=cumsum)
}
for (id in scenario_table$scenario_id) {
  ix <- annual$scenario_id==id
  stopifnot(abs(sum(annual$discounted_cost_total_sgd[ix])-
    endpoint$total_discounted_cost_2026_2030_sgd[endpoint$scenario_id==id])<1e-5)
}
stopifnot(all(process$year>=config$policy_start_year & process$year<=WHO_YEAR),
  all(is.finite(process$discounted_cost_total_sgd)),
  all(abs(process$discount_factor-(1.03)^-(process$year-2026))<1e-12))
item_cols <- c("discounted_cost_daa_sgd","discounted_cost_antibody_sgd",
  "discounted_cost_rna_sgd","discounted_cost_consultation_sgd")
item_totals <- aggregate(process[item_cols],list(scenario_id=process$scenario_id),sum)
stopifnot(all(abs(rowSums(item_totals[-1])-
  endpoint$total_discounted_cost_2026_2030_sgd[match(item_totals$scenario_id,endpoint$scenario_id)])<1e-5))
endpoint$total_treatment_starts <- as.numeric(tapply(process$treatment_starts,process$scenario_id,sum)[endpoint$scenario_id])
stratum_totals <- aggregate(cbind(discounted_cost_total_sgd,treatment_starts)~scenario_id+stratum,process,sum)
cumulative <- cumulative_outcomes(trajectories_all,no_tx_all,process_all,endpoint)
cells <- do.call(rbind,lapply(runs,`[[`,"cells"))
list(no_tx=no_tx,process=annual,trajectories=trajectories,endpoint=endpoint,treatment=treatment,
     item_totals=item_totals,stratum_totals=stratum_totals,cumulative=cumulative,
     long_trajectories=long_trajectories,cells=cells)
}

# ---- Aggregate over posterior draws: median and 95% UI (2.5th-97.5th percentile) ----
q_ui <- function(x,p) { x <- x[!is.na(x)]; if (!length(x)) return(NA_real_)
  if (all(x==x[1])) return(x[1]); unname(quantile(x,p,type=7,names=FALSE)) }
agg_draws <- function(dfs,keys) {
  d <- dfs[[1]]; n <- nrow(d)
  for (x in dfs) stopifnot(nrow(x)==n,identical(x[keys],d[keys]))
  out <- d[,keys,drop=FALSE]
  for (col in setdiff(names(d),keys)) {
    if (!is.numeric(d[[col]]) && !is.logical(d[[col]])) next
    m <- matrix(vapply(dfs,function(x) as.numeric(x[[col]]),numeric(n)),nrow=n)
    if (is.logical(d[[col]])) { out[[paste0(col,"_prob")]] <- rowMeans(m,na.rm=TRUE); next }
    s <- apply(m,1,function(v) c(median(v,na.rm=TRUE),q_ui(v,.025),q_ui(v,.975)))
    out[[col]] <- s[1,]; out[[paste0(col,"_lo")]] <- s[2,]; out[[paste0(col,"_hi")]] <- s[3,]
  }
  rownames(out) <- NULL; out
}
# Library mode (source()d by scripts/cell_values.R): stop before the draw loop and the outputs.
if (sys.nframe() == 0L) {
cat("Running",nrow(scenario_table),"policies x",nrow(draw_table),"posterior draws (",
    paste(table(draw_table$seed),collapse="+"),"per seed ) on",N_CORES,"cores...\n")
psa_list <- if (!is.null(PSA_SEED)) { set.seed(PSA_SEED); lapply(seq_len(nrow(draw_table)), function(i) psa_fixed_inputs()) }
if (!is.null(PSA_SEED)) write.csv(cbind(draw_table[c("seed","draw")], do.call(rbind, lapply(psa_list, function(p)
  c(unlist(p$override), setNames(p$cost, paste0("cost_mult_", names(p$cost))))))),
  file.path(OUT,"psa_inputs.csv"), row.names=FALSE)
results <- parallel::mclapply(seq_len(nrow(draw_table)),function(i)
  tryCatch(evaluate_draw(as.numeric(draw_table[i,theta_cols]), psa=psa_list[[i]]),error=function(e) e),
  mc.cores=N_CORES,mc.preschedule=TRUE)
if (any(vapply(results,function(r) is.null(r) || inherits(r,"try-error"),logical(1))))
  stop("A parallel worker returned no result (crashed or killed)")
errors <- vapply(results,function(r) inherits(r,"error"),logical(1))
if (any(errors)) stop("Draw failed: ",conditionMessage(results[[which(errors)[1]]]))
valid <- !vapply(results,function(r) isTRUE(r$invalid),logical(1))
cat("Valid draws:",sum(valid),"of",length(valid),"(equilibrium failures:",sum(!valid),")\n")
draw_seed <- draw_table$seed[valid]; results <- results[valid]
MIN_VALID_SHARE <- as.numeric(arg("--min-valid-share", 0.9))
stopifnot(length(results) > 0, length(results)>=MIN_VALID_SHARE*length(valid))
writeLines(c(paste("draws_requested", length(valid)), paste("draws_valid", sum(valid)),
             paste("j_start_year", J_START), paste("j_annual_start_probability", J_PROB),
             if (INFLOW != "constant") paste("inflow", INFLOW),
             if (END_YEAR != WHO_YEAR) paste("end_year", END_YEAR),
             if (LINKAGE != 1) paste("linkage", LINKAGE),
             if (STAGES != "all") paste("stages", STAGES),
             if (REGIMEN != "main") paste("regimen", REGIMEN),
             if (REGIMEN == "rbv") paste("ribavirin_course_sgd", price["ribavirin_course"]),
             if (BG_PROB > 0) c(paste("background_care", BG_PROB), paste("background_year", BG_YEAR)),
             if (ATTEND != 1) paste("attendance", ATTEND), if (X_OUTREACH > 0) paste("x_outreach_sgd", X_OUTREACH),
             if (SCREENED_HAZARD) "screened_hazard TRUE", if (!is.null(PSA_SEED)) paste("psa_seed", PSA_SEED),
             paste("command_args", gsub(" ", "%20", paste(args, collapse = "|"))),
             if (!is.null(PARAM_FILE)) paste("param_override", jsonlite::toJSON(override, auto_unbox = TRUE, digits = NA)),
             if (VARIANT != "main") paste("variant", VARIANT),
             if (fit$base_params$relapse_rate != 0) paste("fit_relapse_rate", fit$base_params$relapse_rate),
             if (BUDGET_MODE != "tests") paste("budget_mode", BUDGET_MODE),
             if (length(FAMILIES)) paste("families", paste(FAMILIES, collapse = ",")),
             # One "key value" pair per line (decision_analysis.R, figures.py and facts.py parse two tokens).
             if ("greedy" %in% FAMILIES) c(paste("cell_values", gsub(" ", "%20", sub(paste0(ROOT,"/"), "", CELL_VALUES, fixed = TRUE))),
               paste("greedy_horizon", GREEDY_HORIZON), paste("greedy_value", GREEDY_VALUE),
               paste("greedy_discounted", GREEDY_DISC))),
           file.path(OUT,"draw_validity.txt"))
collect <- function(name) lapply(results,`[[`,name)
process <- agg_draws(collect("process"),c("scenario_id","year","stratum"))
trajectories <- agg_draws(collect("trajectories"),c("scenario_id","year"))
no_treatment <- agg_draws(collect("no_tx"),c("scenario_id","year"))
write.csv(no_treatment,file.path(OUT,"no_treatment_trajectory.csv"),row.names=FALSE)
endpoint_draws <- collect("endpoint")
endpoint <- agg_draws(endpoint_draws,"scenario_id")
# Draw-level 2030 endpoints for key outcomes.
key_cols <- c("scenario_id","incidence_reduction","mortality_reduction","who_incidence_pass",
  "who_mortality_pass","who_joint_pass","total_discounted_cost_2026_2030_sgd","fx_treatment_starts",
  "hcv_mortality_reduction")
write.csv(do.call(rbind,lapply(seq_along(endpoint_draws),function(i)
  cbind(draw=i,seed=draw_seed[i],endpoint_draws[[i]][,intersect(key_cols,names(endpoint_draws[[i]]))]))),
  file.path(OUT,"scenario_2030_draws.csv"),row.names=FALSE)
treatment <- agg_draws(collect("treatment"),c("scenario_id","stratum"))
# Cumulative outcomes and cost per event averted: per draw, then median and 95% UI.
cumulative_draws <- collect("cumulative")
fam <- function(d) { d$family <- scenario_table$family[match(d$scenario_id,scenario_table$scenario_id)]; d }  # last column
write.csv(fam(do.call(rbind,lapply(seq_along(cumulative_draws),function(i)
  cbind(draw=i,seed=draw_seed[i],cumulative_draws[[i]])))),file.path(OUT,"scenario_cumulative_draws.csv"),row.names=FALSE)
write.csv(fam(agg_draws(cumulative_draws,"scenario_id")),file.path(OUT,"scenario_cumulative_summary.csv"),row.names=FALSE)
# Greedy rules: tests and treatment starts per stratum x age cell and year (median and 95% UI).
if ("greedy" %in% FAMILIES) write.csv(agg_draws(collect("cells"),c("scenario_id","year","stratum","age_group")),
  file.path(OUT,"greedy_cell_allocation.csv"),row.names=FALSE)
write.csv(agg_draws(collect("long_trajectories"),c("scenario_id","year")),
  file.path(OUT,"scenario_trajectories_long.csv"),row.names=FALSE)
item_totals <- agg_draws(collect("item_totals"),"scenario_id")
stratum_totals <- agg_draws(collect("stratum_totals"),c("scenario_id","stratum"))
# Pass flags use the median reductions shown in the figures; *_prob columns give the share of draws passing.
trajectories <- add_pass(trajectories); endpoint <- add_pass(endpoint)
endpoint <- merge(endpoint,scenario_table,by="scenario_id",sort=FALSE)
endpoint <- endpoint[match(scenario_table$scenario_id,endpoint$scenario_id),]
rownames(endpoint) <- NULL
endpoint$target_status <- ifelse(is.na(endpoint$who_joint_pass),"Unknown",
  ifelse(endpoint$who_joint_pass,"PASS","FAIL"))
endpoint$n_posterior_draws <- length(results)
endpoint$discount_rate <- config$discount_rate
endpoint$discount_base_year <- config$discount_base_year
endpoint$price_year <- config$price_year
endpoint$price_basis <- config$price_basis
# Per-file medians show whether the posterior files agree.
by_seed <- do.call(rbind,lapply(sort(unique(draw_seed)),function(k) {
  e <- agg_draws(endpoint_draws[draw_seed==k],"scenario_id")
  e <- e[,c("scenario_id","incidence_reduction","incidence_reduction_lo","incidence_reduction_hi",
            "mortality_reduction","mortality_reduction_lo","mortality_reduction_hi",
            "total_discounted_cost_2026_2030_sgd","total_discounted_cost_2026_2030_sgd_lo",
            "total_discounted_cost_2026_2030_sgd_hi","who_joint_pass_prob")]
  data.frame(seed=k,n_draws=sum(draw_seed==k),e)
}))
# Formatted "median (95% UI: lo-hi)" text for tables and the report.
ui_text <- function(col,scale=1,digits=1,prefix="",suffix="") {
  f <- function(v) paste0(prefix,formatC(v*scale,format="f",digits=digits,big.mark=","),suffix)
  sprintf("%s (95%% UI: %s\u2013%s)",f(endpoint[[col]]),f(endpoint[[paste0(col,"_lo")]]),f(endpoint[[paste0(col,"_hi")]]))
}
endpoint$incidence_reduction_text <- ui_text("incidence_reduction",100,1,suffix="%")
endpoint$mortality_reduction_text <- ui_text("mortality_reduction",100,1,suffix="%")
endpoint$hcv_mortality_reduction_text <- ui_text("hcv_mortality_reduction",100,1,suffix="%")
endpoint$total_cost_text <- ui_text("total_discounted_cost_2026_2030_sgd",1e-6,2,prefix="S$",suffix="m")
endpoint$incremental_cost_text <- ui_text("incremental_discounted_cost_vs_j_only_sgd",1e-6,2,prefix="S$",suffix="m")
endpoint$fx_starts_text <- ui_text("fx_treatment_starts",1,0)
endpoint$j_starts_text <- local({
  # J starts: use per-draw sums for the interval.
  jd <- agg_draws(lapply(collect("process"),function(p) {
    a <- aggregate(treatment_starts~scenario_id,subset(p,stratum=="J"),sum)
    a[match(scenario_table$scenario_id,a$scenario_id),]}),"scenario_id")
  f <- function(v) formatC(v,format="f",digits=0,big.mark=",")
  sprintf("%s (95%% UI: %s\u2013%s)",f(jd$treatment_starts),f(jd$treatment_starts_lo),f(jd$treatment_starts_hi))})
endpoint$joint_pass_probability <- endpoint$who_joint_pass_prob
annual <- process
stopifnot(nrow(process)==nrow(scenario_table)*(WHO_YEAR-config$policy_start_year+1)*3)
writeLines(paste0("Posterior draws: ",DRAWS_PER_SEED," random draws from each posterior file (valid: ",
  paste(paste0("file ",sort(unique(draw_seed)),": ",as.vector(table(draw_seed))),collapse=", "),
  "); sampling seed ",SAMPLE_SEED,". Medians and 95% UIs (2.5th-97.5th percentiles) across draws.\nSources: ",
  paste(sub(paste0(ROOT,"/"),"",posterior_files,fixed=TRUE),collapse="; ")),file.path(OUT,"calibration_source.txt"))  # repo-relative
write.csv(scenario_table,file.path(OUT,"scenario_definitions.csv"),row.names=FALSE)
write.csv(trajectories,file.path(OUT,"scenario_trajectories.csv"),row.names=FALSE)
write.csv(treatment,file.path(OUT,"scenario_treatment_summary.csv"),row.names=FALSE)
write.csv(annual,file.path(OUT,"scenario_annual_services_costs.csv"),row.names=FALSE)
write.csv(subset(endpoint,target_status=="PASS"),file.path(OUT,"target_scenario_treatment_summary.csv"),row.names=FALSE)
# Sensitivity on unit costs alone; model events and epidemiology are held fixed.
for (mult in config$cost_sensitivity_multiplier) for (suffix in c("","_lo","_hi")) {
  field <- paste0("cost_x",gsub("\\.","_",as.character(mult)),"_sgd",suffix)
  endpoint[[field]] <- endpoint[[paste0("total_discounted_cost_2026_2030_sgd",suffix)]]*mult
}
write.csv(endpoint,file.path(OUT,"scenario_2030_summary.csv"),row.names=FALSE)
if (requireNamespace("writexl",quietly=TRUE)) writexl::write_xlsx(
  list(Definitions=scenario_table,Endpoint=endpoint,BySeed=by_seed,Annual=annual,Treatment=treatment),
  file.path(OUT,"scenario_results.xlsx"))
# Medians of per-draw totals, for the cost figures in scripts/figures.py.
write.csv(stratum_totals,file.path(OUT,"scenario_stratum_totals.csv"),row.names=FALSE)
write.csv(item_totals,file.path(OUT,"scenario_item_totals.csv"),row.names=FALSE)

cat("Wrote", nrow(scenario_table), "policies to", OUT, "\n")
}
