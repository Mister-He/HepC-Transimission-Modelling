# =============================================================================
# setup.R  —  Parameter and data lists for the HCV PWID compartmental model
# Compile the C++ ODE solver first:
#   Rcpp::sourceCpp("sim.cpp")
# Then source this file and call run_sim(params, data)
# =============================================================================

library(Rcpp)

# =============================================================================
# HELPER: flat compartment index (mirrors C++ idx())
# s in {0=D,1=J,2=F,3=X}, k in {1,2,3,4},
# h in {0=u,1=a,2=c,3=t,4=r}, i in {0..5}
# =============================================================================
# Returns the output-matrix column for compartment (s,k,h,i).
# C++ flat index = s*120 + (k-1)*30 + h*6 + i; column = index + 2 (col 1 is time).
idx <- function(s, k, h, i) s * 4 * 5 * 6 + (k - 1) * 5 * 6 + h * 6 + i + 2L

# =============================================================================
# PARAMETERS
# Sources:
#   q         — Boelen et al. (2014)
#   kappa     — Micallef et al. (2006)
#   iota1/2   — Fasano (2024); WHO (2026)
#   rho       — Zhao et al. (2019)
#   alpha_*   — Pawlotsky (2020 EASL); Xiao et al. (2025)
#   p_*       — Thein et al. (2008); Alazawi et al. (2010, PMID 20497143);
#               Rivera-Irigoin et al. (2006, PMID 17209765)
#   r3_*      — Kanwal et al. (2014)
#   phi_*     — van Meer (2012); Morgan et al. (2013)
#   mu_DC/HCC — Lim et al. (2018)
#   psi_*     — Pageaux et al. (2022); Dang et al. (2020)
#   pi_recid  — fitted to SPS data (0.724; scripts/model/update_rate_params.R)
#   lambda2/3 — fitted to SPS data (scripts/model/update_rate_params.R)
#   c_first   — CALIBRATED first-arrest multiplier (lambda1 = c_first * lambda3)
#   relapse_rate — X -> F relapse; 0 in the main model (sensitivities 0.032 and 0.1 per year)
#   smr_*     — van Santen et al. (2014); Lee et al. (2012) extrahepatic HR
#   mu        — SingStat 2015 resident death rates (fixed)
#   C_contact — base 6 x 6 matrix; row scales calibrated (theta1-6)
#   beta      — SingStat/CNB 2015 new drug abusers; scaled by the calibrated entry scales (theta7-12)
# =============================================================================

params <- list(

  # ── Transmission & natural history ────────────────────────────────────────
  q      = 0.0057,          # transmission coefficient per contact-matrix unit per year (effective; SI S2.1), not a per-event probability
  kappa  = 0.26,            # prob spontaneous clearance after acute infection
  iota1  = 180 / 365,       # mean acute duration (years); 180 days
  iota2  =  84 / 365,       # mean treatment duration (years); 84 days = 12 weeks

  # ── Genotype ──────────────────────────────────────────────────────────────
  rho    = 0.78,            # proportion with genotype 3

  # ── SVR12 rates (effective, genotype-weighted) ─────────────────────────────
  # Stages 1-2 (NC & CC), RBV-free
  # alpha_NC = rho * alpha3_NC + (1-rho) * alphao_NC
  #          = 0.78*0.976 + 0.22*0.988 = 0.9787
  alpha_NC     = 0.9787,

  # Stage 3 (DC) with RBV+
  # alpha_DC_pos = 0.78*0.87 + 0.22*0.92 = 0.8818
  alpha_DC_pos = 0.8818,

  # Stage 3 (DC) without RBV (the costed SOF/VEL regimen used in the scenarios)
  # alpha_DC_neg = 0.78*0.45 + 0.22*0.90 = 0.5490
  alpha_DC_neg = 0.5490,

  # Stage 4 (HCC): assumed equal to DC+ (no dedicated trial data)
  alpha_HCC    = 0.8818,

  # ── Treatment initiation rates (per year, per stage) ──────────────────────
  # GUESS: set to 0 (no treatment) as base scenario; override in scenarios
  tau = c(
    0.0,   # tau_1: NC   — SCENARIO-DEFINED; 0 = no treatment
    0.0,   # tau_2: CC   — SCENARIO-DEFINED
    0.0,   # tau_3: DC   — SCENARIO-DEFINED
    0.0    # tau_4: HCC  — SCENARIO-DEFINED
  ),
  # Treatment eligibility: which strata and which minimum age group
  # (1-based) can initiate treatment. D=never, J=current, F=ever, X=former.
  tau_stratum = c(1, 1, 1, 1),
  tau_min_age = 1,
  tau_max_age = 6,

  # ── Baseline progression rates (per year, other genotype) ─────────────────
  p_NC_CC   = 0.027,   # NC  → CC  (Thein et al. 2008)
  p_CC_DC   = 0.039,   # CC  → DC  (Lim et al. 2018)
  # CC/DC → HCC (other genotype; GT3 x r3_*_HCC in sim.cpp): Japanese untreated HCV cirrhosis,
  # 5-year HCC incidence 30% (Fattovich et al., Gastroenterology 2004;127:S35, review of Japanese
  # cohorts) -> 1 - 0.7^(1/5) = 0.069 a year; range 0.045 (Ikeda 1993, 21.5% at 5 years) to 0.094
  # (above Yoshida 1999 IHIT, 7.9%/yr untreated F4). Author decision 2026-12-23, replacing 0.014
  # (Fattovich 1997, Italy, via Lim 2018), which is low against untreated cohorts (3.4-4.8%/yr).
  p_CC_HCC  = 0.069,
  p_DC_HCC  = 0.069,

  # ── GT3 relative risks ────────────────────────────────────────────────────
  r3_NC_CC   = 1.36,   # r3^{NC→CC}  derived; CI: 1.27–1.46
  r3_CC_DC   = 1.36,   # r3^{CC→DC}  derived; CI: 1.27–1.46
  r3_CC_HCC  = 1.93,   # r3^{CC→HCC} derived; CI: 1.71–2.17
  r3_DC_HCC  = 1.93,   # r3^{DC→HCC} derived; CI: 1.71–2.17

  # ── Post-SVR progression modifiers ────────────────────────────────────────
  phi_CC_DC   = 0.07,  # relative risk CC→DC after SVR (van Meer 2012)
  phi_CC_HCC  = 0.23,  # relative risk CC→HCC after SVR (Morgan et al. 2013)
  phi_DC_HCC  = 1.00,  # assumed no reduction DC→HCC after SVR

  # ── Background mortality (per year, age-varying) ──────────────────────────
  # Singapore resident age-specific death rates (per year), 2015, mapped from
  # SingStat 5-year bands (data.gov.sg "Age-Specific Death Rates, Annual",
  # 2015 total):
  #   <20 = 15-19 (0.2/1000)
  #   20-29 = mean(20-24, 25-29) = 0.25/1000
  #   30-39 = mean(30-34, 35-39) = 0.45/1000
  #   40-49 = mean(40-44, 45-49) = 1.20/1000
  #   50-59 = mean(50-54, 55-59) = 3.35/1000
  #   60+   = population-weighted mean over 60-64, 65-69, 70-74 (2015 resident
  #           population weights, SingStat M810141 and M810011):
  #           (6.5*240493 + 10.4*182425 + 18.2*102631) / 525549 = 10.14/1000.
  #           Ages 75+ are left out (author decision, 2026-11-03): PWID aged 60+ are
  #           assumed to be mostly under 75; the 60-90+ mean (21.88/1000) is dominated
  #           by the 75+ bands.
  # Age groups (example boundaries): <20, 20-29, 30-39, 40-49, 50-59, 60+
  mu = c(0.0002000000, 0.0002500000, 0.0004500000, 0.0012000000, 0.0033500000, 0.0101386000),

  # ── PWID mortality (background = mu[i] * SMR of the state) ─────────────
  # Each cause of death has one route: liver deaths only through mu_DC/mu_HCC (DC/HCC),
  # all other deaths through mu * SMR.
  # smr_nonviraemic: all-cause SMR of HCV/HIV-uninfected people who use drugs vs the
  #   general population, 4.73 (3.47-6.45), Amsterdam Cohort Studies 1985-2012 (van Santen
  #   et al. 2014, AIDS 28:2589, Table 3); it contains almost no liver deaths. States u, r.
  # smr_viraemic: the same times the adjusted hazard ratio of extrahepatic death for
  #   anti-HCV-positive people with detectable HCV RNA vs anti-HCV-negative people, 1.47
  #   (1.23-1.77) (Lee et al. 2012, J Infect Dis 206:469, Table 3). States a, c, t.
  # The viraemic excess mu * smr_nonviraemic * 0.47 is extrahepatic HCV death; it is not
  # part of the WHO outcome (liver deaths) and is reported as a secondary outcome.
  smr_viraemic = 4.73 * 1.47,
  smr_nonviraemic = 4.73,

  # Transmission is constant over time; its level is set by the calibrated contact scales.

  # ── Disease-specific excess mortality ──────────────────────────────────────
  mu_DC   = 0.130,  # additional mortality in decompensated cirrhosis (Lim 2018)
  mu_HCC  = 0.430,  # additional mortality in HCC                     (Lim 2018)

  # ── SVR mortality modifiers (cured people, r, only) ────────────────────────
  # Adjusted hazard ratios of liver-related death, SVR vs no SVR (author decision 2026-11-04;
  # was 0.5 from Premkumar 2024, whose abstract reports no such ratio, and Dang's all-cause 0.37).
  psi_DC  = 0.40,   # DC: 0.40 (0.17-0.96), Pageaux et al. 2022 BMC Infect Dis 22:94 (HEPATHER)
  psi_HCC = 0.34,   # HCC: 0.34 (0.13-0.88), Dang et al. 2020 Hepatology 71:1910

  # ── Incarceration rates (per year, age-varying) ────────────────────────────
  # Fitted to SPS records by preprocess.R and written by update_rate_params.R.
  # First arrest (D -> J) is lambda1_i = c_first * lambda3_i; c_first is calibrated
  # (theta13), so the value here is only a placeholder for uncalibrated runs.
  c_first = 1,
  lambda2 = c(0.462, 0.636, 0.454, 0.337, 0.325, 0.394),  # release rate lambda_i^(2) (SPS fit)
  lambda3 = c(0.548, 0.478, 0.469, 0.471, 0.384, 0.265),  # re-arrest rate lambda_i^(3) (SPS fit)
  pi_recid = 0.724,          # share of released who return to injecting (SPS fit)
  # X -> F relapse (people who stopped injecting resume; HCV state and liver stage kept), per year.
  # Main analysis 0 (no relapse, as before). Sensitivities, each recalibrated with the relapse in
  # place: 0.032 (SPS pilot MLE, logs/review_20261222/q1-structure/sps_relapse.R) and 0.1.
  relapse_rate = 0,

  # ── Needle-sharing contact rate ────────────────────────────────────────────
  # Base 6 x 6 contact matrix; build_params() multiplies row i by exp(theta_i).
  C_contact = matrix(c(
    1.23, 1.01, 0.2, 0.15, 0, 0,
    23.53, 101.22, 95.84, 21, 1.64/2, 1.64/2,
    3.36, 62.69, 240.59, 83.91, 6.93/2, 6.93/2,
    0, 7.96, 34.58, 35.12, 3.19/2, 3.19/2,
    0.18/2, 3.40/2, 4.48/2, 2.60/2, 0.42/4, 0.42/4,
    0.18/2, 3.40/2, 4.48/2, 2.60/2, 0.42/4, 0.42/4
  ), byrow = T, nrow = 6
  ) * 4,
  

  # ── Population entry rates (per year, age-varying) ────────────────────────
  # SingStat/CNB 2015 new-drug-abuser counts by age times the share who inject, as a proxy for
  # people who start injecting (author decision 2026-12-23, replacing the Cambodia 2012-13 shares,
  # now variant share_cambodia). Share: Hong Kong Central Registry of Drug Abuse 2015 (65th report,
  # Table 3d), share of reported users of each drug who injected it (heroin 1,880/4,393,
  # methamphetamine 101/2,116, cannabis 10/331, ketamine 17/1,951, cocaine 13/576,
  # triazolam/midazolam/zopiclone 452/968 for nimetazepam), weighted by Singapore's 2015 new drug
  # abusers by main drug (SingStat M891521); ecstasy and NPS (8 people) not injected. Must equal
  # pwid_share_by_age in data/calibration_targets.json (tests/unit/test_targets.R); variant_params()
  # resets beta from the targets. build_params() multiplies it by the calibrated entry scales
  # (theta7-12). Held constant in every year.
  beta = c(
    257, # age group 1
    644, # age group 2
    292, # age group 3
    94,  # age group 4
    21,  # age group 5
    1    # age group 6
  ) * (113 * 1880 / 4393 + 1014 * 101 / 2116 + 156 * 10 / 331 + 3 * 17 / 1951 + 2 * 13 / 576 +
         13 * 452 / 968) / 1309  # 8.22%, the same at every age (data/pwid_share_hk2015.csv)
)

# =============================================================================
# INITIAL CONDITIONS
# 480 compartments (4 strata x 4 stages x 5 HCV states x 6 ages). This is only the seed of
# the 150-year burn-in: susceptibles and an acute seed in D_u,1,i and D_a,1,i (never
# imprisoned, no cirrhosis); the 2015 state is the equilibrium the burn-in reaches.
# =============================================================================
y0 <- rep(0.0, 480)

# Susceptible population: put most of PWID in D_u,1,i
# Seed infection: pos acute per age group in D_a,1,i
pos = c(26, 95, 164, 169, 183, 241)
tot = c(145, 607, 759, 649, 564, 544)
for (i in 0:5) {
  # idx() is the output-matrix column (time is column 1), so y0 position = idx - 1.
  y0[idx(s=0, k=1, h=0, i=i) - 1L] <- tot[i+1] - pos[i+1]  # D_{u,1,i}
  y0[idx(s=0, k=1, h=1, i=i) - 1L] <- pos[i+1]             # D_{a,1,i}
}

# =============================================================================
# DATA / SIMULATION SETTINGS
# =============================================================================
data <- list(
  t_start = 0.0,    # start at model year 0
  t_end   = 150.0,   # simulate 150 model years
  dt      = 1/365,   # daily time steps (1/365 of a year)
  y0      = y0       # initial conditions (length-480 vector)
)
# Entry into D is params$beta (the CNB 2015 counts) in every year, including the 2016-2030
# projection: there is no year-by-year inflow schedule.
