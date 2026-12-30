# Methods summary (design of 2026-12-23)

Short version of the Methods and S1 Text after the 22 Dec 2026 critical review (in git history;
specification `docs/structured_prompt.md`; author changes of 23 Dec 2026 to the community target,
injecting share and CC/DC → HCC rate). Commands and run times are in `MANUAL.md` §10; the rerun is
`logs/dfx11000_20261223.sh` (main fit `r_20261223_dfx11000`). Result numbers are not given here; they
follow the rerun.

**Question.** Given a fixed post-release screening capacity, when should case-finding move from
people still injecting (F) to people who stopped (X), and how do prison-treatment history,
resource denominator and population scale change that?

## 1. Model
- Deterministic age-structured compartmental model of PWID in Singapore (`scripts/model/sim.cpp`,
  called from R through Rcpp): 4 groups (D, J, F, X) × 4 liver stages (non-cirrhotic, compensated
  cirrhosis, DC, HCC) × 5 HCV states (susceptible, acute, chronic, on treatment, recovered) × 6 age
  groups = 480 compartments.
- RK4 with a daily step; 150-year run from a seed population to a 2015 steady state, accepted only if the
  last 10 years are stable (equilibrium check).
- Force of infection from an age contact matrix (northern Vietnam, Smith 2018) with a calibrated
  multiplier per age group, acting only in D and F.
- **Relapse X → F** at annual rate `relapse_rate` (η; ρ is the genotype-3 share), for every age,
  HCV state and liver stage; people keep their infection and liver state, and those on treatment
  keep treating. Main analysis η = 0 (the previous model, permanent cessation); sensitivity analyses 0.032 and 0.1 a year.
  X survival is unchanged.

## 2. Inputs
- **Prison rates** (release, re-arrest, π) from Singapore Prison Service records of 20,720 people,
  Bayesian survival models in Stan (cure-type model for re-arrest). The records cover all drug
  detainees; they have no injecting field.
- **Entry** from CNB 2015 new drug abusers × share who inject, 8.22% at every age: Hong Kong Central
  Registry of Drug Abuse 2015 drug-specific injecting shares weighted by Singapore's 2015 new abusers by
  main drug (`data/pwid_share_hk2015.csv`). Sensitivities: Cambodia 2012–13 (3.2%, 7.1%, 12.5% at 30+)
  and Kajang Prison 7.34%, recalibrated.
- Natural history, treatment efficacy, mortality from the literature (S1 Text Table A); CC/DC → HCC
  0.069 a year (untreated Japanese HCV cirrhosis, Fattovich 2004; one-way 0.045–0.094); non-liver
  mortality × 4.73 (van Santen 2014).

## 3. Calibration and validation
- 13 parameters (6 contact multipliers, 6 entry scales, first-arrest factor c), fixed priors.
- Likelihood (main):
  - beta for prison seroprevalence by age (2015);
  - first arrests: multinomial for the age composition **and** negative binomial for the total
    (proxy 21, 53, 24, 8, 2, 0 = 108 a year; mean = model total, size 5, an assumption);
  - log-normal for the community PWID estimate, 11,000 (Teo 2019, NSUM 2017, 95% CI 6,500–17,000;
    log SD 0.2453) against **D + F + X**. 11,000 against D + F is retired.
- Variants, recalibrated in one batch (`--variant`): `quaye3470` (3,470 on D + F + X, log SD
  0.41485); `share_cambodia` and `share_kajang` (entry and first-arrest proxy from the other share);
  `total_unfitted` (composition only); `burden` (adds total chronic viraemic D + J + F + X vs 3,855,
  log SD 0.5); `relapse032`; `relapse10`. Variant MCMC: 30,000 evaluations per chain.
- Feasibility tension: with about 108 first arrests a year the constant-entry equilibrium is not
  expected to reach 11,000 in D + F + X (likely missing the heroin-era injecting cohort); the fit is
  run as specified and the misfit reported.
- Multistart Nelder–Mead for the posterior mode, then adaptive random-walk Metropolis (8 chains);
  acceptance R-hat ≤ 1.01 and bulk ESS ≥ 400. Simulation-based calibration on the main variant.
- Validation: posterior predictive intervals against each target; unfitted 2015 prison population
  against the number held; external burden as a posterior predictive check (2015 chronic viraemic vs
  Chaillon 2021, 3,855; HCC deaths a year among PWID vs a national HCV-attributable 35–60 a year;
  both derived and unverified); unit and integration tests, including an independent R
  implementation of the model equations.

## 4. Policy scenarios
- No treatment before 2026 in the main analysis; from 2026 prison treatment (annual start
  probability 99.995%). Prison history bounds: J from 2019; J coverage 0 / 0.5 / 0.9.
- Community screening of F and X at 600, 1,000, 2,000, 5,000 or 8,000 tests a year, or uncapped.
  Each year's tests find chronic infections in proportion to the HCV states of the stock tested;
  those found set the year's treatment capacity (× linkage share in the linkage sensitivity
  analysis). Stratum rules (static, two-phase) test at most a stratum's untested stock and set one
  pooled treatment cap per stratum, used across ages; the greedy rule tests at most each
  (stratum × age) cell's untested stock and caps treatment per cell. Every rule except the original
  static shares moves slots one stratum cannot use to the other (spillover).
- **Main policy classes:**
  - *Sequenced two-phase rules*: F share s1 ∈ {0.75, 1.0} for T ∈ {1, 2, 3, 5} years from 2026,
    then s2 ∈ {0.1, 0.25}. Comparators: the reverse order (X first) and, for each rule, a static
    share with the same nominal F slots over 2026–2050, (T·s1 + (25 − T)·s2)/25, the same for
    every draw.
  - *Greedy cell rule GL(λ)*, λ ∈ {1, 2, 5, 10, ∞}: each year tests go to (F/X × age) cells in
    descending order of expected value per test = (liver deaths averted + acquisitions averted/λ)
    per treatment course × expected courses per test. Both factors come from training draws that
    exclude the evaluation sample (`scripts/cell_values.R` → `cell_values.csv`), so they are
    posterior means that do not use the evaluated draw's parameters or state:
    - value per course: a pulse experiment (+100 tests in one cell in one year, 2026–2050) on the
      J-only path, outcomes from the pulse year to 2050 discounted 3% a year to 2026, pulse minus
      base within each draw, per extra course;
    - expected courses per test: the posterior-mean yield of each cell on the rule's own path, from
      the same rule run on all training draws in lockstep. It follows the depletion of the cells
      the rule tests (the model keeps no record of who was tested, so a cell can be re-tested).
    Each prison history and recalibrated variant has its own values. Sensitivity: last year's
    observed courses per test in the cell instead of the projected yield.
- **Comparators:** static F shares 25/50/75% (unused slots lost, and with spillover to the other
  stratum); J only (status quo); no treatment (counterfactual for outcomes averted).
- **Budget unit:** tests a year (main); an annual S$ cap on tests, RNA, consultations and DAA
  (`--budget-mode money`) as a sensitivity.
- **Horizons:** WHO targets in 2030; allocation compared through 2050; liver deaths through 2100
  as a truncation check.
- Other sensitivity analyses: observed 2016–2025 inflow; genotype 3 share 10% / 50%; one-way
  variation of fixed inputs (tornado); linkage 80% / 60%; early liver stages only; DC/HCC regimen;
  the recalibrated variant posteriors (community target, injecting share, total, burden, relapse;
  500 draws each).
- Every scenario run for each of 2,000 posterior draws (`scripts/scenarios_2026.R`), summarised as
  median and 95% UI (2.5th–97.5th percentiles).

## 5. Outcomes
- Primary (WHO 2030 elimination targets): reduction in 2030 vs 2015 of yearly new infections (target
  80%) and yearly liver (DC/HCC) deaths (target 65%); probability of meeting each target across draws.
- Secondary: HCV deaths including the extrahepatic excess of viraemic people.
- Cumulative new infections and liver deaths over 2026–2030 and 2026–2050 (2026–2100 in the
  truncation check), averted vs no treatment and vs J only, per draw.
- Programme budget (testing, consultations, DAA), treatment courses; every result per test and per
  treatment course / S$ where relevant.
- Events and costs discounted at 3% a year to 2026 in every decision rule.

## 6. Strategy selection (`scripts/decision_analysis.R`)
- **Primary rule:** WHO 2030 targets as chance constraints, P(meet) ≥ 0.9 (0.8 also reported); among
  strategies that satisfy them, minimum discounted cost.
- **λ\* flip table:** the acquisitions-per-death exchange rate at which the preferred strategy
  changes, by capacity × horizon × prison history.
- `treatment_courses` is not a criterion (it double counts cost); the w = 0.28 weight is removed.
- TOPSIS is kept only as an exploratory SI output.

## 7. Framing and reporting
- Allocation rules are "sequenced" or "phase-dependent", never "adaptive" (the sampler name is
  exempt). The incidence direction (X tests avert no
  acquisitions) is structural in the main model, because X neither transmits nor relapses; the
  relapse sensitivity analyses test it.
- Manuscript built from outputs (`docs/result/build.py`); every number is read from `output/`.
- Figures by `scripts/figures.py` (matplotlib).
