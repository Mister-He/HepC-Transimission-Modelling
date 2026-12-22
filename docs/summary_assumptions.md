# Key assumptions (design of 2026-12-22)

Summary of the assumptions behind the HCV model of people who inject drugs (PWID) in Singapore, the
policy scenarios and the decision analysis. The full table with basis and likely effect is S1 Text,
Section 14 (Table O); limitations are in the main text Discussion and `docs/limitations_assumptions.md`.
The design follows `docs/structured_prompt.md`; posterior numbers below are from the outputs before
the 22 Dec 2026 rerun and are to be updated after it.

## Population and entry
- **Who injects.** Singapore records the main drug of new drug abusers, not the route. The share who
  inject comes from a 2012–13 national survey of people who used drugs in Cambodia (Sopheab 2018):
  3.2% under 21, 7.1% at 21–29, 12.5% at 30+ (applied to ages <20, 20–29, 30+). Sensitivity: 7.34% at
  every age (Kajang Prison, Malaysia). No regional systematic review reports this share by age.
- **First arrests: composition and total.** The age composition is multinomial and the total (105 a
  year) is negative binomial with mean = model total and size 5. The size is an assumption: it lets the
  total inform population scale while tolerating the gap between injectors and the drug detainees whose
  kinetics the model uses (the previous fit, total not fitted, implied about 1,443 a year).
  Sensitivity: composition only (`total_unfitted`).
- **Community PWID = D + F + X.** Quaye 2023 (NSUM 2019) 3,470 (1,540–7,830), log SD 0.41485,
  against everyone ever released or never arrested (D + F + X), because the source does not say
  whether it counts current or past injectors. Sensitivity: 11,000 (Teo 2019) on D + F + X. The old
  target, 11,000 on D + F, is retired.
- **Entry is constant.** Entry into D = calibrated scale (≥ 1) × injecting share × CNB 2015 new abusers by age,
  held at the 2015 level in every year, before 2015 and to 2050. The observed-inflow sensitivity
  (2016–2025 CNB series) holds the 2025 level afterwards (run to 2030 only).
- **Steady state in 2015.** 150 model years with constant parameters; 2016–2025 stays at the 2015
  level without treatment (within 0.09%).

## Prison and movement between groups
- Groups: D (never imprisoned, injecting), J (prison), F (released, injecting), X (released, stopped).
- **First arrest** = c × re-arrest rate, same age pattern (records only contain arrested people);
  c is calibrated and weakly identified (posterior SD 72% of the prior's).
- **Release.** People eventually re-arrested (π ≈ 72%) go to F; the others stop (X) and are never
  re-arrested. **Main analysis: no relapse from X** (permanent cessation). Sensitivity: X → F relapse at
  0.032 a year (SPS re-arrest pilot MLE) or 0.1 a year, recalibrated; people keep their HCV and liver
  state when they relapse. X survival is the same as before.
- Prison rates constant over time and the same in every HCV state.
- J represents everyone held for drug consumption (8,725 at end 2015); its seroprevalence is that of
  the 3,367 screened. The prison records have no injecting field, so release and re-arrest rates come
  from all drug detainees. The modelled J is not fitted.
- No injecting attribute and no record linkage: injectors and non-injectors in custody are not
  separated.

## Transmission and natural history
- Transmission only in D and F; none in prison or after stopping. Age-only mixing with a calibrated
  multiplier per age group; reinfection at the same rate as first infection.
- Progression, clearance and treatment efficacy from the literature with a fixed genotype 3 share
  (varied 10% / 50% in a sensitivity analysis); not in the uncertainty intervals.
- **Mortality.** Non-liver deaths = 2015 Singapore rate × SMR 4.73, × 1.47 more for viraemic people
  (extrahepatic HR, general-population cohort). Liver deaths only in DC and HCC; after cure (state r
  only) multiplied by ψ_DC 0.40 and ψ_HCC 0.34. Liver deaths are the WHO outcome.

## Policies and care cascade
- **Main analysis: nobody treated before 2026.** Prison treatment and community screening both start
  in 2026 (sensitivity: prison treatment from 2019).
- **Status quo comparator = J only** (prison treatment, annual start probability 99.995%, no community
  screening). **No treatment** is the counterfactual for outcomes averted.
- **Ideal cascade.** Every chronic infection found by community screening is linked to treatment within
  the year's capacity; everyone who starts completes; cure at trial efficacy. Sensitivity: 80% / 60%
  linkage (completion not varied separately).
- Screening is an aggregate approximation: tests find chronic infections in proportion to the HCV
  states of the stock tested, and repeat screening across years is allowed. Stratum rules (static,
  two-phase, equal-slot) test at most a stratum's untested stock in a year and give each stratum one
  pooled treatment cap used across ages; only the greedy rule allocates and caps per (F/X × age) cell,
  at most the cell's untested stock. D is never screened or treated. The original static policies lose
  slots a stratum cannot use; the spillover variant, the two-phase rules (both orders), their
  equal-slot comparators and the greedy rule move them on.
- **Greedy cell values are posterior means** from a paired pulse experiment on training draws that
  exclude the evaluation draws, not the evaluated draw's own values, so the rule does not know each
  draw's parameters. Outcomes are counted from the pulse year to 2050 and discounted 3% a year to 2026.
  The stated base path is the F 50% stratum rule with spillover at the same capacity, on the run's own
  posterior and prison history; values may change by year. Linkage, stages, regimen, inflow, genotype 3
  and money runs reuse the main values.
- **Liver stages and regimen.** Every liver stage is treated with a 12-week sofosbuvir–velpatasvir course.
  Cure in DC uses the rate without ribavirin (0.549) and in HCC the rate with ribavirin (0.882); only the
  drug without ribavirin is costed. Sensitivity: treat NC/CC only; or one consistent regimen in DC and HCC
  (both without RBV, or both with RBV plus a ribavirin course of S$2,209 at an online retail price).
- Capacities (600–8,000 tests a year), static F/X shares (25/50/75%) and the two-phase grid (s1 0.75 or
  1.0 for 1, 2, 3 or 5 years, then s2 0.1 or 0.25) are illustrative; 600 was set with reference to a
  public programme.
- **Prison treatment history:** none before 2026 (main); from 2019 and coverage 0 / 0.5 / 0.9 are
  bounds. No observed prison DAA history is used.

## Outcomes, horizon and costs
- WHO targets assessed in **2030** against the modelled 2015 yearly numbers: new infections −80%,
  liver (DC/HCC) deaths −65%. Targets are chance constraints: a strategy qualifies if at least 90% of
  draws meet them (80% also reported).
- **Horizon to 2050** because liver deaths lag infection by decades; a 2100 run checks truncation. Entry, prison rates, prices and
  treatment efficacy are held at current values for 25 years, so these are scenarios, not forecasts.
- **Costs = programme budget only:** antibody and RNA tests, one consultation per treatment start and a
  12-week sofosbuvir–velpatasvir course, at published charges and a published price (2026 SGD, not
  inflated), discounted 3% a year to 2026. They exclude care for decompensated cirrhosis and liver cancer
  and savings from disease averted, follow-up visits, tests of cure and navigation.
- Events and costs are both discounted at 3% a year to 2026 in every decision rule. Budget mode `money`
  (annual S$ cap) is a sensitivity to the tests-a-year unit.
- **External burden is a check, not a target** (main): 2015 chronic viraemic among all PWID vs
  Chaillon 2021 (3,855) and HCC deaths a year vs a national HCV-attributable 35–60. Both numbers are
  derived and unverified; the `burden` sensitivity adds the first as a likelihood term (log SD 0.5).
- No QALYs or DALYs (by design).

## Decision analysis
- **Primary rule:** among strategies meeting the 2030 chance constraints, minimum discounted cost.
- **Exchange rate:** no fixed weight between acquisitions and liver deaths; the λ* flip table shows the
  acquisitions-per-death rate at which the preferred strategy changes (by capacity, horizon and prison
  history). The w = 0.28 weight is removed.
- `treatment_courses` is not a criterion (it is already in cost). TOPSIS is exploratory, SI only.
- **Structural incidence direction:** with no relapse, X tests avert no acquisitions by construction;
  the relapse sensitivity analyses test how much this drives the allocation.

## Uncertainty
- Intervals reflect posterior uncertainty in the 13 calibrated parameters only (2,000 reference-MCMC
  draws; the model is deterministic). Not included: fixed epidemiological inputs (one-way analysis
  instead), model structure, prices, screening uptake, linkage, completion. Intervals are too narrow.
