# Critical review and research plan: Singapore post-release HCV screening model

Synthesis of six investigator reports (Q1 to Q6) and one adversarial challenge. Date: 2026-12-22. The repository was not modified. All pilot outputs are in the scratch folder:
`logs/review_20261222/`

Labels: **(E)** is an essential methodological correction and **(O)** is an optional extension. Unless stated otherwise, "the contrast" means moving 4,000 of 8,000 annual slots from F to X (S8000_F25 minus S8000_F75), with prison treatment from 2026.

---

## 1. Bottom line

The headline result is "F-priority cuts acquisitions, X-priority cuts liver deaths: 782 more acquisitions and 47 fewer liver deaths through 2030". It is not the paper's defensible contribution, for four reasons.

- **The incidence half is partly structural.** X has zero force of infection and cannot relapse, so X tests avert exactly 0 acquisitions (max |ΔInf_X| = 5.6e-10). That F tests avert acquisitions is an empirical result. It holds in every draw but is not a theorem.
- **The mortality half depends on near-universal prison treatment.** With no prison treatment (production run `output/scenarios_2026_jcov/j000`), F-priority gives fewer liver deaths to 2050 at 600 tests (+125 deaths for X-priority, P = 1) and at 2,000 tests (+197).
- **The absolute scale is not anchored to injectors.** The model's J and first imprisonments match all drug-consumption detainees: 9,705–9,824 against 8,725 held, and 1,417–1,443 a year against 1,309 CNB new abusers of any drug. X ≈ 44k is a by-product of that mapping, and the model's HCV burden is 3–5 times above external evidence.
- **The capped-strategy conclusions change sign with scale.** At the proxy-consistent scale, 14 of 15 capped strategies meet the incidence target, against 3 of 15 now, and the F-to-X contrast falls from 46 deaths to 4.6.

The mechanism of the proposed "F-then-X tipping point" was also refuted. The tipping point exists only per **test**. Per treatment **course** the exchange rate falls (0.29 → 0.08) in 100% of draws. It is driven by the policy's own F screening, not by prison treatment depleting the reservoir: on an all-X base path there is no crossing by 2040. Its w = 0.28 anchor double counts liver deaths.

What survives, and could generalise, is narrower:

1. Prison-only relative effects are exactly invariant to population scale: −50.5% incidence with a 2026 start and −83.8% with a 2019 start.
2. Under a fixed test quota, prison treatment and an F pool that saturates, a **static split is the wrong control**. A sequenced, cell-targeted rule ("sweep the existing F chronic stock in 1–2 years, then screen X aged 30–59 with a 15–25% F maintenance share; do not prioritise 60+") beat F25 on both deaths (+155) and acquisitions (+1,025) to 2050 in 100% of 186 pilot draws. Running it in reverse was dominated.
3. The decisive unknowns for allocation are (a) the injecting share among detainees, which sets scale, (b) the size and survival of X, (c) relapse after cessation and (d) actual prison-treatment coverage since 2019. All four can be measured.

The publishable paper is a **conditional, sequenced-allocation study with the structural assumptions stated up front**. It is publishable only after the population mapping is corrected and all results are rerun once.

---

## 2. Findings by question

### Q1. Is the F-incidence / X-mortality trade-off predetermined by permanent cessation?

**Direct answer.** Only partly. "X tests prevent nothing" is predetermined by the model structure. "F tests prevent infections" is empirical: it holds in all 4,800 marginal-value rows, but curing F returns people to the susceptible state r, so the sign is not guaranteed. The X mortality advantage is **not** predetermined. It requires near-universal prison treatment (0.99995 annual start probability), plus F saturation, X's older stage mix and no reinfection in X. Q1's list of drivers omitted prison treatment. That driver is necessary: production j000 reverses the mortality sign at 600 and 2,000 tests while X stock, age, stage mix and no-reinfection are unchanged.

**Root cause.**
- In `scripts/model/sim.cpp` the X block has inflow only from release, (1−π)λ2·J. There is no infection, no re-arrest and no relapse, and `infectious_share()` sums D and F only.
- Cessation happens only at prison release; there is no D→X or F→X flow.
- π_recid = 0.724 comes from a cure-type re-arrest model in which "never re-arrested within follow-up" is read as "permanently stopped injecting". Follow-up is censored at 2017-12-31 (median censored follow-up 2.2 years).

**Evidence.**
- Reimplementation reproduces production draw 1 exactly. Over 200 draws the contrast is +806 acquisitions and −47.6 liver deaths to 2030, and +1,163 and −432 to 2050 (manuscript: 782, 47, 1,132, 434).
- **Relapse switched on from 2026, no recalibration:**
  - Neither sign changes up to ρ = 0.3/yr. The 2050 liver-death gap shrinks: −381 at ρ = 0.01, −292 at 0.032, −142 at 0.1 and −18 at 0.3.
  - At ρ = 0.5 the 2050 sign reverses (+18; 49 of 50 draws). At ρ = 1 the 2030 sign reverses.
  - The acquisition sign never reverses.
- **Recalibrated (13 parameters; Nelder–Mead plus 3,000-iteration Metropolis, 100 draws):**
  - The fit is as good as or better than without relapse (mode log-posterior −1.9 to −2.0 against −3.0).
  - At ρ = 0.1: X 8,464; contrast +530/−10 (2030) and +713/**−15** (2050).
  - SPS-consistent setting (ρ 0.0325, π 0.659): X 26,362; +809/−46 and +1,114/−251.
  - The share of F+X chronic infections that are in X falls from 74% to 67% (SPS-consistent) and to 42% (ρ = 0.1).
- **SPS re-arrest profile:** ρ MLE 0.032/yr (about 0.02–0.045), π 0.659; LR χ² ≈ 25 against ρ = 0. Kaplan–Meier share never re-arrested: 0.73 (1 year), 0.47 (3 years), 0.31 (7 years), with no plateau.
- **Challenge:** this likelihood cannot separate "ceased then relapsed" from "still injecting with a low re-arrest hazard" (arrest frailty). It also treats 26,166 intervals from repeat persons as independent, so the χ² is inflated. The 3,000-iteration chains support signs only.

Files: `logs/review_20261222/q1-structure/sim_relapse.cpp`, `.../q1-structure/pilot_AB_draws.csv`, `.../q1-structure/pilot_A2_draws.csv`, `.../q1-structure/pilot_C_draws.csv` (use only the C_0.01 and C_0.1 rows), `.../q1-structure/pilot_Csps_draws.csv`, `.../q1-structure/sps_relapse.R`, and the prison-coverage check `logs/review_20261222/q5-adversary/chk2.R`.

**Essential**
- E1.1 Rewrite the Results and Discussion of the manuscript and SI:
  - The zero prevention value of X is an assumption.
  - The F prevention value is an empirical regularity of this calibration.
  - The X mortality advantage is conditional on prison coverage, F saturation and no reinfection. Cite the j000 reversal.
  - Qualify the 74% figure in `docs/summary_results.md`.
- E1.2 Re-fit the SPS re-arrest model as a three-class mixture (F; X with relapse ρ; and an arrest-frailty alternative), with person-level random effects and age-specific λ3. Compare the classes by LOO or likelihood. Then add X→F relapse (dX −= ρX, dF += ρX for all k, h and ages) to `sim.cpp` and recalibrate once (see §3).

**Optional**
- Mechanism decomposition: reinfection in X, an equalised stage mix, and rolling over unused F capacity, run on the existing posterior (1–2 h).
- Community cessation D/F→X with X1/X2 tunnel states. This becomes essential if Decision 1 redefines X as "ever-injectors".

### Q2. Is X ≈ 44,337 former PWID credible, and how much do the mortality results depend on it?

**Direct answer.** No. X follows from the model's accounting: X ≈ 0.825 × first imprisonments (≈1,456/yr) × 37 years mean residence. No calibration target touches X. Three external checks put the model's absolute HCV burden 3–5 times too high:
- Chaillon 2021 estimates 3,855 chronic infections among all ever-PWID (2019); the model has 12,766 viraemic.
- National anti-HCV prevalence of about 0.1% implies about 4–5.5k people; the model has 17,339 antibody-positive PWID.
- About 35–60 HCV-attributable HCC deaths a year nationally (a derived figure, not verified against SCR tables) compare with 82 HCC deaths a year among PWID alone in the model.

The prevalence and stage mix inside X are internally reasonable (15% viraemic; NC/CC/DC/HCC 0.61/0.28/0.08/0.02) because prison seroprevalence pins them.

How much X matters depends on the outcome:
- **2030 F→X gain (47 deaths):** does not depend on X size (r = −0.33).
- **2050 F→X gain (434 deaths):** scales with X (r = 0.89; elasticity ≈ 0.8).
- **WHO mortality pass/fail:** depends steeply on X. For S8000_F25 the 2030 mortality reduction falls 0.158 per log-unit of X (R² 0.99). At X ≈ 10k it is predicted to reach about 68% and pass, but that is an extrapolation outside the posterior range of 27–73k.

**Root causes.**
- Release is the only route into X.
- Background mortality is general-population × SMR 4.73, which is very low in absolute terms.
- The 60+ band is absorbing and uses 60–74 mortality (10.1/1000), so 38% of X is aged 60+.
- The equilibrium assumes a constant 2015 inflow.
- The first-imprisonment total is unconstrained.

**Evidence.**
- Variants without refitting:
  - 60+ given the full 60–90+ rate: X ×0.79, total liver deaths 150/yr.
  - SMR 14.7 (Mathers 2013, unverified): X ×0.58, liver deaths 93/yr.
  - SMR 14.7 plus the 60+ fix: X ×0.54.
- Inflow history shaped on CNB arrests: X/(D+F) rises from 4.41 to 6.65, so a declining epidemic makes the problem worse.
- The halfway-house data (Soh 2019) show 47 of 83 drug detainees had ever injected (57%).

Files: `logs/review_20261222/q2-former-pwid/x_decomp_base.csv`, `.../q2-former-pwid/x_decomp_mu60_full.csv`, `.../q2-former-pwid/x_decomp_smr147.csv`, `.../q2-former-pwid/x_decomp_smr147_mu60.csv`, `.../q2-former-pwid/hist_cnb.csv`, `.../q2-former-pwid/hist_epi.csv`, `.../q2-former-pwid/dl/cnb2013.txt`.

**Essential**
- E2.1 Report every capped strategy's 2030 mortality reduction and 2050 deaths averted as a function of per-draw X (regression plus tercile table). Add stratum sizes, stage mix and the liver-death split to the 2015 posterior summary.
- E2.2 Fix X survival:
  - Split the oldest band into 60–69 and 70+, or give 60+ the 60–90+ rate.
  - Give X its own uncertain SMR_X with a prior from former-injector cohorts. Primary sources are still to be found.
- E2.3 Use external burden as a posterior predictive check: HCV-HCC or liver deaths compared with SCR × HCV fraction × PWID share. Use it as a likelihood term only after the data are verified (Decision 4).
- E2.4 Fix the population mapping. This is the same fix as Q3 E3.1.

**Optional**
- PPCs against Chaillon, CDA and halfway-house prevalence (<1 h).
- Structural-world set S0–S3 with EVPPI/EVSI of X.
- Administrative linkage of SPS/CNB ever-detained people to death and cancer registries. This is the only way to observe X directly, and it has the highest long-run value.

### Q3. Why 1,443 first imprisonments against a proxy of 105, and does it matter?

**Direct answer.** The gap is not caused by the Cambodian injecting share. A heroin-based proxy gives about 123/yr, and any credible injecting share leaves a 5–50× gap. It is a **definitional conflict**: J's kinetics (λ2, λ3, π) and seroprevalence denominators describe all drug-consumption detainees, mostly methamphetamine users, while D+F ≈ 11,000 and the 105 proxy describe injectors.

The equilibrium is homogeneous of degree 1. Under the SPS kinetics (D+F)/A ≈ 7, so D+F = 11,000 forces A ≈ 1,450. Reconciling the two counts needs c ≈ 0.02, which the age composition rejects (+12 nats at c = 0.1 and +27 at c = 0.02).

It matters a great deal:
- Prison-only relative effects are exactly invariant.
- **Every capped-screening conclusion depends on scale.** Capped strategies meeting the incidence target: 3–4/15 at the current scale, 8/15 at the NSUM-2019 scale (×0.315), 14/15 at the proxy scale (÷14).
- Strategies meeting the mortality target: 0, about 1 and 6 of 15 at the same three scales.
- The F-to-X contrast falls from 46 deaths / 854 acquisitions to 4.6 / 0 at ÷14.

**Evidence.**
- At the posterior mode: J 9,705 against 8,725 held for drug consumption; A 1,417 against 1,309 CNB new abusers of all drugs; admissions 4,373 against 3,343 abusers arrested.
- Dividing entry by 14 leaves seroprevalence unchanged to 3 decimals.
- Treating the total of 105 as a Poisson-weighted target costs 52.7 nats at c = 1. Agreement within 2 SD needs σ_A ≳ 1.3, i.e. the total is uninformative to within a factor of about 3.7.
- The 2019 NSUM estimate is 3,470 (1,540–7,830) (Quaye 2023).
- The repository's own feasibility bound already gives D+F ≤ 1,828 at A = 104.78.

Files: `logs/review_20261222/q3-discrepancy/t1.R`, `.../q3-discrepancy/profile_c.csv` (rows with c ≤ 0.5 failed the equilibrium flag, so treat them as indicative), `.../q3-discrepancy/scale_profile.csv`, `.../q3-discrepancy/scen_compare.csv`, `.../q3-discrepancy/scen_nsum2019.csv`, `.../q3-discrepancy/dl/`. The scenario comparison used 24 draws only.

**Essential**
- E3.1 Make J, F and D one population.
  - Option A, preferred: add an injecting/non-injecting attribute g to every stratum (960 states). Force of infection acts only on injectors. Fit A_total to all 1,309 CNB new abusers (negative binomial), fit D_inj+F_inj to the community estimate, fit the J seroprevalence mixture, and optionally fit J_total to 8,725.
  - Option B: refit λ2, λ3, π and seroprevalence on injecting/opioid records only, if `sps.csv` has a drug-type or injecting field.
- E3.2 Until E3.1 exists, report policy results across population scales (×1, ×0.315, ÷14) and express caps per released person.
- E3.3 State the measured conflict (52.7 nats) in the SI. Fit A_total as overdispersed data in a sensitivity analysis.
- E3.4 Choose the community target: 11,000, 3,470 or a pooled value of about 7,300 (Decision 2). Clarify the PWID definition; Teo 2019's definition is not verified.

**Optional**
- Split arrest from custody (λ1 = q·a). Expected effect is small, since DRC admissions (1,213) argue against a small q.
- Never-arrested stock with cessation and c ≪ 0.5. Implausible under Singapore enforcement.
- Heroin-based proxy as an SI cross-check (<0.5 h).

### Q4. How can the trade-off become usable allocation guidance?

**Direct answer.** The fixed 25/50/75% F share is the wrong control variable. Once F is swept, F yield collapses:
- Under 8000/F75 the F chronic stock falls 2,379 → 119 (2028) → 40 (2030) while X still holds 4,645 chronic cases.
- About 6,000 F tests a year therefore find 35–100 cases.

A greedy cell rule (stratum × age, yield × value per course) dominates the static shares:

| Comparison (K = 8,000) | Deaths averted | Acquisitions averted | Cost | Better on both |
|---|---|---|---|---|
| GL1 vs F25, to 2050 | +155 (67–292) | +1,025 (339–2,573) | −S$9M | 100% of draws |
| GL1 vs F25, to 2030 | +15 | +773 | | 97% of draws |
| GL1 vs F75, to 2050 | +593 | −74 | +S$99M | |

Age targeting of X at 40+ is refuted: −142 deaths averted to 2050 against all-X, because the 60+ band dilutes the yield (17 deaths per 1,000 tests at 60+ against 46–47 at 30–49).

Registry recall of people with a known antibody-positive result roughly doubles the 2050 benefit (+706 deaths at 2,000 tests), but costs +S$129M and assumes every such person can be found (f_known = 1).

The decision analysis is internally inconsistent:
- Discounting is mixed: undiscounted events against discounted costs in the frontier and budget rule (`decision_analysis.R` L164–166).
- Treatment volume is double counted (cost plus courses).
- The binary WHO pass is scored as a criterion.
- TOPSIS has rank reversal. The equal-weight winner (8000/F75, 0.560) beats 5000/F75 (0.552) and SInf (0.551) only within normalisation noise.

The best fixed share depends on the exchange rate λ, the horizon and the prison history. At 8,000 tests, F25 against F75 trades about 17 acquisitions per death to 2030, 2.7 to 2050, and 1.0 to 2050 with a 2019 prison start.

**Synthesis caveat (not raised by Q4).**
- The greedy rule ranks cells using **per-draw** pulse values, which is oracle knowledge of each draw's parameters. A deployable rule must use posterior-mean values or observable yields, and its dominance must be re-established **out of sample**.
- 14 of 200 draws failed in the scratch bisection. Q4 did not test whether the failures are selected on outcome.
- At the ÷14 scale (Q3) F+X is only about 3,600 people and every arm saturates, so the greedy advantage is scale-dependent too.

Files: `logs/review_20261222/q4-policy/sim_cell.cpp`, `.../q4-policy/pilot_main_results.csv`, `.../q4-policy/summary_main.csv`, `.../q4-policy/analysis_main.txt`, `.../q4-policy/pilot_j2019_results.csv`, `.../q4-policy/analysis_j2019.txt`, `.../q4-policy/pilot_values_cellvalues.csv`, `.../q4-policy/pilot_diag_results.csv`.

**Essential**
- E4.1 Add per-cell capacity and an allocation-rule hook to `sim.cpp` and `scenarios_2026.R`.
  - Run GL(λ) for λ ∈ {1, 2, 5, 10, ∞} using posterior-mean cell values, evaluated out of sample.
  - Add a fixed-share variant with spillover of unused slots, to separate the gain from "no wasted slots" from the gain from targeting.
  - Fix the bisection edge case.
- E4.2 Replace TOPSIS as the headline with an explicit-λ net-health ranking and a λ*(K, H, history) flip table.
  - Discount events and costs consistently.
  - Drop `treatment_courses` as a criterion.
  - Treat the WHO joint pass as a chance constraint.
  - Move TOPSIS to an exploratory SI section.

**Optional**
- Registry recall at f_known ∈ {0.25, 0.5, 1} with tracing cost.
- YLL/QALY layer and downstream DC/HCC costs, giving NMB and a CEAC.
- ε-constraint multi-objective optimisation over (s1, T, s2, w_age). The cheap path takes 2–6 h per history; the full grid takes 200–500 core-h.

### Q5. Does the optimal focus shift from F to X as prison treatment depletes the reservoir?

**Direct answer.** **Not in the stated form.** Q5 found that, per test and along a 50/50 base path, the exchange rate w*(t) rises monotonically: 0.086 (2026), 0.24 (2030), 0.56 (2035), 1.40 (2045), with prison treatment from 2026 and C = 2,000, in 100% of draws. The numerics hold: perturbations are linear and all draws reach equilibrium. But the challenge showed that the transition is an artefact of three choices:

1. **The denominator.** Per treatment course, w*_c falls from 0.29 to 0.15, 0.10 and 0.08 in 100% of draws. Under a course or money budget the order is therefore X then F, for w between about 0.08 and 0.29. Drug cost is about S$40.9k a course against under S$350 a test.
2. **The base path.** At w = 0.28 the crossing comes in 2028 on an all-F path, in 2030–2033 on the 50/50 path, and not at all by 2040 on an all-X path. So the policy's own F screening, not prison treatment, depletes F.
3. **The anchor.** w = 0.28 (2015 deaths/acquisitions) is roughly the lifetime death risk of an untreated acquisition. Those deaths are already counted in D, so adding 0.28 × I double counts them. Under prison treatment the model implies about 0.06 deaths per averted acquisition.

Two further points:
- Q5's claim that "X is preferred only if w < 0.06" holds only to 2030. To 2050 the break-even is 0.39 at 8,000 tests, 0.23 at 2,000 and 0.18 at 600.
- The policy-pilot gains are in-sample, use spillover that production lacks, and the 8,000-test catch-up advantage under D50 has a 90% range of −12.5 to 23.

What survives:
- Under a lifetime-deaths objective with prison treatment, X from 2026 is optimal in every draw and on every base path.
- Without prison treatment and with C = 2,000, F is better even on lifetime deaths. A 2050 horizon shows a spurious late switch to X: D50 favours the switch (3,138 vs 3,207 deaths), D100 does not (5,922 vs 4,952).
- At 50% prison coverage, F beats X on lifetime deaths at 2026 (X/F ratio 0.95) and X wins from about 2028. That is a genuine deaths-only transition, but at a coverage the main analysis does not use.

Files: `logs/review_20261222/q5-dynamic/mv_pilot_draws.csv`, `.../q5-dynamic/policy_pilot_draws.csv`, `.../q5-dynamic/policy_summary.csv`, `.../q5-dynamic/mv_jcov_draws.csv`; challenge files `logs/review_20261222/q5-adversary/chk4.R` (per-course w*), `.../q5-adversary/path_pilot.R`, `.../q5-adversary/path_pilot_draws.csv`, `.../q5-adversary/an_path.R`.

**Essential**
- E5.1 Do not claim an "F-then-X transition caused by prison depletion". Any timing claim must name its resource denominator, base path and objective. Results must be reported per test **and** per course/money, with a lifetime horizon (D100) as a check on the 2050 truncation.
- E5.2 Any weight on acquisitions is a normative choice. It stands for non-fatal harm or the value of elimination, not 0.28. Prefer WHO targets as constraints, or QALYs/DALYs.
- E5.3 Report allocation results across prison coverage (existing `output/scenarios_2026_jcov` j000/j050/j090), with the sign of F25 − F75 deaths for each coverage, capacity and horizon.

**Optional**
- Two-phase switch and catch-up policies, evaluated out of sample against a greedy benchmark. These go into the E4.1 run.
- An observable yield-ratio switching rule. Downgraded, because the crossing depends on the path.
- Robust optimal control of the yearly F share (25–50 CPU-h).

### Q6. Should the question be reframed to adaptive allocation as interventions reshape the epidemic?

**Direct answer.** Yes, but narrower and without the word "adaptive". There is no feedback or learning in the model; use "sequenced" or "phase-dependent". The static trade-off is not new:
- Innes 2015 showed it in Scotland.
- Chaillon 2021 showed it in Singapore.
- The SI's own S4.3 proposition makes its incidence sign structural.

Q6 found no study that sequences post-release case-finding between current and former injectors in time and conditions on prior prison treatment. The search was not systematic, so treat the novelty claim as provisional.

Q6 pilot (200 draws, 8,000 tests, to 2050):
- sw3 (75% F for 3 years, then 25%) against F50: −244 acquisitions, −52 deaths, +S$2M; both lower in 93% of draws.
- The reverse order (rev2) is dominated: +224 acquisitions and +139 deaths.
- With a 2019 prison start the sw3 gain shrinks to −50 acquisitions and −28 deaths (85% of draws).
- There is no dominance through 2030: sw2 and sw3 have 4–17 more deaths than F50.
- At 2,000 tests, P(both lower) is about 0.60.
- Naive positivity-threshold and yield-proportional rules are worse than static rules (+218 and +422 acquisitions).

**Synthesis caveat.**
- sw3 allocates about 31% of 25-year F slots overall, so comparing it with F50 is not an equal-F-slot comparison. The fair comparator, a static share of about F30 or a greedy benchmark, has not been run.
- Q6 tested only two-phase rules. Q4's greedy rule is the stronger benchmark, and the challenge showed that "switching beats static" is nearly automatic once per-test yield collapses.

Files: `logs/review_20261222/q6-literature-reframe/policies.R`, `.../q6-literature-reframe/j2026/pilot.rds`, `.../q6-literature-reframe/j2019/pilot.rds`, `.../q6-literature-reframe/results_j2026.txt`, `.../q6-literature-reframe/paired.txt`.

**Essential**
- E6.1 Reframe the question to: "Given a fixed post-release screening capacity, when should case-finding move from people still injecting to people who stopped, and how do prison-treatment history, resource denominator and population scale change that?" Lead with the structural sign.
- E6.2 Replace the hypothetical 2026 and 2019 starts with a realistic prior history: piecewise τ_J(t) matched to the roughly 2,000 prison DAA courses for 2019–2025. Keep 2026 and 2019 as bounds.
- E6.3 Estimand fixes, taken from Q6 and the SI; this synthesis did not verify them:
  - competing-risk hazard conversion of annual probabilities;
  - incident chronic infection as a co-primary endpoint;
  - reconciling the youngest-age antibody target (12.75% stored against 5.88% audited).

**Optional**
- Fibrosis-targeted outreach arm.
- Optimal-control benchmark.
- QALY layer with EVPPI.

---

## 3. Ranked work programme

Ordering principle: text and post-processing first (no model change); then data and sub-model fits that set inputs; then **one** consolidated code change with flags that default to the current model and regression tests; then **one** base recalibration with its structural-sensitivity recalibrations run in parallel; then **one** scenario rerun covering every policy family, history and denominator. CPU-h figures use 0.13–0.16 s per 150-year burn-in and the logged 26 min for 17 policies × 2,000 draws on 8 cores (about 3.5 CPU-h). The injecting attribute roughly doubles both.

| # | Item | E/O | Novelty / robustness / policy value | Files to change | Compute (CPU-h) | Depends on |
|---|---|---|---|---|---|---|
| **Phase 0: no model change** |||||||
| 1 | Rewrite claims: X zero-prevention is structural; F prevention is empirical; X mortality advantage conditional on prison coverage (j000 reversal), F saturation and no reinfection; break-even w by horizon (0.06 to 2030, 0.18–0.39 to 2050); qualify the 74% figure; disclose that J ≈ all drug-consumption detainees and that capped results depend on scale | E | Low / **High** / High | docs/result/Manuscript.md, docs/result/Supplementary Information.md, docs/summary_results.md | 0 | — |
| 2 | Diagnostics on existing outputs: X-stratified results (regression and terciles); jcov sign table by coverage × capacity × horizon; PPCs against Chaillon 3,855, CDA ~0.1%, halfway-house 107/351, HCV-HCC deaths; scale sensitivity at ×1, ×0.315 and ÷14 via entry shift | E | Low / High / High | new check script (copy of scripts/predict_2015_posterior.R or scripts/check_calibration.R); SI | ~6 (3 × 1.5 for scale; <1 for the rest) | — |
| 3 | Decision-analysis repair: consistent discounting, drop treatment_courses, WHO as a chance constraint, λ* flip table, TOPSIS to the SI | E | Low / High / High | scripts/decision_analysis.R; SI S7 | <0.5 (rerun after #14) | — |
| 4 | Design pilots before coding, all in scratch: (a) out-of-sample policy selection (choose on draws 1–30, evaluate on 31–130) with a non-oracle greedy rule; (b) resource denominator: test quota against course quota against money budget; (c) base-path dependence × prison coverage {0, 0.5, 0.9, 0.99995}; (d) equal-F-slot comparator for sw3 | E | Med / **High** / High | scratch only | ~4 | — |
| **Phase 1: data and sub-models** |||||||
| 5 | Data requests: SPS injecting history (or drug type) by age; SCR liver-cancer incidence and deaths 2013–17 plus the Lim 2021 full text for the HCV fraction; prison and community DAA starts 2019–25; the Teo 2019 PWID definition; SMR after cessation from primary cohorts | E | — / High / High | data/ (later) | 0 (calendar weeks) | — |
| 6 | SPS re-arrest re-fit: mixture with relapse ρ against an arrest-frailty alternative against both; person-level random effects; age-specific λ3; LOO comparison; output (π, ρ, λ3) with uncertainty | E | Med / **High** / Med | scripts/model/rearrest_rate.stan, preprocess.R, update_rate_params.R | 1–3 | — |
| **Phase 2: one consolidated code change (flags default to the current model; tests must reproduce current outputs with all flags off)** |||||||
| 7 | Population mapping: injecting attribute g (Option A) or injector-restricted rates (Option B); A_total fitted to 1,309 (negative binomial); optional J_total ≈ 8,725 target; community target per Decision 2 | E | Med / **Very high** / **Very high** | scripts/model/sim.cpp, setup.R, scripts/calibration/likelihood.R, model_metrics.R, data/calibration_targets.json, scripts/scenarios_2026.R, docs/equations.tex, docs/AGENTS.md | dev 1–2 days | 5, Decisions 1–2 |
| 8 | X survival: split the 60+ band (60–69/70+) or use the full 60–90+ rate; SMR_X as an uncertain prior; reconcile X mortality between equations.tex and sim.cpp | E | Low / High / High | sim.cpp, setup.R, docs/equations.tex | dev 0.5 day | 5 |
| 9 | Relapse X→F at ρ (and ρ_age), from #6; optional community cessation D/F→X with X1/X2 tunnel states | E (relapse) / O (cessation) | Med / High / High | sim.cpp, setup.R, docs/equations.tex | dev 0.5 day (cessation +1–2 days) | 6, Decision 3 |
| 10 | Estimand fixes: competing-risk hazards; chronic-incidence endpoint; youngest-age antibody target | E | Low / Med / Med | setup.R, model_metrics.R, data/calibration_targets.json | dev 0.5 day | custodian confirmation |
| 11 | Policy machinery: per-cell capacity (port scratch sim_cell.cpp with the bisection fix), time-varying quota hook, spillover flag, registry flag (f_known), money-budget mode, realistic τ_J(t) history file | E | **High** / High / **Very high** | sim.cpp, scripts/scenarios_2026.R, data/scenario_policy_config.json, tests/ | dev 2–3 days | 4, 5 |
| 12 | External-burden term: PPC by default, likelihood behind a flag (nll_hcc) | E (PPC) / Decision 4 (likelihood) | Med / High / High | likelihood.R, calibration_targets.json, tests/unit/test_targets.R | dev 0.5 day | 5 |
| **Phase 3: one recalibration batch** |||||||
| 13 | Base recalibration (Nelder–Mead, reference MCMC 8 × 60k, SBC spot-check) with all Phase 2 changes; in parallel, sensitivity recalibrations: ρ = 0 vs ρ_MLE vs 0.1; community 11,000 vs 3,470; burden likelihood on/off | E | — / **Very high** / Very high | output/calibration/<new run id> | base ~40–50; 4 sensitivity fits ~25–40 each (shorter chains, 500 draws) → total ~150–210 (about 1–1.5 days wall on 8 cores) | 7–12 |
| **Phase 4: one scenario rerun** |||||||
| 14 | All policy families (11 static shares with and without spillover, two-phase switch grid, reversed order, GL(λ) for λ ∈ {1, 2, 5, 10, ∞} with posterior-mean values, registry at f_known ∈ {0.25, 0.5, 1}, J_only, SInf) × capacities {600, 2,000, 5,000, 8,000} × histories {realistic 2019–25, 2026 start, 2019 start, coverage 0/0.5/0.9} × denominators {tests, money}; base posterior 2,000 draws on the main histories, sensitivity posteriors 500 draws on a reduced set; marginal values per test and per course for the SI | E | **High** / Very high / **Very high** | output/scenarios_2026*/ (overwrite), output/decision_analysis/, output/tornado/ | ~100–150 (about 15–20 h wall on 8 cores) | 13 |
| 15 | Manuscript and SI rewrite to the sequenced, conditional framing (§4, Decisions 5–11) | E | High / — / High | Manuscript.md, SI, MANUAL.md §10, docs/summary_*.md | 0 | 14 |
| **Optional, ranked by value per hour** |||||||
| 16 | EVPPI/EVSI for X size, ρ, SMR_X and the injecting share (Strong et al. 2014 regression method) on the #14 draws | O | Med / High / High | new scripts/voi_x.R | <1 | 14 |
| 17 | Mechanism decomposition of the X mortality advantage (reinfection in X, equalised stage mix, F rollover) | O | Med / High / Med | scratch or flag | 1–2 | 14 |
| 18 | QALY/DALY layer plus downstream DC/HCC costs; NMB and CEAC (removes the arbitrary w) | O | Med / Med / High | model_metrics.R, scenarios_2026.R, decision_analysis.R | dev 2–3 days; ~4 | 14 |
| 19 | Fibrosis-targeted X outreach arm (stage-weighted sampling) | O | Med / Low / Med | scenarios_2026.R | ~2 | 11 |
| 20 | Formal ε-constraint or optimal-control benchmark for the yearly share | O | Med / Low / Med | new script | 25–60 (cheap path 6–15) | 14 |
| 21 | Non-equilibrium inflow history (CNB-shaped 1966–2015) with refit | O | Low / Med / Low | sim driver, calibration | ~7 | 13 |
| 22 | Record linkage SPS/CNB × NRDO deaths and cancer registry to observe X directly | O | High / **Very high** / Very high | data/, preprocess.R, targets | analysis ~1 week + refit ~8 | ethics and data access |

Critical path: #5 (data) → #7 → #13 → #14. If injecting-history data cannot be obtained, run #7 Option A with ω_i given a Beta prior centred on 47/83 (Soh 2019) and flag it as an assumption.

---

## 4. Decisions for the user

1. **What do J and X represent?** Recommendation: injectors only, implemented as an injecting attribute (Option A), not "all drug detainees". The rate and seroprevalence data describe all detainees, and community targets describe injectors. The current hybrid causes the 14× gap, the 44k X and the 3–5× burden excess. Option A keeps the SPS data intact and lets seroprevalence and community size identify the injecting share.
2. **Community scale target.** Recommendation: a pooled log-normal over 11,000 (SD 0.245) and 3,470 (SD ~0.41), median about 7,300, as the base case, with 11,000 and 3,470 as sensitivity analyses. Capped conclusions change across this range, the 2019 NSUM is the more recent estimate, and the 2017 PWID definition is unverified.
3. **Relapse after cessation.** Recommendation: decide from the #6 re-fit. If relapse beats arrest frailty by LOO, use ρ_MLE (≈0.03/yr) in the base case; otherwise keep ρ = 0 as base. Report ρ ∈ {0, MLE, 0.1} either way. The SPS data reject ρ = 0 only under an independence assumption that inflates the evidence, and the 2050 mortality gap moves from 432 to 15 across this range.
4. **External burden data: target or check?** Recommendation: a posterior predictive check in the main analysis, and a likelihood term in a sensitivity analysis until the SCR counts and the PWID share of HCV-HCC are verified. The burden check is the only evidence that bears on X. Fitting it on derived, unverified numbers would trade one unanchored quantity for another.
5. **Policy family.** Recommendation: make sequenced and cell-targeted rules the main policy class (greedy with posterior-mean values plus two-phase switches), and keep static shares as comparators. Static shares waste slots on a swept F pool. The greedy rule beat F25 on both outcomes in 100% of pilot draws, subject to out-of-sample confirmation (#4a).
6. **Objective.** Recommendation: WHO 2030 targets as chance constraints with minimum cost as the primary decision rule. Report the λ* flip table rather than choosing one w. QALYs/DALYs (#18) only if resources allow. **Do not use w = 0.28**: it double counts deaths.
7. **Resource denominator.** Recommendation: keep the test quota as the operational frame, matching the programme design, but require a money-budget sensitivity. Claim only results that hold under both. The tipping-point direction reverses between test and course denominators.
8. **Horizon.** Recommendation: pre-specify 2030 for the WHO targets and 2050 for allocation, with deaths to 2100 as a truncation check. The F25-vs-F75 break-even moves from 0.06 (2030) to 0.39 (2050), and a 2050 horizon can create a spurious late switch to X.
9. **Prison-treatment history in the main analysis.** Recommendation: a realistic 2019–2025 history fitted to observed DAA starts, with 2026 and 2019 starts as bounds and coverage 0/0.5/0.9 as sensitivity analyses. The X mortality advantage needs near-universal coverage, and the hypothetical 2026 start treats 3,820 people in one year.
10. **Wording "adaptive".** Recommendation: use "sequenced" or "phase-dependent". The model has no learning or feedback, and the naive positivity-feedback rules performed worse than static rules.
11. **Headline trade-off (47 deaths / 782 acquisitions).** Recommendation: demote it to a conditional static comparison. Lead with: prison-only effects (scale-invariant); the sequenced-allocation result and its conditions; and the identified data gaps. Q4 and Q6 show sequencing removes most of the trade-off, and Q3 shows its size depends on scale.
12. **Seek record linkage (#22)?** Recommendation: yes, start the ethics and access process now. It is the only route to observing X and has the highest value of information. Results do not need to wait for it.
13. **Registry recall arm.** Recommendation: include it only at f_known ≤ 0.5 with an explicit tracing cost, as an SI arm. At f_known = 1 it is an upper bound that assumes every antibody-positive person can be found.

---

## 5. References

Citations the investigators report as verified, with the level of verification noted. "Unverified" means the item was taken from memory, a search snippet or the repository, and must be checked before citing.

**Verified (full text, PMC or Europe PMC record, or the official page fetched)**
- Kimber J, Copeland L, Hickman M, Macleod J, McKenzie J, De Angelis D, Robertson JR. Survival and cessation in injecting drug users: prospective observational study of outcomes and effect of opiate substitution treatment. BMJ 2010;340:c3172. doi:10.1136/bmj.c3172.
- Genberg BL, Gange SJ, Go VF, Celentano DD, Kirk GD, Mehta SH. Trajectories of injection drug use over 20 years (1988–2008) in Baltimore, Maryland. Am J Epidemiol 2011;173(7):829–836. doi:10.1093/aje/kwq441.
- Chaillon A, Thurairajah PH, Hsiang JC, Martin NK. What is required for achieving HCV elimination in Singapore? A modeling study. J Gastroenterol Hepatol 2021;36(4):1110–1117. doi:10.1111/jgh.15211.
- Soh BYM, Kumar R, Ekstrom VSM, et al. Prevalence of hepatitis C virus infection and the IL28B genotype polymorphism among blood donors and high-risk populations. Singapore Med J 2019;60(1):34–39. doi:10.11622/smedj.2018078.
- Muthiah M, Chong CH, Lim SG. Liver disease in Singapore. Euroasian J Hepatogastroenterol 2018;8(1):66–68. doi:10.5005/jp-journals-10018-1262.
- Quaye SED, Cheng Y, Tan RKJ, Koo JR, Prem K, Teo AKJ, Cook AR. Application of the network scale-up method to estimate the sizes of key populations for HIV in Singapore using online surveys. J Int AIDS Soc 2023;26(3):e25973. doi:10.1002/jia2.25973.
- Martin NK, Pitcher AB, Vickerman P, Vassall A, Hickman M. Optimal control of hepatitis C antiviral treatment programme delivery for prevention amongst a population of injecting drug users. PLoS One 2011;6(8):e22309. doi:10.1371/journal.pone.0022309.
- Martin NK, Vickerman P, Dore GJ, Grebely J, Miners A, Cairns J, et al. Prioritization of HCV treatment in the direct-acting antiviral era: an economic evaluation. J Hepatol 2016;65(1):17–25. doi:10.1016/j.jhep.2016.02.007.
- Scott N, McBryde ES, Thompson A, Doyle JS, Hellard ME. Treatment scale-up to achieve global HCV incidence and mortality elimination targets: a cost-effectiveness model. Gut 2017;66(8):1507–1515. doi:10.1136/gutjnl-2016-311504.
- Cousien A, Tran VC, Deuffic-Burban S, Jauffret-Roustide M, Dhersin JS, Yazdanpanah Y. Hepatitis C treatment as prevention of viral transmission and liver-related morbidity in persons who inject drugs. Hepatology 2016;63(4):1090–1101. doi:10.1002/hep.28227.
- Stone J, Martin NK, Hickman M, Hutchinson SJ, Aspinall E, Taylor A, et al. Modelling the impact of incarceration and prison-based hepatitis C virus (HCV) treatment on HCV transmission among people who inject drugs in Scotland. Addiction 2017;112(7):1302–1314. doi:10.1111/add.13783.
- Fraser H, Vellozzi C, Hoerger TJ, et al. Scaling up hepatitis C prevention and treatment interventions for achieving elimination in the United States: a rural and urban comparison. Am J Epidemiol 2019;188(8):1539–1551. doi:10.1093/aje/kwz097.
- Garcia-Cascales MS, Lamata MT. On rank reversal and TOPSIS method. Math Comput Model 2012;56(5–6):123–132. doi:10.1016/j.mcm.2011.12.022.
- Innes H, Goldberg D, Dillon J, Hutchinson SJ. Strategies for the treatment of hepatitis C in an era of interferon-free therapies: what public health outcomes do we value most? Gut 2015;64(11):1800–1809. doi:10.1136/gutjnl-2014-308166. (Verified by web search in Q6.)
- Stone J, Lim AG, Dore GJ, et al. Prison-based interventions are key to achieving HCV elimination among people who inject drugs in New South Wales, Australia: a modelling study. Liver Int 2023;43(3):569–579. doi:10.1111/liv.15469.
- Lim AG, Stone J, Hajarizadeh B, et al. Evaluating the prevention benefit of HCV treatment: modeling the SToP-C treatment as prevention study in prisons. Hepatology 2021;74(5):2366–2379. doi:10.1002/hep.32002.
- He T, Li K, Roberts MS, et al. Prevention of hepatitis C by screening and treatment in U.S. prisons. Ann Intern Med 2016;164:84–92. doi:10.7326/M15-0617.
- Scott N, Sacks-Davis R, Wade AJ, et al. Australia needs to increase testing to achieve hepatitis C elimination. Med J Aust 2020;212(8):365–370. doi:10.5694/mja2.50544.
- Olafsson S, Fridriksdottir RH, Love TJ, et al. Cascade of care during the first 36 months of the treatment as prevention for hepatitis C (TraP HepC) programme in Iceland: a population-based study. Lancet Gastroenterol Hepatol 2021;6(8):628–637. doi:10.1016/S2468-1253(21)00137-0.
- Roberts K, Macleod J, Metcalfe C, et al. Cost effectiveness of an intervention to increase uptake of HCV testing and treatment (HepCATT): cluster randomised controlled trial in primary care. BMJ 2020;368:m322. doi:10.1136/bmj.m322.
- Cipriano LE, Liu S, Shahzada KS, Holodniy M, Goldhaber-Fiebert JD. Economically efficient hepatitis C virus treatment prioritization improves health outcomes. Med Decis Making 2018. doi:10.1177/0272989X18792284.
- Papaluca T, Craigie A, McDonald L, et al. Care navigation increases initiation of hepatitis C treatment after release from prison (C-LINK). Open Forum Infect Dis 2022;9(8):ofac350. doi:10.1093/ofid/ofac350.
- Kwon JA, Chambers GM, Luciani F, et al. Hepatitis C treatment strategies in prisons: a cost-effectiveness analysis. PLoS One 2021;16(2):e0245896.
- Central Narcotics Bureau. CNB maintains enforcement efforts in 2015 amid concerns from global and local drug situation (press release, 2016). https://www.cnb.gov.sg/mediaroom/news/cnb-maintains-enforcement-efforts-in-2015-amid-concerns-from-global-and-local-drug-situation/
- Central Narcotics Bureau. CNB statistics release 2013 (updated 15 May 2014), Table 2. https://isomer-user-content.by.gov.sg/266/888de7ae-fce3-4dce-8687-ba0b5d387fd3/cnb-2013-stats-release-final_updated-as-of-15-may-2014.pdf
- Singapore Prison Service via data.gov.sg: DRC admissions (d_03a9f55160d2f00fc9457aa5360fba9d), DRC population (d_d44cd0cf3ef9f514847811eed6e2aed7), DRC releases (d_28b8cd2a15fd88f6c9be1ab5d5b7c6c7). Retrieved 2026-12-22.
- Communicable Diseases Agency Singapore. Hepatitis C (professional page). https://www.cda.gov.sg/professionals/diseases/hepatitis-c/ (accessed 2026-12-22).
- Ministry of Home Affairs Singapore. Written reply to parliamentary question on recidivism rates of DRC and LT imprisonment, 2012–2014 cohorts.
- Ministry of Health Singapore. Speech by A/Prof Benjamin Ong at the 8th APPLE meeting, 14 July 2017.

**Partly verified (abstract or listing only, or some details unchecked)**
- Shah NG, Galai N, Celentano DD, Vlahov D, Strathdee SA. Drug Alcohol Depend 2006;83(2):147–156. PMID 16364568 (abstract only).
- Hser YI, Hoffman V, Grella CE, Anglin MD. A 33-year follow-up of narcotics addicts. Arch Gen Psychiatry 2001;58(5):503–508. doi:10.1001/archpsyc.58.5.503. The "quarter relapse after 15 years" figure comes from a NIDA summary.
- Wegman MP, Altice FL, Kaur S, et al. Lancet Glob Health 2017;5(2):e198–e207. PMID 27964869.
- Teo AKJ et al. Sex Transm Infect 2019;95(8):602–607. Estimate of 11,000 confirmed; author list, DOI and PWID definition not verified.
- Lim et al. JGH Open 2021. doi:10.1002/jgh3.12624. Authors, pages and the 9.3% HCV share not checked against the full text.
- Stone J, Fraser H, Lim AG, et al. Lancet Infect Dis 2018;18:1397–1409. Co-authors not verified.
- SingStat table M891521 (repository extract).

**Unverified (do not cite until checked)**
- Mathers BM et al. Bull World Health Organ 2013;91:102–123 (pooled SMR ~14.7 quoted from memory).
- Strong M, Oakley JE, Brennan A. Med Decis Making 2014;34(3):311–326.
- Martin NK et al. Hepatology 2013;58(5):1598–1609 (author list and DOI from memory).
- Kerr CC et al. (Optima). J Acquir Immune Defic Syndr 2015 (volume, pages and DOI).
- Thokala P et al. Value Health 2016;19(1):1–13 (DOI).
- Cantor SB 1994. Stinnett AA and Mullahy J 1998.
- Hickman M et al. Curr Opin Infect Dis 2015.
- Martin NK et al. Clin Infect Dis 2013;57 Suppl 2.
- Godin A et al. Int J Drug Policy 2021;88 (article number).
- Kwon JA et al. J Viral Hepat 2019;26(1):83–92 (co-authors).
- Scott N et al. J Hepatol 2018;68(5):932–939 (co-authors).
- Fraser H et al. J Hepatol 2018;68:402–411.
- Nambiar D et al. Drug Alcohol Depend 2015 (volume, pages, DOI).
- Winter RJ et al. Drug Alcohol Depend 2016.
- Genberg BL et al. Addiction 2011;106(11):1966–1974 (authors, DOI).
- Sopheab H et al. BMC Infect Dis 2018;18:562 (taken from the repository).
- SPS 2015 annual statistics release (penal population 9,602 from a snippet).
- Park M et al. medRxiv 2025 (predecessor model; content not accessible).
- J Viral Hepat 2025 doi:10.1111/jvh.70096 (authors not verified).
- Hsiang JC et al. Singapore Med J 2022 (as cited in the repository).
