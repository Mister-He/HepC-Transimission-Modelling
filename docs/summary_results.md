# Results summary (design of 2026-12-23; batch run 23–25 Dec 2026)

Main design: Teo 2019 community PWID 11,000 against model D + F + X; injecting share 8.22% (Hong Kong
2015 × Singapore 2015 drug mix); first-arrest proxy 108 a year, total fitted; CC/DC → HCC 0.069 a year.
Fit `output/calibration/r_20261223_dfx11000/`, posterior `output/calibration/mcmc_reference/`, batch
`logs/dfx11000_20261223.sh`. Medians with 95% uncertainty intervals (UI) over posterior draws (2,000 for
scenarios, 4,000 for 2015 predictions, 500 for recalibrated variants); posterior parameter uncertainty only.
Costs are the **programme budget only** (testing, consultations, DAA; 2026 SGD, discounted 3%); they exclude
care for advanced liver disease and savings from disease averted.

## Calibration and the 2015 population
- Nelder–Mead: all 8 starts converged (objective 6.861–6.906); best 6.8605, `c` 1.15, D + F + X 9,190,
  first arrests 231 a year; the 50–59 and 60+ entry scales sit at their lower bound (1).
- MCMC converged: largest R-hat 1.004; smallest bulk ESS 2,121, tail ESS 1,495; 2.6 hours on 8 cores.
  Posterior `c` 1.34 (0.65–3.29); its SD is 83% of the prior's (weakly identified). Entry scales 1.7–3.9.
- SBC (8 datasets, check only): pooled 95% coverage 0.96, 90% coverage 0.91; mean rank 0.50.
- 13 of 14 fitted targets overlap their 95% ranges (the 60+ first-arrest share target is exactly 0).
- **2015 (4,000 draws):** 12,001 (8,020–18,217) people who had ever injected: D 412, J 1,733, F 1,246,
  X 8,569. **D + F + X 10,272 (6,830–15,617) against the target 11,000**: the community target is met.
- **The tension moved to the other targets:**
  - **First arrests 262 (177–399) a year against the proxy 108**: 2.4 times the proxy, inside its
    negative-binomial range (33–224) in only 22% of draws.
  - **Prison 1,733 (1,176–2,631) against 8,725 held** for drug consumption at end 2015. The prison size is
    not fitted; the model holds about one fifth of the recorded detainees.
  - The likely cause is constant entry at the 2015 level, which leaves out the injecting cohort of the
    heroin era (1970s–1990s).
- **Burden (2015):** 107 (73–170) new infections and **41 (27–65) liver deaths a year**. HCC deaths 35
  (23–55) a year against an unverified 35–60. Chronic viraemic 1,858 (1,218–2,910) against an unverified
  3,855. Without treatment the burden stays flat.

## WHO 2030 targets (main analysis, treatment from 2026)
- **J only (status quo):** new infections −51.4% (39.8–58.1), liver deaths −29.1% (28.1–30.1). Fails both.
- **Static shares (15 policies):** 12 meet the incidence target at the median (the exceptions are 600 and
  1,000/yr with 25% to F, and 600/yr with 50% to F). Three meet the mortality target:
  - 8,000/yr 25% F: −72.7% (69.4–73.4); both targets in 98.2% of draws;
  - 8,000/yr 50% F: −70.0% (64.0–72.8); both targets in 94.5% of draws;
  - 5,000/yr 25% F: −69.3% (62.8–72.6); both targets in 90.2% of draws.
- **Uncapped screening:** −97.7% infections, −73.2% (71.9–73.4) liver deaths; both targets in 98.3% of
  draws. In the remaining 1.7% of draws no strategy can cut infections by 80%.
- **With the smaller population, 8,000 tests a year is close to uncapped screening.** About 9,700 people
  in F + X are eligible each year, so 8,000 tests reach 82% of them, and at 5,000 tests a year or more the
  whole F stratum (1,233 people in 2026) is tested. 8,000/yr 25% F comes within 0.5 percentage points of
  uncapped screening on liver deaths and meets both targets in most draws.
- **All families (285 finite policies):** 218 meet incidence and 111 meet mortality at the median. 79 meet
  both targets in at least 90% of draws, all at 5,000 or 8,000 tests a year. No policy below 5,000 tests a
  year meets the mortality target at the median. The best at 2,000 tests a year is the greedy GL(5): −64.1%
  (53.1–70.0), with both targets in 42.5% of draws (static 25% F: −54.7%). Greedy GL(1)/GL(2) at 8,000/yr
  reach −73.2%, the uncapped value.
- More tests to F → larger fall in infections and smaller fall in liver deaths (8,000/yr: −72.7%,
  −70.0% and −60.1% liver deaths at 25%, 50% and 75% to F).
- **Prison coverage:** at J 0% no strategy meets both targets in 90% of draws (uncapped 85.1%; liver deaths
  −66.0%). At J 50% and 90% the same three static policies as in the main analysis meet mortality.
- **Prison treatment from 2019:** J only −84.4% infections (meets) and −50.8% liver deaths. All 15 static
  policies meet incidence and 7 meet mortality (from 2,000/yr 25% F upwards). Uncapped −79.1%.
- **Secondary outcome (liver + extrahepatic deaths):** J only −31.0%, 8,000/yr 25% F −78.8%, uncapped −79.3%.
- Budget 2026–2030: J only S$40.1M (27.1–63.9); 5,000/yr 25% F S$77.5M; 8,000/yr 25% F S$82.3M;
  uncapped S$84.8M.

## Long horizon, 2026–2050
- J only vs no treatment: 2,006 (1,319–3,164) infections and 517 (347–826) liver deaths averted. **About
  92% of those liver deaths averted occur after 2030** (median 42 by 2030).
- Extra liver deaths averted vs J only: uncapped 305 (203–495); 8,000/yr 25% F 298 (202–460); 8,000/yr
  GL(1) 302; 5,000/yr GL(1) 294; 2,000/yr GL(5) 256 (179–355); 2,000/yr 25% F 222 (164–302); 8,000/yr 75% F 250.
- Median liver deaths reach 35% of 2015 in **2027** (uncapped), **2028** (8,000/yr 25% F), **2029**
  (5,000/yr 25% F), **2033** (2,000/yr 25% F) and **2043** (J only). J-only infections reach 20% of 2015 in 2036.
- Budget 2026–2050: J only S$51.7M (35.0–83.9); 8,000/yr 25% F S$91.3M (64.0–136.9); uncapped S$96.6M (64.4–154.4).

## Cost per outcome averted vs J only, 2026–2050
| Policy | Extra budget, S$M | S$ per liver death averted | S$ per infection averted |
|---|---|---|---|
| 600/yr, 75% F | 0.1 (−4.2–2.1) | budget-neutral | budget-neutral |
| 2,000/yr, GL(1) | 22.7 (14.6–29.1) | ~126,000 (89,000–142,000) | ~47,300 |
| 2,000/yr, 25% F | 24.4 (16.6–33.7) | ~152,000 (123,000–165,000) | ~69,300 |
| 8,000/yr, 25% F | 39.5 (27.4–55.6) | ~173,000 (145,000–193,000) | ~81,100 |
| Uncapped | 44.7 (28.8–72.1) | ~191,000 (166,000–203,000) | ~91,800 |
- 600 and 1,000 tests a year with 75% to F are **budget-neutral** vs J only (the 95% UI of the extra budget
  includes 0): the infections they prevent need no treatment later.

## Strategy selection (decision analysis; 2026–2050, 287 policies, discounted)
- **Chance constraint P(meet) ≥ 0.9, then minimum cost:**
  - both targets: 80 strategies qualify; the cheapest is **5,000/yr 25% F** (P 0.902; mean S$87.8M). No
    strategy at 600–2,000 tests a year qualifies (best at 2,000: GL(5), P 0.425). At 8,000/yr the cheapest
    is 50% F (P 0.945; S$88.5M); uncapped has P 0.983 at S$99.8M;
  - incidence only: 1,000/yr, X first for 1 year then 25% to F (P 0.957; S$49.9M);
  - mortality only: 5,000/yr, 75% to F for 1 year then 25% (P 0.905; S$87.7M);
  - at P ≥ 0.8 (both targets): 5,000/yr 75% F with spillover (P 0.836; S$87.4M). The 2100 horizon gives
    the same choices.
- **λ* flip table:** at 8,000 tests a year GL(1) is preferred for every λ. At 5,000 tests a year GL(1),
  GL(2), GL(5) and GL(10) differ by less than one discounted liver death; at 2,000 tests a year GL(5) is
  preferred above λ 46, GL(2) down to λ 1.7 and GL(1) below that. Among static rules, more of F is preferred
  as λ falls.
- **Frontier (liver deaths):** X-first two-phase rules at 600–1,000 tests → GL(1) at 600, 1,000 and 2,000 →
  5,000/yr (two-phase, GL(1), GL(2)) → 8,000/yr GL(2) → uncapped. The last step costs about S$1.19M per extra
  discounted liver death averted.
- **Other prison histories:** from 2019, 2,000/yr GL(1) qualifies on both targets (P 0.918; S$30.1M). At
  J 50%, 5,000/yr GL(1); at J 90%, 8,000/yr 50% F. At J 0% nothing qualifies.
- **S$ caps (`money`):** with each capacity's 2026 spend as an annual cap, the 2,000-test cap (S$17.5M a
  year) with GL(1) qualifies (P 0.973).
- **TOPSIS (exploratory):** 5,000/yr GL(1) first (closeness 0.684; first under 39% of random weights).

## Sensitivity analyses
- **Recalibrated variants (500 draws each; 2015 D + F + X / first arrests / liver deaths a year):**
  - `quaye3470` (target 3,470): 6,373 / 166 / 27; the community target is overshot;
  - `share_cambodia`: 9,765 / 274 / 45; `share_kajang`: 9,871 / 251 / 39;
  - `total_unfitted`: 11,771 / 298 / 47; `burden`: 11,377 / 290 / 47;
  - `relapse032`: 9,918 / 297 / 62 (prison 3,129); `relapse10`: 9,509 / 330 / 79 (prison 4,698).
  - In every variant uncapped screening and 8,000/yr 25% F meet both targets in at least 97% of draws;
    5,000/yr 25% F in 74% (`total_unfitted`) to 99.6% (`quaye3470`). With relapse, J only cuts liver deaths
    more (−39.2% at 0.032 a year, −48.9% at 0.1 a year) and infections less.
  - Variant MCMC: bulk ESS ≥ 804, but R-hat 1.008–1.015, above 1.01 in 6 of 7 variants (shorter chains).
- **Linkage 80% / 60%:** 3 / 1 static policies meet mortality (8,000/yr 25% F −71.5% / −68.5%). Uncapped
  screening still meets both targets (−73.1% / −71.8%), because people missed are rescreened.
- **Early stages only (NC + CC):** J only −26.6%; uncapped −70.4% (69.0–70.8) still meets mortality; among
  static policies only 8,000/yr 25% F (−68.5%).
- **Regimen in DC/HCC (SOF/VEL alone vs + RBV):** same pass sets; uncapped −74.2% vs −73.0%; liver deaths
  averted vs no treatment 2026–2050 821 vs 822; RBV budget lower (S$95.8M vs S$98.1M; fewer second courses).
- **Observed inflow:** J only −55.9% / −29.4%; 13 static policies meet incidence; the same 3 meet mortality.
- **Genotype 3 share 10% / 50%:** J only liver deaths −25.5% / −27.7%; same pass sets as the main analysis.
- **Tornado (54 of 55 one-way runs; `q` low has no 2015 equilibrium):** uncapped screening meets both
  targets in every run (lowest: ψ_HCC high, −65.0%). 8,000/yr 25% F loses the mortality target only with
  ψ_HCC high (−64.3%). With `q` high (0.0105) J only cuts infections by only 9.3%, and 600–2,000/yr policies
  that passed the incidence target fail it. 29 pass/fail changes in all.

## Whom / where / how intensively
- **Whom:** released people. Those still injecting (F) drive infections; those who stopped (X) hold most
  chronic infections (983 of 1,407 active in F + X in 2015). People never imprisoned (D, about 400) are not reached by any strategy.
- **Where:** prison treatment is the base. Without it nothing qualifies; from 2019 it would already meet
  the incidence target.
- **How intensively:** 5,000–8,000 community tests a year, most of them to X, meet both 2030 targets in
  most draws; below 5,000 a year the mortality target is missed.

| Question | File |
|---|---|
| Does policy X meet the WHO 2030 targets? | `output/scenarios_2026/scenario_2030_summary.csv` |
| Year-by-year infections and deaths to 2050 | `output/scenarios_2026/scenario_trajectories_long.csv` |
| Cumulative outcomes averted, budget, cost per death averted | `output/scenarios_2026/scenario_cumulative_summary.csv` |
| Which strategy to choose | `output/decision_analysis/` (start with its `README.md`) |
| How good is the calibration? | `output/calibration/mcmc_reference/`, `figures/calibration_interval_overlap.csv` |
