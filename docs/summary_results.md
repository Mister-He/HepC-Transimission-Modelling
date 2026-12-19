# Results summary (state of 2026-12-19, probabilistic analysis)

Medians with 95% uncertainty intervals across **100 probabilistic seeds**. Community screening grid: 21
annual capacities (500–10,000 by 500, plus 600) × 25/50/75% to F = 63 capped policies. Each seed draws one row of the
reference MCMC posterior and every fixed input (natural history, cure, mortality, prison rates, unit prices;
`output/psa/README.md`); the same seeds are used for every strategy and sensitivity analysis.
Sources: `output/scenarios_2026*/`, `output/decision_analysis/`, `output/psa/`, `output/tornado/`,
`output/calibration/mcmc_reference/`.
Costs are the **programme budget only** (testing, consultations, DAA; 2026 SGD, discounted 3%); they exclude
care for advanced liver disease and savings from disease averted.

## Calibration and the 2015 population
- MCMC converged (largest R-hat 1.005; smallest bulk ESS 1,641); all 13 targets overlapped (posterior draws,
  unchanged by the seeds).
- 2015 (posterior): 59,599 people who had ever injected (53,968–69,269): D 1,000, J 8,768, F 6,303, X 43,510.
  Community injectors (D + F) 7,332 (6,513–8,610) vs survey 11,000. First-arrest factor c 2.71 (1.54–5.23).
- Across the 100 seeds (fixed inputs drawn, no refit): seroprevalence RMSE 0.044 (0.029–0.080) vs 0.023 at the
  mode; 7 of the first 107 seeds had no 2015 equilibrium and were replaced. q is not drawn (identified only with
  the contact scales).
- 2015: 538 (464–656) new infections and 156 (107–212) liver deaths a year; flat without treatment.

## WHO 2030 targets (main analysis, treatment from 2026)
- **J only (status quo):** new infections −50.2% (39.2–57.8), liver deaths −21.4% (16.7–27.5). Fails both.
- **Finite screening:** 37 of 63 policies meet the incidence target at the median, from 2,500/yr with 75%
  to F, 3,500/yr with 50% and 7,000/yr with 25%. **None meets the mortality target**, even at 10,000/yr;
  best 10,000/yr 25% to F −47.7%. No finite policy meets both in any seed.
- **Uncapped screening:** −99.6% infections, −70.6% (58.2–80.9) liver deaths; the only policy meeting both,
  in **83 of 100 seeds**.
- More tests to F → larger fall in infections, smaller fall in deaths. In 2026, 73% of chronic infections in
  F + X are in X, and F + X account for 89% of liver deaths.
- **Prison coverage:** every reduction rises with coverage; without prison treatment 9 capped policies meet
  incidence (from 6,500/yr 75% F); uncapped screening reaches −64.5%, just **below** the mortality target (46 of 100 seeds).
- **Prison treatment from 2019 (sensitivity):** J only −83.8% infections (meets at the median), no capped
  policy meets mortality (best 10,000/yr 25% F −58.7%); all 63 capped policies meet incidence; uncapped
  screening meets both in 98 of 100 seeds.
- Genotype 3 share 10% / 50%: same pass sets. Observed inflow: 42 finite policies meet incidence.
- Budget 2026–2030: J only S$206.3M (123.4–386.0); cheapest incidence-passing policy (2,500/yr 75% F)
  S$228.7M, +S$22.4M.

## Long horizon, 2026–2050
- Median liver deaths reach 35% of 2015 in **2029** (uncapped), **2035** (8,000/yr 25% F), **2041**
  (8,000/yr 75% F), **2048** (J only). J-only infections reach 20% of 2015 in 2036.
- J only vs no treatment: 9,818 (8,514–11,845) infections and 1,607 (1,081–2,341) liver deaths averted;
  **93% of those liver deaths averted occur after 2030.**
- Extra liver deaths averted vs J only: uncapped 1,437 (1,066–1,984); 8,000/yr 25% F 945 (712–1,271);
  8,000/yr 75% F 546 (415–718).
- At every capacity, 25% to F averts more liver deaths; 75% to F averts more infections and needs fewer
  treatment courses.

## Cost per outcome averted vs J only, 2026–2050
| Policy | Extra budget, S$M | S$ per liver death averted | S$ per infection averted |
|---|---|---|---|
| 8,000/yr, 75% F | 41.2 (20.0–83.8) | ~108,000 (52,000–220,000) | ~16,200 |
| 8,000/yr, 50% F | 94.1 (56.0–188.8) | ~176,000 | ~39,300 |
| 8,000/yr, 25% F | 138.3 (81.4–263.9) | ~210,000 (132,000–388,000) | ~77,600 |
| Uncapped | 269.6 (166.5–460.1) | ~261,000 (169,000–424,000) | ~99,200 |
- 600 / 1,000 / 2,000 tests a year with 75% to F are **budget-neutral** vs J only (95% UI of the extra budget
  includes 0): the infections they prevent need no treatment later.

## Strategy selection (multi-seed method of DEMOS-MISCAN-Lung, linear scaling; horizon 2026–2050)
- **Pareto set:** a policy is dominated if another is significantly better (paired t-tests over the 100
  seeds) on at least one criterion and significantly worse on none. 36 of 65 policies remain.
- **TOPSIS within each seed (min-max scaling), averaged:** **uncapped screening first** over every horizon
  (mean closeness 0.736 through 2050; first in 83% of seeds); next 8,500–9,500/yr 75% F (about 0.315).
  Selected in every random subset of 50 or 75 seeds and under 19 of 23 weight sets.
- **Weights:** dropping the WHO target criterion → 10,000/yr 50% F; costs only → 1,500/yr 75% F.
- **Single criterion:** uncapped screening significantly beats every other policy on infections and liver
  deaths averted; lowest cost per infection averted 4,000/yr 75% F, per liver death averted 6,500/yr 75% F.
- **259 combinations (prison coverage as a choice; no treatment excluded):** uncapped screening with full
  prison coverage first over every horizon (nearly tied with 90% coverage); cost-heavy weight sets favour
  500/yr 25% F without prison treatment.
- **Scaling:** the log(x + 1) scaling of DEMOS-MISCAN-Lung selects the same strategies.
- The earlier median-based efficiency frontier and budget rule were removed.

## Linkage to care (sensitivity)
- 80% / 60% linkage: 31 / 23 finite policies meet incidence at the median (main 37); none meets mortality.
- 8,000/yr 25% F: liver deaths −40.2% / −36.2% in 2030 (main −43.6%); 848 / 722 liver deaths averted vs J
  only to 2050 (main 945).
- Uncapped screening −70.1% / −68.0%; meets both targets in 82 / 68 of 100 seeds.

## Liver stages treated and regimen (sensitivity)
- **Early stages only (NC + CC):** every 2030 fall in liver deaths is smaller (J only −17.5%, 8,000/yr 25% F
  −33.1%); uncapped screening −58.7% (50.0–65.5) **misses the mortality target at the median** (3 of 100
  seeds meet it). 35 finite policies meet incidence, all within the main 37.
- **Regimen in DC/HCC, SOF/VEL (status quo) vs SOF/VEL + RBV:** small effect; RBV adds 6,500/yr 25% F to the incidence pass set. 8,000/yr 25% F
  −43.2% vs −45.8%. Uncapped screening −71.1% vs −70.7% in 2030, but RBV averts more liver deaths over
  2026–2050 (3,054 vs 3,036 vs no treatment) at a lower budget (S$525.1M vs S$541.6M; fewer second courses).

## Whom / where / how intensively
- **Whom:** released people — those still injecting (infections) and those who stopped (liver deaths);
  people never imprisoned (D) are not reached by any strategy.
- **Where:** prison treatment is the base; higher prison coverage is preferred in every comparison.
- **How intensively:** several thousand community tests a year; screening every released person each year
  is needed to meet the 2030 mortality target, and even then it is missed in about 1 in 6 seeds.
