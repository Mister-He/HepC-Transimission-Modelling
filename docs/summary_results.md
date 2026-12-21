# Results summary (state of 2026-12-22, age-specific injecting share)

Medians with 95% uncertainty intervals across 2,000 posterior draws (posterior parameter uncertainty only).
Sources: `output/scenarios_2026/`, `output/scenarios_2026_jcov/`, `output/scenarios_2026_linkage/`,
`output/decision_analysis/`, `output/tornado/`, `output/calibration/mcmc_reference/`.
Costs are the **programme budget only** (testing, consultations, DAA; 2026 SGD, discounted 3%); they exclude
care for advanced liver disease and savings from disease averted.

## Calibration and the 2015 population
- Entry and the first-arrest proxy use the Cambodia 2012–13 age-specific share who inject (3.2%, 7.1%,
  12.5% at 30+); only the age composition of the proxy (105 a year) is fitted.
- MCMC converged (largest R-hat 1.004; smallest bulk ESS 2,700); 12 of 13 targets overlapped (the 60+
  first-arrest share target is exactly 0).
- 2015: 64,139 people who had ever injected (40,067–104,715): D 3,017, J 9,824, F 6,979, X 44,337.
  Community injectors (D + F) 10,034 (6,485–15,811) vs survey 11,000. First-arrest factor c 1.00 (0.55–2.39).
  Model first imprisonments 1,443 (904–2,336) a year, about 14 × the proxy total.
- 2015: 636 (380–1,060) new infections and 181 (108–306) liver deaths a year; flat without treatment.

## WHO 2030 targets (main analysis, treatment from 2026)
- **J only (status quo):** new infections −50.5% (39.8–56.6), liver deaths −23.2% (22.1–24.3). Fails both.
- **Finite screening:** 3 of 15 policies meet the incidence target at the median (8,000/yr with 50% or 75%
  to F; 5,000/yr 75% to F). **None meets the mortality target**; best 8,000/yr 25% to F −44.0% (37.0–52.7).
- **Uncapped screening:** −93.3% infections, −71.3% (70.1–71.6) liver deaths; the only policy meeting the
  mortality target, and both targets in 1,837 of 2,000 draws. Fails mortality only if ψ_DC (liver death after
  cure in DC) is at the unfavourable end of its range (−59.2%).
- More tests to F → larger fall in infections, smaller fall in deaths. In 2026, 74% of chronic infections in
  F + X are in X.
- **Prison coverage:** without prison treatment no finite policy meets incidence; uncapped screening reaches
  −64.5%, just below the mortality target.
- **Prison treatment from 2019 (sensitivity):** J only −83.8% infections (meets); all 15 finite policies meet
  incidence; none meets mortality (best −56.7%).
- Genotype 3 share 10% / 50%: same pass sets. Observed inflow: 4 finite policies meet incidence. Kajang
  7.34% injecting share: 4 finite policies meet incidence; the allocation trade-off holds in all draws.
- Budget 2026–2030: J only S$254.7M (152.1–425.7); cheapest incidence-passing policy (5,000/yr 75% F)
  S$296.1M, +S$41.8M.

## Long horizon, 2026–2050
- Median liver deaths reach 35% of 2015 in **2028** (uncapped), **2035** (8,000/yr 25% F), **2040**
  (8,000/yr 75% F), **2047** (J only). J-only infections reach 20% of 2015 in 2036.
- J only vs no treatment: 11,751 (6,899–19,930) infections and 1,974 (1,188–3,292) liver deaths averted;
  **93% of those liver deaths averted occur after 2030.**
- Extra liver deaths averted vs J only: uncapped 1,593 (938–2,729); 8,000/yr 25% F 1,034 (726–1,396);
  8,000/yr 75% F 596 (456–746).
- At 8,000/yr, 25% to F averts more liver deaths; 75% to F averts more infections and needs fewer
  treatment courses.

## Cost per outcome averted vs J only, 2026–2050
| Policy | Extra budget, S$M | S$ per liver death averted | S$ per infection averted |
|---|---|---|---|
| 8,000/yr, 75% F | 54.8 (21.2–72.5) | ~134,000 (49,000–185,000) | ~21,400 |
| 8,000/yr, 50% F | 115.8 (84.3–146.6) | ~194,000 | ~52,300 |
| 8,000/yr, 25% F | 164.5 (114.6–221.3) | ~229,000 (204,000–240,000) | ~105,200 |
| Uncapped | 318.7 (188.1–529.1) | ~267,000 (242,000–278,000) | ~119,200 |
- 600 / 1,000 / 2,000 tests a year with 75% to F are **budget-neutral** vs J only (95% UI of the extra budget
  includes 0): the infections they prevent need no treatment later.

## Strategy selection (main decision horizon 2026–2050, 17 policies)
- **Frontier (liver deaths):** J only → 600 → 1,000 → 2,000 → 5,000 → 8,000/yr (all 75% F) → 8,000/yr 50% F
  → uncapped. All 25%-to-F policies are dominated or extendedly dominated.
- **Rule (b), lowest cost per outcome averted vs no treatment:** 5,000/yr 75% F (infections), 8,000/yr 75% F
  (liver deaths).
- **Rule (c), TOPSIS, equal weights:** 10 Pareto-efficient; first **8,000/yr 75% to F** (closeness 0.560;
  first in 78.4% of draws), then 5,000/yr 75% F (0.552), uncapped (0.551).
- **Over 2026–2030 only:** uncapped screening ranks first.
- **Weights:** doubling the weight on liver deaths or on the WHO targets → uncapped first; doubling the
  budget or courses → 5,000/yr 75% F. Random weights: uncapped first in 48%, 8,000/yr 75% F 19%,
  5,000/yr 75% F 16%, 2,000/yr 75% F 13%.
- **Rule (a), budget caps (liver deaths):** S$350M → 2,000/yr 75% F; S$400M → 8,000/yr 75% F; S$450M →
  8,000/yr 50% F; S$500–600M → 8,000/yr 25% F; S$650M → uncapped.
- **S1 Text S7 risk limits** (≤ 10% of draws below the incidence target, ≤ 20% above the 2026–2050 cap):
  no strategy qualifies at S$400–450M; 8,000/yr 75% F at S$500M and S$550M.
- **68 combinations (prison coverage as a choice):** uncapped screening with full prison coverage first
  (91.9% of draws); the next three are uncapped screening at 90% and 50% coverage and 5,000/yr 75% F.

## Linkage to care (sensitivity)
- 80% / 60% linkage: 3 / 1 finite policies meet incidence (main 3); none meets mortality.
- 8,000/yr 25% F: liver deaths −40.6% / −36.9% in 2030 (main −44.0%); 925 / 784 liver deaths averted vs J
  only to 2050 (main 1,034).
- Uncapped screening still meets the mortality target (−70.8% / −68.7%), because people missed are rescreened.

## Liver stages treated and regimen (sensitivity)
- **Early stages only (NC + CC):** every 2030 fall in liver deaths is smaller (J only −19.1%, 8,000/yr 25% F
  −34.4%); uncapped screening −59.3% (57.9–59.8) **no longer meets the mortality target**, so no strategy does.
  The same 3 finite policies meet incidence.
- **Regimen in DC/HCC, SOF/VEL (status quo) vs SOF/VEL + RBV:** small effect; same pass sets. 8,000/yr 25% F
  −43.5% vs −46.0%. Uncapped screening −71.8% (SOF/VEL) vs −70.9% (SOF/VEL + RBV), but RBV averts slightly
  more liver deaths over 2026–2050 (3,580 vs 3,571 vs no treatment) at a lower budget (S$631.7M vs S$650.1M;
  fewer second courses).

## Whom / where / how intensively
- **Whom:** released people — those still injecting (infections) and those who stopped (liver deaths);
  people never imprisoned (D) are not reached by any strategy.
- **Where:** prison treatment is the base; higher prison coverage is preferred in every comparison.
- **How intensively:** several thousand community tests a year; screening every released person each year
  is needed to meet the 2030 mortality target.
