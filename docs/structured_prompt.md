# Task: redesign after the critical review (22 Dec 2026)

Source: the 22 Dec 2026 critical review (`docs/critical_review_plan.md`, now in git history; six investigator reports and an adversarial challenge,
pilots under `logs/review_20261222/`) and the user decisions of 22 Dec 2026 below. The previous
specification (age-specific injecting share, 21 Dec 2026) is in git:
`git show HEAD:docs/structured_prompt.md`. Its decisions D1, D2, D4–D7 still hold; D3 (community
target 11,000 on D + F, first-arrest total not fitted) is replaced by items 1–2 below.

## Decisions after 22 Dec 2026 (these override the table below)

- **23 Dec 2026.** Main community target: Teo 2019, 11,000 on D + F + X (log SD 0.2453);
  Quaye 2023, 3,470, is the `quaye3470` variant. Injecting share: Hong Kong 2015 registry shares
  weighted by Singapore's drug mix, 8.22% at every age (first-arrest proxy total 108); Cambodia and
  Kajang are the `share_cambodia` and `share_kajang` variants. CC/DC → HCC 0.069 a year.
- **30 Dec 2026 (adversarial reviews).** The paper reports `static` and `static_spill` side by side
  and leads with the 2019 prison history. Added: the 2019 history at J coverage 0.5/0.9; one-way
  ψ_HCC 0.88/1.0, φ_CC→HCC 0.5 and HCC rate 0.037 on the main posterior; background hospital care
  for DC/HCC from 2018 (`--background-care`); refits `pi060`, `pi085` (share resuming injecting) and
  `u20_6` (<20 antibody target 6/102). Prison size and antibody-positive count are posterior
  predictive checks (`antibody_positive_J`).
- **31 Dec 2026 (technical audit, `review/technical_audit/`).** Author decision: keep the main fit
  and add structural sensitivity refits, each with its own MCMC and 500 scenario draws under both
  prison histories (`logs/audit_refits_20261231.sh`): `cess10`, `cess20` (D, F → X cessation
  outside prison at 0.1 or 0.05 a year), `liver` (NC → CC from infection onset, annual
  probabilities converted to hazards, no GT3 HCC multiplier), `cprior` (log c prior SD 1.5),
  `disp` (Beta precision 50, NB size 2), `jcount` (one-sided term, model antibody-positive J ≥
  1,165) and `revised` (cessation 1/15 + `liver` + band-specific ageing + `u20_6`). On the main
  posterior: PSA over fixed inputs (`--psa-seed`), ψ_DC = 1, screened-share start hazard
  (`--screened-hazard`), attendance 0.7 with X outreach S$50 (`--attendance`,
  `--x-outreach-sgd`) and background care with counted starts. All new model terms are 0 or off
  in main, which is unchanged.

## Question

Given a fixed post-release screening capacity, when should case-finding move from people still
injecting (F) to people who stopped (X), and how do prison-treatment history, resource
denominator and population scale change that?

Call allocation rules "sequenced" or "phase-dependent", never "adaptive" (the sampler's name,
adaptive random-walk Metropolis, is exempt). The incidence direction is structural:
in the main model X neither transmits nor relapses, so X tests avert no acquisitions. State this
wherever X is compared with F.

## Objectives

1. Anchor the population scale to a community estimate that counts the same people as the model
   (D + F + X) and fit the first-arrest total as overdispersed data.
2. Test the permanent-cessation assumption with X → F relapse, recalibrated.
3. Replace the static F share as the main control with sequenced two-phase rules and an
   out-of-sample greedy cell rule, compared under a fixed test quota.
4. Make the decision analysis internally consistent (discounting, criteria, chance constraints).
5. Check the model's absolute burden against external evidence without letting unverified numbers
   drive the fit in the main analysis.

## Agreed specification (do not re-litigate)

| # | Item | Main analysis | Sensitivities |
|---|---|---|---|
| 1 | Community target | *Current since 23 Dec:* log(11,000) vs log(model D + F + X), log SD 0.2453 (Teo 2019). Originally log(3,470), Quaye et al. *J Int AIDS Soc* 2023;26:e25973, NSUM 2019, 95% CI 1,540–7,830, log SD 0.41485 | `quaye3470`: D + F + X = 3,470, log SD 0.41485. The old target (D + F = 11,000) is retired |
| 2 | First arrests | Multinomial age composition (as now) **and** the total (108 = sum of `first_arrests` since 23 Dec; was 105) as negative binomial, mean = model total, size 5 (an assumption) | `total_unfitted`: composition only (the 21 Dec likelihood) |
| 3 | Relapse X → F | `relapse_rate` = 0 (model identical to the current one) | `relapse032` (0.032/yr, SPS pilot MLE), `relapse10` (0.1/yr); both recalibrated with the relapse in place. Flow for every age, HCV state h and liver stage k: dX −= ηX, dF += ηX (η = `relapse_rate`; ρ is the genotype-3 share); people keep their infection and liver state; state t keeps treating |
| 4 | Out of scope | X survival unchanged; no injecting attribute; no record linkage; no registry-recall arm | — |
| 5 | External burden | Posterior predictive check only: 2015 chronic viraemic in D + J + F + X vs Chaillon 2021, 3,855 (2019, model-derived, all ever-PWID); HCC deaths a year among PWID vs a national HCV-attributable HCC-death range of 35–60/yr (derived, unverified). Flag both as unverified in code comments | `burden`: adds a log-normal term on total chronic viraemic (D + J + F + X) vs 3,855, log SD 0.5 |
| 6 | Prison treatment history | J from 2026 | J from 2019 (`--j-start-year 2019`); J coverage 0 / 0.5 / 0.9 (`--j-probability`). No new history |
| 7 | Policy | Families: sequenced two-phase rules and a greedy cell-targeted rule; static F shares 25/50/75% stay as comparators | Budget mode `money` (annual S$ cap on tests + RNA + consultations + DAA); 2100 end year as a truncation check |
| 8 | Decision analysis | Discount events and costs at 3% (base 2026) in every rule; drop `treatment_courses` as a criterion; WHO 2030 targets as chance constraints, P(meet) ≥ 0.9 (also report 0.8), then minimum cost; λ* flip table by capacity × horizon × prison history; remove the w = 0.28 weight; report per test and per course / S$ | TOPSIS as an exploratory SI output only |
| 9 | Framing | Question above; "sequenced"/"phase-dependent"; incidence direction structural | — |

### Item 7 in detail

- **Capacities:** {600, 1,000, 2,000, 5,000, 8,000} tests a year, plus uncapped.
- **Horizons:** WHO targets in 2030; allocation compared through 2050; liver deaths through 2100
  as a truncation check (a separate `--end-year 2100` run).
- **Budget unit:** tests a year (main); `--budget-mode money` (sensitivity).
- **Families** (scenario column `family`; grids in `data/scenario_policy_config.json`
  `policy_families`):
  - `static`: F share 25/50/75%, rest to X, unused slots lost (the 15 original comparators).
  - `static_spill`: as `static`, but slots a stratum cannot use (it is swept) go to the other.
  - `two_phase`: F share s1 for the first T years from 2026, then s2; s1 ∈ {0.75, 1.0},
    T ∈ {1, 2, 3, 5}, s2 ∈ {0.1, 0.25}.
  - `two_phase_rev`: the same grid in reverse order (X first), a comparator.
  - `static_equal_slot`: for each two-phase rule, the static share with the same **nominal**
    F slots over 2026–2050: s̄ = (T·s1 + (Y − T)·s2)/Y, Y = 25, identical for every draw (not the
    per-draw realised share, which would use outcome information). Forward and reversed rules
    with the same grid point share one comparator.
  - `greedy`: GL(λ), λ ∈ {1, 2, 5, 10, Inf (deaths only)}. Each year the quota goes to cells
    (stratum F/X × age group) in descending order of value per test = (liver deaths averted +
    acquisitions averted / λ) per treatment course × expected courses per test (yield) on the
    rule's own path. Per-cell capacity = the cell's eligible stock (the model keeps no record of
    who was tested). Unused quota moves to the next cell.
- **Spillover:** every new family (`static_spill`, `two_phase`, `two_phase_rev`,
  `static_equal_slot`) moves slots one stratum cannot use to the other (`policy_families.spillover`
  = true), so each two-phase rule and its equal-slot comparator are treated alike; `greedy` moves
  unused quota between cells by construction. Only the original `static` rules lose slots.
- **Treatment capacity:** stratum rules (`static`, `static_spill`, `two_phase*`,
  `static_equal_slot`) test min(K·s, N_S) people in stratum S and set **one pooled** treatment
  cap per stratum, tested × T_S/N_S (T_S the treatable chronic stock: all chronic, or NC/CC under
  `--stages early`), which the ODE uses across ages. Per-cell tests and caps (q ≤ N_{S,i}) apply to
  the greedy rule only. This keeps `static` identical to the current code.
- **Money mode:** each capacity K becomes an annual S$ cap (`money_budget_sgd`: the 2026 F + X
  spend of S{K}_F50 in tests mode). Tests bought = budget / expected cost per test, with the
  expected cost from the year-start stock (antibody + RNA × antibody-positive share + course and
  consultation × treatable share × linkage), capped at the stock.
- **Cell values are out of sample and non-oracle.** `scripts/cell_values.R` computes them once
  on a training set of draws (`cell_values.training_draws`), written to `cell_values.csv` under the
  run's output folder and read by `scenarios_2026.R --cell-values <csv>`.
  - *Training draws are disjoint from the evaluation draws.* A different seed alone does not do
    this (two samples of 2,000 from the 32,000-row posterior share about 125 rows), so
    `cell_values.R` reproduces the evaluation sample (same posterior files, `--sample-seed`
    20261005 and `--draws-per-seed`), removes those rows, and samples the training draws
    (`cell_values.training_draws`, `training_seed` in the config) from the rest. The training row
    indices are saved with the CSV and a test asserts an empty intersection.
  - *Value per course:* a pulse experiment (+100 tests in one cell in one pulse year), paired within
    each draw (pulse path minus base path, same θ), on the **J-only path** (no F/X screening, so no
    later test finds the same case and a course gets the whole benefit of treating it); averted
    liver deaths and acquisitions from the pulse year to the greedy horizon
    (`policy_families.greedy.horizon`, 2050; 2100 for the `--end-year 2100` run via
    `--greedy-horizon 2100`), discounted at 3% a year to 2026 (the rule of `decision_analysis.R`),
    divided by the extra courses, then posterior **means**. Pulse years `cell_values.pulse_years`
    (2026–2050), linearly interpolated; after 2050 the 2050 pulse's 2100-horizon values.
  - *Yield on the rule's own path:* for each capacity, λ and horizon, the greedy rule is run on all
    training draws in lockstep (2026–2100): each year the posterior-mean expected courses per test
    of every cell (treatable chronic / eligible × linkage, year-start stock), ranking by value per
    course × that mean yield, the same allocation in every training draw. The evaluation run ranks
    by these plan yields (`policy_families.greedy.value` = `plan`); `--greedy-value lagged`
    (sensitivity) uses the courses per test the rule observed in the cell the year before.
  - *Why not values per test on a fixed base path* (the first implementation, static F50 with
    spillover): per-test values carry the base path's yields, so the greedy kept testing the cells
    it had already swept, and on a screened path a course is credited only with bringing treatment
    forward. It averted fewer deaths than static F25; the plan rule beats F25 on both outcomes to
    2050 for λ ≥ 5 (check in `MANUAL.md` §10.5).
  - The CSV records variant, posterior files, excluded evaluation sample, J history (start year,
    coverage) and discounting; `scenarios_2026.R` refuses a file that differs from the run in any
    of them.
  - *Which runs get their own values:* every run whose posterior, fit or J history differs:
    j2026, j2019, J coverage 0/0.5/0.9, and each recalibrated variant (`quaye3470`, the share variants,
    `total_unfitted`, `burden`, `relapse032`, `relapse10`; with relapse, X acquisitions averted
    are no longer 0, so main values would bias GL against X). Linkage, stages, regimen, inflow,
    genotype 3, Kajang and money runs reuse the main values; that is their declared base path.
  - The pilot's per-draw values (`logs/review_20261222/q4-policy/pilot.R`) are oracle values and
    must not be reused; the pilot's bisection edge case (14 of 200 failed draws) must be fixed,
    not filtered.

## Interfaces (shared between tracks)

- Calibration: `--variant` (`TARGET_VARIANTS` in `scripts/calibration/targets.R`: `main`, `quaye3470`,
  `share_cambodia`, `share_kajang`, `total_unfitted`, `burden`, `relapse032`, `relapse10`, and the
  30–31 Dec review variants listed above) on
  `run_calibration.R`, `run_mcmc_reference.R` and the 2015 checks; model parameter
  `relapse_rate` (η, per year; 0 = main).
- Cell values: `scripts/cell_values.R` (sources `scenarios_2026.R` in library mode, so it takes
  the same `--fit`, `--posterior-files`, `--j-start-year`, `--j-probability`, `--sample-seed`
  and `--out-dir` flags) → `<out-dir>/cell_values.csv`, columns `capacity`, `year`, `stratum`,
  `age_group`, `value_{deaths,infections}_<H>[_discounted]_per_course`, `yield_<H>_L<λ>`.
- Scenarios: `scenarios_2026.R --cell-values <csv> [--greedy-horizon H] --budget-mode tests|money
  --end-year 2100 --families all|legacy|<list>`; per-draw and summary outputs carry `family` ∈
  {`control`, `static`, `ideal`, `static_spill`, `two_phase`, `two_phase_rev`,
  `static_equal_slot`, `greedy`}. Without a cell-values file `--families all` skips greedy with
  a message. `tornado.R` runs `--families legacy` (the 17 original strategies).
- Regression contract: a `static` scenario with `relapse_rate` = 0 must reproduce the current
  per-draw numbers for the same θ exactly (against `scenario_cumulative_draws.csv` or code at
  git HEAD). In the main variant (`relapse_rate` 0) only the likelihood changes; the simulator
  is unchanged. The new main posterior changes θ, so published numbers will change.

## Run order (detached with `nohup`, from frozen script copies)

1. `Rscript scripts/run_tests.R --scope all` passes; regression reproduction passes.
2. **One consolidated recalibration batch**, all variants: `main`, `quaye3470` (22 Dec text: `comm11000`),
   `total_unfitted`, `burden`, `relapse032`, `relapse10`. Each: Nelder–Mead, reference MCMC,
   `predict_2015_posterior.R` (includes the burden PPC), `check_calibration.R`. Main writes its
   Nelder–Mead fit to `output/calibration/r_20261223_dfx11000/` (22 Dec text: `r_20261223_dfx3470`, retired) and its MCMC to
   `output/calibration/mcmc_reference/` (overwritten); the others to `output/calibration/sens_<variant>/{nm,mcmc}/`. MCMC
   SBC on the main variant only.
3. **Cell values** (training draws disjoint from the evaluation draws) per prison history
   (j2026, j2019, coverage 0/0.5/0.9) and per recalibrated variant, each on its own posterior.
4. **One scenario batch**: every family × capacity, for each prison history; budget mode `money`;
   the `--end-year 2100` check; the existing sensitivities (linkage, stages, regimen, inflow,
   genotype 3) on the main posterior (Kajang is a separate fit, not rerun); main-policy runs on the `quaye3470`,
   `total_unfitted`, `burden`, `relapse032` and `relapse10` posteriors.
5. `decision_analysis.R` (item 8), `tornado.R`, `python scripts/figures.py .`.

All of steps 2–5 except the figures are in `logs/redesign_20261223.sh` (not launched by an agent).
6. Manuscript and S1 Text rewrite (framing item 9) and rebuild (`docs/result/README.md`); update
   `MANUAL.md` result numbers, `docs/summary_results.md` and the folder READMEs.

## Acceptance criteria

- Unit and integration tests pass (`scripts/run_tests.R --scope all`), including new tests for
  relapse conservation, the NB total term, the D + F + X community term, the burden term,
  per-cell capacity and the greedy allocation.
- Regression: static policies with `relapse_rate` = 0 reproduce the current per-draw numbers
  for the same θ exactly.
- Every MCMC: R-hat ≤ 1.01 and bulk ESS ≥ 400 for all 13 parameters; failures reported, not hidden.
- Cell values: training and evaluation draws disjoint (evaluation rows excluded before the
  training sample is drawn; asserted in a test), posterior means only, outcome window and
  discounting as in item 7.
- Decision analysis: one discount rule everywhere; no `treatment_courses` criterion; no w = 0.28.
- Manuscript and SI build without assertion errors; no "adaptive" wording for allocation rules; every narrative number
  read from the new outputs.

## Commit plan

Conventional Commits on `review/liver-deaths-recalibration`, one per step, no `Co-Authored-By`
line, no push:

1. `feat(model): add X->F relapse_rate (0 in the main analysis)`
2. `feat(calibration): community target on D+F+X, NB first-arrest total and calibration variants`
3. `feat(scenarios): two-phase, spillover, greedy cell families, cell values and money budget mode`
4. `refactor(decision): consistent discounting, chance constraints and lambda* flip table`
5. `docs: redesign specification, equations, assumptions and limitations`
6. `data(output): recalibration batch, cell values, scenarios and decision analysis`
7. `docs(manuscript): sequenced-allocation framing and rerun results`
