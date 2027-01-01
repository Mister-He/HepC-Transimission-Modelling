# 07 — Validation and numerical verification (reviewer A5, computational verification)

Scope: computational verification only (integrator, step size, event handling, invariants, extreme
conditions, reproduction of a stored result). External and predictive validation is covered by
reviewer 06.

Snapshot: HEAD `acb4c0c` plus uncommitted changes (`checks/snapshot_start.txt`). Files that changed
while I worked (another agent is applying fixes): `scripts/scenarios_2026.R` (sha256 `b604…` at
snapshot, `a2f73c3f…` when my experiments ran: it adds an opt-in `--background-care` flag that is
off by default), `Dockerfile`, a new untracked `.dockerignore`, and `data/calibration_targets.json`.
`scripts/model/sim.cpp` = `4d0ad99f…`, the same as the snapshot. Every experiment below ran against
these hashes, which `checks/a5_dt_convergence.log` records.

## 1. Numerical method (from source inspection)

| Item | Implementation | Location |
|---|---|---|
| Integrator | Hand-written classical RK4 with a fixed step. No deSolve and no adaptive error control | `scripts/model/sim.cpp:277-294` (`rk4_step`), `:331-350` (`rk4_policy_step`) |
| Step | `data$dt = 1/365` yr | `scripts/model/setup.R:223` |
| Ageing | Operator-split explicit Euler after each RK4 step (`AGE_RATE = 0.1`) | `sim.cpp:585-594` |
| Event counters | Integrated with the same four RK4 stages as the states | `sim.cpp:309-350` |
| Capacity discontinuities | A quota crossing is found by 42 bisections of the RK4 sub-step. The step is cut at the crossing and the exhausted stratum or cell is switched off. Quotas that cannot be resolved below 1e-12 yr are closed | `sim.cpp:516-569` |
| Yearly policy changes | Each calendar year is its own `run_sim` call: allocation is recomputed from the year-start state, then the quotas reset | `scripts/scenarios_2026.R:146-158` (`run_year`), `:576-600` |
| Negative states | Set to 0 after each step. Totals are returned as attributes `clipped_mass` / `max_clipped_share` | `sim.cpp:574-584` |
| Hazards | `tau_j = -log1p(-0.99995) = 9.903/yr`, `tau_fx = -log1p(-0.99) = 4.605/yr` | `scenarios_2026.R:144-145` |

Stiffness: `tau_j * dt = 0.027`, far inside the RK4 real-axis stability bound of about 2.785. The
fastest rate, 1/iota2 = 4.35/yr on treatment, is also non-stiff at a daily step. The SI (S4.4)
documents the first-order split ageing correctly.

## 2. Experiments run

All scripts are in `review/technical_audit/checks/`. All are read-only for research files. Scenario
library mode wrote only to the scratchpad.

### 2.1 Existing test suite — `a5_tests.log`
`Rscript scripts/run_tests.R --scope all`: **10/10 files pass, 276 checks, 0 failures** (9.2 s).
`git status` of `output/ data/ scripts/` was identical before and after the run, so the tests write
nothing into the repository.

### 2.2 Step-size convergence of the full pipeline — `a5_dt_convergence.R`
I ran one posterior draw (draw_table row 1), all 17 original strategies, 2026–2050, through the
production `evaluate_draw()`, which includes the 150-year burn-in, the 2016–2025 history and the
annual policy loop. Steps per year were 12, 52, 365, 730, 1460 and 2920. Errors are relative to
2920 steps/yr (`a5_dt_convergence_err_draw1.csv`):

| Steps/yr | max rel. error, any of 9 outputs × 17 strategies | max abs. error, 2030 mortality reduction | Runtime |
|---|---|---|---|
| 12 | 2.6e-3 | 2.1e-4 (0.021 pp) | 2.8 s |
| 52 | 5.5e-4 | 5.3e-5 | 2.9 s |
| **365 (production)** | **7.8e-5** | **6.7e-6 (0.0007 pp)** | 5.1 s |
| 730 | 3.4e-5 | 2.9e-6 | 7.4 s |
| 1460 | 1.1e-5 | 9.6e-7 | 12.7 s |

The 9 outputs are new infections and liver deaths for 2026–2030, liver deaths for 2026–2050, annual
2030 incidence and liver deaths, the incidence and mortality reductions, treatment courses and cost.

The error falls about 2–3× per halving of the step. That is first-order convergence: the split
ageing step dominates, not RK4.

**F25 − F75 allocation contrast** (2030 mortality-reduction difference, percentage points;
`a5_dt_convergence_contrast_draw1.csv`):

| K | 12/yr | 365/yr | 2920/yr |
|---|---|---|---|
| 600 | 3.796 | 3.798 | 3.798 |
| 1000 | 6.894 | 6.895 | 6.896 |
| 2000 | 12.893 | 12.894 | 12.894 |
| 5000 | 15.888 | 15.898 | 15.898 |
| 8000 | 11.185 | 11.200 | 11.201 |

At the production step the numerical error in the contrast is about 0.001 pp, against effects of
3.8–15.9 pp in this draw and the ~5 pp effects reported. That is at least 3,000 times smaller. Even a
monthly step changes the contrast by under 0.02 pp. **Discretisation error cannot change any
allocation conclusion.** Clipped mass was exactly 0 in all run_sim calls at every step size.

### 2.3 Independent integrator — `a5_invariants.R`, part 7
deSolve `lsoda` (rtol 1e-10, atol 1e-8) solved the test suite's independently derived RHS
(`tests/integration/test_independent_rhs.R::indep_rhs`) with continuous ageing added, so this check
has no operator splitting. It ran one uncapped year from the draw-1 2026 state with J and F/X
treatment hazards on. Compared with `run_sim` at a daily step:

- annual incidence rel. diff **5.5e-6**
- liver deaths **7.9e-7**
- end-of-year chronic, cured and on-treatment totals **1.4–3.3e-6**
- largest compartment (>1 person) **1.4e-4**

### 2.4 Invariants and extreme conditions — `a5_invariants.R` (`a5_invariants.log`, `.csv`)
All 19 checks pass. Draw 1, 2026 state, policy S2000_F75 with binding F and X quotas:

| Check | Result |
|---|---|
| Mass balance, N(end) − N(start) − (entry − deaths), as a share of annual deaths | 5.2e-5 (trapezoid quadrature error) |
| Clipped mass in a capped policy year | 0 |
| Binding quota: starts − capacity, F / X | −5.7e-14 / −1.0e-12 courses |
| 20 random capacities: max(starts − capacity) | −1.4e-14 |
| Capacity 0 in F/X vs no F/X treatment | identical states (max diff 0) |
| q = 0: annual new infections | 0 exactly; total acute strictly decreasing |
| Completions counter vs ∫ t/iota2 (trapezoid) | 3.4e-5 relative |
| Common 2026 state for two calls with the same theta | `identical()` TRUE, so draws are paired across strategies |
| Hazard conversions | 9.9035 and 4.6052 per year |

### 2.5 Duplicated-logic cross-check — `a5_incidence_crosscheck.R`
Every reported acquisition count comes from R's `event_rates()` (`scripts/calibration/model_metrics.R:98-115`),
not from the C++ solver. I recovered the infection flow implied by `sim.cpp` from the change in total
acute infections in D + F over a 1e-7-yr step, adding back the outflows and the J → F inflow
(ageing cancels in the sum). The result was 89.484608/yr; `event_rates()` gives 89.484624/yr. The
relative difference is **1.9e-7**, so the two codings agree. No existing test checks incidence
against the solver; only deaths are cross-checked (COD-02).

### 2.6 Reproduction of a stored result — `a5_reproduce_draw1_vs_stored.csv`
I re-ran draw 1 at the production step with the current code and compared it with the stored main run
(`output/scenarios_2026/scenario_cumulative_draws.csv`, draw 1, 24 Dec 2026). For all 17 strategies,
liver deaths, new infections and cost (2026–2030) agree to a **maximum relative difference of
4.7e-15**. This holds even though `sim.cpp` has changed since the MCMC was run (recorded md5
`d8ba…`, current `bb9f…`): the change is bit-neutral on the main path.

## 3. Numerical issues

### NUM-01 (P3) — Effective order is 1, not 4; the daily step is far finer than needed
`sim.cpp:585-594` applies ageing as a split Euler step after each RK4 step:
```cpp
double moved = y[idx(s, k, h, age)] * AGE_RATE * dt;
aged[idx(s, k, h, age)] -= moved;  aged[idx(s, k, h, age + 1)] += moved;
```
Expected: "daily RK4" (header, `sim.cpp:2`) suggests fourth-order accuracy. Actual: global first
order (§2.2). The SI (S4.4) does state this. Consequence: none at the production step (error ≤ 8e-5
relative). Correction: none required. Optionally note in the `sim.cpp` header that the scheme is
first order because of the split. Recalibration: no.

### NUM-02 (P3) — The clipped-mass attribute is recorded but never checked in production
`run_year` (`scenarios_2026.R:146-158`) and `simulate_theta` (`likelihood.R:127-134`) ignore
`attr(z, "clipped_mass")`. Only `tests/integration/test_independent_rhs.R:117` reads it. Clipping
could therefore hide a negative-state error in some future parameter region. Measured: 0 in every
call of the draw-1 run at every step size. Minimal fix, in `run_year`:
```r
if (attr(z, "max_clipped_share") > 1e-9) stop("negative states clipped in ", year)
```
Verify by re-running the main batch, or a 50-draw subset, and checking that nothing stops.
Recalibration: no.

### NUM-03 (P3, Plausible but unverified) — The convergence study covers one draw
§2.2 used one posterior draw. Draws with faster contact or entry rates give larger hazards, but every
hazard in the model stays below ~10/yr, so at a daily step h·λ < 0.03 for any draw inside the
bounds. Verification: repeat `a5_dt_convergence.R <row> 365,1460` for 5–10 draws from the tails of
theta1–6 (a few minutes). No recalibration.

No numerical issue in my scope reaches P0–P2.

## Validation evidence: see 06
