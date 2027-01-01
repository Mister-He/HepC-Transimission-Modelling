# 10 — Scientific code review (reviewer A5)

Files reviewed:
- `scripts/model/sim.cpp` (607 lines, sha `4d0ad99f…`)
- `scripts/model/setup.R`
- `scripts/scenarios_2026.R` (842 lines, `a2f73c3f…`; at snapshot `b604…`, since given an opt-in `--background-care` flag)
- `scripts/cell_values.R`
- `scripts/calibration/{likelihood,model_metrics,equilibrium,mcmc}.R`
- `tests/**`
- `docs/result/{build,review}.py` (read only)

Line numbers are as of 30 Dec 2026, 22:3x. The evidence runs are in
`review/technical_audit/checks/a5_*` and summarised in 07.

## Summary verdict

The scientific code is correct wherever I could test it:
- RHS: matches an independent derivation; lsoda agrees to 1e-6.
- Indexing: the 480-state layout is used consistently, with C++ index `s*120+(k-1)*30+h*6+i`.
- Calendar mapping: year Y runs over model time [150+Y−2016, 151+Y−2016], so 2030 is [164, 165]. An assertion checks this at `scenarios_2026.R:583`.
- Outcome accounting: acquisitions include reinfection of `r`; liver deaths come only from DC/HCC; both are integrated by the trapezoid rule over daily rows within each calendar year.
- Quotas: honoured to 1e-12.
- Cost and discounting: consistent between costs and events (start-of-year factor 1.03^-(Y−2026)).
- Pairing: every strategy in a draw starts from the same deterministic 2026 state.

Draw exclusion depends only on the parameters, not on outcomes: the equilibrium test runs on the
burn-in, before any policy, and the MCMC already rejects the same failures. Every stored run reports
`draws_valid = draws_requested` (all 89 `draw_validity.txt` files). There are no silent `tryCatch`
swallows in the scenario path.

The remaining issues are maintainability and test-coverage risks. None changes a reported number.

## Issues

### COD-01 (P3, Confirmed through source inspection; Computationally reproduced) — Two index conventions under one name
- `scripts/model/setup.R:17` and `scripts/calibration/model_metrics.R:9-10`: `idx <- function(s,k,h,i) s*120 + (k-1)*30 + h*6 + i + 2L`. This returns the output-matrix column (time is column 1), not the state index.
- `sim.cpp:29-32`: `idx()` returns the 0-based state index.
- Callers adjust by hand: `y0[idx(...) - 1L]` (`setup.R:213`); `state_cols(s,x,k)-1L` on state vectors (`scenarios_2026.R:141`); `array(y, c(6,5,4,4))` (`scenarios_2026.R:188-193`).

Expected: one convention, or names that say which convention they use. Actual: writing new analysis
code against this convention produced an off-by-one. My first invariant check used
`z[, 1 + state_cols(...)]` and reported a spurious 16% completions mismatch (`a5_invariants.R` history).
Existing code is correct.

Minimal correction: rename the R helpers `col_idx()` / `state_cols()`, add `state_pos() = col - 1L`,
and keep both in `model_metrics.R` only. `setup.R` should source it rather than redefine `idx`. This
is a DRY fix. Verify with the existing suite. No reanalysis.

### COD-02 (P3, Computationally reproduced) — Scientific formulas duplicated between C++ and R; only deaths are cross-tested
Three parts of the model are coded twice:
- Force of infection: `sim.cpp:118-123` and `model_metrics.R:98-103`.
- Liver and all-cause mortality: `sim.cpp:84-96` and `model_metrics.R:110-123`.
- Prison-entry flows: `sim.cpp:124-138` and `scenarios_2026.R:159-165`.

All reported acquisitions and liver deaths come from the R copies. `test_sim_and_pipeline.R:57` checks
deaths against the solver; no test checks incidence. I checked it directly
(`a5_incidence_crosscheck.R`): the R incidence equals the solver's infection flow to a relative
difference of **1.9e-7**, so there is no current error.

Minimal correction: add that check as a test. Proposed test, expected |rel diff| < 1e-5:
```r
# tests/integration/test_sim_and_pipeline.R — acquisitions counted in R equal the solver's infection flow
h <- 1e-7; d <- e$data; d$y0 <- y; d$t_end <- h; d$dt <- h
y1 <- run_sim(P, d)[2, -1]
# d/dt sum(a in D,F) = incidence + pi*lambda2*a_J - (exit + mu_a + liver + 1/iota1) * a  (ageing cancels)
```
Recalibration: no.

### COD-03 (P3, Confirmed through source inspection) — Calibration silently converts any error into "outside support"
`scripts/calibration/likelihood.R:128-133`:
```r
pm  <- tryCatch(build_params(theta, base_params), error = function(e) NULL)
out <- if (!is.null(pm)) tryCatch(run_sim(pm, data), error = function(e) NULL)
...
list(cs = cs, eq = tryCatch(check_equilibrium(out), error = function(e) NULL))
```
These NULLs become `lp = -Inf` (`mcmc.R:13`) or `1e12` (`likelihood.R:142`). Expected: numerical
failures are rejected, and programming errors (a missing parameter, a bad length) stop the run.
Actual: both look identical. A code error would show up only as `init_failed` or a collapsed
acceptance rate.

Minimal correction: count and log the first error message per chain, for example
`error = function(e) { .err <<- conditionMessage(e); NULL }`, and write it to
`mcmc_chain_summary.csv`. The current posterior passed `check_fit_current` and my reproduction check,
so no reanalysis is needed.

### COD-04 (P3, Confirmed through source inspection) — Hard-coded calendar and structural constants
- `150+year-2016` (`scenarios_2026.R:148`), `150+WHO_YEAR-2015` (`:583`), `rbind(c(149,initial),c(150,initial))` (`:558`). The burn-in length is also `targets$equilibrium_horizon_years = 150`.
- `AGE_RATE = 0.1` (`sim.cpp:26-27`).
- Event-column offsets `482:497` and `498:521` (`scenarios_2026.R:204,587,593-597`), which depend on `N_COMP+1`.

If the burn-in horizon in `calibration_targets.json` changes, the scenario calendar shifts silently.
Minimal correction: define `T2015 <- targets$equilibrium_horizon_years` and
`EV0 <- 482L # = 480 states + time + 1` once, and use them throughout. No reanalysis.

### COD-05 (P3, Requires author clarification) — Youngest age band leaves at 1/10 per year
`sim.cpp:26`: `AGE_RATE = 0.1` for every band. Band 1 is "<20", mapped to 15–19 in `setup.R:111`,
which is 5 years wide; the SI states the choice explicitly (S2.2). The <20 band therefore holds
people for 10 years on average. This shifts the age distribution of D/F towards "<20", which matters
for the age-specific calibration and for the greedy age-cell allocation. This is a modelling
decision, not a coding error, but the constant is hard-coded and not exposed as a parameter. Pass to
the model-structure reviewer. Verification needs a sensitivity run with v1 = 0.2, which requires a
refit.

### COD-06 (P3, Confirmed through source inspection) — Size and density of `scenarios_2026.R`
842 lines mix CLI parsing, five allocation families, cost accounting, aggregation and I/O. Most
variable names are one or two letters (`a`, `f`, `x`, `z`, `st`, `tr`, `nt`, `pr`). Most critical
logic sits in nested closures inside `evaluate_draw()`. The `j_pm`/`fx_pm` and `run_policy` closures
are reachable only through `setup_only=TRUE`, a library-mode hook that cell_values.R and the tests
depend on.

There is dead or vestigial code:
- `setup.R` `tau`/`tau_stratum`/`tau_min_age`, overridden by `tau_by_stratum` in every scenario.
- The unused `time` argument of `rhs`, which is autonomous.
- The uncapped `rk4_step` branch, reached only in burn-ins because `run_year` always passes `treatment_capacity`.

KISS: no framework is needed, but moving `screen_plan`/`cell_plan`/`allocate`/`add_cost` into
`scripts/calibration/`-style helper files would let them be unit-tested without sourcing the whole
script. Low priority.

### COD-07 (P3, Plausible but unverified) — The "out-of-sample" greedy training uses autocorrelated chain draws
`scenarios_2026.R:125-131` and `cell_values.R:53` exclude evaluation rows from the training pool, but
both sets come from the same thinned chains, where neighbouring rows are near-duplicates. The values
are posterior means over 100 training draws, so leakage into individual evaluation draws is
negligible. Record the limitation in the README of `cell_values.csv` rather than changing the code.

## What is verified correct (no issue)
- RHS against the independent derivation: per day <1e-12 (existing test); over one year lsoda agrees to ≤5.5e-6 (07 §2.3).
- Capacity events: quotas binding to 1e-12; zero capacity is bit-identical to no treatment (07 §2.4).
- Year windows: history 2016–2025 at t 150–160, policy 2026 at 160–161, WHO year 2030 at 164–165, asserted at `:583`. The 2015 denominator is one year at the snapshot rate, and `:552-555` checks it against simulated 2016 to 1e-3.
- Outcomes: `event_rates()` counts acquisitions as u→a plus r→a, which includes reinfection, in D and F only. Liver deaths are `mu_DC`/`mu_HCC` with ψ applied to `r` only. Cumulative 2026–h sums annual rows inclusively (`:482-490`).
- Costs: per-year start-of-year discounting; several `stopifnot` identities (`:612-631`, `:668-680`).
- Pairing: `evaluate_draw(theta)` runs every strategy from one `common_2026_state`. `identical()` holds across calls, and evaluate_draw uses no RNG. The only RNG is `sample_rows()` with a fixed seed, so results do not depend on `--cores`.
- Silent failures in the scenario path: worker crashes stop the run (`:721-722`), draw errors stop it (`:723-724`), and a lost endpoint stops it (`:155`).
- Invalid draws: exclusion is decided before any policy runs and applies to all strategies jointly. The count is 0 in every stored run.

## Test gaps and proposed tests (all should pass on the current code)

| # | Test | Expected |
|---|---|---|
| T1 | Incidence cross-check (COD-02) | rel diff < 1e-5 |
| T2 | Annual mass balance with binding quotas: ΔN = Σβ − ∫deaths (`a5_invariants.R` §2) | gap/deaths < 1e-4 |
| T3 | Step-size regression: one draw, 17 strategies, dt 1/365 vs 1/730 | max rel diff < 1e-4; F25−F75 contrast diff < 0.01 pp |
| T4 | Paired draws: `evaluate_draw(theta)` twice gives `identical()`; J_only F/X starts are 0 (partly in-script stopifnot `:629-631`) | TRUE |
| T5 | Zero transmission (q = 0): incidence 0; acute non-increasing | exact |
| T6 | Clipping guard: `max_clipped_share == 0` for a posterior draw's full scenario run | 0 |
| T7 | Golden-value regression: draw 1, 17 strategies, liver deaths, infections and cost 2026–2030 vs a small tracked CSV (`a5_reproduce_draw1_vs_stored.csv` currently agrees to 4.7e-15) | rel diff < 1e-10 |
| T8 | The burn-in horizon drives the calendar (COD-04): change `equilibrium_horizon_years` and the WHO-year assertion must still hold | pass |

T3, T6 and T7 together take about 15 s. They would catch any future change to `sim.cpp` that is
claimed to be "bit-neutral".
