# 15 — Essential versus unnecessary additional analyses

Ordered by expected effect on the principal conclusions. "Data" states whether the inputs exist in
the repository today. Machinery already present (variants, flags) is named where it exists.

## Essential

| # | Analysis | Issues addressed | Why existing evidence is insufficient | Data | Simplest implementation | Burden | Could change conclusions? |
|---|---|---|---|---|---|---|---|
| E1 | Add a D/F → X cessation hazard (injecting career 10–20 y) and refit | STR-02, G01 | Without it >99% of injectors pass through prison, so prison treatment reaches all by construction | External range from literature; no Singapore data | One hazard term in `sim.cpp` active strata; refit with the hazard fixed at 2–3 values | Refit + scenarios per value (~6 h each) | **Yes**: the prison-history interaction and F prevention value |
| E2 | Re-derive NC→CC from infection onset (Thein chain or 2–3 NC substages); convert probabilities to hazards | MAT-08, PAR-01–03, STR-06 | One-step exponential gives about 10× early cirrhosis; 2015 liver deaths 39 → 17/yr in a probe | Yes (Thein rates verified) | Replace 0.027 with an Erlang chain or the onset-equivalent rate; `-log(1-p)` | Refit (seroprevalence barely moves) + scenarios | **Yes**: every liver-death ratio and benchmark share |
| E3 | Rebuild prison targets from the current extract; refit `u20_6` | DAT-02, IDN-03 | The <20 target is 2.2× the reconstruction and drives θ1 | Yes (local records; aggregates only) | `u20_6` variant already in `targets.R` (added during review) | Refit | Possibly (age FOI, θ1) |
| E4 | Confront the prison stock: fit J size × assumed injecting fraction, or the antibody-positive count | DAT-01, CAL-01 | Prevalence fits while the count misfits by 2–5×; dilution and a small prison are not distinguished | Partly (held counts yes, injecting fraction no) | Add a wide log-normal term or a formal PPC; two values of the injecting fraction | Refit | Yes (prison channel scale) |
| E5 | π range refits (≈0.55, ≈0.85) excluding foreigners and deaths from "cured" | UNC-02, PAR-04 | π varied only ±0.01; it sets the F/X split | Yes | `pi060`/`pi085` variants exist in `targets.R` (added during review) | 2 refits + scenarios | **Yes** (F vs X trade-off) |
| E6 | Probabilistic analysis over fixed inputs (natural history, ψ/φ, π, λ2/λ3, SMR, prices) | UNC-01, CAL-07 | UIs reflect 13 parameters; ψ_HCC alone spans the 65% threshold | Yes | Draw fixed inputs per posterior draw (the 100-seed PSA on `psa/seeds-100` is a start) | Hours | Yes (benchmark shares) |
| E7 | Prior sensitivity for log c and the contact prior centre; dispersion sensitivity (φ, NB size) | IDN-01, IDN-02, CAL-04, CAL-08 | c is prior-determined yet moves the headline by about 5 points; scale is set by assumed dispersions | Yes | NM + short MCMC per setting; report S1000 contrasts | Low–moderate | Yes (magnitude) |
| E8 | Background care comparator (community/hospital DAA before 2026, DC/HCC care) | SCN-04 | Untreated comparator inflates X mortality benefit | Assumed rates | `--background-care` flag added during review; count its starts and costs (MAT-14) | Scenarios only | Yes (liver-death benefit) |
| E9 | Report the specified families (two-phase, greedy) with the corrected frontier | ECO-05, ECO-03 | Reported static rules are dominated | Outputs exist | Fix tie/NaN in `decision_analysis.R:124-139`; rerun the script | Minutes | Yes (which allocation is recommended) |

## Worth doing, not blocking

| Analysis | Issue | Note |
|---|---|---|
| Report residual-relative contrast beside percentage points | SCN-03 | Arithmetic on saved outputs |
| Cumulative 2026–2050 contrasts in the main text; distance to threshold | UNC-03, UNC-06 | Saved outputs |
| Diagnosed/screened flag, or scale community starts by screened share | STR-07 | Bounds the pooled-cap optimism |
| Attendance < 100% and an X identification cost; registry-recall arm | SCN-06 | Scenario arithmetic plus one run |
| Age-band ageing 1/width and 75+ mortality | STR-04, PAR-06 | Requires refit; bundle with E1–E3 |
| Time-varying entry (heroin-era cohort) | STR-05, DAT-04 | High effort; the inflow machinery exists; do after E1–E3 |
| Longer refit chains to R-hat ≤ 1.01 | CAL-09 | Before quoting Table S12 |
| ψ_DC = 1 one-way | MS-05 | Its cited source reports no association |
| Singapore DAA net price range | ECO-01 | Changes S$ numbers only |

## Not needed (or should be removed)

- **Microsimulation, agent-based or stochastic versions.** No demonstrated need. The deterministic error is negligible relative to the structural uncertainty.
- **Smaller time steps or a different solver.** The error is 1e-5 relative (07).
- **More SBC datasets** under the assumed model. SBC cannot detect the misspecifications that matter here. Spend the effort on E3–E5.
- **TOPSIS and the chance-constrained "minimum cost" choice** until the full PSA exists. Choices sit within Monte Carlo error (ECO-04).
- **A contact matrix with more structure.** It is not identified (PAR-07, IDN-03). Pool the 50+ contact multipliers instead.
- **Separate entry scales for 50+ ages.** Prior-dominated (IDN-04). Pool to reduce 13 parameters to about 9.
- **The money-budget mode** while the drug price is unverified. It is a rescaling of one price (ECO-01).
