# 03 Mathematical audit (reviewer A1)

Checks: `checks/a1_verify.R`, `a1_threshold.R`, `a1_sensitivity.R`, with outputs in the matching `*_output.txt` files. All checks compile a frozen copy of sim.cpp (sha256 4d0ad99f…, identical to the repo and snapshot at the end of the review).

## A. Per-equation table
| ID | Equation / element | Code | SI | equations.tex | Status |
|---|---|---|---|---|---|
| E1 | FOI γ_i = q e^{θ_i} Σ_j C_ij (A_j+B_j)/N_j over D∪F | sim.cpp:57-72,118-123 | S2.1 | not defined; γ_{i,j}(t) used without definition | Code = Manuscript = SI; equations.tex incomplete (MAT-04) |
| E2 | Movement generator M_i | :124-126,170,192,231 | S2.2 | eq. lines 85-619 | Consistent |
| E3 | Relapse X→F (η) | :264-271 | S2.2 (called ω) | :50-58 (called η) | Consistent; notation collision (MAT-05) |
| E4 | Background death μ_i·4.73·(1+0.47·1{a,c,t}) | :89-90 | S2.2 | single "ωμ_i" for all h | equations.tex ≠ code (MAT-02) |
| E5 | Liver death L_k[1−(1−ψ_k)1{h=r}] | :91-94 | S2.2 | :77-78 ψ(ωμ^DC + ωμ_i), also applied to t (:157,188,281,…) | equations.tex ≠ code (MAT-01) |
| E6 | Genotype-weighted progression p[1+ρ(r−1)] | :415-418 | S2.3 | :17-26 | Consistent ("p_3" mislabels the other-genotype base) |
| E7 | Post-SVR φ·p̃; no r NC→CC | :422-424,108-116 | S2.3, Table S3 | :28-33 | Consistent |
| E8 | Acute exit κ/ι1, (1−κ)/ι1 | :174-182 | S2.3 | :39-40 | Consistent |
| E9 | Treatment τ, SVR α/ι2 | :127-134,177-183 | S2.4, S4.2 | :41-43 | Consistent |
| E10 | Entry β_i = b_i·0.0822·e^{θ} | :172; likelihood.R:55 | S1.3 | :3-13 (Cambodia shares) | equations.tex stale (MAT-03); README "unscaled" wrong |
| E11 | Ageing (𝒜x)_i, v = 0.1, v6 = 0 | :585-594 | S2.2, S4.4 | absent | equations.tex incomplete (MAT-04) |
| E12 | Population balance dW/dt = Σβ − Σdx | implied | S2.4 | — | Verified to 1.1e−6 relative per year (MAT-V1) |
| E13 | Treatment hazards −ln(1−p): 9.90 (J), 4.61 (F/X) | scenarios_2026.R:144-145 | S4.2 | — | Correct conversion (37-d mean) |
| E14 | Quota switch τ·1{Z<K}, bisection | :516-569 | S4.2, S4.4 | — | Correct; quotas hit exactly (50/120) |
| E15 | Likelihood | likelihood.R | S3.2 | :622-660 (main = 3,470) | equations.tex stale (MAT-03) |
| E16 | Equilibrium criterion (years 140 vs 150) | equilibrium.R:19-50 | S3.1 | — | Consistent; seed-dependent (MAT-12) |

## B. Verification by execution
| Check | Result |
|---|---|
| MAT-V1 mass balance over one year from the 2015 state, untreated and capped-treated | ΔW = 0.6353 vs ∫(entry−deaths) = 0.6222 (untreated), and 8.365 vs 8.352 (capped). Relative error 1.1e−6 of W per year. The residual is O(dt) accounting from the post-step ageing split (deaths are evaluated before the age shift), not a mass leak. Clipped mass 0. |
| Non-negativity | 150-y burn-in: clipped mass 0, min state 0. Capped year: 0. |
| q = 0 | Acute falls from 6.6 at 1 y to 1e−43 at 50 y; viraemic 1,818 → 58 by 50 y. |
| β = 0 | W non-increasing every year (11,794 → 2,335 in 50 y). |
| No treatment | t ≡ 0 exactly. |
| Independent RHS (written from SI S2.4), 1 RK4 day + split ageing, random state, random τ, age window | max rel. diff 2.1e−16; Σ RHS − (entry − deaths) = 6.8e−13. |
| Split vs coupled ageing (lsoda, rtol 1e−10), 1 y treated | max cell rel. diff 1.2e−3; total 1.0e−6. |
| RK4 stability limit at dt = 1/365 | Stable for τ ≤ 1000/yr. τ = 1100: clipped mass 5e56. τ = 2000: non-finite. Scenario τ = 9.9 is far inside the limit. |
| Equilibrium | y150 vs y300 max cell rel. diff 0.98% (passes the 2% criterion). Alternative initial condition (all F chronic CC + large X): differs by 4% at 150 y, 2.8e−5 at 300 y, i.e. the same endemic state, so a unique attractor is supported. A tiny seed (0.06 acute) is 72% away at 150 y, and `check_equilibrium` fails it (max comp log ratio 0.43). |
| Threshold | R0 = 1.45 at the posterior median; 1.40–1.80 in 5 draws. R at the endemic state = 1.000 exactly (consistency check). |
| S4.3 proposition | D/J/F states identical (≤ 1.3e−11) for X caps 0, 120 and ∞. |

## C. Issues
**MAT-08 (P1). The fixed natural-history hazards imply implausibly fast progression.**
- Effective hazards: NC→CC 0.0346; CC→DC 0.0500; CC→HCC = DC→HCC 0.1191 (`setup.R:86-100`, `sim.cpp:415-418`).
- Worked example (a1_threshold): starting chronic, NC, in the 20s band, untreated:
  - cumulative cirrhosis at 20 y = 49.9% without death (48.1% with death). The cited source (Thein 2008) gives ≈16% at 20 y, and ~7% for community/PWID cohorts.
  - cumulative liver death at 30 y = 44.9%; lifetime = 62.2%.
  - 5-y HCC from CC = 44.0% (28.7% for other genotypes alone), against the 30% source figure. The GT3 ×1.93 is applied on top of a Japanese (largely GT1b) base.
- Probe (not recalibrated): an NC→CC hazard consistent with Thein (0.0087 effective) cuts 2015 liver deaths 39.2 → 16.8/yr (−57%). CC/DC→HCC 0.014 gives 32.5.
- Consequence: the absolute liver-death burden, the deaths averted, and the speed of response to treatment are inflated. It likely offsets the missing historical cohort (STR-05), with wrong timing.
- Direction: overstates near-term liver deaths averted per course; the effect on the 2030 % reduction is uncertain but probably overstated.
- Evidence: mathematically demonstrated + computationally reproduced. The original scale of 0.027 requires external evidence.
- Fix: re-derive NC→CC from infection onset (Thein stage rates, or ≈0.009–0.012/yr effective), reconsider GT3 × Japanese base for HCC, then rerun the scenarios. Calibration of transmission is barely affected (seroprevalence moved ≤ 0.05).

**MAT-01 (P2). Post-SVR mortality: equations.tex ≠ code.** equations.tex:77-78 multiplies ψ by liver plus background mortality and applies it to t (:157, 188, 281, 314, 429, 469, 572, 607). Code (`sim.cpp:91-94`) multiplies ψ by liver mortality only, for r only. SI S2.2 matches the code. `docs/AGENTS.md` now declares equations.tex stale. Confirmed through source inspection. Fix: rewrite equations.tex from SI S2.4, or retire it.

**MAT-02 (P2). SMR in equations.tex.** It uses one ω for all states, and ωμ^DC implies the SMR scales liver mortality. Code uses 4.73 (u, r) and 6.95 (a, c, t) and no SMR on liver death. Source inspection. Same fix.

**MAT-03 (P2). Stale definitions.**
- equations.tex:3-13 (Cambodia shares, "s_i"), :625-650 (main P_obs = 3,470).
- `scripts/model/README.md:23` ("unscaled" entry, contradicted by likelihood.R:55).
- `docs/AGENTS.md` (12 parameters, Cambodia inflow).
- Source inspection. Fix: synchronise with code and MANUAL.

**MAT-04 (P3).** equations.tex lacks the FOI definition and ageing terms; the notation γ_{i,j}(t) suggests a pair-specific hazard. Fix: add E1/E11.

**MAT-05 (P3). Notation collisions.** ω = SMR (equations.tex) vs relapse (SI S2.2) vs RK4 weights (SI S4.4). η = relapse (equations.tex) vs capacity/linkage multiplier (SI S4.1). "p_3" names the other-genotype base. Fix: one symbol table.

**MAT-06 (P3). Probability-vs-hazard.** p's and μ_DC/μ_HCC are annual probabilities entered as hazards (SI S2.3 acknowledges). With −ln(1−p) (0.139, 0.562): liver deaths 39.16 → 39.39 (+0.6%). Negligible. Computationally reproduced.

**MAT-07 (P3).** 0.069 = 1−0.7^{1/5} is an annual probability; the constant hazard giving 30% at 5 y is 0.0713. Small effect. Mathematically demonstrated.

**MAT-09 (P3). Per-act probability used as a rate.** q (per sharing event) × C (events/yr) is used as a rate. The SI already reinterprets q·e^θ·C as an effective coefficient, so with fitted θ this is harmless. Fix: describe q as a scale, not a per-act probability, in setup.R:46.

**MAT-10 (P3). RK4 has no stability guard.** It diverges for any hazard > ~1,016/yr (2.785/dt), and clipping then hides the divergence until Inf. Fix: stop() if max hazard × dt > 2.

**MAT-11 (P3). Clipping and ageing split.** Clipping is non-conservative but measured as 0 in all realistic runs. The first-order ageing split gives errors of 1e−3 per cell per year. Acceptable; keep reporting `clipped_mass`.

**MAT-12 (P3). Equilibrium depends on the seed.** Convergence to the endemic equilibrium within 150 y depends on the large initial seed: a tiny seed fails the criterion. θ with R0 near 1 (slow approach) are therefore more likely to be rejected as "non-equilibrium". This truncates the posterior near threshold. Fix: start from the endemic state of the previous accepted θ, or use 300 y. Computationally reproduced.

**MAT-13 (P3). Annual quota semantics live in the caller.** `run_sim` quotas are cumulative per call, so a multi-year capped call would silently misapply them. Correct in `scenarios_2026.R`. Fix: document or assert t_end − t_start ≤ 1 when capped.

**MAT-14 (P3). Background-care accounting.** `tau_background` is uncapped and excluded from start events, so background starts are not costed in capped runs. It is 0 in the main analysis. Source inspection.

**MAT-15 (P3).** The Fig 1 caption implies NC→CC progression after recovery; the code has none. Fix the caption.

## D. Threshold reasoning
- With η = 0, X is a pure sink: the infection subsystem (a, c in D, J, F) is closed, and X enters neither F nor V of the NGM. R0 is therefore independent of anything done in X. This is the algebraic core of S4.3.
- R0 ≈ 1.45 means removing ≈31% of the infectious person-time in D∪F is enough to cross the threshold. Prison treatment at τ_J = 9.9 nearly guarantees elimination of transmission under STR-02. The near-threshold R0 makes the projected incidence reductions highly sensitive to the prison funnel and the cessation structure.
