# 01 Independent model reconstruction (reviewer A1: structure + mathematics)

Sources read: `scripts/model/sim.cpp` (sha256 4d0ad99f…, same as snapshot, unchanged during the review), `scripts/model/setup.R` (3806cb16…), `scripts/model/genotype.R`, `scripts/calibration/equilibrium.R`, `scripts/calibration/likelihood.R:51-56` (`build_params`), `scripts/scenarios_2026.R:143-155, 525-600` (how treatment is switched on), `docs/equations.tex` (140940…), `docs/result/model.tex`, Manuscript Methods, SI S2–S4. **The Manuscript and SI changed on disk while I was reviewing them** (Manuscript d4963…→3b0b…→beb71…; SI 2ab23…→6796…). Line numbers below are as I read them. `docs/AGENTS.md` and `scripts/model/README.md` were also edited by the concurrent agent. Tags: **[D]** = documented (SI/manuscript/equations.tex); **[C]** = reconstructed from code; **[D≠C]** = the documents and the code disagree (see 03).

## 1. System boundary
| Element | Reconstruction | Tag |
|---|---|---|
| Population | Open cohort of people who have ever injected. Entry goes only into D, susceptible (u), NC, age-specific `beta_i` per year, constant in every model year (`sim.cpp:172`, `setup.R:188-196`). `beta_i` = CNB 2015 new drug abusers × 8.22% × exp(θ7–12) (`likelihood.R:55`) | [C]; equations.tex:3-13 says Cambodia shares (stale) [D≠C]; `scripts/model/README.md:23` says entry is "unscaled", which is false [D≠C] |
| Exits | Death only: background μ_i×SMR(h) plus liver death in DC/HCC (`sim.cpp:84-96`). No emigration. The 60+ band is absorbing (no ageing out) | [C][D] SI S2.2 |
| Ageing | 0.1/yr out of bands 1–5, applied as a separate explicit-Euler step after each RK4 day (`sim.cpp:585-594`) | [C][D] SI S2.2, S4.4; absent from equations.tex |
| Time | Model years 0–150 untreated burn-in; year 150 = 2015 "equilibrium". Projections run as one `run_sim` call per calendar year (`scenarios_2026.R:146-155`), so quota counters reset each year | [C][D] |
| Integrator | Classical RK4 with dt = 1/365 y. Negative states are clipped to 0 after each day, and the clipped mass is recorded (`sim.cpp:574-584`) | [C][D] S4.4 |

## 2. State space (480 = 4 × 4 × 5 × 6)
Flat index `s*120 + (k-1)*30 + h*6 + i` (`sim.cpp:29-32`).
- s: D (injecting, never imprisoned), J (in prison, no injecting), F (injecting after release), X (stopped injecting = never re-imprisoned).
- k: NC, CC, DC, HCC.
- h: u, a (acute), c (untreated chronic), t (on treatment), r (antibody-positive, aviraemic, reinfectable).
- i: <20, 20–29, 30–39, 40–49, 50–59, 60+.

Structurally empty compartments [C]: u at k = 2–4 (72 cells, because u is never created above NC; verified as 0 in the run). D·t is unused in every scenario (D is never treated, `scenarios_2026.R:541-545`).

## 3. Transitions (all per year)
| # | From → To | Rate | Source of value | Code |
|---|---|---|---|---|
| T1 | ∅ → D,u,NC,i | β_i (count/yr) | CNB 2015 × 8.22% × e^{θ7..12} | sim.cpp:172 |
| T2 | D → J (same h,k,i) | λ1_i = c·λ3_i, c = e^{θ13} | SPS cure model λ3; c calibrated | :124,138,192 |
| T3 | J → F | π λ2_i, π = 0.724 | SPS | :170,173-183 |
| T4 | J → X | (1−π) λ2_i | SPS | :231 |
| T5 | F → J | λ3_i | SPS | :138,192 |
| T6 | X → F | η (relapse_rate; 0 in main) | sensitivity 0.032, 0.1 | :266-271 |
| T7 | u → a and r → a (D, F only) | γ_i = q Σ_j C_ij(θ) (A_j+B_j)/N_j, where A, B, N are sums over D∪F at partner age j | q = 0.0057; C from Viet Nam × e^{θ_i} | :57-72,118-123,173-174 |
| T8 | a → r / a → c | κ/ι1 and (1−κ)/ι1, κ = 0.26, ι1 = 180/365 | Micallef | :174-182 |
| T9 | c → t | τ_{s,k} (programme hazard × age window × cell mask) + τ_bg | scenario: J −ln(5e−5) = 9.90, F/X −ln(0.01) = 4.61 | :127-134,147 |
| T10 | t → r / t → c | α_k/ι2 and (1−α_k)/ι2, ι2 = 84/365 | α_NC 0.9787, α_DC (scenario: α_DC_neg 0.549), α_HCC 0.8818 | :177-183 |
| T11 | c: NC→CC, CC→DC, CC→HCC, DC→HCC | p̃ = p[1+ρ(r3−1)] = 0.0346, 0.0500, 0.1191, 0.1191 | Thein / Lim / Fattovich 2004; Kanwal | :97-107,149-169, 415-418 |
| T12 | r: CC→DC, CC→HCC, DC→HCC | φ·p̃ with φ = 0.07, 0.23, 1.0. No r NC→CC | van der Meer, Morgan | :108-116,155-168, 422-424 |
| T13 | death, background | μ_i × 4.73 (u, r) or × 4.73×1.47 (a, c, t) | SingStat 2015 (60–74 for 60+), van Santen, Lee | :89-90 |
| T14 | death, liver | μ_DC = 0.13, μ_HCC = 0.43, × ψ (0.40, 0.34) for r only | Lim 2018; Pageaux; Dang | :91-94 |
| T15 | age i → i+1 | 0.1 (i ≤ 5), 0 for 60+ | — | :585-594 |

J and X keep T8–T14. They have no T7. Stratum moves preserve h and k, so treatment continues across admission and release.

## 4. Governing equations (reconstructed; matches SI S2.4)
For cell x_{s,k,h,i}, with movement generator M_i (SI S2.2), ageing operator 𝒜 and death hazard d_{khi} = μ_i·SMR_h + L_k·[1−(1−ψ_k)1{h=r}]:

```
du/dt = B_u + 1{s=D,k=1} β_i − g_si u
da/dt = B_a + g_si (u + r) − a/ι1
dc/dt = B_c + (1−κ)a/ι1 + (1−α_k) t/ι2 − τ_sk c + (P^c c)_k
dt/dt = B_t + τ_sk c − t/ι2
dr/dt = B_r + κ a/ι1 + α_k t/ι2 − g_si r + (P^r r)_k
B_h = (M_i x_{·khi})_s + (𝒜 x_{skh·})_i − d_khi x_skhi,   g_si = 1{s∈{D,F}} γ_i
```
Total: dW/dt = Σ β_i − Σ d x. I verified this numerically (03, MAT-V1).

## 5. Treatment capacity in the ODE [C]
- `treatment_capacity` (4 strata) and/or `cell_capacity` (24 cells) cap the cumulative RK4-integrated starts, τ_sk·c (`sim.cpp:309-329`).
- When a quota would be crossed within a day, the step is bisected 42 times to the crossing time (`:536-554`). That stratum's τ (or the cell's mask) is then set to 0 for the rest of the `run_sim` call. This makes the RHS piecewise-smooth with located switching times, and it conserves mass.
- `tau_background` is never capped or counted (`:128-129`).
- Quotas are per call, not per year inside the solver. Annual semantics rely on the caller making one call per year, which `scenarios_2026.R:146-155` does.
- The year-start capacity is computed outside the ODE from stocks: tested × chronic/eligible × linkage (`scenarios_2026.R:170-183`). Inside the ODE, the starts are drawn by hazard from the whole chronic pool of the stratum (03 STR-07).

## 6. Interventions in sim.cpp [C]
- Prison treatment = τ_J = 9.90/yr in J at all stages, uncapped.
- F/X programmes = τ = 4.61/yr, capped by the screening-derived quota.
- DC SVR = α_DC_neg (`scenarios_2026.R:534`).
- Optional τ_bg, relapse η, age windows `tau_min_age`/`tau_max_age`.
- D is never treated.

## 7. Fig 1 (model.tex) vs implemented transitions
- Panel A matches T2–T5. T6 is omitted, as the caption states.
- Panel B matches T7, T8, T9, T10.
- Panel C matches T11 and T14.
- The caption "Arrows in C show liver disease progression during chronic infection and after recovery" implies an NC→CC arrow after recovery. The code has none (φ_NC_CC = 0). Minor (MAT-15).
