# 05 — Parameterisation and identifiability (reviewer 4: statistical inference)

Scope: the 13 calibrated parameters of the production posterior
(`output/calibration/mcmc_reference/`, 8 chains × 39,999 retained, 32,000 stored draws), the
prior (`scripts/calibration/likelihood.R:34-37`), and what the data can and cannot pin down.
Files as seen 2026-12-30. `scripts/calibration/targets.R` and `scripts/run_mcmc_reference.R`
changed after the review snapshot (new variants `pi060`, `pi085`, `u20_6`; sha256 1c3787b3… and
e4612e8c…), and `scripts/model/sim.cpp` differs from the one the MCMC ran with (md5 bb9f06f6… now
vs d8ba6580… in `mcmc_run_config.json`). The sim.cpp diff touches only treatment (`tau_background`,
the `alpha_DC` check). I re-simulated the stored Nelder–Mead optimum with the current code and got
objective 6.8605, the stored 6.860511, so the untreated 2015 calibration still reproduces.

Scripts and logs: `review/technical_audit/checks/a4_posterior_geometry.R|.log`, `a4_slices.R|.log`,
`a4_policy_sensitivity.R|.log`, `a4_ppc.R|.log`; tables `a4_contraction.csv`,
`a4_posterior_correlation.csv`, `a4_eigen_prior_units.csv`, `a4_profile_c.csv`.

## 1. Parameterisation

| Block | Parameter | Enters model as | Bounds (natural) | Prior (log scale) |
|---|---|---|---|---|
| θ1–6 | log contact multiplier by age row | `C_contact[i,] * exp(θi)`; FOI γi = q·e^θi·Σj Cij·sharej (`model_metrics.R:103`, `likelihood.R:54`) | 0.01–1000 | N(0,1.5) |
| θ7–12 | log entry scale | entry into Di = e^θ · CNB2015_i × 0.0822 (`likelihood.R:55`, `targets.R:59-63`) | 1–100 | N(0,2.5) truncated at 0 (half-normal) |
| θ13 | log c | first arrest λ1i = c·λ3i (`likelihood.R:56`) | 0.5–100 | N(0,0.5) |

The prior and the parameter both live on the log scale, so no Jacobian is needed. Truncation
constants cancel in the MCMC. SI S3.2 states this correctly.

**Prior is fixed, not data-centred.** In the current code the prior is the fixed
`PRIOR_MEAN = 0` (`likelihood.R:34-36`, `mcmc_run_config.json` prior_mean = 0). The Nelder–Mead
fit is used only by `check_fit_current()`. The "Normal(best fit, 0.20)" prior, which would use
the data twice, exists only as stale text in `docs/AGENTS.md:113` (see CAL-11). **The
double-use concern is refuted for the production posterior.**

## 2. Prior-to-posterior contraction (computed)

Contraction = 1 − var_post/var_prior. The prior variance used is that of the *truncated* prior
(the entry and log c priors are truncated). The z shift is (posterior mean − prior mean) / prior SD.

| Parameter | Prior SD (trunc.) | Post. median (95% CrI) | Post. SD | Contraction | z shift |
|---|---|---|---|---|---|
| contact <20 | 1.49 | 1.63 (0.93, 2.09) | 0.295 | 0.96 | +1.07 |
| contact 20–29 | 1.49 | −2.88 (−3.46, −2.42) | 0.267 | 0.97 | **−1.94** |
| contact 30–39 | 1.49 | −3.29 (−4.14, −2.74) | 0.346 | 0.95 | **−2.23** |
| contact 40–49 | 1.49 | −0.96 (−1.87, −0.37) | 0.379 | 0.94 | −0.67 |
| contact 50–59 | 1.49 | −0.31 (−2.97, 1.44) | 1.153 | **0.40** | −0.30 |
| contact 60+ | 1.49 | −1.12 (−3.41, 0.49) | 1.003 | **0.55** | −0.82 |
| entry <20 | 1.19 | 0.98 (0.41, 1.56) | 0.291 | 0.94 | −0.64 |
| entry 20–29 | 1.19 | 0.96 (0.48, 1.46) | 0.247 | 0.96 | −0.65 |
| entry 30–39 | 1.19 | 0.62 (0.06, 1.28) | 0.327 | 0.92 | −0.94 |
| entry 40–49 | 1.19 | 0.53 (0.03, 1.40) | 0.379 | 0.90 | −0.98 |
| entry 50–59 | 1.19 | 0.68 (0.03, 1.86) | 0.509 | 0.82 | −0.84 |
| entry 60+ | 1.19 | 1.36 (0.06, 3.73) | 1.033 | **0.24** | −0.20 |
| **log c** | **0.431** | 0.30 (−0.44, 1.19) | **0.413** | **0.08** | +0.55 |

Eigenvalues of the posterior covariance in prior-SD units (1 means no information):
0.944, 0.766, 0.618, 0.434, 0.187, 0.119, 0.102, 0.076, 0.044, 0.042, 0.027, 0.021, 0.0036. The
sum of (1 − λ) gives about 9.6 data-informed directions out of 13. The four weakest directions are
almost pure axes: log c (loading 0.99), entry 60+ (0.98), contact 50–59 (−0.94) and contact 60+ (−0.95).
The best-informed direction is the overall transmission level at 20–49 (contacts 20s 0.66, 30s 0.62,
40s 0.33, <20 0.18).

Posterior correlations are moderate. The largest |r| values are contact30s–contact40s −0.61,
contact20s–contact30s −0.59, entry<20–entry20s 0.49 and contact20s–log c 0.32. The condition
number of the raw covariance is 184. Regressing log c on the other 12 parameters gives R² 0.63:
c's *conditional* SD is about 0.25, but its *marginal* SD stays at the prior's.

## 3. Structural (exact) non-identifiabilities

| Direction | Why | Status |
|---|---|---|
| log q + θi | γi = q·e^θi·(…): q = 0.0057 and each row scale form one product (`model_metrics.R:103`; sim.cpp the same) | Mathematically demonstrated. q only sets the prior centre (SI line 127 says so; the Manuscript line 45 presents q as an input) |
| Common entry scale b | f(bx, bβ) = b·f(x, β) (SI S2.5). **Numerically verified:** shifting all θ7–12 by ±0.5 scaled D+F+X by 0.6063 / 1.6496 (exp: 0.6065 / 1.6487), changed seroprevalence by at most 1.2e-4 and the first-arrest shares by at most 2e-8 | Computationally reproduced. Only the two count targets (D+F+X and the first-arrest total) see b |
| D+F+X vs first-arrest total | Both scale with b, so across the posterior cor(log D+F+X, log FA) = **0.992**. The model ratio D+F+X/FA is **36.6–40.8 for every c in [0.5, 30]** (`a4_profile_c.csv`); the data ratio is 11,000/108 = **101.9** | Computationally reproduced. No point in the 13-parameter space fits both counts |

## 4. Issues

### IDN-01 (P1) First/re-arrest ratio c is prior-determined, and it moves the main policy contrast
- **Evidence.** Marginal contraction is 0.08 (post SD 0.413 vs truncated prior SD 0.431). It is the
  same in every refit (posterior SD 0.39–0.42 in all 8 `sens_*/mcmc`). A slice at fixed other
  parameters is sharp, and the seroprevalence term pins it (negative log posterior 8.57 at c = 1,
  7.49 at 1.34, 10.25 at 2). But the contact multipliers absorb that (R² 0.63), so the marginal
  posterior equals the prior N(0, 0.5).
- **Docs contradict this.** MANUAL §10 ("`c` is pinned by the tension between the first-arrest age
  composition and the scale targets") is wrong. MANUAL §10.2 ("posterior SD 0.41, 83% of the prior's
  0.5") compares against the untruncated SD; against the truncated SD it is 96%.
- **Consequence.** The 2030 loss in acquisitions decline from moving 500 of 1,000 appointments
  (decline under S1000_F75 minus decline under S1000_F25) correlates +0.49 with log c. Its slope is +3.7 points per unit log c.
  Across draws, the median loss is 15.9 points at the bottom decile of c and 20.9 at the top decile
  (main median 18.8). That 5-point swing comes from the prior centre ("first arrest as fast as
  re-arrest") and its SD of 0.5. There is no prior-sensitivity run for c.
- **Evidence status:** Computationally reproduced.

### IDN-02 (P1) The population scale is a compromise between two irreconcilable counts, set by assumed dispersions
- The model cannot produce D+F+X/FA ≈ 102 (only 37–41). So the posterior scale is a precision-weighted
  compromise. The community log SD is 0.2453. NB size 5 implies a log SD of about 0.48 for the
  total. Result: D+F+X falls 7% below target and FA sits 2.4× above.
- The scale drives absolute D+F+X, the size of the X pool (8,569 of 10,272, 83%), liver deaths, and,
  because appointment numbers are fixed, the policy contrasts in percentage points (SI S2.5).
  The mortality gain is 98% explained by the 13 parameters and correlates −0.75 to −0.88 with entry
  <20 and 20s (−3.3 points per unit log scale).
- With the first-arrest total unfitted, FA is 298 and D+F+X 11,771. With quaye3470, D+F+X is 6,373
  and FA 166.
- **Evidence status:** Mathematically demonstrated (homogeneity) + Computationally reproduced.

### IDN-03 (P2) Prior–data conflict in the contact multipliers; the age pattern is implausible
- Posterior multipliers are e^θ = 5.1 at <20, 0.056 at 20–29, 0.037 at 30–39 and 0.38 at 40–49,
  relative to q·C (Viet Nam C × Boelen q). At 20–29 and 30–39 that is 1.9–2.2 prior SDs from the
  prior centre: the data reject the prior transmission structure.
- A force of infection ~140× higher per contact-weight at <20 than at 30–39 is more likely
  compensation than biology. Candidates:
  - the <20 target (13/102; the repo's own `u20_6` variant reconstructs 6/102, and
    `output/prison_2015_counts.csv` gives 15/122);
  - dilution of the prison seroprevalence by detainees who never injected (CAL-01);
  - the missing heroin-era cohort (CAL-03).
- **Consequence.** The age-specific force of infection drives where community treatment prevents
  infections. The prevention loss correlates +0.53 with contact 40–49.
- **Evidence status:** Computationally reproduced (conflict). The cause is Plausible but unverified.

### IDN-04 (P3) Prior-dominated 50+ parameters are harmless for the headline contrasts
- Contact 50–59 (contraction 0.40), contact 60+ (0.55) and entry 60+ (0.24) are prior-dominated.
- Splitting the 2,000 scenario draws at each one's median moves the median prevention loss by ≤1.2 points
  and the median mortality gain by ≤0.2 points.
- They may matter for liver-death levels by age (not checked).
- **Evidence status:** Computationally reproduced.

### IDN-05 (P3) Entry and the first-arrest proxy share their inputs
- β_i = CNB_i × 0.0822 and the target FA_i = round(CNB_i × 0.0822) (`targets.R:21,61`;
  `calibration_targets.json`). The entry lower bound s ≥ 1 is therefore "entry ≥ the target count".
- Because the injecting share is the same at every age, the composition target is exactly the age
  distribution of entry. The composition term thus mainly pushes the age-specific entry scales to be
  equal; it is not independent information about arrest.
- SI S3.2 acknowledges the shared source.
- **Evidence status:** Confirmed through source inspection.

## 5. Are policy outputs identified even where the parameters are not?

Scenario draw k uses mcmc_draws row `sample.int(32000, 2000)[k]` under seed 20261005
(`scenarios_2026.R:117-135`). The join is not checksummed, but a linear model on the 13
parameters explains 98% of the mortality gain, which a wrong join could not produce.

| 2030 contrast (S1000, F25 vs F75) | Median (95% UI) | R² on 13 params | Main drivers (r) | Weakly identified driver? |
|---|---|---|---|---|
| Prevention loss = decline(F75) − decline(F25), acquisitions | 18.8 pts (13.9–25.8); range over draws 10.4–38.2 | 0.67 | log c +0.49, contact 40s +0.53, entry 30s +0.28 | **yes, log c (IDN-01)** |
| Mortality gain = decline(F25) − decline(F75), liver deaths | 6.4 pts (3.8–9.4); range 2.4–12.4 | 0.98 | entry 20s −0.88, <20 −0.75, 30s −0.51 (larger population → smaller gain at fixed capacity; −3.3 pts per unit log scale) | **yes, the scale (IDN-02), set by assumed dispersions and the target mapping** |
| J-only incidence decline | 51.4% (39.8–58.1) | 0.55 | contact 40s −0.58, 50s 0.29 | partly |

**Verdict.** The *sign* of both contrasts is robust within the posterior: all 2,000 draws have a
prevention loss and a mortality gain. The *magnitudes* depend on one parameter that only the prior
determines (c) and on a scale fixed by a structural misfit. The posterior UIs therefore understate
the uncertainty, and refits that change the scale (Table S12: 9.2–20.2 points) are the more honest
range.
