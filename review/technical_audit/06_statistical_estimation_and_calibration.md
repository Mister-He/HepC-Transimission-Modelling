# 06 — Statistical estimation and calibration (reviewer 4)

Companion to `05_parameterisation_and_identifiability.md` (IDN-xx). Scripts and logs are in
`review/technical_audit/checks/a4_*`. Source as seen 2026-12-30 (version notes in 05 §preamble).

## 1. Calibration targets: what they are and what they target

| Target | Value | Observed or derived | Latent model quantity | Likelihood | Assessment |
|---|---|---|---|---|---|
| Prison antibody prevalence by age (2015) | 0.127, 0.192, 0.300, 0.483, 0.531, 0.429 | Observed proportions among *screened detainees* (3,367 screened, 1,165 positive; `output/prison_2015_counts.csv`) | Antibody share of ever-PWID in J (`model_metrics.R:19-27`) | Beta(100p, 100(1−p)) per age (`likelihood.R:76-79`) | Coded correctly (mean/precision form, normalised `dbeta`). **Latent mismatch:** detainees include people who never injected, while J holds only ever-PWID (CAL-01). The <20 numerator is inconsistent across sources: 13/102 in the target, 15/122 positive/screened, 6/102 in variant `u20_6` (CAL-05) |
| First-arrest age composition | 21, 53, 24, 8, 2, 0 | **Derived:** CNB 2015 new drug abusers × 8.22% (a Hong Kong share applied to the Singapore drug mix), rounded | Shares of c·λ3·D | Multinomial conditional on n = 108 (`likelihood.R:80-83`) | Coded correctly. The pseudo-sample size of 108 is arbitrary. With a constant share, the composition is just the CNB age mix, which is also the entry age mix (IDN-05) |
| First-arrest total | 108 | Derived (as above) | Σ c·λ3·D | NB(mean m, size 5) (`likelihood.R:84-87`) | Coded correctly. NB × multinomial uses the total once. Size 5 is an assumption (log SD ≈ 0.48) |
| Community PWID (2017) | 11,000 (6,500–17,000) | Observed survey estimate (NSUM; Teo 2019) | **D+F+X** (ever-injected, not in prison) | log-normal, SD 0.2453 (`likelihood.R:89-90`) | Coded correctly; no Jacobian is needed for a likelihood on the log of the data. **Mapping:** 83% of the fitted D+F+X is permanently ceased X. Whether Teo's estimand is current injectors or ever-injectors requires external evidence (CAL-02). The 2017 survey is compared with the 2015 equilibrium snapshot |

**Independence.** The terms are treated as conditionally independent (SI S3.2). The composition and
total share their source with each other and with the entry baseline (IDN-05). Only one direction
(the scale b) is informed by the two counts, and they conflict (IDN-02).

## 2. Objective and optimisation

- **Objective.** The NM objective is the negative log posterior plus a penalty for failing the
  equilibrium check (`likelihood.R:138-145`). The MCMC uses the same target with equilibrium
  failure set to −∞ (`mcmc.R:10-15`). They are consistent.
- **Multi-start NM.** 8 starts (theta = 0 plus 7 perturbations, sd_perturb 0.9 in
  `r_20261223_dfx11000/run_config.json`; the code default is 0.4), with 5 restarts. All 8
  converged to objectives 6.8605–6.9063 with liver deaths 36.1–36.9.
- **Reproduced.** Re-simulating `perturb_5` with the current code gives D+F+X 9,190, FA 231.4 and
  objective 6.861. The stored value is 6.860511.
- **What the start set does not test.** All starts are near the prior centre. That does not show
  the mode is unique, but the 8 prior-started MCMC chains agree (below), so I found no evidence of a
  second mode.
- **The NM mode is not used for inference.** Its only downstream use is `check_fit_current()`.
- **Log-posterior decomposition** at the posterior median (`a4_slices.log`):

| Term | Value (nats) |
|---|---|
| prevalence | −12.59 |
| composition | 8.39 |
| total | 6.22 |
| community | −0.43 |
| prior | 5.91 |

## 3. MCMC

| Item | Finding | Status |
|---|---|---|
| Algorithm | Random-walk Metropolis with an adaptive proposal: the empirical covariance of the recent half of warmup × 2.38²/13, refreshed every 50 proposals. It has a fixed 5% safety component (`mcmc.R:27-95`), and adaptation is **frozen before the first retained draw** (`mcmc.R:72`). The retained chain is therefore a valid time-homogeneous Metropolis chain; diminishing adaptation is not needed. Bounds and equilibrium failures are rejected, which is correct for the truncated target | Confirmed through source inspection |
| Starts | 8 independent truncated-prior draws, each finite on its first try | Confirmed (`mcmc_chain_summary.csv`) |
| Length | 20,000 warmup (adaptation from 5,000), 39,999 retained per chain, every 10th stored (32,000 rows). Diagnostics use all retained draws | Confirmed |
| Convergence | Max R-hat 1.004. Bulk ESS 2,121–4,217, tail ESS ≥ 1,495. IAT 77–177 iterations. Per-chain median shift ≤ 0.17 posterior SD (entry 60+). First-vs-second-half mean shift ≤ 0.09 SD. Per-chain mean lp −13.36 to −12.87 | Computationally reproduced from the stored draws |
| Acceptance | 0.150–0.173, below the ≈0.23 optimum but adequate by ESS | Confirmed |
| Wasted proposals | 29% of evaluations ran no ODE (out-of-bounds proposals, mostly entry ≥ 1 and c ≥ 0.5). This is valid but inefficient; reflection or a logit transform would help | Computed |
| What the diagnostics cannot show | Modes no chain visited (the support restricted by the equilibrium check may be disconnected); target misspecification; sensitivity to the prior | — |
| Refits | 30,000 evaluations. R-hat max 1.008–1.015 (6 of 7 above 1.01); bulk ESS ≥ 804 | Confirmed (CAL-09) |
| SBC | 8 datasets, one chain each, truths drawn from the prior. Pooled cov95 0.962 over 104 dependent ranks. This only rules out gross coding errors under the assumed model. The truths sit far from the posterior region (contact 20s/30s posterior is about 2 prior SDs out), and nothing tests misspecification | Confirmed (CAL-10) |

## 4. Calibration adequacy (proper posterior predictive checks)

The repo's "PPC" (`model_prediction_2015_ppc.csv`, column `share_in_range`) reports the share of
noise-free model values inside the target's likelihood interval. That is not a posterior predictive
p-value. I replicated data under the fitted observation model (`a4_ppc.R`, 2,000 stored age-level
draws).

| Target | Observed | Posterior model median (95%) | PPC p | Verdict |
|---|---|---|---|---|
| Antibody prevalence, <20 | 0.127 | 0.117 (0.057–0.186) | 0.38 | fits |
| 20–29 | 0.192 | 0.197 (0.130–0.273) | 0.54 | fits |
| 30–39 | 0.300 | 0.310 (0.225–0.406) | 0.55 | fits |
| 40–49 | 0.483 | 0.492 (0.407–0.563) | 0.54 | fits |
| 50–59 | 0.531 | 0.497 (0.430–0.564) | 0.29 (0.18 with a binomial of n = 557) | acceptable |
| 60+ | 0.429 | 0.461 (0.392–0.538) | 0.69 | fits |
| First-arrest composition | 21/53/24/8/2/0 | shares 0.194/0.492/0.216/0.073/0.020/0.005 | 0.62 (multinomial deviance) | fits |
| First-arrest total | 108 | 262 (177–399), 2.4× | **0.074** | borderline. The miss is absorbed by NB size 5 |
| Community D+F+X | 11,000 | 10,272 (6,830–15,617) | 0.39 | fits |

**Untargeted observables: the model fails two independent counts.**

| Observable | Data | Model | Posterior probability of reaching the data |
|---|---|---|---|
| People in prison for drug consumption, end 2015 | 8,725 held | J 1,733 (ratio 0.20; 0.135–0.30) | ≈0 |
| Antibody-positive in prison | ≥1,165 (positives among only the 3,367 screened, so a lower bound) | 577 (384–896) | **0.00075** |
| Chronic viraemic, ever-PWID | 3,855 (Chaillon 2021; 2019; model-derived) | 1,858 (1,218–2,910) | not comparable (different year and definition) |
| Liver deaths (derived national range 35–60/yr; unverified) | — | 41 (27–65) | 0.72 inside the range |

## 5. Compensating errors and alternative parameter sets

1. **Scale.** The model ratio D+F+X/FA is structurally 37–41 against 102 in the data (IDN-02). The
   calibration covers the gap with high entry (s ≈ 2.6 at <30) and lets FA overshoot 2.4×. The
   permanently ceased pool X (8,569) is the reservoir that soaks up the survey count. The likely root
   cause is constant 2015 entry with no heroin-era cohort (CAL-03), which the authors acknowledge.
2. **Transmission.** The age pattern of the contact multipliers (5.1 at <20, 0.04–0.06 at 20–39)
   conflicts with the prior (IDN-03). It is probably compensating for target issues at <20 and/or
   dilution by non-injectors.
3. **c vs contacts.** These trade off (R² 0.63), leaving c at its prior (IDN-01).
4. **Alternative sets that fit equally well.** Along log c, the posterior already contains them: at
   the 10th vs 90th percentile of c the prevention loss is 15.9 vs 20.9 points. Along the scale, the
   refits stand in for them (total_unfitted: D+F+X 11,771 and FA 298; quaye3470: 6,373 and 166).
   The manuscript reports the prevention loss across refits as 9.2–20.2 points.

## 6. Consequences for intervention predictions

| Output | Depends on | Identified? |
|---|---|---|
| Sign of the F-vs-X trade-off (prevention loss, mortality gain) | everything | Robust: same sign in 2,000/2,000 draws |
| Size of the prevention loss | log c (prior), contact 40–49, the scale | Partly. The prior on c contributes about 5 points between deciles |
| Size of the mortality gain | the scale (fixed capacity), i.e. how the counts are compromised and the D+F+X mapping | Only conditionally on the dispersions and the mapping |
| Absolute liver deaths and the X pool | the scale and the omitted cohort | Not validated; they depend on the structure |
| Prison-treatment effect (2019 history) | J size and throughput | **J's HCV-positive stock is ≥2× too small** (CAL-01). The direction of the effect on the prison-vs-community conclusion requires further computation |

## 7. Uncertainty propagation

- **What varies.** Only the 13 calibrated parameters.
- **What is held fixed in the posterior:**
  - λ2, λ3 and π at Stan point estimates (`setup.R:156-158`);
  - C pattern and q;
  - SMRs and progression rates;
  - the injecting share;
  - φ, NB size and σ;
  - the equilibrium/constant-entry structure.
- **Separate treatment.** Some of these appear in the tornado and the refits, but they are not
  combined.
- **Consequence.** Posterior UIs are conditional and narrower than the true uncertainty (CAL-07).
- **Draws used.**
  - Scenarios use 2,000 rows randomly sampled from the 32,000 stored (seed 20261005).
  - The 2015 predictions use 4,000 rows (seed 20261011).
  - `check_calibration` uses 2,000 more.
- **Monte Carlo error.** Given ESS 2,100–4,200 over the full chains, the effective size of a 2,000
  subsample is about 1,000–1,400. MCSE of the scenario medians is negligible (prevention loss
  ≈ 0.001, i.e. 0.1 points, even doubled). Tail shares such as "3 of 4,000 draws" have large
  relative MC error. Different subsets give slightly different numbers for the same quantity
  (FA 262 in the predictions vs 259 in `check_calibration`) (CAL-12).

## 8. Existing validation evidence

- **Nothing is validated out of sample.** Every external comparison is in-sample-adjacent or not
  comparable:
  - prison size is not fitted and fails by 5×;
  - prison antibody-positive count is not fitted and fails by ≥2×;
  - Chaillon 3,855 has a different year and definition and is itself model-derived;
  - the liver-death range 35–60 is derived and unverified; 72% of draws fall inside it.
- **The SBC** checks computational self-consistency only.
- **No held-out data.** No temporal hold-out (for example, prevalence in other years) and no
  cross-validation exists.
- **Stale claim.** The NPE/LHS "cross-validation" described in `docs/AGENTS.md:117-118` does not
  exist in the code.

## 9. Issues

| ID | Sev | Problem (location) | Evidence status |
|---|---|---|---|
| CAL-01 | P1 | Fitted prison prevalence but J holds 1,733 vs 8,725 detainees and 577 vs ≥1,165 antibody-positive (P = 0.00075). Either the target is diluted by non-injectors (latent mismatch) or the prison is ≥2× too small (structural). Both damage the prison channel (`model_prediction_2015_draws.csv`, `prison_2015_counts.csv`, Manuscript l.83) | Empirically verified |
| CAL-02 | P1 | 11,000 mapped to D+F+X. X is 83% of it and acts as a residual (SI bound D+F ≤ ~1,880 at FA = 108). The F-vs-X allocation contrast leans on this definitional choice (`calibration_targets.json` community_pwid_definition) | Requires external evidence (estimand of Teo 2019); decomposition computed |
| CAL-03 | P1 | 150-year constant-entry equilibrium as 2015 (`equilibrium.R`, SI S3.1). It omits the heroin-era cohort, produces the structural count ratio (IDN-02), and the calibration absorbs it through entry and FA | Strongly supported but not independently reproduced (cause); misfit reproduced |
| CAL-04 | P2 | Observation-model weights are arbitrary and untested: Beta φ = 100 regardless of n (binomial information 5.6–10× higher at 20–59); NB size 5; multinomial N = 108 on a derived composition. No sensitivity on φ or size (`calibration_targets.json`, `likelihood.R:76-87`) | Confirmed through source inspection; information ratios computed |
| CAL-05 | P2 | Targets are derived (FA = CNB × a Hong Kong share, rounded) but treated as counts. Share uncertainty is not propagated. The <20 numerator is inconsistent (13/102; 15/122; 6/102) | Confirmed through source inspection |
| CAL-06 | P3 | The repo's "PPC" is not predictive (`predict_2015_posterior.R:128-145`). Proper PPC: total p = 0.074, others 0.29–0.69 | Computationally reproduced |
| CAL-07 | P2 | Only 13 parameters are propagated. λ2, λ3, π, C, SMR, progression, share and dispersions are fixed, so UIs are understated | Confirmed through source inspection |
| CAL-08 | P2 | No prior sensitivity in the current design. `sens_entry_prior_sd1` is the old design and NM only. No sensitivity on the c or contact priors, although c is prior-determined and the contacts conflict with their prior | Confirmed (folder contents) |
| CAL-09 | P3 | 6 of 7 refits miss R-hat ≤ 1.01 (1.008–1.015), yet the refit range is quoted in the manuscript. Disclosed in SI | Confirmed |
| CAL-10 | P3 | SBC has 8 datasets, truths from the prior, a single chain, and the assumed model; it cannot detect misspecification. Disclosed | Confirmed |
| CAL-11 | P3 | Stale or contradictory docs: `docs/AGENTS.md:113` (Normal(best fit, 0.20) prior), `:117-118` (NPE SBC); MANUAL §10.2 default fit `r_20261103_agepop` vs code `r_20261223_dfx11000` (`run_mcmc_reference.R:26-27`); MANUAL "c pinned", "83% of prior" (the truncated prior gives 96%); config sim_cpp_md5 ≠ current file (treatment-only diff; calibration reproduces) | Confirmed through source inspection |
| CAL-12 | P3 | MC/subsample bookkeeping: three different draw subsets; tail shares with large relative MC error | Computationally reproduced |

## 10. Essential diagnostics and simplest improvements (ranked)

1. **Prior sensitivity for log c** (SD 1.0, and centre ±0.5) and for the contact prior centre, rerun
   through the S1000 F25/F75 contrast. This is cheap: NM plus a short MCMC per setting.
2. **Fit or at least confront the prison stock.** Add J size (8,725 × an assumed injecting fraction,
   with a wide SD) or the antibody-positive count as a likelihood term or a formal PPC. Report which
   explanation (dilution or a small prison) the data support.
3. **Dispersion sensitivity:** φ ∈ {50, binomial n}, NB size ∈ {2, 20}, σ doubled. Report how the
   scale, X and the two policy contrasts move.
4. **Proper PPC** (replicated data) in `predict_2015_posterior.R` in place of `share_in_range`.
5. **Relax constant entry.** Use a time-varying entry history (heroin-era cohort) or estimate entry
   before 2015, then re-check the D+F+X/FA ratio.
6. **Propagate λ2, λ3, π** from their Stan posteriors by random draw per MCMC iteration (or at
   least per scenario draw).
7. **Refits:** run to R-hat ≤ 1.01 before quoting Table S12.
8. **Docs:** fix `docs/AGENTS.md` and MANUAL §10 statements about the prior, c and the defaults.
