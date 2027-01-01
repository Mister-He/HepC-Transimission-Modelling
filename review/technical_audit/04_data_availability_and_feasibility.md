# 04 — Data availability, compatibility and parameterisation (reviewer A3)

Scope: data/, scripts/model/{preprocess.R, *.stan, update_rate_params.R, setup.R, sim.cpp (parameter use), genotype.R}, scripts/gt3_params.R, scripts/calibration/{targets.R, likelihood.R}, output/prison_2015_counts.csv, rate-fit .rds, cost inputs, SI S1–S2.3, docs/assumption_justification.md, docs/limitations_assumptions.md.
Snapshot: setup.R, preprocess.R, likelihood.R match `checks/snapshot_start.txt`. `data/calibration_targets.json` and `scripts/calibration/targets.R` changed during review (the concurrent agent added `pi060`, `pi085`, `u20_6` variants). sim.cpp and the SI were already modified at snapshot. Refits `output/calibration/sens_pi060`, `sens_u20_6` were empty or target-only when checked.
Companion files: `parameter_register.csv` (55 rows), `data_feasibility_matrix.csv` (18 rows). Scripts and outputs: `checks/a3_*.R`, `checks/a3_*.out`. All record-level work stayed local. Only aggregates are reported.

## 1. Data inventory

| Quantity | Source | Population / period / unit | Access | Model role |
|---|---|---|---|---|
| Prison stays | data/sps.csv (SPS) | 44,352 records, 26,519 persons. 20,720 persons ever held for consumption (34,801 records; 33,557 after merging). Admissions 2000–2017, but the earliest release date is 2008-01-04 and only 234 persons were first admitted before 2008 | Restricted, in repo | λ2, λ3, π. 2015 snapshot |
| Anti-HCV screening | same file, screening column Dec 2014–Feb 2016; HCV database flag at Dec 2017 | 4,347 of 20,720 kept persons have a known result. 3,367 were in custody on 31/12/2015 | Restricted | Seroprevalence targets (but stored values come from an earlier extract) |
| New drug abusers by age | SingStat/CNB (singstat_new_drug_abusers.csv) | Singapore 2015–2025, persons/yr | Public, in repo | β base, first-arrest proxy |
| New abusers by main drug | SingStat M891521 | 2015, 1,309 new | Public, in repo | Weights for injecting share |
| Injecting share by drug | HK CRDA 65th report Table 3d (hand-entered) | Hong Kong 2015, all reported users | Public; not re-verified | 8.22% share |
| Arrested abusers by age 2003–2024 | DataonDrugAbusersArrestedByAgeGroup.csv | Singapore | Public, in repo | Unused in calibration |
| Community PWID | Teo 2019 NSUM 2017; Quaye 2023 NSUM 2019 | Singapore, persons | Public (Teo 11,000 [6,500–17,000] and Quaye 3,470 web-verified) | D+F+X target |
| Natural history, SVR, mortality | Literature (register) | Mixed | Public | Fixed inputs |
| Costs | Wong 2019 (USD 2019), NHG/Parkway charges | Mixed years and currencies | Public | Cost outputs |
| Prison DAA history, route of injection in SPS | — | — | Not available (DRUG_ANTECEDENT is constant 1) | Needed, absent |

## 2. Re-derivations (checks/a3_derivations.out, a3_rate_fits.out)

| Item | Claimed | Re-derived | Status |
|---|---|---|---|
| HK-weighted share | 107.6/1,309 = 8.22% | 107.61/1,309 = 0.08221. Heroin and methamphetamine each contribute 48.4 | Matches |
| First-arrest proxy | 21,53,24,8,2,0 (108) | 21.13, 52.94, 24.01, 7.73, 1.73, 0.08 | Matches |
| Teo log SD | 0.2453 | 0.2453. CI is asymmetric (lower half 0.268, upper half 0.222). Geometric mid-point 10,512 | Matches (minor asymmetry) |
| Quaye log SD | 0.414849 | 0.414849 | Matches |
| SVR composites | 0.9787 / 0.8818 / 0.5490 | 0.97864 / 0.8810 / 0.549 | alpha_DC_pos is off by 0.0008 |
| μ 60+ | 10.1386/1000 | 10.13856 | Matches |
| λ2, λ3, π in setup.R | setup.R:156-158 | Posterior means from the .rds: identical. Rhat ≤ 1.001, ESS > 11,000 | Matches |
| p_NC_CC 0.027 | "Thein 2008" (derivation not shown) | 1/Σ(1/0.117, 1/0.085, 1/0.120, 1/0.116) = 0.0268. Thein rates web-verified | This is the mean of the 4-stage chain collapsed into one exponential |

Stan code: release_rate.stan:31 is the correct piecewise-exponential likelihood. rearrest_rate.stan:40 is a correctly coded mixture-cure likelihood: event = π λ_{last band} e^{−H}; censored = 1−π+πe^{−H}. Pieces always have positive length (preprocess.R:255). Two limitations: intervals are treated as independent with a per-interval cure indicator (no person frailty), and the event-band hazard is taken from the maximum age band, which is correct because events fall in the last piece. The pooled Kaplan–Meier curve fits the cure curve well (re-arrest 1 y 0.268 vs 0.271; 5 y 0.633 vs 0.655; 8 y 0.708 vs 0.707).

## 3. Preprocessing trace (preprocess.R as seen; hash = snapshot)

| Step | Lines | Finding |
|---|---|---|
| Cohort | 44-55 | Keeps every stay of anyone ever held for consumption. 7,817 kept records are non-consumption stays and 5,497 have CURRENT_DRUG = 0. These make up 7.1% of custody days. Re-arrest therefore means any offence |
| Merge | 57-90 | Merges negative or zero gaps. first() for screening is safe: every person has exactly one screening value |
| HEPC_IND | 93-112 | A diagnosis >90 d **before** admission is coded Negative (3 rows). The composite uses the Dec-2017 database flag when the date is N.A., which brings in post-snapshot information |
| Exposure | 116-124 | A missing end date is censored at 2017-12-31. **2,236 release dates after the cutoff are counted as observed events.** No left truncation: the extract effectively begins in 2008 (the SI says 2000–2017) |
| Truncation | 141-148 | Drops all records after the first censored stay |
| Snapshot | 156-170 | Counts use age at year end. Seroprevalence uses age at admission. The two give different <20 denominators (102 vs 122) |
| Lexis split | 181-198 | Correct. Integer age at admission (year − birth year) |
| Re-arrest | 239-258 | Tails are restricted to end < cutoff. 482 intervals of foreigners (5 y re-arrest 5.5% vs locals 64.6%) count toward the cure fraction |

## 4. Issues

| ID | Sev | Evidence status | Location | Problem → consequence |
|---|---|---|---|---|
| DAT-01 | P1 | Computationally reproduced | calibration_targets.json seroprevalence; likelihood.R:78; model_prediction_2015_strata.csv | Targets are antibody proportions among **all** screened drug-consumption detainees, fitted to PWID-only J. The model holds 1,733 (1,176–2,631) people in J against 8,725 held. Its antibody-positive J is 577 (384–896), but the screened subset alone has 1,165 positives (composite) or 1,156 (screen-only). The model cannot reproduce the observed number of infected detainees. Either PWID prevalence is understated (if most detainees never injected) or J is several-fold too small. The SI acknowledges this; every fit keeps it |
| DAT-02 | P1 | Computationally reproduced | calibration_targets.json; data/README.md; SI Table S2 | Stored proportions come from an earlier NPE `x_obs.csv`. Implied numerators are 13/192/242/364/296/63; the current extract gives 6/195/237/366/296/65 (screen-only 6/189/236/366/294/65). At <20 the target is 2.2× the reconstruction, and this group drives θ1, the largest contact multiplier. The `u20_6` refit is not yet available |
| DAT-03 | P1 | Requires external evidence (definition); numbers reproduced from outputs | calibration_targets.json community_pwid; likelihood.R:72 | Teo 2019 estimates "intravenous drug users" (web-verified), most plausibly current injectors, but the fit maps it to D+F+X (ever-injected). The posterior has current community PWID (D+F) of 1,675 and X of 8,569. If the survey counts current injectors, current PWID are about 6.6× too few. Quaye 2023 (same group) gives 3,470: the target varies 3× between surveys |
| DAT-04 | P1 | Computationally reproduced | likelihood.R:82-86; strata/age draws | Model first arrests are 262 (177–399) against the proxy 108, and 64/113/58/29/10/3 by age against 21/53/24/8/2/0. Entry scales are about e^0.5–e^1.4. NB size 5 (SD ≈ 118 at mean 262) makes the total nearly uninformative, so the 11,000 target sets entry. The proxy and the community target are incompatible under constant-entry equilibrium (also acknowledged in limitations_assumptions.md:12) |
| DAT-05 | P2 | Requires external evidence | pwid_share_hk2015.csv; setup.R:188-196 | HK Table 3d gives injection of the named drug among prevalent registered users. It is not injection of any drug among new users, and it is flat across ages. Heroin and methamphetamine each contribute half of the 107.6, so the share is sensitive to HK methamphetamine injecting (4.8%) |
| DAT-06 | P2 | Confirmed through source inspection + aggregates | preprocess.R:44-55 | λ2, λ3 and π come from all drug-consumption detainees, about 80% of whom are non-injectors on the model's own scale. The re-arrest event is any offence. These rates are applied to PWID only |
| DAT-07 | P2 | Confirmed through source inspection | calibration_targets.json beta_precision | Precision φ = 100 at every age, although denominators run from 102 to 1,001. Screening coverage falls from 91% (<20) to 25% (50–59) and selection into screening is unknown. The weighting between ages is arbitrary |
| DAT-08 | P2 | Confirmed through source inspection | cost_evidence.csv; scenario_policy_config.json | SOF/VEL is priced from a 2019 USD list price: 12 × 2,577 = 30,924, against 32,325 in the source abstract. It uses 2025 FX with no inflation adjustment. Tests are priced at patient charges. Monitoring, SVR testing, liver care and programme costs are absent. Cost levels are unreliable |
| DAT-09 | P3 | Plausible but unverified | setup.R:52; gt3_params.R | ρ = 0.78 comes from a clinic cohort of ex-substance users. The ρ sensitivity runs without a refit, which is acceptable |
| DAT-10 | P3 | Confirmed through source inspection | scripts/model/README.md:23; SI S1.1; preprocess.R:41-43 | "Entry … unscaled" is stale: entry is scaled by θ7–12. The SI says "admitted in 2000–2017", but releases are observed only from 2008. The "re-arrest share 0.99" claim is not checkable |
| DAT-11 | P2 | Confirmed through source inspection | setup.R:226-227 | Entry is held constant from model year 0 to 2050 while the CNB 2003–2024 series sits unused in the repo. The heroin-era cohort is omitted, which distorts X and prevalence at older ages |
| PAR-01 | P1 | Mathematically demonstrated | setup.R:86; sim.cpp:415 | NC→CC is a single exponential with the Thein chain's mean. Cumulative cirrhosis at 10 y is 23.7% (29.2% with GT3) against 2.4% (5.2%) for Thein's 4-stage chain; at 20 y it is 41.7% (49.9%) against 17.3% (30.0%). Cirrhosis arrives roughly 10× too early in recent infections, so liver deaths, and their timing relative to 2030/2050, are overstated |
| PAR-02 | P2 | Mathematically demonstrated | setup.R:93-100 | Effective CC→HCC is 0.069 × 1.725 = 0.119/y, so 5-y HCC from CC ≈ 40%. That exceeds every untreated cohort cited (Japan 30%). The GT3 ratio sits on a GT1b-dominant base. Model liver deaths (41/yr among PWID) equal the whole national HCV-HCC range of 35–60, which is itself unverified |
| PAR-03 | P2 | Mathematically demonstrated | setup.R:86-94,142-143; sim.cpp:90-94 | Annual probabilities are used as hazards. μ_HCC 0.43 should be a hazard of 0.562 (−23%); μ_DC 0.13 should be 0.139. HCC deaths are delayed and HCC person-time is overstated by about 31% |
| PAR-04 | P2 | Computationally reproduced | setup.R:158; rearrest_rate.stan | π = 0.724 is a latent re-arrest susceptibility. It counts deportation, death and emigration as "stopping". It is per interval and dominated by non-injectors. The 2007–10 release cohort is already 0.805 re-arrested, above π, which points to heterogeneity. If 1−π overstates cessation, X is too large and F too small |
| PAR-05 | P3 | Computationally reproduced | preprocess.R:116-124 | 2,236 post-cutoff release dates are treated as events. Pre-2008 left truncation is not handled. Credible intervals (±2%) ignore within-person correlation, and only the means are propagated |
| PAR-06 | P2 | Plausible but unverified | setup.R:123,136-137 | An age-constant SMR of 4.73 gives a <20 non-liver death rate of 0.00095/y, implausibly low for young PWID (overdose). The open 60+ band uses 60–74 rates while people stay there about 21 y. The same ratio is applied in J and X. Lifetimes and X size are distorted |
| PAR-07 | P3 | Confirmed through source inspection + outputs | setup.R:46,166-174; likelihood.R:27 | q enters only through the prior centre of θ1–6. The posteriors θ2 = −2.88 and θ3 = −3.29 sit 1.9–2.2 prior SD below that centre, so the prior pulls the wrong way. The Viet Nam column pattern is unidentified |
| PAR-08 | P3 | Confirmed through source inspection | setup.R:62-69 | HCC SVR is the with-RBV value while the costing is RBV-free. The stored 0.8818 differs from the recomputed 0.8810 |
| PAR-09 | P3 | Empirically verified (values) | setup.R:104,149 | Morgan 0.23 (0.16–0.35) and Dang 0.34 (0.13–0.88) are confirmed. Both are observational and applied immediately at cure |

## 5. Data sufficiency

| Cannot be informed by available data | Recommendation |
|---|---|
| Injecting share among detainees and new users (no route field) | Request the SPS/CNB intake route variable. Until then treat the share as a structural scenario family (8.22%, 7.34%, Cambodia) and report results by scenario, not as one main fit |
| π as the share resuming injecting; relapse ω | Fix π as a scenario range (0.6–0.85) rather than presenting it as fitted. Link the cohort to a death registry and exclude foreigners |
| c_first (never-arrested unobserved) | Posterior ≈ prior. Fix it at 1 with a sensitivity range, or derive first-ever admissions from SPS |
| Contact column pattern, q | Treat mixing as a structural scenario. Drop q as a cited "parameter" |
| Age-specific entry scales (6 params) against a weak proxy | Aggregate to 1–2 scales |
| θ5, θ6 (posterior ≈ prior) | Pool 50–59 and 60+ |
| Absolute J size | Needs the injecting share of detainees, or a fit to the count of antibody-positive detainees |
| Payer costs | Obtain MOH/ACE subsidised prices; label cost outputs illustrative until then |

## 6. External verification

Verified: Thein 2008 stage rates; Teo 2019 = 11,000 (6,500–17,000) "intravenous drug users", NSUM 2017; Quaye 2023 = 3,470 (1,540–7,830); Morgan 2013 HR 0.23 (advanced disease); Dang 2020 liver-related HR 0.34 (0.13–0.88).
Not verified: van Santen 4.73 (not found in the abstracts searched); HK CRDA Table 3d counts; Boelen 0.0057; Wong 2019 price; Zhao 2019 78%; Lim 2018/Planas/Fattovich values; the survey definition wording in Teo/Quaye full texts (the pages failed to load).
