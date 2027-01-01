# 02 Model structure audit (reviewer A1)

All numbers come from `checks/a1_*_output.txt`, using the posterior-median θ of `output/calibration/mcmc_reference/mcmc_parameter_summary.csv` unless stated otherwise. The "probes" in a1_sensitivity are **not recalibrated**: they show direction and order of magnitude only.

Key computed facts at the 2015 state (posterior median):
- D 393, J 1,695, F 1,221, X 8,485.
- **X is 84% of D+F+X**; it was 83–86% in each of 5 random posterior draws.
- J/(D+F) = 1.05.
- R0 (next-generation matrix at the disease-free state) = 1.45 (1.40–1.80 in the 5 draws). The R computed at the endemic state is exactly 1.000, which confirms the equilibrium and the NGM construction.
- Reinfections are 9.9% of acquisitions.
- Mean time in D before first arrest is 1.2–1.6 y (2.5 y at 60+).

## Component table
| Component | Purpose | Key assumptions | Data required | Data available | Validity | Necessity | Simpler alternative | Consequence if wrong |
|---|---|---|---|---|---|---|---|---|
| D (never imprisoned) | Pre-prison injecting exposure | Only exits are arrest and death; first-arrest hazard c·λ3 | Injecting duration before first arrest; share never arrested | None in Singapore; c is calibrated against a proxy (fit gives 255 vs 105 first arrests/yr) | Weak: P(arrest before death) > 0.99 by construction (STR-02) | Needed to separate pre- and post-prison exposure | Add a D→X cessation hazard, or D→"community former" | Prison becomes a funnel through which nearly all PWID pass |
| J (prison) | Treatment venue; no transmission | No injecting in prison; release λ2_i; treatment continues | Stay lengths | SPS 33,557 stays (good) | Good for movement. Size not targeted (1,695 PWID modelled vs 8,725 drug detainees) | Yes | — | — |
| F (injecting after release) | Post-release transmission | Re-arrest λ3 is the only exit; cessation only at release (π) | Re-arrest and cessation | SPS cure model (π, λ3) | Moderate: cessation is administrative (STR-01) | Yes | — | — |
| X (stopped after release) | Non-transmitting former injectors | "Never re-imprisoned" = permanently stopped; mortality 4.73×general; no relapse in main | Cessation and relapse rates; mortality of former PWID | Relapse pilot only (η = 0.032); no data on undetected injecting | Weak: administrative proxy conflated with behaviour; 84% of the community target | Needed for the screening question | η > 0 as main, or a non-imprisoned-injecting state | Screening X cannot prevent infection by construction (S4.3, verified numerically 1.3e−11) |
| HCV states u/a/c/t/r | Infection, clearance, treatment | Exponential acute stage (mean 180 d); r fully susceptible; t not infectious | Clearance, durations | Literature | Standard | Yes | — | Minor |
| Liver stages NC/CC/DC/HCC | Liver deaths | Exponential NC→CC from infection; no fibrosis sub-stages or duration dependence | Stage hazards | Literature; the chosen values imply 50% cirrhosis at 20 y (MAT-08) | Weak (STR-06, MAT-08) | Yes, for the WHO mortality target | F0–F3 sub-stages, or a Thein-consistent NC→CC | Liver deaths overstated per infection |
| Age (6 bands) | Age-specific targets and FOI | 10-y exponential ageing, including the 5-y "<20" band; 60+ absorbing with 60–74 mortality | Age at entry; old-age mortality | SingStat | Weak at both ends (STR-04) | Yes (targets are by age) | Band-specific ageing 1/width; 60+ mortality including 75+ | <20 dwell inflated; X inflated |
| Mixing | Who infects whom | Frequency-dependent; homogeneous within D∪F by age; directed, non-reciprocal C with free row scales | Partnership data | None for Singapore (Viet Nam pattern) | Acceptable as an effective coefficient (SI S2.1) | — | — | Unmodelled heterogeneity (STR-08) |
| Entry & equilibrium | 2015 baseline | Constant entry for 150 y; untreated equilibrium = 2015 | Historical incidence/entry | CNB 2015 only | Weak for liver deaths (STR-05) | Convenient | Back-cast entry from historical CNB series | Wrong 2015 baseline and trajectory to 2030 |
| Capacity mechanics | Screening → treatment | Year-start quota; hazard 4.61 on the whole stratum chronic pool until the quota is used | — | — | Approximation (STR-07) | — | Treat only the screened fraction (split state or factor S/E) | Starts reach people who were not screened |

## Structural issues
**STR-01 (P1). X = "never re-imprisoned" is treated as permanent cessation.**
- Location: `sim.cpp:227-263` (X has no FOI and no exits except death); `setup.R:158` (π = 0.724 from the cure model); Manuscript Methods "Transmission, imprisonment…" ¶1.
- The cure fraction (1−π) of a re-arrest survival model counts people who continue injecting without re-arrest, who emigrate, or who die unrecorded. All of these are assigned to non-transmission for life.
- Consequence: under η = 0, screening X provably averts no infection (SI S4.3; I reproduced it: D/J/F identical to 1.3e−11 for X caps 0, 120 and ∞). Allocation results between F and X are therefore partly an assumption, not a finding.
- The authors acknowledge this and run η = 0.032 and 0.1 refits. Those refits test relapse but not "injecting without re-arrest" while in X.
- Evidence status: confirmed through source inspection; requires external evidence for the magnitude.
- Minimal correction: present the η > 0 refits alongside main results for every ranking claim, or add an X→F hazard informed by external cessation/relapse data (e.g. cohort cessation-relapse rates).

**STR-02 (P1). Injecting stops only through prison.**
- Location: `sim.cpp:137-185`. D and F have no cessation hazard. D exits only by arrest (c·λ3 ≈ 0.63–0.73/yr) or death. F exits only to J.
- Computed: P(first arrest before death) = λ1/(λ1+d) > 0.99 at all ages; mean D duration 1.2–1.6 y; on average 2.6 F episodes per entrant.
- Every injector is therefore modelled as passing through prison, and under τ_J = 9.9/yr ~95% of chronic infections are treated within one stay (9.9/(9.9+λ2+…)).
- Consequence: the prison funnel is structural. It is not tested by the J-coverage sensitivity (90/50/0%) because the funnel itself is unchanged. It inflates the prison-treatment effect and shrinks the residual role of community screening of F.
- Direction: overstates the impact of prison treatment and understates untreated community infection (people who stop without arrest are missing).
- Evidence: confirmed through source inspection + computationally reproduced.
- Fix: add a cessation hazard from D and F to X (literature injecting-career length ≈ 10–20 y), recalibrate, and rerun the main scenarios.

**STR-03 (P1). The community target (D+F+X = 11,000) is mostly fitted by the non-transmitting X.**
- Location: `data/calibration_targets.json:41-45`; `likelihood.R`.
- X is 84% of D+F+X, so the transmission-relevant size (D+F ≈ 1,600; 1,040–1,760 in draws) is identified only through X-accumulation assumptions: X mortality, the 60+ mortality truncation, π, and η = 0.
- Probe: using full 60+ mortality (21.88/1000) cuts X by 19% and D+F+X by 17% (10,100 → 8,419). Recalibrating to 11,000 would then raise entry and D+F.
- If Teo 2019's 11,000 refers to current injectors, D+F would be ~7× larger.
- Evidence: computationally reproduced (share and probe); the survey definition requires external evidence.
- Fix: report D+F explicitly. Run a variant targeting D+F (or D+F plus a recent-cessation subset of X). Fix the X mortality assumptions (STR-04) before relying on the mapping.

**STR-04 (P2). The edges of the age structure.**
- Location: `sim.cpp:26-27,585-594`; `setup.R:111-123`.
- (a) "<20" behaves as 15–19 (its mortality is the 15–19 rate) but ages out at 0.1/yr: mean dwell ≈ 10 y instead of ≈ 2.5 y for a 5-y band entered mid-way (SI S2.2 acknowledges this). Probe with ageing 0.2: J <20 seroprevalence 0.113 → 0.072 (target 0.127). θ1 (already the largest at +1.63) would have to rise further.
- (b) 60+ is absorbing with the 60–74 death rate. 35% of X is 60+, with a mean residence of ~21 y at 4.73 × 10.1/1000.
- Direction: inflates the old X stock and the liver deaths among them; biases θ1.
- Evidence: computationally reproduced (probes not recalibrated).
- Fix: band-specific ageing 1/width (0.2 for 15–19), and a 60+ death rate that includes 75+ (or an extra 70+ band). Recalibrate.

**STR-05 (P1). Constant-entry 150-year equilibrium is used as the 2015 baseline.**
- Location: `setup.R:226-227`; `equilibrium.R`; Manuscript Methods ¶ "Estimating the population at risk" (end); Discussion.
- There is no historical heroin cohort and no pre-2015 treatment, and every WHO reduction is measured against this untreated equilibrium.
- In reality an ageing earlier cohort drives rising liver deaths through 2030 independently of programmes, so the 65% liver-death target is harder to reach than modelled.
- The authors acknowledge that deaths are "likely underestimated". The baseline-relative reduction, though, is likely **overstated**.
- Evidence: requires external evidence (historical CNB series).
- Fix: back-cast entry from historical CNB counts (the `--inflow observed` machinery exists) for the pre-2015 period, and report 2030 reductions under it.

**STR-06 (P2). No duration dependence in fibrosis.** NC→CC is exponential from the onset of chronic infection, so recent infections already carry a 3.5%/yr cirrhosis hazard. Combined with the parameter value (MAT-08), this front-loads cirrhosis. Source inspection. Fix: two or three NC sub-stages (F0–F2, F3) with Thein-type stage rates.

**STR-07 (P2). Capacity semantics.**
- Location: `scenarios_2026.R:170-183`; `sim.cpp:127-134,516-569`.
- Screening sets a year-start quota, but starts are drawn at hazard 4.61 from **all** chronic people in the stratum, including people infected or released after the screen and people never tested. The SI states this (S4.1).
- Effect: F treatment reaches newly infected and newly released people "for free" within the quota. This overstates the timeliness of community treatment relative to a real test-then-treat pathway.
- Evidence: confirmed through source inspection; magnitude needs computational verification.
- Fix: scale the hazard by S_s/E_s (screened share), or keep a "diagnosed" flag state.

**STR-08 (P2). Homogeneous mixing within D∪F.** There is no assortativity by prison history and no high-/low-risk split. Reinfection uses the same γ as primary infection. Untested risk heterogeneity changes treatment-as-prevention (it typically makes it more effective if high-risk people are reached in prison, less effective otherwise). Plausible but unverified.

**STR-09 (P3).** C is directed and non-reciprocal, and its rows are freely rescaled, so N_i C_ij ≠ N_j C_ji. This is acceptable as an "effective coefficient" (SI S2.1) but has no contact interpretation. Confirmed through source inspection.

**STR-10 (P3).** 72 structurally empty u cells (k ≥ 2) and unused D·t states: over-stratification, harmless. Verified = 0.

**STR-11 (P3).** There is no injecting/transmission in prison, and DC/HCC patients keep injecting and being arrested at the same rates. These are simplifications. Documented.

**STR-12 (P3).** π is applied afresh at every release (geometric decline of injecting with the number of stays), while it was estimated as a pooled cure fraction. The repeat-release structure is not validated against the stay-number distribution in SPS. Requires additional data (SPS stay-order analysis).
