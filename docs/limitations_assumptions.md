# Assumptions and limitations (design of 2026-12-23)

Where each item appears in the manuscript:
- Main text: Discussion, "Strengths and limitations". The abstract's limitations sentence leads with the PWID definition and population scale.
- S1 Text: the assumptions table, which gives each assumption with its basis and likely effect.
- Source of the prose: `docs/result/` (Markdown sources). Numbers are read from the saved outputs when the paper is built; the design is in `docs/structured_prompt.md`.

## 1. Who counts as a person who injects (PWID), and how many
- **Injecting share at entry.** Singapore records each new drug abuser's main drug, not the route. Entry = CNB 2015 new drug abusers by age × 8.22% × a calibrated scale ≥ 1. The 8.22% weights the Hong Kong Central Registry of Drug Abuse 2015 drug-specific shares of reported users who injected (heroin 42.8%, methamphetamine 4.8%, cannabis 3.0%, ketamine 0.9%, cocaine 2.3%; triazolam/midazolam/zopiclone 46.7% for nimetazepam) by Singapore's 2015 new abusers by main drug. It assumes Hong Kong injecting practice per drug transfers to Singapore and is the same at every age. Sensitivities: the Cambodia 2012–13 age-specific shares (3.2%, 7.1%, 12.5% at 30+) and Kajang Prison, Malaysia (7.34%), each moving entry and the first-arrest proxy together.
- **Community estimate: current or ever injecting?** Teo et al. (2019; NSUM 2017, 11,000, 95% CI 6,500–17,000) is compared with D + F + X, everyone in the community who has injected. If it counts only current injectors, D + F would be the better comparator. Quaye et al. (2023; NSUM 2019, 3,470, 1,540–7,830) on D + F + X is a sensitivity analysis; 11,000 on D + F is retired.
- **First-arrest total.** The proxy (108 a year) counts new abusers who inject. Its total is fitted with a negative binomial of size 5, an assumption chosen to let it inform scale while tolerating the known definitional gap; the composition-only fit is a sensitivity.
- **Feasibility tension between the targets.** With about 108 first arrests a year, a constant-entry 2015 equilibrium cannot hold 11,000 people in D + F + X. A pre-batch test with the Cambodian share reached about 9,850, overshot the first-arrest proxy about 2.5×, held about 1,800 people in prison (against 8,725 held for drug consumption) and gave about 33 liver deaths a year. The likely cause is that constant entry omits the cohort who began injecting heroin in the 1970s–1990s. The main analysis is run as specified and the misfit is reported, not resolved.
- **Entry is constant.** Entry stays at its 2015 level in every year, before and after 2015. A fall in new injectors after 2015 would make the modelled reductions too small; a rise would make them too large. The observed 2016–2025 series is a sensitivity.

## 2. Prison and release
- **Prison kinetics come from all drug detainees.** `sps.csv` has no injecting field, so release and re-arrest rates (and the seroprevalence denominators) describe everyone held for drug consumption, mostly methamphetamine users. Once the population is scaled to the community estimate, the model's J is small relative to the roughly 5,000 people in custody who have ever injected (47/83 = 57% ever injected in a halfway-house sample, Soh 2019, × 8,725 held for drug consumption; an extrapolation, and ever-injected rather than current injectors), and J, F and D do not describe one population exactly. The model has no injecting attribute to separate them.
- **Who goes back to injecting.** Released people who will eventually be re-arrested (72.4%) return to injecting (F). The others stop (X) and are never re-arrested.
- **Permanent cessation in the main analysis.** X never relapses (relapse rate 0). The SPS re-arrest records fit a relapse rate of about 0.032 a year, but that fit cannot separate relapse from continued injecting with a low arrest hazard. Relapse 0.032 and 0.1 a year are recalibrated sensitivities. Because X neither transmits nor relapses in the main model, X tests avert no acquisitions by construction; the incidence direction of the F-versus-X comparison is structural.
- **X survival unchanged.** X has the same mortality as other PWID (general-population rate × SMR); X size is not observed and no target constrains it directly, apart from the community estimate on D + F + X.
- **First arrest.** The first-arrest rate is c × the re-arrest rate, with the same age pattern; c is weakly identified.
- **Constant prison rates.** Release and re-arrest rates are fixed over time and the same for every HCV state (admissions 2000–2017).
- **No transmission in prison or in X.** Only people in D and F can infect others or be infected.

## 3. Epidemic, natural history and mortality
- **Steady state in 2015.** The epidemic is at equilibrium in 2015, reached after 150 model years with constant parameters, so past trends are ignored.
- **Mixing depends only on age.** Base contact matrix from northern Vietnam (Smith 2018), with one calibrated multiplier per age group, the same for D and F; reinfection at the same rate as first infection; high-risk networks are not modelled.
- **Natural history fixed.** Progression, clearance, treatment efficacy and genotype mix come from the literature; their uncertainty is not propagated (one-way analysis instead). CC/DC → HCC is 0.069 a year (untreated Japanese HCV cirrhosis cohorts, 5-year incidence 30%; range 0.045–0.094), higher than the 0.014 used before 23 Dec 2026 and possibly high for a non-Japanese population.
- **Mortality.** Every PWID, including those who have stopped injecting, dies at the 2015 Singapore rate × 4.73, × 1.47 more if viraemic. The viraemic excess counts as HCV death; not every cohort finds it (Piselli 2021).
- **Deterministic model.** No chance variation.

## 4. Calibration targets and external checks
- **Seroprevalence target.** Antibody prevalence among people in prison with a screening result (December 2014 to February 2016) represents J by age. The stored targets differ from the current processing of the records by up to 0.5 percentage points.
- **External burden numbers are derived and unverified.** Chaillon 2021 (3,855 chronic infections among all ever-PWID in 2019) is itself model-derived, and the national HCV-attributable HCC-death range (35–60 a year) is derived from registry totals and attributable fractions not yet checked against the source tables. In the main analysis both are posterior predictive checks only; the `burden` sensitivity adds the first as a likelihood term with a wide log SD (0.5).
- **Weakly identified parameters.** The oldest contact multipliers and c are mostly determined by their priors.

## 5. Scenarios, allocation rules and outcomes
- **No observed prison DAA history.** When and at what coverage prison treatment started in Singapore is unknown. The main analysis starts it in 2026; a 2019 start and coverage 0 / 0.5 / 0.9 are bounds. No new history is modelled.
- **Near-complete prison treatment.** An annual start probability of 0.99995 is close to the most prison treatment can achieve in the model.
- **Simplified screening.** Tests within an (F/X × age) cell find chronic infections in proportion to its HCV states, with perfect linkage within capacity and no loss to follow-up (linkage 80% / 60% as sensitivity); repeat screening across years is allowed; D is never screened.
- **Greedy values are model-based.** Cell values are posterior means from a pulse experiment on training draws, on a stated base path. They are out of sample with respect to the evaluation draws but still come from the same model, so a programme would need observed yields to apply the rule.
- **Sequenced rules are pre-specified.** Two-phase rules switch at fixed years and do not respond to observed data.
- **Targets are measured against the model, not observed counts.** Reductions are compared with the modelled 2015 yearly numbers; the targets enter as chance constraints (P ≥ 0.9).
- **Capacities are illustrative.** Apart from 600 tests a year, the capacities, shares and two-phase grid are not announced policy.
- **Horizon truncation.** Allocation is compared to 2050; a 2100 run checks how much liver-death comparisons depend on the cut-off.

## 6. Costs, decision analysis and uncertainty
- **Costs are charges.** Published charges and a published drug price, not payer costs, not inflated to 2026. Follow-up visits, tests of cure, care navigation, liver-disease care and savings from disease averted are excluded. Totals track the drug price.
- **Exchange rate between outcomes.** No fixed weight between acquisitions and deaths; the λ* flip table reports where the preferred strategy changes. TOPSIS ranks depend on normalisation and the strategy set and are exploratory only.
- **Parameter uncertainty only.** Intervals do not include structural, price or uptake uncertainty, so they are likely too narrow. Structural alternatives (relapse, community target, injecting share, first-arrest total, burden) are shown as recalibrated variants, not pooled.

## Open items for the authors (not stated as facts in the manuscript)
- **PWID definition in Teo 2019 and Quaye 2023.** Current or ever injecting.
- **Feasibility tension.** Whether a pre-2015 heroin-era injecting cohort (time-varying entry) should replace constant entry.
- **Burden numbers.** Verify the HCC-death range against Singapore Cancer Registry tables and the Chaillon estimate against its source.
- **Seroprevalence gap.** Why the stored seroprevalence targets differ from the current record processing.
- **Prison treatment history.** When treatment in prison actually started in Singapore, and at what coverage.
