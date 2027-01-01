# 00 — Executive technical verdict

Reviewed: commit `acb4c0c` (`review/liver-deaths-recalibration`) plus the uncommitted tree in
`checks/snapshot_start.txt`, 30 Dec 2026. Another agent edited the manuscript, SI, `docs/AGENTS.md`,
`scripts/scenarios_2026.R`, `scripts/calibration/targets.R`, `data/calibration_targets.json` and the
Dockerfile during the review. Issues marked "fixed in v2" were already corrected by those edits.
Check the others against the current tree. Issue IDs refer to `issue_register.csv` (141 rows; 121
after duplicates are folded: 1 P0, 15 P1, 37 P2, 68 P3, by the lead severities).

## Verdict in one paragraph

The software is correct and the reported numbers are real. The scientific conclusions are not yet
defensible. An independent right-hand side matches `sim.cpp` to 2e-16. A second integrator (lsoda)
agrees to 6e-6, and the time-step error on the headline contrast is about 0.001 points. Stored draws
reproduce bit for bit, all 50 provenance hashes match, and the test suite passes (10 files, 276 checks).
More than 150 numbers in the manuscript and SI recompute exactly from saved outputs. The problems lie
upstream of the code:

1. The model structure builds in the two findings the paper reports.
2. The 2015 data it is calibrated to measure different populations from the model compartments they
   are fitted to.
3. The liver natural history is mis-parameterised by a large factor.
4. The uncertainty statements cover 13 calibrated parameters, while the conclusions turn on fixed ones.

**Editorial recommendation: major revision, bordering on reject in the current framing.** The project
needs structural correction (one hazard), re-parameterisation of liver progression, recalibration and
reanalysis. It does not need a different model type.

## Assessment by dimension

| Dimension | Assessment | Key issues |
|---|---|---|
| Mathematical validity | Equations are well defined, dimensionally consistent and conserve mass (residual 1e-6/yr from the ageing split). Annual probabilities are entered as hazards (μ_HCC 0.43 vs 0.56), and 0.069 is a probability used as a rate | MAT-06/07, PAR-03 |
| Structural validity | **Weak.** Injecting stops only through prison (no D/F cessation hazard), so >99% of injectors are imprisoned within about 1.3 years. X is permanent cessation defined from a re-arrest proxy. Ages <20 dwell 10 years, and 60+ uses 60–74 mortality | **STR-02 (P0, conditional)**, STR-01, STR-04, STR-07 |
| Empirical feasibility | **Weak.** Prison antibody proportions from all drug-consumption detainees are fitted to injectors-only J. The <20 target cannot be rebuilt from the current extract (13/102 stored vs 6/102). A current-PWID survey (Teo 2019, "intravenous drug users") is fitted to ever-injectors. The first-arrest proxy (108) contradicts that target (fit 262) | DAT-01, DAT-02, DAT-03, DAT-04 |
| Parameter credibility | **Weak for liver outcomes.** Thein's four-stage chain is collapsed into one exponential: 24% cirrhosis 10 years after infection vs 2.4%, 62% lifetime liver death. Effective CC→HCC is 0.119/yr. π = 0.724 is susceptibility to re-arrest for any offence; foreigners and deaths count as "stopped" | MAT-08/PAR-01, PAR-02, PAR-04 |
| Identifiability | 13 parameters against about 9 effective data points. The first-/re-arrest ratio c is prior-determined (contraction 0.08) yet moves the headline contrast (15.9 vs 20.9 points across deciles). Population scale is a compromise between two counts the model cannot both match, set by assumed dispersions. Contact multipliers conflict with their prior (a 140-fold age gradient) | IDN-01, IDN-02, IDN-03 |
| Calibration adequacy | Prevalence fits. The prison count misfits by 2–5× (577 vs ≥1,165 antibody-positive; 3/4,000 draws). The repository "PPC" is not predictive. Calibration absorbs the missing heroin-era cohort through entry and first arrests | CAL-01, CAL-06, STR-05 |
| Validation | None out of sample. Every external comparison (Chaillon 3,855; 35–60 HCC deaths) is model-derived or unverified | 06 §validation |
| Computational correctness | **Strong.** No defect changes a reported number. Hygiene items: unchecked clipping, tryCatch swallowing errors, duplicated FOI in R and C++ | NUM-*, COD-* |
| Uncertainty quantification | **Inadequate.** Only the 13 calibrated parameters are varied. ψ_HCC alone moves the S8000_F25 liver-death decline from 64% to 85%, against a reported UI of 71.9–73.4. π is never refitted. The tornado is not refitted and breaks the 2015 fit | UNC-01, UNC-02, UNC-04, IDN-01 |
| Interventions and economics | Implemented as described, but optimistic: the pooled cap means courses reach unscreened people, X is identifiable at no cost, and attendance is 100%. Costs are 95–99% one unverified 2019 drug price. There are no QALYs, so "cost per" outputs are budget impact. The frontier code is wrong (43 rows vs 9). The specified main families (two-phase, greedy) were run but not reported, and dominate the reported static rules | STR-07, SCN-06, ECO-01–05 |
| Reproducibility | Code-level reproducibility is good. The MCMC ran on uncommitted code while the SI cites 07c66bd. Batch scripts are untracked, CI has been red since ≥19 Dec, no lockfile exists, and the Dockerfile copied record-level data (a fix is in progress, uncommitted) | XA-07, REP-01–04 |
| Manuscript and SI accuracy | Numbers are accurate. Labels and attributions contain errors ("−0.3" compares different rules; the abstract's 98%/7% are the counterfactual history). Methods omit the pooled-cap mechanics. Seven `[VERIFY]` placeholders remain per document, and stale reference documents (equations.tex, docs/AGENTS.md, structured_prompt) describe a different main design | XA-01, XA-03, MS-05, MS-07, G11 |

## The strongest technically defensible reasons for rejection

1. **The prison-history finding is largely structural (G01).** In `sim.cpp:136-182`, D and F leave
   only through arrest or death. With an initiation hazard of about 9.9/yr in prison, almost every chronic
   infection among injectors is treated before release once prison treatment exists. "Earlier prison
   treatment narrowed the prevention advantage" therefore follows from the funnel, and the J-coverage
   sensitivity does not test it. Separately, the 13.3-point narrowing is mostly a floor effect: as a
   share of acquisitions remaining under prison-only, the loss is 39% (2026) vs 37% (2019) (SCN-03).
   P0 is conditional on an injecting-career length (cessation without arrest) materially shorter than
   the current implicit one, which the literature suggests (careers of 10–20 years, with many PWID never
   imprisoned). This needs external evidence and a refit to quantify.
2. **The prevention/mortality trade-off between F and X is defined, not estimated (G01, G03).** X cannot
   transmit, and 1 − π (the X share) is a re-arrest cure fraction contaminated by deportation and death.
   The 11,000 target makes X 83–84% of the community. π has never been refitted outside its ±0.01
   statistical interval.
3. **The liver-death results rest on a progression model that is about 10× too fast early (G05).** A
   Thein-consistent NC→CC rate alone cuts 2015 liver deaths from 39 to 17 a year (not recalibrated).
   This changes the denominator of every WHO liver-death ratio and the deaths averted per course.
4. **The calibration targets do not describe the modelled population (G02, G03).** They cannot be
   regenerated (DAT-02), and the uncertainty statements omit every quantity that drives the conclusions
   (G06).

## What the work requires

| Requirement | Needed? | Why |
|---|---|---|
| Technical clarification | Yes | Pooled-cap mechanics, history attribution, π meaning, provenance |
| Limited mathematical corrections | Yes | Probability→hazard conversions; NC→CC from infection onset |
| Code corrections | Minor | Frontier tie/NaN bug; clipping check; .dockerignore; CI |
| Recalibration | **Yes** | Rebuilt prison targets; D/F cessation hazard; liver progression; π range; prior sensitivity for c |
| Reanalysis | **Yes** | All scenario outputs after recalibration; PSA over fixed inputs; background care |
| Additional empirical data | Desirable, not blocking | Injecting share among detainees; prison DAA uptake; Singapore DAA net price |
| Simplification | Yes, in reporting | Drop 13→fewer free parameters (pool 50+ contacts, entry scales); report D+F and X directly |
| Structural redesign | Limited | One cessation hazard, NC substages, time-varying entry (the inflow machinery exists) |
| Reconsider research objective | Partly | Frame as "under which assumptions does F vs X matter", with the structural assumptions as explicit scenario axes, rather than as estimates |

## Model choice (prompt §4)

A deterministic age-structured compartmental model is appropriate for a decision-analytic
counterfactual with transmission feedback. A microsimulation is not needed. A simpler alternative
deserves stating. The transmitting population is small (D+F ≈ 1,600; R0 ≈ 1.45, with R = 1 at the
endemic state), and the policy question mainly concerns who holds untreated chronic infection after
release. A cohort model of the post-release population with prison re-entry, and with transmission
represented by a scenario-varied incidence, would answer most of the question with fewer unidentified
parameters. The transmission component earns its place only if the D+F scale and the contact structure
can be pinned down, which the current data cannot do (IDN-02, IDN-03).

## Relation to the earlier reviews

`docs/critical_review.md` and `docs/result/Audit.md` (same day) were not read by the six review
passes. Overlap was checked afterwards. Already raised there and confirmed independently here: lost
capacity at high budgets, the prison denominator, the population scale, overconfident intervals,
near-universal prison treatment, the no-care comparator, observational post-cure effects, the
unoperational X lever, Docker confidentiality and duplicate frontier points. **New in this audit:**
STR-02 (prison-only exit from injecting), MAT-08/PAR-01 (collapsed fibrosis chain), DAT-02
(unreproducible targets), PAR-04 (what π measures), IDN-01/02/03 (prior-determined c,
dispersion-set scale, prior–data conflict in contacts), SCN-03 (floor effect), UNC-03 (non-monotone
2030 endpoint), ECO-05 (reported rules dominated by unreported ones), STR-07 (courses reach unscreened
people) and XA-07 (cited revision is not the one that ran).

## Lead severity changes

The lead reviewer raised STR-02 from P1 to P0 (conditional) because, combined with STR-01 and
UNC-02, it determines the principal finding. REP-01 is P1 on confidentiality grounds regardless of its
effect on results. MAT-06/PAR-03 are P2 because the two passes disagreed on magnitude: −23% on the HCC
death hazard is not negligible for within-horizon deaths, though one pass measured +0.6% on total
liver deaths at equilibrium.
