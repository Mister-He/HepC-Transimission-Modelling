# Integrated response to reviewers: revision for review round 3

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study".
**Revised materials:** `docs/result/Manuscript.md`, `docs/result/Supplementary Information.md` and their PDF/Word builds; code under `scripts/`; outputs under `output/`. Snapshot: branch `review/round3-baseline` (commit recorded in `review/rounds/round_003/round_manifest.json`).
**Compiled by:** review_coordinator, 1 Jan 2027, from the rebuttal letters of `rebuttal_reviewer1` and `rebuttal_reviewer2`. The coordinator added no scientific claim. The sections below are the two sessions' letters, unchanged apart from heading depth. The overview numbers were checked against `output/scenarios_2026_audit/refit_summary.csv`.

## Reviewer naming

The source letters use their own labels. They map as follows:

| This letter | Source document | Answered in |
|---|---|---|
| Reviewer 1 (scientific), round 1 | `adversarial_review.md` (P1-x, P2-x, P3); called "Review 2" in Part A | Part A, section "Review 2" |
| External review (not a managed reviewer), round 1 | `docs/critical_review.md` (M1–M8); called "Review 1" in Part A | Part A, section "Review 1" |
| Reviewer 1, round 2 | `second_round_review.md` (R2-1 to R2-9) | Part B |
| Reviewer 2 (technical), round 1 | `review/technical_audit/` (issue_register.csv, 141 rows, 121 distinct) | Part C |

Reviewer 2 has reviewed once (round 1). Reviewer 1 has reviewed twice (rounds 1 and 2). Round 3 is the first round in which both review the same revised snapshot.

## Overview of substantive revisions

1. **Framing and reference case (Reviewer 1).** The title no longer promises an allocation rule. The paper now leads with a realistic reference case: prison treatment from 2019, unused appointments reassigned, and hospital treatment of DC/HCC from 2018 at an assumed 50% a year. The 2026 prison start, lost appointments and no hospital care are reported as stress tests. High-capacity attainment is quoted with reassignment (P1-2/M1, R2-1, R2-2).
2. **Structural sensitivity refits (Reviewer 2, G01–G06).** The main fit is kept, at the author's decision. Nine refits run the full pipeline and are reported in SI S8 and S3: injecting cessation at 10 and 20 years (`cess10`, `cess20`), liver natural history (`liver`), a contact prior (`cprior`), a combined `revised` model, counted J (`jcount`), dispersion (`disp`), and π = 0.60/0.85 with λ3 refitted at fixed π (`pi060`, `pi085`). Narrowing of the 1,000-appointment acquisition contrast between the 2026 and 2019 prison histories (Γ, pp): main 13.3 (9.3–15.5); cess20 10.3; revised 10.1; cess10 7.1; π 0.60 7.2 (3.0–11.8); π 0.85 12.9. **The direction holds in every refit. The size depends on injecting-career length and on π.** The manuscript now says so.
3. **Main-posterior analyses.** These cover PSA over fixed inputs, ψ_DC = 1, screened-share start hazard, attendance 0.7 with X outreach cost, background hospital care at 25/50/75% a year under both histories, and post-SVR effects. Hospital care weakens the liver-death benchmark, and the paper reports this (R2-3, P1-8/SCN-04).
4. **Code and reproducibility.** The new model options are default-off, and the main model is bit-identical at defaults, which is tested. Other changes: a fix for `run_mcmc_reference.R` overwriting `prior_mean`/`prior_sd` (regression-tested); RK4 stability guard; clipped-mass checks; an allow-list `.dockerignore` with R 4.5.1; CI; frozen-tree batch runs with manifests and code hashes; and the decision-analysis frontier fix.
5. **Convergence.** The two π refits reach R-hat 1.004 with main-length chains. Four structural refits have R-hat 1.010–1.013 (cess10 1.013, cess20 1.010, cprior 1.012, revised 1.013; min bulk ESS 686). They are flagged in S8 and not rerun at main length (DEFERRED in Part C).

## Validation performed for this revision

See `review/rounds/round_002/validation_report.md`. In short: all 10 test files pass (320 checks, 0 failures, coordinator rerun 1 Jan 2027). All batch logs end with their completion markers, with no failed steps apart from two superseded MCMC runs that were rerun. The final `review.py`/`build.py` exited 0. No placeholder or `[pending]` marker remains.

## Remaining limitations and open items (stated, not resolved)

- **Author-only [VERIFY] items** (BLOCKED): ethics approval and data-access terms; authorship, funding and competing interests; disclosure of overlap with the Park 2025 preprint; national source for the share of infections from injecting; prison DAA uptake since 2019; SI items on genotype response and pricing. Manuscript: 7 markers. SI: 6 markers.
- **Data not available:** injecting share among detainees, prison DAA uptake, Singapore DAA net price, Singapore injecting-career length, Singapore data on hospital treatment of DC/HCC (the 50%/yr value is an assumption, with a 25–75% range).
- **Not done (DEFERRED):** rebuilding the seroprevalence targets beyond the reconstructed <20 numerator; back-casting heroin-era entry; a diagnosed-status flag; QALYs; main-length chains for the seven structural refits.
- **Provenance (R2-6 / P1-6):** the earlier blocker is resolved by the baseline commit on `review/round3-baseline`, made with the investigator's approval on 31 Dec 2026. Scenario run records still lack a dirty-tree flag for runs made before the commit.
- **Two X-share measures:** the letters quote two different quantities. One is the share of *viraemic* people after release who are in X: 82.7% at π 0.60 and 45.0% at π 0.85 (Parts A and B, SI S3). The other is the share of the *whole community population* D+F+X that is in X: 90.7% and 65.7% (`refit_summary.csv`, Part C). They are not in conflict.

## Cross-references for overlapping comments

Reviewer comment IDs map to permanent issue IDs in `review/issue_registry.json`. The full table is in the appendix. Overlaps between reviewers:
- **Prison and population scale:** P1-3 / M2 / M3 (Reviewer 1, external) relate to DAT-01, DAT-03, DAT-04, IDN-02, STR-03 and UNC-02 (Reviewer 2). They are answered in Part A (M2, M3, P1-3), Part B (R2-5) and Part C (G02, G03).
- **No care outside the programmes:** P1-8 / M6 are the same issue as SCN-04. Answered in Part A (M6) and Part C (G04).
- **Natural history and post-cure effects:** P1-5 / M7 relate to MAT-08 and UNC-01. Answered in Part A and Part C (G05, G06).
- **Docker and restricted data:** P2-9 is the same issue as REP-01. Answered in Part A and Part C (G10).
- **Framing of the prison-history finding:** P1-1 relates to STR-02 and STR-03. Answered in Part A and Part C §2(1).

---

# Part A. Response to round 1: Reviewer 1 (`adversarial_review.md`) and the external review (`docs/critical_review.md`)

Author: rebuttal_reviewer1. Source: `review/normal_audit/response_to_reviewers.md`.

## Response to the adversarial reviews

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore:
a modelling study" (previously "Allocation of hepatitis C screening after prison release in Singapore")

**Reviews answered:**
- Review 1: `docs/critical_review.md` (30 Dec 2026), items M1–M8, moderate 1–7, §5 code, §6 manuscript.
- Review 2: `.claude/worktrees/adversarial-review/review/adversarial_review.md` (30 Dec 2026), items
  P1-1 to P1-8, P2-1 to P2-14 and P3.

The technical audit in `review/technical_audit/` is not answered here.

**State of the revision:** the uncommitted working tree on `review/liver-deaths-recalibration`, 31 Dec 2026,
based on commit `acb4c0c`. The revised drafts are `docs/result/Manuscript.md` and
`docs/result/Supplementary Information.md`, with their PDF and Word builds. The new runs are in
`logs/adv_review_20261230.sh` and `logs/adv_refits_20261230.sh`. Every new run completed with all draws valid. All 10
test files pass. Two archived main-posterior draws rerun with the revised code match the archived 2030 outcomes exactly.

We thank both reviewers. Their two main points were right and changed the paper:
- At high capacity, the allocation contrast mostly measured discarded appointments.
- The narrowing of the contrast under earlier prison treatment is largely a matter of scale.

The paper now reports both points, and its title no longer promises an allocation rule. One new analysis
weakened a headline further than either review expected: background hospital care (M6/P1-8 below).

Numbers are medians with central 95% intervals across posterior draws. "Contrast" means the paired difference
between 25% and 75% of appointments going to people still injecting (F), at 1,000 appointments a year,
for the 2030 reduction relative to 2015. "Prevention lost" and "liver deaths gained" mean the result of
moving 500 of those 1,000 appointments to people who had stopped (X).

Each item ends with a status: ADDRESSED, PARTIALLY_ADDRESSED, JUSTIFIED_NO_CHANGE, DEFERRED, BLOCKED (needs the author) or UNRESOLVED.

---

### Summary of the new analyses

| Analysis | Prevention lost (pp) | Liver deaths gained (pp) | 8,000 appointments meeting both targets, 25% / 75% to F |
|---|---|---|---|
| Reference, 2026 prison start | 18.8 (13.9–25.8) | 6.4 (3.8–9.4) | 98% / 7% |
| Reference, 2019 prison start | 5.5 (3.4–11.2) | 5.3 (3.5–7.2) | 100% / 98% |
| 2019 start, prison coverage 90% | 8.6 (5.8–15.4) | 5.2 (3.4–7.3) | >99% (25% to F) |
| 2019 start, prison coverage 50% | 17.9 (13.4–25.9) | 4.6 (2.7–7.0) | 99% (25% to F) |
| ψ_HCC 0.88, 2026 start | 18.8 | 3.9 (2.1–6.2) | 10% (25% to F) |
| φ_CC→HCC 0.5, 2026 start | 18.8 | 5.9 (3.6–8.7) | 85% (25% to F) |
| HCC rate 0.037, 2026 start | 19.1 (14.2–26.2) | 6.8 (4.1–9.9) | 98% / 2% |
| Hospital care 50%/yr from 2018, 2026 start | 18.1 (13.4–25.1) | 3.5 (2.0–5.4) | 0% / 0% |
| Hospital care 50%/yr from 2018, 2019 start | 5.2 (3.3–10.8) | 3.2 (2.1–4.4) | 100% / 35% |
| Refit, 60% resume injecting* | 12.2 (5.3–24.8) | 8.8 (5.6–12.3) | 90% / 1% |
| Refit, 85% resume injecting* | 18.6 (14.0–23.2) | 2.3 (1.3–3.7) | 100% / 91% |
| Refit, under-20 antibody target 6/102 | 18.9 (13.6–25.9) | 6.3 (4.0–9.2) | 97% / 8% |

\* Updated on 1 Jan 2027: the two π refits were rerun with re-arrest hazards refitted at each π and main-length chains (second round, R2-5). The 30 Dec values were 16.4 / 8.1 / 93% / 1% and 15.9 / 3.9 / 100% / 74%.

Tables S12 and S13 report these results, and Table S11 reports the ratio of ratios. In the ψ_HCC 0.88 and
φ 0.5 rows the 75%-to-F attainment is omitted, and the 2019-history rows for ψ_HCC 0.88, φ 0.5 and
HCC 0.037 are in Table S13. The ψ_HCC 0.88, φ 0.5 and HCC 0.037 runs keep the main posterior, so they are
not refits.

---

### Review 1 (`docs/critical_review.md`)

#### M1. At 5,000 and 8,000 appointments the contrast measures discarded capacity

**Agreed.** We now report the reassignment family (`static_spill`) beside every static allocation. In
this family, appointments one group cannot use go to the other group.
- **8,000 appointments:** with reassignment, 25% and 75% to F give the same results. 98% of draws meet
  both targets either way, against 98% vs 7% when unused appointments are lost. The liver-death
  difference is −0.25 points (−0.50 to 0.03). At 75% to F about 4,800 appointments go unused.
- **2,000 appointments:** reassignment matters here too, contrary to the review. The liver-death contrast
  falls from 12.2 to 8.1 points. Under the 75% allocation about 270 appointments go unused.
- **5,000 appointments:** the median acquisition difference is zero, but in 278 of 2,000 draws the 75%
  allocation loses more than one point.

**Changes:**
- **Manuscript:** Methods (strategies paragraph, which states the two operating assumptions first),
  Results (high-capacity paragraph), Abstract and Discussion.
- **Supplementary Information:** S4.1, with the reassignment formula
  $S_F=\min\{E_F, fQ+\max(0,(1-f)Q-E_X)\}$ checked against the code, and rows marked R in Tables S9–S10.
- **Test:** `tests/unit/test_allocation.R` checks that `static` and `static_spill` agree when no slots are
  left over and differ when they are.

**Status:** ADDRESSED.

#### M2. The model cannot reproduce the prison, and the antibody targets use the wrong denominator

**Agreed in part.** We now report prison size and the antibody-positive count as a posterior predictive
check, and we state the denominator mismatch.

**Findings:**
- The model holds 1,733 (1,176–2,631) people with an injecting history in prison, compared with 8,725
  people held for drug consumption.
- 577 (384–896) of them are antibody-positive, compared with 1,165 recorded among those screened. Only 3
  of 4,000 draws reach the recorded count.
- The 85%-resumption refit raises this to 948 (649–1,481), still below the recorded count. So part of the
  shortfall is the share-resuming assumption (M3). (Updated 1 Jan; the 30 Dec refit gave 1,008.)

**Not done: the structural fix.** We scoped two options in `TODO.md`:
- (a) A non-injecting detainee stratum, so the antibody targets apply to everyone screened. This needs the
  injecting share among detainees and changes the state space.
- (b) A one-sided count term in the likelihood.

Both require recalibration and new data, so this remains a stated limitation.

**Changes:**
- New output column `antibody_positive_J` (`scripts/predict_2015_posterior.R`).
- Manuscript Methods (denominator mismatch) and Results (predictive check).
- SI S1.2 ("Prison counts as a posterior predictive check").

**Status:** PARTIALLY_ADDRESSED. The predictive check and the denominator statement are in; the structural fix is DEFERRED to the author (option (a) or (b)).

#### M3. The population scale is an interpretive choice, and the 70% "finding" is structural

**Agreed.** The Methods now say:
- the share resuming injecting (π) is a proxy taken from re-imprisonment;
- people who have stopped cannot transmit by construction;
- the negative binomial term rejects the first-imprisonment proxy rather than reproducing it.

The share of viraemia among people who stopped is now described as set by π rather than as a finding.

As requested, we refitted at π = 0.6 and π = 0.85 (variants `pi060` and `pi085`).
- **Share of viraemia in X:** 82.7% (81.3–83.9) at π = 0.6 and 45.0% (43.3–46.6) at π = 0.85,
  against 69.9% in the reference. The community total stays near 10,000.
- **Policy contrast:** the direction holds across this range, but its size does not (summary table). At
  π = 0.6 the narrowing between prison histories (Γ) falls to 7.2 points, from 13.3.
- These are the 1 Jan refits, with re-arrest hazards refitted at each π (second round, R2-5).

**Changes:**
- Manuscript Methods, Results and Discussion. The Discussion sentence "we did not refit…" is replaced
  with the refit results.
- SI S3.4 (text after Table S7) and S6 ("Refitted populations").
- Tables S7 and S12.

**Status:** ADDRESSED. The π refits were rerun with re-arrest hazards refitted at each π (second round, R2-5).

#### M4. Intervals and target probabilities are overconfident

**Agreed. Partly addressed.**
- Intervals are relabelled throughout as covering only the 13 calibrated parameters.
- The Methods list the fixed inputs.
- Attainment is reported in whole percentages, and Monte Carlo standard errors are given (≤ 1.1 points).
- The Discussion says the shares of projections meeting benchmarks are not probabilities of meeting the
  WHO targets.

**Not done:** we have not merged a probabilistic analysis over the natural-history inputs (the
`psa/seeds-100` branch). The one-way runs in Table S13 cover the inputs both reviews named.

**Status:** PARTIALLY_ADDRESSED. The probabilistic analysis over natural-history inputs is DEFERRED.

#### M5. Prison treatment is near 100%, and the abstract's main history is the counterfactual

**Agreed.** The Abstract, Results and Discussion now lead with the 2019 history, which is closest to
current practice. We reran the 2019 history at prison coverage of 90% and 50%:
- **Prevention lost:** 8.6 (5.8–15.4) at 90% coverage and 17.9 (13.4–25.9) at 50%, against 5.5 in
  the reference.
- **Narrowing relative to a 2026 start (Γ):** stays at 13–15 points at every coverage: 13.3 in the
  reference, 14.6 at 90% and 13.7 at 50%.

We could not find uptake figures for prison treatment since 2019. A `[VERIFY]` marker asks the author to
supply them.

**Changes:** Table S13; Manuscript Abstract, Results and Discussion.

**Status:** ADDRESSED. The uptake figures since 2019 are BLOCKED on the author (`[VERIFY]`).

#### M6. The counterfactual has no HCV care outside the programmes

**Agreed, and this changed a headline.**
- **Text:** the Methods and Discussion now say the 2015 reference is an untreated equilibrium with no
  hospital treatment of DC or HCC.
- **Code:** we added an optional, uncapped background treatment hazard for DC and HCC in every stratum
  (`sim.cpp` `tau_background`, `scenarios_2026.R --background-care`). It does not count against
  programme quotas.
- **Run:** treatment probability of 50% a year from 2018, under both histories.

**Results:**
- **Allocation contrast in liver deaths:** roughly halves, to 3.5 points (2.0–5.4) under a 2026 start
  and 3.2 points (2.1–4.4) under the 2019 history. The acquisition contrast and Γ (12.8) barely change.
- **Liver deaths over time:** they fall early, then rise, because more people survive with treated
  advanced disease and keep dying at reduced rates.
- **2026 start:** no projection reaches the 65% liver-death decline by 2030, even with screening of
  everyone eligible (61.7%, 60.7–62.1).
- **2019 history:** 25% to F at 8,000 appointments still meets both targets in every draw, but 75% does
  so in only 35%.

**Caveat:** the 50% rate is our assumption, not an estimate, and the paper says so. The result shows the
liver-death benchmark is sensitive to care outside the programmes, which we cannot calibrate.

**Changes:**
- Manuscript Discussion (comparator paragraph).
- SI S6 and Table S13.
- New integration tests in `tests/integration/test_independent_rhs.R`: equality with an independent
  right-hand side, zero hazard bit-identical, programme counters unaffected, negative values rejected.

**Status:** ADDRESSED. The hospital-care probability is an assumption; a 25%/75% range is run in the second round (R2-2).

#### M7. Liver-death outcomes rest on immediate observational effects of cure on HCC

**Agreed.** We ran one-way analyses on the main posterior with paired draws: ψ_HCC 0.88 and 1.0, φ_CC→HCC
0.5, and an HCC rate of 0.037 instead of 0.069 (Table S13).
- **ψ_HCC 0.88 (the upper confidence limit):** the mortality benefit of the transfer falls by about two
  fifths (6.4 → 3.9 points).
- **Attainment under a 2026 start:** 8,000 appointments with 25% to F meet both targets in 10% of draws,
  and screening everyone eligible in 68%.
- **Under the 2019 history:** every draw still meets both.
- **φ 0.5 and HCC 0.037:** these change little.

The Discussion reports this, and the SI discusses the net direction of the liver-death bias, including the
effective HCC rate of 0.119.

**Status:** ADDRESSED.

#### M8. The policy lever has no operational counterpart

**Agreed.** The Methods now describe the split between people still injecting and people who stopped as an
analytical device, with 100% attendance. The Discussion names possible delivery mechanisms
(records-based recall, Educate Test Treat throughput) and says allocation matters only if unused
appointments cannot be moved.

**Not done:** we did not model attendance below 100%.

**Status:** PARTIALLY_ADDRESSED. Attendance below 100% is DEFERRED.

#### Moderate issues

1. **Mismatched discounting.** We kept costs discounted at 3% and events undiscounted. The Methods now
   state this, and we report no cost per event averted.
2. **Equal precision across ages.** We kept a common Beta precision. SI S3.2 justifies it: screening
   coverage fell from 91% to 25% with age, which suggests selective testing that neither binomial nor
   common precision represents. The Discussion lists it as a limitation.
3. **Under-20 discrepancy.** We refitted with 6/102 (variant `u20_6`). The results match the reference
   within intervals (summary table). SI S1.2 and the Discussion report this.
4. **Exponential ageing with ten-year bands.** Acknowledged in the Discussion and SI. Not changed.
5. **Probabilities entered as hazards.** Acknowledged. SI S3.2 discusses the direction of the bias, with
   the effective HCC rate of 0.119 compared with Fattovich 2004. Not changed.
6. **Overstated wording.** Reworded:
   - "calibrated to an estimate of first imprisonments" is now stated as a proxy that the fit rejects;
   - "met both" is now "reached both benchmarks", with whole percentages;
   - Results use "posterior interval".
7. **Table S12 "Both (%)".** Renamed "All eligible, both (%)", with a note saying it refers to screening
   everyone eligible.

**Status:** 1 JUSTIFIED_NO_CHANGE (convention stated); 2 JUSTIFIED_NO_CHANGE (justified in S3.2, limitation stated); 3 ADDRESSED; 4 JUSTIFIED_NO_CHANGE (limitation stated); 5 JUSTIFIED_NO_CHANGE (bias direction discussed); 6 ADDRESSED; 7 ADDRESSED.

#### §5 Code, tests and reproducibility

1. **Stale contract.** `docs/AGENTS.md` and `docs/structured_prompt.md` are updated to the 23 Dec design,
   with the author's approval:
   - main target 11,000 on D + F + X;
   - injecting share 8.22%;
   - first-imprisonment total 108;
   - zero-centred priors;
   - ten-year equilibrium window;
   - the new variants and the background-care option.

   `docs/equations.tex` is protected and is marked superseded in `docs/README.md`.
2. **Old folders.** `output/scenarios_2026_comm11000` and `output/scenarios_2026_pwid_kajang` are kept and
   labelled as retired in `output/README.md`, at the author's choice.
3. **Silent clipping.** `sim.cpp` now records the clipped mass and the largest clipped share as attributes
   of the output. The main runs are unchanged bit for bit.
4. **No test for M1.** Added (`tests/unit/test_allocation.R`).
5. **Two-decimal output.** `build.py` now prints whole percentages, with "<1" and ">99".
6. **Open items.**
   - `output/scenarios_2026/cost_evidence.csv` is re-quoted and parses as 5 × 12.
   - The ribavirin and local prices keep their `[VERIFY]` marker.
7. **Restricted data.**
   - A new `.dockerignore` keeps `data/sps.csv`, `output/cleaned_data.rds` and `logs/` out of the image.
   - The Manuscript availability statement points to the aggregate Tables S1–S2 and the draw files.

**Status:** 1 ADDRESSED (`equations.tex` marked superseded, BLOCKED on the author for reconciliation); 2 JUSTIFIED_NO_CHANGE (author's choice); 3 ADDRESSED; 4 ADDRESSED; 5 ADDRESSED; 6 PARTIALLY_ADDRESSED (local prices BLOCKED on the author); 7 ADDRESSED.

#### §6 Manuscript

- **Title.** Changed to the suggested title.
- **Introduction.** Now cites Stone 2017, Stone 2023, Hajarizadeh 2021 (SToP-C), Martin 2016 and
  Park 2025, and rewords the Chaillon comparison. Park 2025 shares an author with this paper; a
  `[VERIFY]` marker asks for the overlap to be disclosed.
- **Methods.** The 99.995% initiation assumption (about 37 days) and the unused-appointment rule now open
  the strategies section.
- **Results.** Sensitivity results are folded into the paragraphs whose findings they test.
- **Discussion.** It now says plainly that:
  - the two key results are assumptions rather than findings;
  - the modelled prison is about one fifth of the recorded size;
  - the comparator has no clinical care.

  It closes on measuring untreated infection at release.

**Status:** ADDRESSED, except the Park 2025 disclosure, which is drafted and BLOCKED on the author's confirmation.

---

### Review 2 (`adversarial_review.md`)

#### P1: major

**P1-1. The headline interaction depends on the scale.** Agreed.
- **New column in Table S11:** the ratio of ratios, the ratio of acquisitions remaining under 25% vs
  75% to F with a 2019 start, divided by the same ratio with a 2026 start.
- **Values:** 1.01 at 600 appointments, 0.94 (0.83–1.05) at 1,000 and 0.91 (0.81–1.00) at 2,000.
- **Meaning:** the relative effect of allocation barely changes. The additive narrowing of 13.3 points
  mostly reflects less transmission left to prevent.
- **Text:** the Abstract, Results and Discussion now say this.

**Not done:** absolute acquisitions averted per 1,000 tests, beyond the existing count of 135 more
acquisitions (95–183) over 2026–2030.

**P1-2. The high-capacity contrast measures discarded appointments.** As M1.

**P1-3. Prison size, community size and the F/X split are fixed by assumptions.** As M2 and M3: a
predictive check, the π refits and a scoped redesign.

**P1-4. Prison treatment at ~100%, and the headline history is the counterfactual.** As M5.

**P1-5. Liver-death attainment rests on fixed, optimistic inputs.** As M7. HCC 0.037 is included, and
the source of ψ_DC (Pageaux 2022) was verified in the second round (R2-8).

**P1-6. The recorded model revision does not reproduce the results.** Agreed.
- **S7 now states:** the calibrations recorded revision `07c66bd`, which still holds the retired design.
  The runs used an uncommitted tree that was later committed unchanged as `acb4c0c`.
- **Replay:** rerunning two main-posterior draws at that revision reproduces the archived 2030 outcomes
  exactly.
- **Run configurations:** `run_calibration.R` and `run_mcmc_reference.R` now record uncommitted files
  under `scripts/` and `data/` at launch (`git_dirty_files`).

**P1-7. Novelty is overstated; the nearest prior work is not cited.** Agreed. As §6 Introduction. The
title and conclusions now claim a conditional finding rather than an allocation rule.

**P1-8. No HCV care outside the programmes.** As M6.

**Status:** P1-1 PARTIALLY_ADDRESSED (absolute acquisitions averted per 1,000 tests DEFERRED); P1-2 ADDRESSED; P1-3 PARTIALLY_ADDRESSED (as M2); P1-4 ADDRESSED; P1-5 ADDRESSED (ψ_DC source resolved in the second round, R2-8); P1-6 PARTIALLY_ADDRESSED (commit and tag BLOCKED on the author, R2-6); P1-7 ADDRESSED; P1-8 ADDRESSED.

#### P2: moderate

| Item | Response | Status |
|---|---|---|
| P2-1 Two-decimal attainment | Whole percentages everywhere; MCSE ≤ 1.1 points stated in Methods | Done |
| P2-2 "Allocation changed only liver deaths" at 5,000 | Reworded; 278 of 2,000 draws lose more than 1 point of prevention | Done |
| P2-3 Equal appointments, not equal cost | Methods state that equal appointments are not equal spending and that no allocation is preferred | Fixed-budget comparison not done |
| P2-4 List drug price | Methods state the price is a list price and that cost differences scale in proportion to it | Local prices kept as `[VERIFY]` |
| P2-5 WHO counts new chronic infections; absolute target | Not done | Open (`TODO.md`) |
| P2-6 "Calibrated to first imprisonments" | Reworded; the fit rejects the proxy (2.4×) | Done |
| P2-7 Beta precision; <20 target | As moderate issues 2 and 3 | Done |
| P2-8 X has no operational counterpart | As M8 | Attendance below 100% not done |
| P2-9 Dockerfile | `.dockerignore` added; image R 4.5.1 to match the calibrations | Done |
| P2-10 Equation reference and contract stale | As §5 item 1 | `equations.tex` marked superseded, not edited |
| P2-11 Table S12 "Both (%)" | As moderate issue 7 | Done |
| P2-12 Refit R-hat above 1.01 | The two π refits were rerun at the main fit's chain length and reach R-hat 1.004 (second round, R2-5). S3.3 lists the other eight refits: 1.008–1.015, seven above 1.01; Table S12 is read with that caution | Longer chains for the other eight not run |
| P2-13 `[VERIFY]` placeholders and statements | Ethics, data and code availability, and authorship placeholders added for the author | Author to complete |
| P2-14 Chaillon used 11,000 for ever-injectors yet found 3,855 chronic infections | Discussion now says both studies applied 11,000 to ever-injectors, so the twofold gap (1,858 here) is not the population scale; it names likely sources (prison antibody targets, mortality after cessation, years compared) and says they were not decomposed | Done |

**Status:** Done = ADDRESSED: P2-1, P2-2, P2-6, P2-7, P2-9, P2-11, P2-14. PARTIALLY_ADDRESSED: P2-3 (fixed-budget comparison DEFERRED), P2-8 (attendance DEFERRED), P2-10 (`equations.tex` not edited), P2-12 (π refits rerun at full length in the second round, R-hat 1.004; other refits DEFERRED). BLOCKED on the author: P2-4 (local prices), P2-13 (declarations). DEFERRED: P2-5.

#### P3: minor

**Text slips.**
- "5.8 to 6.7" is corrected to "5.7 to 6.7".
- The return-0.10 interval now reads "−0.03 to 1.14".
- "6 fewer liver deaths" is kept as the whole-number rounding of 5.6, consistent with the other counts.

**"Unconstrained" label.** The scenario is now called "screening of everyone eligible" throughout, and
"unconstrained" no longer appears.

**Fragile code.**
- `sim.cpp` now stops when DC can be treated without an explicit `alpha_DC`, instead of silently using
  0.8818. Two tests that relied on the default now set it.
- Clipping is now tallied (§5 item 3).

**Not changed:**
- The hard-coded 150-year horizon in `scenarios_2026.R`.
- The repeated stage-progression block and the duplicate `idx()`.
- The `fx_incidence` naming.
- The `/Users/...` paths in tracked run configurations.

The independent right-hand-side test still covers the duplicated code.

**Stale comments and guides.** Fixed:
- `likelihood.R` now says 11,000 and 108.
- `scripts/model/README.md` now says θ13.
- `output/scenarios_2026/README.md` has a notice that its text describes the retired design.
- `docs/result/README.md` now says `provenance.json` holds input hashes only.

Not fixed: `scenarios_2026_pwid_kajang/calibration_source.txt`, a retired folder kept unchanged.

**Age bands.** Acknowledged (moderate issue 4).

**Status:** Text slips, label, stale comments and age bands ADDRESSED; fragile code PARTIALLY_ADDRESSED (refactors listed under "Not changed" are JUSTIFIED_NO_CHANGE, covered by the independent right-hand-side test).

#### H. Missing analyses

| Analysis | Done? |
|---|---|
| Γ on the ratio scale | Yes (Table S11); absolute averted per 1,000 tests not added |
| `static_spill` as the main rule | Reported beside every static result |
| 2019 history at prison uptake 0.5 and 0.9 | Yes (Table S13) |
| ψ_HCC 0.88, φ 0.5, HCC 0.037 | Yes (Table S13) |
| Prison size and antibody positives as a predictive check | Yes (S1.2, Results) |
| Background DC/HCC care from 2018 | Yes, at an assumed 50%/yr (Table S13) |
| Refit at π 0.6 and 0.85 | Yes (Tables S7, S12) |
| Fixed-budget comparison | No |
| Incident chronic infections; ≤ 2/100 person-years | No |
| Attendance below 100% | No |
| <20 target of 6/102 | Yes (Table S12, S1.2) |

We kept the refits the review called removable, so that the existing tables stay complete.

**Status:** PARTIALLY_ADDRESSED: eight of eleven analyses done; fixed-budget comparison, incident chronic infections and attendance below 100% DEFERRED.

---

### Items still open for the author

1. **A source or range for the background-care probability.** The 50% a year used here is an assumption,
   The 25% and 75% runs of the second round bracket it; the 2026-start liver-death result depends on it.
2. **Abstract.** It now reports the hospital-care reference case (second round, R2-2 and R2-7); trim for the
   target journal.
3. **The `[VERIFY]` markers in the drafts:**
   - prison treatment uptake since 2019;
   - a national source for the share of infections from injecting;
   - Park 2025 overlap disclosure;
   - Educate Test Treat throughput;
   - local prices;
   - ethics, data access, authorship and repository statements.
4. **The prison-count redesign (M2/P1-3).** Choose between options (a) and (b) in `TODO.md`.
5. **Analyses not done:**
   - the fixed-budget comparison (P2-3);
   - chronic incidence and the absolute target (P2-5);
   - attendance below 100%;
   - a probabilistic analysis over natural history (M4);
   - longer chains for the eight refits other than π (P2-12).
6. **`docs/equations.tex`.** It is protected and stale, so it needs the author's reconciliation.


---

# Part B. Response to round 2: Reviewer 1 (`second_round_review.md`)

Author: rebuttal_reviewer1. Source: `review/normal_audit/response_to_second_round.md`.

## Response to the second-round review

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"

**Review answered:** `.claude/worktrees/adversarial-review/review/normal_audit/second_round_review.md` (31 Dec 2026), items
R2-1 to R2-9 and the round-1 items it reassessed. The first-round response is `response_to_reviewers.md` in this folder.

**State of the revision:** the uncommitted working tree on `review/liver-deaths-recalibration`, 31 Dec 2026. The
technical-audit session edited the same drafts in parallel; its answers are in `review/technical_audit/` and are not
repeated here. All 10 test files pass.

**New runs:** `logs/second_round_20261231.sh` ran the hospital-care range (R2-2) and the π refits (R2-5) from 01:16 to 09:25 on 1 Jan 2027, after the technical-audit batch, from a frozen copy of the scripts and data (`logs/frozen_20261231_second/MANIFEST.txt`). Every step completed and every draw was valid. The final rebuild of the Manuscript and SI (`review.py`, `build.py`) and the full test suite (10 files, 296 checks, 0 failures) ran after it.

Each item ends with a status: ADDRESSED, PARTIALLY_ADDRESSED, JUSTIFIED_NO_CHANGE, DEFERRED, BLOCKED (needs the author) or UNRESOLVED.

We thank the reviewer for checking the numbers against the outputs. Every figure the review computed reproduces in our
own recomputation. The review's three central points were right, and all three changed the paper:
- the reassignment fix had not been carried into the new analyses;
- the paper led with a stress test rather than a realistic case;
- the 2030 liver-death benchmark penalises survival.

---

### R2-1. The lost-appointment rule still drove the new sensitivity statements

**Agreed.** Every high-capacity attainment figure from the new runs is now given under reassignment, and the static
figure follows in brackets where it is still useful.

| Statement | Before | Now |
|---|---|---|
| ψ_HCC 0.88, 2026 start, 8,000 appointments (Results; SI S6) | 10% met both | 25% with reassignment, whatever the allocation (10% at 25% for F without it) |
| Hospital care, 2019 start, 8,000 × 75% F (Discussion; SI S6) | "only 35%" | every allocation met both in every draw with reassignment; 35% is given only as the no-reassignment value |
| ψ_HCC 0.88, Discussion "most projections then missed…" | static 10% | adds "75% with unused appointments reassigned" |
| Abstract "10%" | in the Abstract | removed; the shortened Abstract (R2-7) no longer reports ψ attainment |

**Table S13.** The attainment columns are now "8,000 · 25% R", "8,000 · 75% R" and "All eligible", all with
reassignment (`docs/result/build.py`). This also moves two values the paper did not quote: ψ_HCC 1.0, from 12% to
27%, and φ 0.5, from 85% to 90%.

**Status:** ADDRESSED.

### R2-2. Lead with a realistic reference case

**Agreed.** The Methods now name a reference case: prison treatment from 2019, unused appointments reassigned, and
hospital treatment of DC and HCC from 2018 at an assumed 50% a year. They describe the projections without hospital
care, with lost appointments, or with a 2026 prison start as stress tests. The Abstract and the first paragraph of
the allocation Results now report the reference case first. These are the reviewer's numbers, reproduced:
- **Prevention lost / liver deaths gained:** 5.2 pp (3.3–10.8) and 3.2 pp (2.1–4.4).
- **Absolute events:** 38 (23–69) more acquisitions and 3.7 (3.0–4.5) fewer liver deaths over 2026–2030; 39 (28–51)
  fewer liver deaths over 2026–2050.
- **Added spending:** S$5.2m (4.3–6.4).
- **Attainment with reassignment:** at least 95% of projections meet both thresholds at 5,000 appointments, and all
  at 8,000.

The Conclusions now carry the reviewer's suggested message in our words: allocation matters little above about 5,000
appointments, and below that it trades a few tens of acquisitions for a few liver deaths.

**Hospital-care range.** We ran probabilities of 25% and 75% a year under both histories, with 2,000 paired draws each and all draws valid (`output/scenarios_2026_bgcare/p025*`, `p075*`, `logs/second_round_20261231.sh`). Table S13 now has both rows.

| Hospital care a year | Liver deaths gained, 2019 history (pp) | Prevention lost, 2019 history (pp) | Γ | Both thresholds at 5,000, reassigned (25% / 75% F) | All eligible, both, 2026 start |
|---|---|---|---|---|---|
| 25% | 3.9 (2.6–5.4) | 5.3 (3.3–11.0) | 13.0 (9.1–15.2) | 100% / 99% | 98% |
| 50% (reference) | 3.2 (2.1–4.4) | 5.2 (3.3–10.8) | 12.8 (9.0–15.0) | 99% / 95% | 0% |
| 75% | 2.7 (1.8–3.8) | 5.2 (3.2–10.7) | 12.7 (8.9–14.9) | 84% / 77% | 0% |

- **Robust to the rate:** the acquisition contrast and Γ. The liver-death gain moves within about ±0.7 points, and at 8,000 appointments more than 99% of projections reach both thresholds at every rate.
- **Sensitive to the rate:** attainment at 5,000 appointments falls to 77% at 75% a year. With a 2026 start, whether any projection meets the liver-death threshold flips between 25% (98% with screening of everyone eligible) and 50%.

**Changes:**
- **Abstract:** "at least 95% of projections (77% at 5,000 if hospital treatment were 75% a year)".
- **Manuscript:** a range sentence in the reference-case Results paragraph, and the 2026-start attainment at 25% and 75% in the comparator paragraph of the Discussion.
- **SI:** S6 note to Table S13.

We could not find Singapore data on treatment of decompensated cirrhosis or liver cancer, so the Methods say the 50% value is an assumption.

**Status:** ADDRESSED. The sourced value for hospital care is BLOCKED on the author.

### R2-3. The 2030 liver-death benchmark worsens when people are kept alive

**Agreed. The mechanism is now stated** (Abstract, Discussion, SI S6):
- Hospital care from 2018 averts liver deaths before 2026.
- People cured with DC or HCC remain in that stage with residual liver mortality of about 0.05 and 0.15 a year.
- Deaths deferred from 2018–2025 therefore fall in 2026–2030.

**Cumulative measures added.** With screening of everyone eligible:
- **Paired increase in 2026–2030 liver deaths with care:** 24.6 (16.4–39.6) under a 2026 start and 16.8
  (11.2–27.3) under the 2019 history.
- **Liver deaths summed from 2018 through 2030:** about 361 with care against 400 without under a 2026 start, and
  285 against 311 under the 2019 history.

These 2018–2030 figures are sums of annual medians, because per-draw annual deaths before 2026 are not stored. They
show the direction, not an interval. The Discussion now calls the single-year relative benchmark a poor guide when care
outside the programmes changes survival, and calls cumulative deaths the better measure.

**Structural note (S2.2).** Next to the ψ_DC source, the SI now states that cured people with DC or HCC stay in that
stage for life. The model therefore treats cure at those stages as deferring rather than removing liver death.

**Not done:** life-years. They would need a new per-draw output; the cumulative counts answer the question.

**Status:** ADDRESSED. Life-years are JUSTIFIED_NO_CHANGE (cumulative counts given instead).

### R2-4. Absolute numbers under the 2019 history

**Agreed.** The spending paragraph now opens with the 2019-history counts at 1,000 appointments without hospital care:
- 39 (24–71) more acquisitions;
- 6.7 (5.5–8.1) fewer liver deaths over 2026–2030;
- S$5.6m (4.6–6.9).

The 2026-start counts follow, with the liver-death figure now given to one decimal: 5.6 (4.1–7.2) instead of "6". The
technical-audit session had already added the 2026–2050 counts to the same paragraph: 62 and 47 under the 2019
history. We kept that sentence rather than duplicating it, as agreed with that session.

**One point where we differ.** The review suggests saying that over 2026–2050 screening people who had stopped averts
more liver deaths than the extra acquisitions over 2026–2030. We have not written this, because it compares events
over different horizons. Over the same 2026–2050 horizon:
- **Without hospital care:** 62 (31–159) more acquisitions against 47 (34–63) fewer liver deaths.
- **In the reference case:** 60 (30–153) against 39 (28–51).

The paper reports both horizons side by side and leaves the weighting to the reader, consistent with its statement that
no allocation is preferred.

**Status:** ADDRESSED. The cross-horizon comparison is JUSTIFIED_NO_CHANGE (reason above).

### R2-5. The π refits kept re-arrest hazards fitted at π = 0.724

**Agreed. The re-arrest mixture has been refitted at fixed π.**
- **Model and script:** `rearrest_rate.stan` gained an optional fixed-π flag; with π free the log density is
  unchanged, and `preprocess.R` passes `fix_pi = 0`. A new script, `scripts/model/rearrest_profile.R`, rebuilds
  the re-arrest intervals exactly as `preprocess.R` does.
- **Check:** the free fit reproduces `setup.R` (π = 0.724; λ3 within 0.001).
- **Output:** aggregates only, in `output/rearrest_profile_pi.csv`.

| π | λ3, ages <20 … 60+ | Log likelihood vs free fit | Re-arrested by 1 / 2 / 5 years |
|---|---|---|---|
| 0.724 (estimated) | 0.549, 0.478, 0.469, 0.471, 0.384, 0.265 | 0 | 26.1 / 42.5 / 64.0% |
| 0.60 (fixed) | 0.602, 0.558, 0.555, 0.548, 0.478, 0.388 | −316 | 24.8 / 39.2 / 55.6% |
| 0.85 (fixed) | 0.458, 0.367, 0.353, 0.366, 0.291, 0.191 | −229 | 24.6 / 41.8 / 68.6% |
| Kaplan–Meier from the records | | | 26.8 / 43.7 / 63.3% |

**What this means.** The records clearly favour π near 0.72 within this cure model. SI S1.1 now says so, and says the
π refits test a proxy error the records cannot reveal, not a better-supported alternative. The variants `pi060` and
`pi085` now carry their conditional λ3 (`data/calibration_targets.json` `model_params`; new check in
`tests/unit/test_targets.R`).

**Refits.** Both refits were rerun with the conditional λ3 and chains as long as the main fit: 20,000 warm-up proposals and 39,999 retained iterations per chain, eight chains. Both converged, with largest R-hat 1.004 for each and minimum bulk ESS 3,247 (π 0.60) and 2,633 (π 0.85). Each ran 500 paired draws under both prison histories, and all were valid.

| | π 0.60 | Reference (0.724) | π 0.85 |
|---|---|---|---|
| Share of viraemia after release in X | 82.7% (81.3–83.9) | 69.9% | 45.0% (43.3–46.6) |
| Antibody-positive in prison (recorded 1,165) | 387 (265–615) | 577 (384–896) | 948 (649–1,481) |
| 2026 start: prevention lost / liver deaths gained (pp) | 12.2 (5.3–24.8) / 8.8 (5.6–12.3) | 18.8 / 6.4 | 18.6 (14.0–23.2) / 2.3 (1.3–3.7) |
| 2019 history: prevention lost / liver deaths gained (pp) | 4.8 (1.8–15.2) / 6.5 (4.3–8.8) | 5.5 / 5.3 | 5.6 (4.0–8.9) / 3.2 (2.2–4.3) |
| Γ (pp) | 7.2 (3.0–11.8) | 13.3 | 12.9 (9.4–15.7) |
| 8,000 appointments, both thresholds, 25% / 75% F, 2026 start | 90% / 1% | 98% / 7% | 100% / 91% |

**What changed compared with the 30 Dec refits (fixed λ3, shorter chains).**
- **The share of viraemia in X moves further:** 82.7% and 45.0%, against 79.7% and 52.0% before.
- **π 0.60:** the 2026-start prevention loss is smaller (12.2 against 16.4), and the liver-death gain larger (8.8 against 8.1).
- **π 0.85:** the liver-death gain falls from 3.9 to 2.3 points. Antibody-positive detainees reach 948, against 1,008 before, still below the recorded 1,165.
- **A claim changed: Γ.** At π 0.60 the narrowing between prison histories roughly halves, to 7.2 points (3.0–11.8), because with fewer people resuming injecting there is less transmission for prison treatment to remove. The paper previously reported a narrowing of 13–15 points at every prison coverage and cited the 30 Dec π refits only for the direction of the trade-off. (The technical-audit refit with a ten-year mean injecting career also gives a narrowing near 7 points; see S8.) The Discussion now says that the size of the trade-off, and the narrowing attributed to prison treatment, both depend on π. The direction of the trade-off still holds across the range.

**Changes:**
- **Manuscript:** Discussion, π sentences. They also say that the records favour the estimated π, so these refits test a proxy error.
- **SI:** S3.3 (R-hat for the two refits), S3.4 (share of viraemia in X), S6 ("Refitted populations", with both histories and Γ), and Tables S7, S12 and S13 (rebuilt).
- **Build:** `docs/result/review.py` now expects main-length chains for these two fits.
- **Round-1 letter:** its summary table and its M2, M3 and P2-12 entries now give these values and note the change.

**Status:** ADDRESSED. The result weakens one claim (Γ depends on π); the paper now says so.

### R2-6. Provenance of the new runs

**Partly done; one step needs the author.**
- **Scenario driver:** the technical-audit session changed `scripts/scenarios_2026.R` so that each run records its
  command arguments and warns when the posterior's model and setup checksums differ from the code. As agreed between
  the sessions, we did not edit that file.
- **Batches:** both the technical-audit batch and our second-round batch freeze `scripts/` and `data/` before running
  and write a `MANIFEST.txt` with the git revision, the uncommitted diff and the checksums of every source file
  (`logs/frozen_20261231_second/MANIFEST.txt`).
- **Commit and tag: not done.** The repository rules allow commits only when the author asks. We have asked the author
  to approve a commit and tag of the revision state. S7 will cite the tag once it exists.
- **The two-draw replay:** the earlier replay was run into a scratch folder and its log was not kept, so the reviewer
  could not verify it. We will repeat it at the tag and record the log in `review/`.

**Status:** PARTIALLY_ADDRESSED. Run records and frozen manifests are in place; the commit, tag and replay log are BLOCKED on the author.

### R2-7. Abstract

**Done.**
- **Length:** about 320 words, down from about 420. Most sensitivity results moved to the Results.
- **Content:** it now leads with the reference case and reports hospital care with the R2-3 interpretation. It gives
  the ratio of ratios with its interval (0.94, 0.83–1.04, the hospital-care pair) and drops the "a quarter of the
  appointments…" sentence.
- **Still above 300 words.** We kept the cumulative counts and the hospital-care mechanism, the two additions the
  review asked for. The author can trim further for a specific journal.

**Status:** ADDRESSED (length for a specific journal left to the author).

### R2-8. Items that block submission

- **ψ_DC source: resolved.** 0.40 (0.17–0.96) is the adjusted hazard ratio in Pageaux et al. 2022 for liver-related
  death **with versus without sustained virological response** in people with previous decompensated cirrhosis. The
  "no association" in their abstract refers to DAA exposure, a different comparison. The model applies ψ_DC only to
  cured people, so the source matches the estimand. The SI `[VERIFY]` is replaced by this explanation. A ψ_DC = 1 run
  is in the technical-audit batch.
- **Park 2025: drafted, needs the author.** The Introduction now states:
  - the shared author;
  - the shared Singapore Prison Service detention records for 2007–2017 and model type;
  - what is new: calibration targets and scale, the comparison of prison histories, and capped allocation with and
    without reassignment.

  A narrower `[VERIFY]` remains for the author to confirm which code, targets and figures are shared, and to state this
  in the cover letter.
- **Declarations (ethics, data access, contributions, repository).** These still need the author; they are listed below.

**Status:** ψ_DC ADDRESSED; Park 2025 disclosure and declarations BLOCKED on the author.

### R2-9. Wording

- **Discussion ¶1.** Revised as suggested. It now reads "once capacity exceeds the number of people still injecting
  after release, a programme that reassigns spare appointments loses nothing by starting with them; below that,
  starting with them forgoes liver deaths". It gives the 6.7 (5.5–8.1) figure.
- **Results, coverage paragraph.** Added the ratio of ratios at reduced coverage, 0.99 (0.86–1.09) at 90% and 1.09
  (0.94–1.23) at 50%, both reproduced. The text now says the narrowing reflects headroom at every coverage.
- **Discussion ¶6.** Now cites the reassignment figure (75% miss).
- **"Γ stays at 13–15 at every coverage."** The Results now say this similarity is not independent evidence of
  robustness, because both histories were compared at equal coverage.

**Status:** ADDRESSED.

### Round-1 items the review reassessed

- **P2-7.** S3.2 now says only that selective testing explains why neither precision choice is right, and that the value
  100 is an assumption.
- **P2-10.** `docs/equations.tex` is not part of the Supplementary Information and will not be distributed with it.
- **P2-12.** As R2-5: the two π refits are rerun with main-fit chain lengths. The other refits keep their shorter chains
  and their R-hat values are listed in S3.3.
- **P2-13.** The remaining `[VERIFY]` markers are listed below.

**Status:** P2-7 ADDRESSED; P2-10 JUSTIFIED_NO_CHANGE; P2-12 ADDRESSED for the π refits (R-hat 1.004); the other eight refits keep shorter chains, PARTIALLY_ADDRESSED; P2-13 BLOCKED on the author.

---

### Items still open for the author

1. **Commit and tag** the revision state (R2-6), so S7 can cite it.
2. **A sourced value or range** for hospital treatment of DC and HCC. The 25% and 75% runs bracket 50%, but none of
   the three is an estimate.
3. **Park 2025:** confirm the shared code, targets and figures, and state them in the cover letter.
4. **Declarations:** ethics and data access, contributions and disclosures, repository link.
5. **Other `[VERIFY]` markers:**
   - national source for the injecting share of infections;
   - prison treatment uptake since 2019;
   - Educate Test Treat throughput;
   - local prices;
   - genotype and response sources;
   - the pilot return rate;
   - archived aggregate draw files.
6. **Abstract length** for the target journal (about 320 words now).

Sources checked for this response:
- [Pageaux et al. 2022, BMC Infectious Diseases 22:94](https://pmc.ncbi.nlm.nih.gov/articles/PMC8796427)
- [Park et al. 2025, medRxiv 10.1101/2025.10.24.25338708](https://www.medrxiv.org/content/10.1101/2025.10.24.25338708.full.pdf)


---

# Part C. Response to round 1: Reviewer 2 (technical audit)

Author: rebuttal_reviewer2. Source: `review/technical_audit/rebuttal_letter.md`.

## Response to the technical audit of 30 December 2026

To the reviewers of the adversarial technical, mathematical and computational audit
(`review/technical_audit/`, issue register of 141 rows, 121 after duplicates).

Date: 31 December 2026 (results of the overnight refits added 1 January 2027).
Branch: `review/liver-deaths-recalibration`, working tree on top of `acb4c0c`.

Thank you for a careful and fair audit. You found that the software is correct, and the problems lie
upstream of the code: model structure, the data the calibration targets measure, liver natural history and
the scope of the uncertainty statements. We accept that diagnosis. This letter states what we changed,
what we ran, what the new analyses show and what we could not do. Each answer gives the issue ID from
`issue_register.csv`. Duplicates are answered under their lead ID (listed at the end).

### 1. Summary

**Decision on scope.** The author decided (31 December) to keep the current main fit and to add the
structural corrections you asked for as refitted sensitivity analyses. The model is not
re-parameterised in place. Every refit uses the full pipeline (Nelder–Mead, reference MCMC,
2015 predictions, scenario projections under both prison histories). We report them as explicit
structural axes beside the main results, following your recommendation to reframe the findings as
conditional on these axes (roadmap stage 1, point 2). The manuscript's reference case has since been
changed to prison treatment from 2019, with hospital care of advanced liver disease and reassignment of
spare appointments. Unless stated otherwise, the figures in this letter are for the configuration you
audited: no hospital care, unused appointments kept in their group, and a 2026 prison start with the
2019 history alongside (SI S8 uses the same configuration).

**What changed.**

- *Model code (all options default-off; at defaults the main model is bit-identical, tested).*
  `sim.cpp` has an injecting-cessation hazard D, F → X outside prison (`cessation_rate`). It also has
  band-specific ageing (`age_rate`), a count of background-care starts, an RK4 stability guard, a stop on
  non-finite states and a one-year limit on capped runs. Calibration variants can now replace any
  `setup.R` input (`model_params`) and the log c prior (`prior_c_sd`). An optional one-sided likelihood
  term covers the prison antibody-positive stock.
- *Scenario driver.* New options for attendance, X outreach cost, start rates scaled by the screened
  share, and a probabilistic analysis over the fixed inputs (`--psa-seed`). Background-care starts are
  now counted and costed separately. The driver checks clipped mass and warns when the posterior's
  code hashes differ.
- *Seven new refits* (`cess10`, `cess20`, `liver`, `cprior`, `disp`, `jcount`, `revised`) and eight
  main-posterior runs (PSA over fixed inputs under both histories, ψ_DC = 1, screened-share starts under
  both histories, attendance 70% with X outreach, counted background care under both histories).
- *Reanalysis of saved outputs* (`scripts/audit_response.R`): replicated-data PPC, residual-relative and
  cumulative contrasts, distance to threshold with MCSE, posterior contraction and correlations.
- *Decision analysis.* The frontier bug is fixed, and the rerun is written to `output/decision_analysis/`.
- *Reproducibility.* We committed an allow-list `.dockerignore` and fixed CI (fails on a missing
  package; R 4.5.1; versions printed). Batch scripts are now tracked, batches run from a frozen copy of
  the whole `scripts/` and `data/` trees with a manifest, and run configurations record code hashes
  and the command.
- *Documents.* We made the manuscript and SI corrections listed under G07–G11, added a new SI section S8
  (technical-audit sensitivity analyses) and synchronised the reference documents. `docs/equations.tex`
  is marked superseded.

**What the new analyses show.** All seven refits converged (largest R-hat 1.013, smallest bulk ESS 686), and every projection run kept all its draws. (i) The prison-history narrowing of the acquisition contrast is conditional on cessation outside prison: 13.3 points in the main fit, 10.3 with 20-year careers, 10.1 in `revised` and 7.1 with 10-year careers. It is also conditional on π: 7.2 at π = 0.60 and 12.9 at 0.85. It is insensitive to the liver chain (13.1), the c prior (14.5), the prison-stock term (13.7) and the dispersions (13.4). (ii) The main fit overstates absolute liver deaths about 2.5-fold, but relative results are stable, and the liver-death benefit of moving appointments to X is larger with the corrected chain (8.1–9.4 points against 6.4). (iii) With a 2026 prison start, the share of projections in which a quarter of 8,000 appointments meets both benchmarks falls from 98% to 83–93% under cessation or `revised`, and to 88% in the PSA. From 2019 it stays at 96% or more in every analysis. (iv) With hospital care counted, no 2026-start projection meets the single-year liver-death benchmark. (v) The model cannot reconcile the prison stock, the first-arrest count and the community estimate, and c is not identified by the data. (vi) In the corrected decision analysis, the static allocations are dominated; the frontier consists of the X-first two-phase rule and the greedy rules.

**What we could not do.** We could not obtain new data: the injecting share among detainees, prison DAA
uptake, Singapore's DAA net price, or a verified Singapore injecting-career length. Nor did we rebuild
the seroprevalence targets beyond the reconstructed <20 numerator, back-cast heroin-era entry, add a
diagnosed-status flag, add QALYs, or resolve the author-only `[VERIFY]` items (ethics, funding, Park 2025
overlap). These are listed in §4 with the reason and what would close each.

### 2. Responses to the principal objections (executive verdict)

**(1) The prison-history finding is largely structural (STR-02, P0 conditional; G01).** Agreed. In the
main model, an entrant to D is imprisoned before death in 99.7% of cases, after a mean of
1.8 years injecting (posterior mode; `refit_summary.csv`). We added the cessation hazard you
specified (E1) and refitted with injecting careers of 10 and 20 years without arrest (`cess10`,
`cess20`) and with 15 years in the combined `revised` structure. With 20-year careers (`cess20`), 91% of entrants were still imprisoned before stopping or dying, because the first-arrest and prison data require fast first imprisonment. Earlier prison treatment narrowed the 1,000-appointment acquisition contrast by 10.3 points (5.8–14.0) instead of 13.3 (9.3–15.5). With 10-year careers (`cess10`) the share was 83% and the narrowing 7.1 points (2.7–12.2). In `revised` (15 years plus the liver and age corrections) they were 88% and 10.1 points (5.5–13.9). With a 2026 start, a quarter of 8,000 appointments for F met both thresholds in 96%, 83% and 93% of projections (main 98%); from 2019 it met them in >99%, 96% and >99%. All three refits converged (largest R-hat 1.013) and fitted the targets as well as the main fit. We therefore agree that the size of the prison-history effect is conditional on cessation outside prison. Within the career range tested it shrinks by up to half but does not disappear, and the direction of the allocation trade-off is unchanged. The Discussion now states the condition and that no Singapore source measures it (SI S8.1).

The floor effect (SCN-03) is now reported in the manuscript. Measured against the acquisitions
remaining in 2030 under prison treatment alone, the transfer of 500 of 1,000 appointments forwent 39%
(27–45) of them with a 2026 prison start and 37% (23–43) with prison treatment from 2019. The 13.3-point
narrowing is therefore almost entirely a change in what remains to prevent. The Results already said
this qualitatively, and the ratio-of-ratios (0.94, 0.83–1.05) agrees.

**(2) The F/X trade-off is defined, not estimated (G01, G03).** Agreed. The manuscript calls X an
analytical device and states that X cannot transmit by construction. We now report the trade-off
conditional on π across 0.60–0.85 (refits `pi060`, `pi085`, repeated on 1 January with the re-arrest rate λ3 re-estimated conditional on π and main-length chains; R-hat 1.004 for both, min bulk ESS 3,247 and 2,633), on cessation
outside prison (`cess10`, `cess20`, `revised`) and on relapse (`relapse032`, `relapse10`). π also varies
uniformly over 0.60–0.85 in the PSA. SI S6 and Table S12 report them. At π = 0.60 the 1,000-appointment acquisition contrast was −12.2 points (−24.8 to −5.3) with a 2026 start and −4.8 (−15.2 to −1.8) from 2019, and the liver-death contrast +8.8 (5.6–12.3) and +6.5 (4.3–8.8). At π = 0.85 they were −18.6 (−23.2 to −14.0), −5.6 (−8.9 to −4.0), +2.3 (1.3–3.7) and +3.2 (2.2–4.3). The narrowing by earlier prison treatment was 7.2 points (3.0–11.8) at π = 0.60 and 12.9 (9.4–15.7) at 0.85, against 13.3. It is therefore sensitive to π as well as to cessation, and the Manuscript now says so. In the PSA, π was the strongest driver of the acquisition contrast (Spearman −0.62; the higher the share resuming injecting, the larger the acquisitions forgone by moving appointments to X) and of the liver-death contrast (−0.33). The trade-off is therefore conditional on π, as the reviewers argue, though both contrasts kept their sign across the 95% range (S8.2). We did not refit π after excluding foreigners and
deaths from the "cured" fraction (PAR-04/DAT-06), because that needs a re-estimation of the Stan
re-arrest model on the record-level data. The π range brackets the likely effect, and we state the
contamination in the Methods.

**(3) Liver deaths rest on a progression model about 10× too fast early (G05).** Agreed. The `liver`
refit replaces NC→CC 0.027 with the onset-equivalent rate 0.0087 = −log(1 − 0.16)/20 (Thein 2008, 16%
cirrhosis 20 years after infection). It converts the annual probabilities to hazards (CC/DC→HCC
−log(0.7)/5 = 0.0713; μ_DC 0.139; μ_HCC 0.562) and drops the genotype-3 multiplier on the Japanese HCC
base (PAR-02). Liver deaths in 2015 fell from 41.1 (27.0–64.6) to 16.5 (11.2–26.3), and the prison and community fit was unchanged. Because the 2015 count sets the WHO reference, the threshold fell with it. Prison treatment alone lowered 2030 liver deaths by 22.6% (2026 start) and 40.7% (from 2019), against 29.1% and 50.8%. The 1,000-appointment liver-death contrast rose from 6.4 to 8.1 points (5.1–11.2). A quarter of 8,000 appointments for F still met both thresholds in 99% (2026) and 100% (2019) of projections, and earlier prison treatment narrowed the acquisition contrast by 13.1 points (10.0–15.5), against 13.3. The absolute liver-death burden is therefore overstated by about 2.5 times in the main fit, but the relative results and the rankings are not. The Discussion now says so.

**(4) Targets do not describe the modelled population; uncertainty omits the drivers (G02, G03,
G06).** Partly addressed; see G02, G03 and G06 below. The PSA over fixed inputs (E6) is the main new
uncertainty analysis. With the fixed inputs drawn (1,000 draws, all valid), the 2030 liver-death decline under prison treatment alone widened to 25.9% (17.7–37.1) with a 2026 start. The share of projections in which a quarter of 8,000 appointments met both thresholds fell from 98% to 88% (2026 start) and stayed above 99% from 2019. The post-cure cancer death ratio ψ_HCC drives most of this (Spearman −0.91).

### 3. Point-by-point responses

Status: **ADDRESSED** = changed, run or corrected, with the evidence named; **PARTIALLY_ADDRESSED** = part done,
the remainder stated; **JUSTIFIED_NO_CHANGE** = current choice kept, with the reason; **DEFERRED** = not done in
this round, with the reason and what would close it (§4); **BLOCKED** = needs data or a decision only the author
or a data custodian can supply.

#### G01 — Exit from injecting only through prison; X from a re-arrest proxy

| ID | Status | Response |
|---|---|---|
| STR-02 | ADDRESSED | Cessation hazard added (`sim.cpp` `cessation_rate`); refits `cess10`, `cess20`, `revised`, each projected under both histories. See §2(1) and SI S8. |
| STR-01 | ADDRESSED | The relapse refits (0.032, 0.10) are reported beside every ranking claim (Table S12). The Methods state that X is an administrative proxy for cessation. No external X→F hazard for Singapore exists; 0.032 is a pilot estimate from the same records (now stated, MS-13). |
| UNC-02 | ADDRESSED | π 0.60/0.85 refits (repeated 1 Jan with conditional λ3; R-hat 1.004) with S1000/S8000 contrasts in Table S12; the narrowing is 7.2 and 12.9 points against 13.3; π is also in the PSA (U(0.60, 0.85)). |
| DAT-06 | DEFERRED | λ2/λ3/π come from all drug-consumption detainees and re-arrest for any offence. A drug-only or injecting-only restriction needs route data, which SPS records lack. Stated as a limitation. The π range covers the plausible effect on the F/X split. |
| MS-06 | ADDRESSED | The Conclusions now quantify the cost of the transfer (5.5 points at 1,000 appointments, 2019 history). |
| SCN-05 | ADDRESSED | The 50% and 90% prison-coverage runs under the 2019 history are in Table S13 and the Results (17.9 and 8.6 points); the Abstract lists lowered prison coverage among the stress tests. We found no published Singapore prison treatment counts; the `[VERIFY]` request to SPS stands. |
| PAR-05 | PARTIALLY_ADDRESSED | The SI now states that releases are recorded only from 2008 (stays ending earlier are absent; left truncation not modelled) and keeps the note on 2,236 post-cutoff release dates. Re-estimating the release hazard with a strict cutoff needs the Stan refit on record-level data; we judged it second-order (the release hazard enters the F/X split only through π·λ2). |
| STR-12 | DEFERRED | Checking the pooled π against the stay-order distribution needs record-level work. Listed in §4. |

#### G02 — Calibration data versus model quantities (prison)

| ID | Status | Response |
|---|---|---|
| DAT-01 | ADDRESSED | Refit `jcount` adds a one-sided term: model antibody-positive J ≥ 1,165 (log SD 0.25). Antibody-positive J rose from 577 to 787 (556–1,099), still below 1,165, by enlarging the whole population (community 13,578; modelled first arrests 347 against 108, PPC p 0.07). The allocation findings were unchanged (narrowing 13.7 points; liver-death contrasts 4.6 and 4.1 points). The three scale data cannot be reconciled in this structure; this is stated as a finding in S8.1. A non-injecting detainee stratum (option a in TODO) needs the injecting share among detainees, which we do not have. |
| DAT-02 | ADDRESSED | We could rebuild only the <20 numerator (6/102) reliably from the current extract. Refits `u20_6` (30 Dec) and `revised` use it. The other five numerators differ by ≤5 positives (195/237/366/296/65 vs 192/242/364/296/63), and their proportions are within 0.02 of the stored ones. `data/README.md` documents both sets. The u20_6 refit left the headline contrasts unchanged (Table S12). |
| CAL-04 | ADDRESSED | Refit `disp` with Beta precision 50 and NB size 2. Community 11,092 and modelled first arrests 284. Contrasts moved by less than 1 point and attainment by less than 2 percentage points, so the scale is not an artefact of the dispersions. The binomial-n alternative needs a vector precision; we did not implement it, because it tightens the fit at ages 20–59, where the fit is already good (PPC p 0.54–0.92). |
| CAL-05 | ADDRESSED | The first-arrest proxy is a derived count (CNB × injecting share, rounded). Its share uncertainty is not propagated. This is disclosed, and the share variants (Cambodian, Kajang) bracket it. The <20 numerator inconsistency is resolved in `data/README.md`. |
| IDN-03 | ADDRESSED | `revised` and `u20_6` test whether the 140-fold contact gradient is compensation for the <20 target. In the main fit the youngest-band contact rate is exp(4.92) ≈ 137 times that at 30–39. With the 6/102 target alone (`u20_6`) the ratio is 66, and in `revised` it is 87. About half of the gradient therefore compensated for the older target; the remainder is what the data still require. Projections changed little (S8.1). |

#### G03 — Population scale

| ID | Status | Response |
|---|---|---|
| DAT-03, STR-03 | PARTIALLY_ADDRESSED | Table S7 and the Results report D+F (1,675) and X (83.8%) directly. The 3,470 variant targets the same D+F+X. A D+F = 11,000 mapping was the retired November design; it requires about 7× more current injectors and fits the prison targets poorly (S3.4). We did not re-run it. The survey authors have not been contacted (§4). |
| DAT-05 | PARTIALLY_ADDRESSED | The Hong Kong injecting share is drug-specific among registered users and flat by age. The share variants (Cambodian age-specific, Kajang) are refitted and reported in Table S12, and they bracket the choice. No Singapore route data exist to replace it; requesting them from CNB is listed in §4. |
| DAT-04 | ADDRESSED | The first-arrest misfit (262 vs 108) is reported as a finding in the Results and S3.2, and the Abstract states that the results depend on one population estimate and a modelled prison smaller than the real one. The replicated-data PPC p-value for the total is 0.14 (two-sided). |
| IDN-02 | ADDRESSED | Refit `disp` (weaker dispersions) tests whether the scale is a dispersion-weighted compromise. See G02. |
| STR-05 | DEFERRED | Back-casting heroin-era entry from the CNB series needs a time-varying entry model before 2015 and a new equilibrium definition, which would be a redesign. It is acknowledged in the Methods and Discussion (direction: lower liver deaths, offset by the high HCC rate). Listed in §4. |
| IDN-05, MS-12 | ADDRESSED | The Methods now state the entry lower bound of 1 and that the bound and the prior dominate the multipliers above age 50. |

#### G04 — Baseline and comparator

| ID | Status | Response |
|---|---|---|
| SCN-04 | ADDRESSED | Background hospital care (0.5/yr from 2018, both histories) is in Table S13 and the Discussion. Its starts and costs are now counted (MAT-14): under prison treatment alone, 345 hospital courses in 2026–2050 at a discounted S$11.0 million, outside the programme budget. With a 2026 prison start no projection meets the liver-death threshold even with unlimited screening (61.7% decline); from 2019 every projection meets both at 8,000·25%. |
| ECO-08 | ADDRESSED | The caveat stays: pre-2026 costs are excluded, so cross-history cost comparisons reflect the window. |
| MAT-12 | JUSTIFIED_NO_CHANGE | The equilibrium check (last decade of 150 years) rejects non-converged draws; all reported draws pass. A warm start would not change any reported number. |

#### G05 — Liver natural history and post-cure effects

| ID | Status | Response |
|---|---|---|
| MAT-08 | ADDRESSED | `liver` and `revised` refits (§2(3)). With the onset-equivalent rate and the genotype mix, cumulative cirrhosis 20 years after infection is 20% (Thein 16%), against 50% in the main model. |
| MAT-06, MAT-07 | ADDRESSED | Probabilities are converted to hazards in `liver` and `revised`. SI S2.3 now states that 0.069 is itself a probability. The main fit keeps the published inputs, and the Discussion states the direction. |
| PAR-02 | ADDRESSED | The genotype-3 multiplier on the HCC base is dropped in `liver` and `revised` (effective CC→HCC 0.071 instead of 0.119). In the PSA it varies uniformly between 1 and 1.93. |
| STR-06 | ADDRESSED | Instead of NC sub-stages (a state-space change), the liver refit uses the onset-equivalent rate. An Erlang chain would lower early cirrhosis further. We state this. |
| MS-05 | PARTIALLY_ADDRESSED | ψ_DC = 1 one-way run: with ψ_DC = 1 the 2030 liver-death decline under unlimited screening fell from 73.2% to 71.0%, and the 1,000-appointment liver-death contrast from 6.4 to 6.0 points; attainment was unchanged (98%). The author-only `[VERIFY]` items (ethics, funding, contributions, Park 2025 overlap, repository link) remain for the author. |
| MS-08 | ADDRESSED | The Methods now name every post-cure modifier (CC→HCC 0.23, CC→DC 0.07, DC death 0.40, HCC death 0.34; DC→HCC unchanged). |
| PAR-08 | ADDRESSED | The HCC SVR (with-RBV value) and the RBV-free costing are now noted; the regimen sensitivity runs both. |
| PAR-09 | JUSTIFIED_NO_CHANGE | Agreed; the post-cure sensitivities (ψ_HCC 0.88/1.0, φ 0.5) remain, and ψ, φ are now in the PSA. |

#### G06 — Uncertainty limited to 13 parameters

| ID | Status | Response |
|---|---|---|
| UNC-01 | ADDRESSED | PSA over fixed inputs (E6): natural history, post-SVR effects, mortality, prison rates (joint Stan draws), π, unit prices (DAA 25–100% of list), 1,000 draws per history. All 1,000 draws were valid under both histories. The allocation contrasts kept their centre: at 1,000 appointments, +18.9 points of acquisitions (10.0–26.8) and −6.9 points of liver deaths (3.5–11.3) with a 2026 start. The narrowing with earlier prison treatment was 13.1 points (6.9–16.8), against 13.3 (9.3–15.5). Attainment fell to 88% (8,000·25%) and 93% (unlimited) with a 2026 start, and stayed above 99% from 2019. ψ_HCC dominates the liver-death outcomes (`psa_input_rank_correlation.csv`). Limitation: π is drawn without re-estimating λ3 conditional on it. The Methods define the 13-parameter intervals once and point to S8. |
| IDN-01, CAL-08 | ADDRESSED | Contraction of log c against its truncated prior is 0.04 (`identifiability_contraction.csv`). Refit `cprior` widens its prior SD from 0.5 to 1.5: the posterior median of c rose from 1.34 to 3.2, with posterior SD 1.01 (contraction 0.01), confirming that c is not identified. The narrowing of the acquisition contrast moved from 13.3 to 14.5 points (8.7–16.4), and the 2026 acquisition contrast widened from 18.8 to 21.3 points; rankings and attainment were unchanged. The SI now states that c is prior-determined and reports this refit. |
| ECO-04 | ADDRESSED | The chance-constrained choice (P = 0.902, MCSE 0.66 points) is a tie with its neighbours. S7 says so, and the choice is not reported as a recommendation. |
| UNC-03 | ADDRESSED | Cumulative 2026–2050 contrasts and the distance to threshold are now reported (`contrast_cumulative.csv`, `distance_to_threshold.csv`; Results). The non-monotone single-year endpoint is explained in S8. |
| UNC-04 | PARTIALLY_ADDRESSED | The tornado stays as a posterior-mode one-way analysis of the 2030 pass flags. It is labelled so and replaced in the argument by the refits and the PSA. Refitting each tornado input was not done. |
| UNC-05 | ADDRESSED | Shares are whole percentages, and the MCSE is stated for 2,000 draws (1.1 points) and 500 draws (2.2 points). |
| CAL-12 | ADDRESSED | The draw subsets (4,000 / 2,000 / 500) and their seeds are now stated (Methods, S7). |
| IDN-04 | ADDRESSED | Agreed: the 50+ parameters are prior-dominated (contraction 0.13–0.57) and harmless for the headline contrasts. Stated. We did not pool them, to keep the main fit unchanged. |

#### G07 — Intervention mechanics

| ID | Status | Response |
|---|---|---|
| STR-07 | ADDRESSED | The Methods now describe the pooled-cap mechanics. A sensitivity run scales the start rate by the screened share (`--screened-hazard`, both histories): starts changed by less than 1% and every contrast by at most 0.1 points. The annual cap already equals the expected number of diagnoses and binds within the year, so start counts match a test-then-treat rule; only the identity and timing of the treated people differ. S8.2 states that this bounds the count, not the targeting. |
| SCN-06 | ADDRESSED | Attendance 70% with S$50 outreach per X test: with 70% attendance the 1,000-appointment liver-death contrast fell from 6.4 to 4.2 points, and attainment at 8,000·25% from 98% to 95%. Fewer courses more than offset the S$50 outreach charge (S$50.8 million against S$54.5 million, 2026–2030, 1,000·25%). A registry-recall arm mixing F and X lies between the static allocations (Discussion). |
| SCN-01 | ADDRESSED | Corrected in the 30 Dec revision (12.2 → 8.1 points). |
| SCN-07 | ADDRESSED | Memoryless annual re-sampling favours yield in later years. Stated in S4.1. |
| SCN-08 | DEFERRED | The launch test round of the prison stock is not costed. It is a one-off cost common to all strategies within a history. Stated. |
| SCN-12 | ADDRESSED | Results corrected: a quarter of 5,000 appointments covers F in about half of the projections. The rewritten Abstract no longer makes the claim. |

#### G08 — Pre-specified analyses and costing

| ID | Status | Response |
|---|---|---|
| ECO-03 | ADDRESSED | `efficiency_frontier()` now marks exact ties "tied" and asserts finite ICERs. In the rerun, main-history frontier rows fell from 189 to 48. Unit tests were added. |
| ECO-05 | ADDRESSED | The rerun frontier confirms your point. Over 2026–2050, static F25 and F75 are dominated or extendedly dominated in every capacity pool. The X-first two-phase rule (25% to F for one year, then 100%) and the greedy rule form the frontier at 1,000 and 8,000 appointments under both histories. We report this in S7 and give the reasons the main text keeps the static rules as the estimand: they isolate the allocation contrast, and the greedy values are learned on the fixed inputs. The Methods now name the specified families and say where they are reported. |
| ECO-01 | PARTIALLY_ADDRESSED | No verified Singapore net price exists. The PSA draws the DAA price at 25–100% of the 2019 list price, and the text says "illustrative". |
| ECO-02 | ADDRESSED | Spending is labelled programme budget impact (Methods, S5.3). The decision-analysis README notes that its "cost per" outputs are not cost-effectiveness ratios. |
| ECO-06 | ADDRESSED | The main text counts events undiscounted. The decision analysis discounts both, and S7 states it. |
| ECO-07 | DEFERRED | The greedy cell values are not in the main text. De-duplicating the training θ and retraining would need `cell_values.R` reruns; listed in §4. |
| MS-18 | ADDRESSED | "Illustrative" is added. |
| SI-05 | ADDRESSED | S5.3 states one consultation per start and none per screen (author decision). |

#### G09 — Labelling and presentation

| ID | Status | Response |
|---|---|---|
| XA-01 | ADDRESSED | Relabelled: with both allocations reassigned, results are identical in >95% of projections (max 1.7 points). The −0.2 (−0.5 to 0.0) figure is now described as F25 without vs F75 with reassignment. |
| XA-02 | ADDRESSED | The note to Tables S9–S10 is corrected (25% rows change by <0.6 points at 5,000–8,000; at 1,000, medians are unchanged but <1% of draws change, by up to 4.8 points). |
| XA-03 | ADDRESSED | The Abstract now states the reference case (prison treatment from 2019) and reports the 2026 start as a stress test. The Results give the attainment by history and allocation (e.g. 98%, 95% and 7% at 8,000 appointments without reassignment) and the 278 (2026) and 46 (2019) projections with a loss above 1 point. |
| SCN-03 | ADDRESSED | Residual-relative contrasts are added to the Results (39% vs 37%). |
| XA-04 | ADDRESSED | Table S13 was populated in the 30 Dec revision, and the audit verified all its cells. It is rebuilt with the new rows. |
| SCN-10 | ADDRESSED | Table S13 and the R rows exist. |
| SCN-11, UNC-06 | ADDRESSED | Absolute cumulative contrasts for 2026–2050 are in the Results (1,000 appointments: 211 more acquisitions and 66 fewer liver deaths with a 2026 start; 62 and 47 with 2019). |
| XA-06 | ADDRESSED | — |
| MS-09, MS-10, MS-13, MS-14, MS-15, MS-16, MS-17, MS-19 | ADDRESSED | All applied as proposed. MS-16 is reworded conditionally, because we could not verify Chaillon's population mapping. |

#### G10 — Provenance, confidentiality, reproducibility

| ID | Status | Response |
|---|---|---|
| REP-01 | ADDRESSED | `.dockerignore` is an allow-list for `data/` and excludes `sps.csv` and `cleaned_data.rds` at any depth. |
| REP-02, REP-03 | ADDRESSED | CI stops on a failed package install, uses R 4.5.1 (as the runs and the image do) and prints package versions. No lockfile (renv) was added; see §4. |
| REP-04 | ADDRESSED | `logs/*.sh` and `logs/README.md` are tracked. Batches freeze the whole `scripts/` and `data/` trees, run with `--root` on the copy and write `MANIFEST.txt` (revision, uncommitted diff, md5). Run configs and `draw_validity.txt` record `command_args` and `code_md5`. |
| XA-07 | ADDRESSED | S7 cites `acb4c0c` and the recorded md5 values. The 31 Dec runs are fully identified by their manifest. |
| REP-05 | ADDRESSED | The scenario driver warns when the posterior's `sim_cpp_md5`/`setup_md5` differ from the current files. It currently warns for the main posterior, because `sim.cpp` gained default-off options; check_fit_current() re-simulates the fit and confirms bit-identity. |
| REP-06 | DEFERRED | `provenance.json` still hashes inputs, not code. The code is now identified by the run manifests. |
| REP-07 | ADDRESSED | MANUAL updated (10 files, ~10 s); `test_allocation.R` is in the tracked set. |
| XA-08 | ADDRESSED | Run configs record `git_dirty_files` and code hashes. |
| XA-12 | ADDRESSED | Word/PDF copies rebuilt with the revised Markdown. |

#### G11 — Reference documents and notation

| ID | Status | Response |
|---|---|---|
| MAT-01–05, XA-09 | ADDRESSED | `docs/equations.tex` carries a superseded banner listing its differences from SI S2.4 and `sim.cpp`. `docs/AGENTS.md`, `docs/structured_prompt.md`, MANUAL §10, the script and output guides are synchronised. |
| MAT-05 (SI-13) | ADDRESSED | Notation is de-collided: day length δ, RK4 weights w, first-arrest shares ϖ, contrasts Δ, return hazard ω. |
| MAT-09 | ADDRESSED | SI S2.1 already interprets qe^θC as an effective coefficient per year. |
| MAT-15, XA-13 | ADDRESSED | Fig 1 caption corrected (no NC progression after recovery; D not treated). |
| CAL-11, DAT-10, SCN-09 | ADDRESSED | Docs corrected (prior, SBC, default fit, "c pinned" replaced by contraction 0.04; scaled entry; SPS years; stale README tables removed). |
| SI-02, SI-03, SI-16 | ADDRESSED | S4.4 now gives the numerical error statements; S8 adds a table of the fixed inputs with ranges and sources (the PSA distributions). SI-02's timeline is in S4/S5. A full copy of `assumption_justification.md` is not inlined. |

#### G12 — Age structure and background mortality

| ID | Status | Response |
|---|---|---|
| STR-04, PAR-06 | ADDRESSED | `revised` uses ageing out of <20 at 1/5 a year and 60+ background mortality including 75+ (21.88/1,000). The combined refit converged (largest R-hat 1.013) and fitted the targets as well as the main fit (posterior predictive p-values 0.20–0.97). The order of the 32 strategies was nearly unchanged (Spearman 0.91 for 2030 acquisitions, lowered by ties among saturated allocations, and 0.99 for liver deaths; no swap above 0.5 points in acquisitions, four in liver deaths, each a larger static allocation falling below a smaller reassigned one). With a 2026 start, the 8,000-appointment, 25% allocation met both benchmarks in 93% of projections (main 98%); from 2019 it met them in >99%. The liver-death contrast rose to 9.4 points (6.0–13.3). The effects of the age changes cannot be separated from those of cessation and liver hazards in this refit. An age-varying SMR (overdose at young ages) has no Singapore source and was not added. |
| DAT-09 | JUSTIFIED_NO_CHANGE | ρ = 0.78 is in the PSA (Beta, 0.74–0.82) and the genotype-3 10%/50% runs. |

#### G13 — Mixing and contact prior

| ID | Status | Response |
|---|---|---|
| STR-08 | DEFERRED | A high-risk subgroup would double the active state space. It is not identified by the current data. Stated. |
| PAR-07 | DEFERRED | Re-centring the contact prior changes the main fit. The posterior moves 2 prior SD from the centre, which the contraction table now documents. |
| STR-09, STR-10, STR-11 | ADDRESSED | Non-reciprocity, structural zeros and no injecting in prison are stated in S2. |

#### G14 — Convergence and checks

| ID | Status | Response |
|---|---|---|
| CAL-06 | ADDRESSED | Replicated-data PPC for every fit (`ppc_replicated.csv`). Main: seroprevalence p 0.54–0.92, first-arrest composition 0.62, total 0.14, community 0.83. |
| CAL-09 | ADDRESSED | New refits use the same chain length. Their R-hat values are reported in S8 (`cess10` 1.013, `cess20` 1.010, `liver` 1.009, `cprior` 1.012, `revised` 1.013, `jcount` 1.007, `disp` 1.009; smallest bulk ESS 686). The four above 1.01 are flagged in S8, which explains why they are adequate for medians and 95% intervals. |
| CAL-10 | ADDRESSED | The SBC claim is limited to self-consistency under the assumed model. |

#### G15 — Numerics and code hygiene

| ID | Status | Response |
|---|---|---|
| NUM-02, MAT-11 | ADDRESSED | Clipped mass above 1e-6 of the population stops the scenario driver and is outside the support in calibration (logged). |
| MAT-10 | ADDRESSED | RK4 stability guard (fastest rate × dt > 2.5 stops) and non-finite-state stop, both tested. |
| MAT-13 | ADDRESSED | A capped run longer than one year is rejected (tested). |
| MAT-14 | ADDRESSED | Background starts are counted (`background_starts`) and costed apart (`cost_background_sgd`), tested. |
| COD-02 | ADDRESSED | A new test checks R's trapezoid incidence against the solver's fall in susceptibles in a closed population (agreement 1e-4). While writing it we found that three test lines read columns off by one (`1 + state_cols()`); they are fixed. This was the COD-01 hazard in practice. |
| COD-03 | ADDRESSED | The first simulation error per process is logged instead of silently becoming −Inf. |
| COD-01, COD-04, COD-06 | DEFERRED | Behaviour-preserving refactors are postponed until results are final, as the roadmap advises. |
| NUM-01 | ADDRESSED | Noted in the `sim.cpp` header and SI S4.4. |
| NUM-03 | DEFERRED | The step-size study is not repeated on tail draws. The guard now catches instability directly. |

### 4. Items not done, and what would close them

| Item | Issues | Why not now | What would close it |
|---|---|---|---|
| Injecting share among detainees; non-injecting J stratum | DAT-01, E4 | No route variable in SPS records | SPS admission offence or urine data |
| Back-cast heroin-era entry | STR-05, DAT-04 | Redesign of the 2015 reference | CNB series 1980s–2015 and a non-equilibrium start |
| π excluding foreigners and deaths | PAR-04, DAT-06, STR-12 | Stan re-estimation on record-level data | Nationality and death linkage in the extract |
| Full rebuild of all six prison targets | DAT-02 | Only the <20 numerator differs materially | Custodian confirmation of the screening extract |
| Diagnosed-status flag | STR-07 | Adds a state dimension | Screened-share bound reported instead |
| QALYs and downstream care costs | ECO-02 | Outside the present question | Singapore liver-care costs and utilities |
| Verified DAA net price | ECO-01 | Not public | MOH or hospital procurement data |
| Singapore injecting-route data | DAT-05, DAT-06 | Not in SPS records | CNB route-of-administration data by age |
| Survey authors on the 11,000 estimand | DAT-03 | Not contacted | Correspondence with Teo et al. |
| Ethics, funding, Park 2025 overlap, repository link | MS-05 | Author-only | Author |
| Code refactors; lockfile | COD-01/04/06, REP-03 | After results are final | renv snapshot at submission |
| Retrained greedy values | ECO-07 | Greedy is not in the main text | `cell_values.R` with de-duplicated θ |

### 5. Duplicates

CAL-01→DAT-01; CAL-02→STR-03; CAL-03, DAT-11→STR-05; PAR-01→MAT-08; PAR-04→UNC-02; DAT-07→CAL-04;
PAR-03→MAT-06; CAL-07→UNC-01; MS-07→STR-07; XA-05→SCN-01; DAT-08→ECO-01; XA-10→ECO-05; SI-04→MAT-07;
MS-11→UNC-05; COD-07→ECO-07; SCN-02→XA-01; SI-13→MAT-05; COD-05→STR-04; XA-11→CAL-09.

### 6. Where to find everything

- Code changes: `scripts/model/sim.cpp`, `scripts/calibration/{targets,likelihood,model_metrics}.R`,
  `scripts/scenarios_2026.R`, `scripts/decision_analysis.R`, `scripts/audit_response.R`, `data/calibration_targets.json`.
- Tests: `tests/integration/test_independent_rhs.R`, `tests/unit/{test_targets,test_decision}.R` (all 10 files pass).
- Runs: `logs/audit_refits_20261231.sh` (manifest in `logs/frozen_20261231_audit/MANIFEST.txt`, local).
- Outputs: `output/calibration/sens_<variant>/`, `output/scenarios_2026_<variant>[_j2019]/`, `output/scenarios_2026_audit/`.
- Documents: `docs/result/Manuscript.md`, `docs/result/Supplementary Information.md` (new S8).


---

# Appendix. Comment-to-issue map

| Issue | Reviewer comments (reviewer, round, ID) | Severity | Related issues |
|---|---|---|---|
| ISSUE-0001 | reviewer2 R1 STR-02 | P0 (conditional) |  |
| ISSUE-0002 | reviewer2 R1 STR-01 | P1 |  |
| ISSUE-0003 | reviewer2 R1 UNC-02; reviewer2 R1 PAR-04 | P1 |  |
| ISSUE-0004 | reviewer2 R1 DAT-01; reviewer2 R1 CAL-01 | P1 |  |
| ISSUE-0005 | reviewer2 R1 DAT-02 | P1 |  |
| ISSUE-0006 | reviewer2 R1 DAT-03 | P1 |  |
| ISSUE-0007 | reviewer2 R1 DAT-04 | P1 |  |
| ISSUE-0008 | reviewer2 R1 IDN-02 | P1 |  |
| ISSUE-0009 | reviewer2 R1 STR-03; reviewer2 R1 CAL-02 | P1 |  |
| ISSUE-0011 | reviewer2 R1 STR-05; reviewer2 R1 CAL-03; reviewer2 R1 DAT-11 | P1 |  |
| ISSUE-0012 | reviewer2 R1 MAT-08; reviewer2 R1 PAR-01 | P1 |  |
| ISSUE-0013 | reviewer2 R1 IDN-01 | P1 |  |
| ISSUE-0014 | reviewer2 R1 UNC-01; reviewer2 R1 CAL-07 | P1 |  |
| ISSUE-0015 | reviewer2 R1 XA-04 | P1 |  |
| ISSUE-0017 | reviewer2 R1 DAT-06 | P2 |  |
| ISSUE-0018 | reviewer2 R1 MS-06 | P2 |  |
| ISSUE-0019 | reviewer2 R1 SCN-05 | P2 |  |
| ISSUE-0020 | reviewer2 R1 CAL-04; reviewer2 R1 DAT-07 | P2 |  |
| ISSUE-0021 | reviewer2 R1 CAL-05 | P2 |  |
| ISSUE-0022 | reviewer2 R1 IDN-03 | P2 |  |
| ISSUE-0023 | reviewer2 R1 DAT-05 | P2 |  |
| ISSUE-0024 | reviewer2 R1 MAT-06; reviewer2 R1 PAR-03 | P2 |  |
| ISSUE-0025 | reviewer2 R1 MS-05 | P2 |  |
| ISSUE-0026 | reviewer2 R1 PAR-02 | P2 |  |
| ISSUE-0027 | reviewer2 R1 STR-06 | P2 |  |
| ISSUE-0028 | reviewer2 R1 CAL-08 | P2 |  |
| ISSUE-0029 | reviewer2 R1 ECO-04 | P2 |  |
| ISSUE-0030 | reviewer2 R1 UNC-03 | P2 |  |
| ISSUE-0031 | reviewer2 R1 UNC-04 | P2 |  |
| ISSUE-0032 | reviewer2 R1 SCN-01; reviewer2 R1 XA-05 | P2 |  |
| ISSUE-0033 | reviewer2 R1 SCN-06 | P2 |  |
| ISSUE-0034 | reviewer2 R1 STR-07; reviewer2 R1 MS-07 | P2 |  |
| ISSUE-0035 | reviewer2 R1 ECO-01; reviewer2 R1 DAT-08 | P2 |  |
| ISSUE-0036 | reviewer2 R1 ECO-02 | P2 |  |
| ISSUE-0037 | reviewer2 R1 ECO-03 | P2 |  |
| ISSUE-0038 | reviewer2 R1 ECO-05; reviewer2 R1 XA-10 | P2 |  |
| ISSUE-0039 | reviewer2 R1 SCN-03 | P2 |  |
| ISSUE-0040 | reviewer2 R1 SCN-10 | P2 |  |
| ISSUE-0041 | reviewer2 R1 XA-01; reviewer2 R1 SCN-02 | P2 |  |
| ISSUE-0042 | reviewer2 R1 XA-02 | P2 |  |
| ISSUE-0043 | reviewer2 R1 XA-03 | P2 |  |
| ISSUE-0044 | reviewer2 R1 REP-02 | P2 |  |
| ISSUE-0045 | reviewer2 R1 REP-03 | P2 |  |
| ISSUE-0046 | reviewer2 R1 REP-04 | P2 |  |
| ISSUE-0047 | reviewer2 R1 XA-07 | P2 |  |
| ISSUE-0048 | reviewer2 R1 MAT-01 | P2 |  |
| ISSUE-0049 | reviewer2 R1 MAT-02 | P2 |  |
| ISSUE-0050 | reviewer2 R1 MAT-03 | P2 |  |
| ISSUE-0051 | reviewer2 R1 PAR-06 | P2 |  |
| ISSUE-0052 | reviewer2 R1 STR-04; reviewer2 R1 COD-05 | P2 |  |
| ISSUE-0053 | reviewer2 R1 STR-08 | P2 |  |
| ISSUE-0054 | reviewer2 R1 PAR-05 | P3 |  |
| ISSUE-0055 | reviewer2 R1 STR-12 | P3 |  |
| ISSUE-0056 | reviewer2 R1 IDN-05 | P3 |  |
| ISSUE-0057 | reviewer2 R1 MS-12 | P3 |  |
| ISSUE-0058 | reviewer2 R1 ECO-08 | P3 |  |
| ISSUE-0059 | reviewer2 R1 MAT-12 | P3 |  |
| ISSUE-0060 | reviewer2 R1 MAT-07; reviewer2 R1 SI-04 | P3 |  |
| ISSUE-0061 | reviewer2 R1 MS-08 | P3 |  |
| ISSUE-0062 | reviewer2 R1 PAR-08 | P3 |  |
| ISSUE-0063 | reviewer2 R1 PAR-09 | P3 |  |
| ISSUE-0064 | reviewer2 R1 CAL-12 | P3 |  |
| ISSUE-0065 | reviewer2 R1 IDN-04 | P3 |  |
| ISSUE-0066 | reviewer2 R1 UNC-05; reviewer2 R1 MS-11 | P3 |  |
| ISSUE-0067 | reviewer2 R1 SCN-07 | P3 |  |
| ISSUE-0068 | reviewer2 R1 SCN-08 | P3 |  |
| ISSUE-0069 | reviewer2 R1 SCN-12 | P3 |  |
| ISSUE-0070 | reviewer2 R1 ECO-06 | P3 |  |
| ISSUE-0071 | reviewer2 R1 ECO-07; reviewer2 R1 COD-07 | P3 |  |
| ISSUE-0072 | reviewer2 R1 MS-18 | P3 |  |
| ISSUE-0073 | reviewer2 R1 SI-05 | P3 |  |
| ISSUE-0074 | reviewer2 R1 MS-09 | P3 |  |
| ISSUE-0075 | reviewer2 R1 MS-10 | P3 |  |
| ISSUE-0076 | reviewer2 R1 MS-13 | P3 |  |
| ISSUE-0077 | reviewer2 R1 MS-14 | P3 |  |
| ISSUE-0078 | reviewer2 R1 MS-15 | P3 |  |
| ISSUE-0079 | reviewer2 R1 MS-16 | P3 |  |
| ISSUE-0080 | reviewer2 R1 MS-17 | P3 |  |
| ISSUE-0081 | reviewer2 R1 MS-19 | P3 |  |
| ISSUE-0082 | reviewer2 R1 SCN-11 | P3 |  |
| ISSUE-0083 | reviewer2 R1 UNC-06 | P3 |  |
| ISSUE-0084 | reviewer2 R1 XA-06 | P3 |  |
| ISSUE-0085 | reviewer2 R1 REP-05 | P3 |  |
| ISSUE-0086 | reviewer2 R1 REP-06 | P3 |  |
| ISSUE-0087 | reviewer2 R1 REP-07 | P3 |  |
| ISSUE-0088 | reviewer2 R1 XA-08 | P3 |  |
| ISSUE-0089 | reviewer2 R1 XA-12 | P3 |  |
| ISSUE-0090 | reviewer2 R1 CAL-11 | P3 |  |
| ISSUE-0091 | reviewer2 R1 DAT-10 | P3 |  |
| ISSUE-0092 | reviewer2 R1 MAT-04 | P3 |  |
| ISSUE-0093 | reviewer2 R1 MAT-05; reviewer2 R1 SI-13 | P3 |  |
| ISSUE-0094 | reviewer2 R1 MAT-09 | P3 |  |
| ISSUE-0095 | reviewer2 R1 MAT-15 | P3 |  |
| ISSUE-0096 | reviewer2 R1 SCN-09 | P3 |  |
| ISSUE-0097 | reviewer2 R1 SI-02 | P3 |  |
| ISSUE-0098 | reviewer2 R1 SI-03 | P3 |  |
| ISSUE-0099 | reviewer2 R1 SI-16 | P3 |  |
| ISSUE-0100 | reviewer2 R1 XA-09 | P3 |  |
| ISSUE-0101 | reviewer2 R1 XA-13 | P3 |  |
| ISSUE-0102 | reviewer2 R1 DAT-09 | P3 |  |
| ISSUE-0103 | reviewer2 R1 PAR-07 | P3 |  |
| ISSUE-0104 | reviewer2 R1 STR-09 | P3 |  |
| ISSUE-0105 | reviewer2 R1 STR-10 | P3 |  |
| ISSUE-0106 | reviewer2 R1 STR-11 | P3 |  |
| ISSUE-0107 | reviewer2 R1 CAL-06 | P3 |  |
| ISSUE-0108 | reviewer2 R1 CAL-09; reviewer2 R1 XA-11 | P3 |  |
| ISSUE-0109 | reviewer2 R1 CAL-10 | P3 |  |
| ISSUE-0110 | reviewer2 R1 COD-01 | P3 |  |
| ISSUE-0111 | reviewer2 R1 COD-02 | P3 |  |
| ISSUE-0112 | reviewer2 R1 COD-03 | P3 |  |
| ISSUE-0113 | reviewer2 R1 COD-04 | P3 |  |
| ISSUE-0114 | reviewer2 R1 COD-06 | P3 |  |
| ISSUE-0115 | reviewer2 R1 MAT-10 | P3 |  |
| ISSUE-0116 | reviewer2 R1 MAT-11 | P3 |  |
| ISSUE-0117 | reviewer2 R1 MAT-13 | P3 |  |
| ISSUE-0118 | reviewer2 R1 MAT-14 | P3 |  |
| ISSUE-0119 | reviewer2 R1 NUM-01 | P3 |  |
| ISSUE-0120 | reviewer2 R1 NUM-02 | P3 |  |
| ISSUE-0121 | reviewer2 R1 NUM-03 | P3 |  |
| ISSUE-0122 | reviewer1 R1 P1-1 | P1 | ISSUE-0001, ISSUE-0009 |
| ISSUE-0123 | reviewer1 R1 P1-2; reviewer1 R2 R2-1; external R1 M1 | P1 |  |
| ISSUE-0124 | reviewer1 R1 P1-3; external R1 M2; external R1 M3 | P1 | ISSUE-0004, ISSUE-0006, ISSUE-0007, ISSUE-0008, ISSUE-0009, ISSUE-0003 |
| ISSUE-0125 | reviewer1 R1 P1-4; external R1 M5 | P1 |  |
| ISSUE-0126 | reviewer1 R1 P1-5; external R1 M7 | P1 | ISSUE-0012, ISSUE-0014 |
| ISSUE-0127 | reviewer1 R1 P1-6; reviewer1 R2 R2-6 | P1 |  |
| ISSUE-0128 | reviewer1 R1 P1-7 | P1 |  |
| ISSUE-0129 | reviewer1 R1 P1-8; external R1 M6; reviewer2 R1 SCN-04 | P1 |  |
| ISSUE-0130 | reviewer1 R1 P2-1 | P2 |  |
| ISSUE-0131 | reviewer1 R1 P2-2 | P2 |  |
| ISSUE-0132 | reviewer1 R1 P2-3 | P2 |  |
| ISSUE-0133 | reviewer1 R1 P2-4 | P2 |  |
| ISSUE-0134 | reviewer1 R1 P2-5 | P2 |  |
| ISSUE-0135 | reviewer1 R1 P2-6 | P2 |  |
| ISSUE-0136 | reviewer1 R1 P2-7 | P2 |  |
| ISSUE-0137 | reviewer1 R1 P2-8; external R1 M8 | P2 |  |
| ISSUE-0138 | reviewer1 R1 P2-9; reviewer2 R1 REP-01 | P2 |  |
| ISSUE-0139 | reviewer1 R1 P2-10 | P2 |  |
| ISSUE-0140 | reviewer1 R1 P2-11 | P2 |  |
| ISSUE-0141 | reviewer1 R1 P2-12 | P2 |  |
| ISSUE-0142 | reviewer1 R1 P2-13; reviewer1 R2 R2-8 | P2 |  |
| ISSUE-0143 | reviewer1 R1 P2-14 | P2 |  |
| ISSUE-0144 | reviewer1 R1 P3 (all) | P3 |  |
| ISSUE-0145 | reviewer1 R2 R2-2 | P1 | ISSUE-0125, ISSUE-0129 |
| ISSUE-0146 | reviewer1 R2 R2-3 | P1 | ISSUE-0129 |
| ISSUE-0147 | reviewer1 R2 R2-4 | P2 | ISSUE-0122 |
| ISSUE-0148 | reviewer1 R2 R2-5 | P2 | ISSUE-0124, ISSUE-0141 |
| ISSUE-0149 | reviewer1 R2 R2-7 | P2 |  |
| ISSUE-0150 | reviewer1 R2 R2-9 | P3 |  |
| ISSUE-0151 | external R1 M4 | major | ISSUE-0014 |
