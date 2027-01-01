# Response to the adversarial reviews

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

## Summary of the new analyses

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

## Review 1 (`docs/critical_review.md`)

### M1. At 5,000 and 8,000 appointments the contrast measures discarded capacity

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

### M2. The model cannot reproduce the prison, and the antibody targets use the wrong denominator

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

### M3. The population scale is an interpretive choice, and the 70% "finding" is structural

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

### M4. Intervals and target probabilities are overconfident

**Agreed. Partly addressed.**
- Intervals are relabelled throughout as covering only the 13 calibrated parameters.
- The Methods list the fixed inputs.
- Attainment is reported in whole percentages, and Monte Carlo standard errors are given (≤ 1.1 points).
- The Discussion says the shares of projections meeting benchmarks are not probabilities of meeting the
  WHO targets.

**Not done:** we have not merged a probabilistic analysis over the natural-history inputs (the
`psa/seeds-100` branch). The one-way runs in Table S13 cover the inputs both reviews named.

**Status:** PARTIALLY_ADDRESSED. The probabilistic analysis over natural-history inputs is DEFERRED.

### M5. Prison treatment is near 100%, and the abstract's main history is the counterfactual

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

### M6. The counterfactual has no HCV care outside the programmes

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

### M7. Liver-death outcomes rest on immediate observational effects of cure on HCC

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

### M8. The policy lever has no operational counterpart

**Agreed.** The Methods now describe the split between people still injecting and people who stopped as an
analytical device, with 100% attendance. The Discussion names possible delivery mechanisms
(records-based recall, Educate Test Treat throughput) and says allocation matters only if unused
appointments cannot be moved.

**Not done:** we did not model attendance below 100%.

**Status:** PARTIALLY_ADDRESSED. Attendance below 100% is DEFERRED.

### Moderate issues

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

### §5 Code, tests and reproducibility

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

### §6 Manuscript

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

## Review 2 (`adversarial_review.md`)

### P1: major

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

### P2: moderate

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

### P3: minor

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

### H. Missing analyses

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

## Items still open for the author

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
