# Integrated response to reviewers: revision for review round 4

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study".
**Revised materials:** `docs/result/Manuscript.md`, `docs/result/Supplementary Information.md` and their PDF/Word builds; code under `scripts/`; outputs under `output/`. Snapshot: the round-4 baseline commit on `review/liver-deaths-recalibration` (hash in `review/rounds/round_004/round_manifest.json`), based on `fc9e8cf`.
**Compiled by:** review_coordinator, 1 Jan 2027, from the round-3 rebuttal letters of `rebuttal_reviewer1` and `rebuttal_reviewer2`. The coordinator added no scientific claim. Parts A and B are the two source letters, verbatim, with headings demoted one level.

## Reviewer naming

| This letter | Review answered | Answered in |
|---|---|---|
| Reviewer 1 (scientific), round 3 | `review/rounds/round_003/reviewer1_feedback.md` (R3-1 to R3-9 and carried items) | Part A |
| Reviewer 2 (technical), round 3 | `review/rounds/round_003/reviewer2_feedback.md` and `reviewer2_issue_status.csv` (V2-01 to V2-15 and residual round-1 items) | Part B, with the items that touch reviewer 1's text answered in Part A |

## Overview of substantive revisions

1. **Reference case on every posterior (V2-01, STR-01, STR-02).** The reference case was run on all 12 refit posteriors (500 draws each) and on the PSA (1,000 draws), 26 runs with every draw valid (`logs/ref_case_20270101.sh`; `output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`; SI S8.4).
2. **One headline claim was corrected.** Reaching both benchmarks in about 95% of projections at 5,000 appointments holds only in the main fit: 1,899/2,000 (95.0%, MCSE 0.5). Across the refits it is 36.2% (181/500, 10-year careers) to 100%, and it is 76.4% (764/1,000) in the PSA. The liver-death benchmark is always the one that fails. At 8,000 it is at least 93.8% (469/500) in every refit and 95.5% (955/1,000) in the PSA. The Abstract, Conclusions, Results and Discussion ¶1 now say "above about 5,000 in the main fit and above about 8,000 under every structural alternative".
3. **What held in every posterior.** The direction of the trade-off at 1,000 appointments holds everywhere: both 95% intervals exclude zero. The ratio of ratios is 0.90–1.02 and every interval includes 1. Γ is positive everywhere (5.8–14.1). The Discussion gives Γ as 6–13 points with the ω condition.
4. **Absolute liver deaths (V2-02, MAT-08).** These counts are now qualified. The main fit gives 3.7 (3.0–4.5) liver deaths averted over 2026–2030, against about a third fewer with the liver or revised refits. The refit range is 1.5–4.2.
5. **Text (R3-1 to R3-8, V2-03 to V2-15).** Other changes in this round:
   - horizons now match;
   - the paper now leads with the ratio of ratios;
   - the convergence caveat for the R-hat 1.010–1.013 refits is added;
   - repeated text is removed;
   - the step-function note is added;
   - the P3 corrections are made.

   The stale `refit_summary.csv` (R3-9) was regenerated with no number changes.

## Validation performed for this revision

See `review/rounds/round_003/validation_report.md`. In short:
- The coordinator reran all 10 test files: 320 checks, 0 failures.
- The V2-01 batch ended with `REF_CASE_DONE` and no failed steps.
- The coordinator checked the S8.4 attainment counts against `reference_case_attainment.csv`.
- No placeholders remain in either letter or in the Manuscript or SI.
- The PDF and Word builds are newer than their sources.
- Where the two letters overlap, their statuses agree.

## Remaining limitations and open items (stated, not resolved)

- **Author-only items (BLOCKED):**
  - the `[VERIFY]` markers and declarations (ISSUE-0142);
  - disclosure of overlap with the Park 2025 preprint (ISSUE-0128);
  - tagging the snapshot and the replay log (ISSUE-0127);
  - data the author or a custodian must supply (ISSUE-0006, ISSUE-0009, ISSUE-0079, ISSUE-0044).
- **Convergence (R3-4, ISSUE-0141):** the cess10, cess20 and revised refits are still at R-hat 1.010–1.013. The caveat is added, but the long-chain rerun is DEFERRED.
- **Partly addressed:** ISSUE-0004, ISSUE-0167, ISSUE-0103, ISSUE-0059 and ISSUE-0088. Part B gives what remains for each.
- **Deferred or kept with reasons:** these are listed item by item in Part B, §4.
- **Attainment at 5,000 appointments is model-dependent.** The paper now says so. No structural alternative is preferred over the main fit.

## Cross-references for overlapping comments

| Reviewer 2 item | Also raised by / answered with | Where |
|---|---|---|
| V2-02 / MAT-08 (ISSUE-0160, ISSUE-0012) | Text answered with reviewer 1's text changes; numbers from rebuttal_reviewer2 | Part A "Reviewer 2 items"; Part B §1–2 |
| STR-02 residual (ISSUE-0001) | Reviewer 1 Discussion ¶1 wording | Part A; Part B §2 |
| V2-07, V2-11 (ISSUE-0165, ISSUE-0169) | Reviewer 1 text | Part A |
| V2-14 (ISSUE-0173) | Same issue as R3-6 | Part A R3-6 |
| R3-5, R3-9 (ISSUE-0155, ISSUE-0158) | Implemented by rebuttal_reviewer2 | Part A (status), Part B §3 |
| P2-13 / MS-05 (ISSUE-0142) | Both reviewers | Part A carried items; Part B §2 |


# Part A. Response to round 3: Reviewer 1 (`rebuttal_reviewer1.md`)

## Response to Reviewer 1, round 3

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"

**Review answered:** `review/rounds/round_003/reviewer1_feedback.md` (snapshot `fc9e8cf`), items R3-1 to R3-9 and the
carried items. Two items of Reviewer 2 that touch the same text are also answered here: V2-02 (with MAT-08) and the
STR-02 residual, together with the P3 items V2-07, V2-11 and V2-14.

**State of the revision:** the uncommitted working tree on `review/liver-deaths-recalibration`, based on `fc9e8cf`.
Numbers for the refits in the reference case come from rebuttal_reviewer2's run `logs/ref_case_20270101.sh`
(`output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`, SI S8.4).

Each item gives our assessment, the response, the changes with their file and section, the evidence, any remaining
limitation and a status: ADDRESSED, PARTIALLY_ADDRESSED, JUSTIFIED_NO_CHANGE, DEFERRED, BLOCKED (needs the author) or
UNRESOLVED. ISSUE IDs are from `review/issue_registry.json`.

We thank the reviewer for reproducing every number again, and for the tables in §4 that made the fixes quick to check.
All four P2 points were right. Our independent recomputation from the draw files reproduces §4.2 to §4.4 exactly,
including every ratio of ratios in §4.3, and adds four more refits (cprior 0.98, jcount 0.98, disp 0.95, and hospital
care at 25% and 75%, both 0.94).

---

### R3-1. Attainment in the reference case depends only on the liver-death benchmark (ISSUE-0152)

**Assessment.** Agreed. In the reference case prison treatment alone meets the acquisition benchmark in 83% of
projections, and every allocation of 2,000 or more appointments in at least 99% (we checked F25, F50 and F75, with and
without reassignment). Joint attainment is therefore the liver-death benchmark, which the paper itself says penalises
survival under hospital care.

**Response.** We took option (a). Reference-case attainment no longer appears in the Abstract, the Conclusions or the
reference-case Results as evidence about allocation. The ≥5,000 conclusion now rests on the contrasts, computed with
both allocations reassigned:

| Reference case, 25% − 75% for F, both reassigned | Acquisition decline (pp) | Liver-death decline (pp) |
|---|---|---|
| 5,000 appointments | 0.0 (−0.9 to 0.0) | 0.0 (0.0 to 1.5) |
| 8,000 appointments | 0.0 (0.0 to 0.0); largest 0.7 | 0.0 (0.0 to 0.0); largest 0.9 |

The reviewer's suggested sentence checks out against the outputs in the slightly stronger form "changed neither
decline by more than 1.5 points in 95% of projections". That statement holds for the main fit only. On the refitted posteriors
(V2-01, SI S8.4) the 5,000 reassigned contrasts stayed within 1.5 points at both 95% bounds in every fit except those in
which more people resumed injecting: after stopping (return at 0.032 and 0.10 a year) or after release (π = 0.85).
There the medians were −2.3, −3.3 and −2.0 points for acquisitions (lower bounds down to −7.2) and 1.6, 0.5 and 1.9
for liver deaths. At 8,000 every median was within 0.5 points. Joint attainment at 5,000 also fell to 36–100% across
refits (76% in the PSA), mostly as a capacity limit that was the same for every allocation, against 94–100% (96%) at
8,000. The Abstract now says "in 95% of main-fit projections" and adds the refit qualification. The Conclusions say
"above about 5,000 appointments a year in the main fit and above about 8,000 under every structural alternative".
The reference-case Results give the refit range, and the no-care attainment sentence (Table S10) is labelled as the
main fit, with the refit range beside it.

**Changes.**
- **Abstract, Results:** the attainment sentence and its "77% at 5,000" clause are replaced by the contrast sentence.
  A new sentence says that with hospital care the 2030 liver-death benchmark alone decided joint attainment.
- **Abstract, Conclusions:** the ≥5,000 statement is kept, because it now follows from the contrasts. We added "so
  cumulative deaths are the better measure" to the benchmark sentence.
- **Results, reference-case paragraph:** the attainment shares are replaced by the contrasts. The paragraph now says
  which benchmark binds (83% and ≥99% for acquisitions), and that we compare allocations in the reference case by
  contrasts, not shares. The shares stay in Table S13, labelled as given for completeness.

**Remaining limitation.** We did not re-base the liver-death benchmark to a comparator with hospital care (option b).
That would be a new benchmark, not the WHO proxy, and the contrasts answer the allocation question without it.

**Status:** ADDRESSED.

### R3-2. Matched horizons (ISSUE-0153)

**Assessment.** Agreed. The Abstract and Results set 38 acquisitions over 2026–2030 beside 39 liver deaths over
2026–2050, which is the comparison we declined to make in round 2 (R2-4).

**Response and changes.** Both outcomes are now given on both horizons, in the Abstract and in the reference-case
Results paragraph: 38 (23–69) more acquisitions and 3.7 (3.0–4.5) fewer liver deaths over 2026–2030, and 60 (30–153)
and 39 (28–51) over 2026–2050. We recomputed these from `output/scenarios_2026_bgcare/p050_j2019/scenario_cumulative_draws.csv`
(paired by seed and draw): 37.8, 3.7, 59.7 and 38.5.

**Status:** ADDRESSED.

### R3-3. Lead with the stable ratio of ratios (ISSUE-0154)

**Assessment.** Agreed. This is the more accurate and the stronger statement. Across every refit the ratio of ratios
at 1,000 appointments is 0.90–1.02, while Γ moves from 7.1 to 14.5 points with the acquisition reduction that prison
treatment alone achieves (76.6% to 87.3% in 2019).

| Fit | Ratio of ratios | Γ (pp) | Prison only, 2019 (%) |
|---|---|---|---|
| Main | 0.94 (0.83–1.05) | 13.3 | 84.4 |
| π 0.60 / 0.85 | 0.96 (0.86–1.04) / 1.02 (0.91–1.06) | 7.2 / 12.9 | 77.0 / 84.1 |
| Cessation 10 y / 20 y | 0.96 (0.87–1.04) / 0.92 (0.84–1.02) | 7.1 / 10.3 | 76.6 / 81.5 |
| Revised / liver | 0.90 (0.82–1.02) / 0.91 (0.79–1.05) | 10.1 / 13.1 | 83.2 / 87.3 |
| Wide c prior / prison stock / weaker data | 0.98 / 0.98 / 0.95 | 14.5 / 13.7 / 13.4 | 81.0 / 84.0 / 84.0 |
| Hospital care 25% / 50% / 75% | 0.94 / 0.94 / 0.94 | 13.0 / 12.8 / 12.7 | 84.8 / 85.1 / 85.3 |

**Changes.**
- **Discussion ¶5 (π):** the sentence "its size, and the narrowing attributed to prison treatment, did not" is replaced
  by the reviewer's wording, with the π ratios 0.96 and 1.02 and the range for the other refits, now 0.90–1.01 with the return-to-injecting refits
  (0.97 and 1.01 in the reference case, S8.4).
- **Discussion ¶7 (cessation):** the ratio of ratios at a ten-year career, 0.96 (0.87–1.04), is added next to Γ 7.1.
  "The effect of the prison history" becomes "the additive effect".
- **Discussion ¶1:** see STR-02 below.
- **Abstract:** the ratio of ratios now opens the prison-history sentence, with "0.90–1.02 in every structural
  alternative we refitted". The Conclusions add "The proportional effect of allocation does not depend on when prison
  treatment began".
- **Table S12:** new column "Ratio of ratios" for every assumption run under both histories, with a note defining it. It is computed in `docs/result/review.py` for each history pair, paired by seed and draw, and rendered by `build.py`. The values match `output/scenarios_2026_audit/refit_summary.csv` (`ratio_of_ratios_S1000_acq`, added by rebuttal_reviewer2) exactly. The PSA row gives 0.94 (0.82–1.08). rebuttal_reviewer2's S8 text cites the column.

**Status:** ADDRESSED.

### R3-4. Convergence caveat for the cessation and revised refits (ISSUE-0141, carried P2-12)

**Assessment.** Agreed. The Discussion quoted these refits quantitatively without the caveat we had applied to the
π refits.

**Response.** We added the caveat rather than rerunning. The rerun would take about 6–8 hours a fit, and
rebuttal_reviewer2's reference-case runs on the same posteriors (V2-01) had first call on the cores this round.

**Changes.** Discussion ¶7, after the ten-year-career result: "These cessation refits, and the combined refit below,
used shorter chains than the main fit (largest R-hat 1.010–1.013; S3.3), so their intervals are approximate." The
sentence about the prison history now says "additive effect", and the ratio of ratios, which is stable, is reported
beside Γ.

**Remaining limitation.** Rerunning cess10, cess20 and revised at main chain length remains preferable. It is listed
as the first item the authors can run before submission.

**Status:** PARTIALLY_ADDRESSED (caveat added; rerun DEFERRED).

### R3-5. S7 sentence cut off; cite `fc9e8cf` (ISSUE-0155)

SI S7 is rebuttal_reviewer2's section under the agreed file ownership, and it answers this item in its own letter
(`rebuttal_reviewer2.md`). The cut-off sentence was ours, added in round 2; we have passed the reviewer's wording to
that session.

**Status:** ADDRESSED (by rebuttal_reviewer2). rebuttal_reviewer2 confirmed the sentence is complete in the source. It checked the
PDF and Word renderings, wrote the folder names out in full, and added the `fc9e8cf` citation to S7.

### R3-6. Discussion ¶1 says the same thing twice (ISSUE-0173, with V2-14)

**Changes.** We deleted the first of the two sentences ("Once capacity exceeded … could not be moved"). The remaining
sentence now gives the reference-case figure first: "3.7 (3.0–4.5) over 2026–2030 at 1,000 appointments in the
reference case, and 6.7 (5.5–8.1) without hospital care."

**Status:** ADDRESSED.

### R3-7. "18.1 points" appears only in the Abstract (ISSUE-0156)

**Changes.** The hospital-care sentence of the Discussion (¶8) now gives the acquisition contrasts: "while the
acquisition contrasts were almost unchanged, at 18.1 points (13.4–25.1) and 5.2 points (3.3–10.8) (Table S13)". The
Abstract keeps 18.1, labelled "with a 2026 prison start", in the reference configuration.

**Status:** ADDRESSED.

### R3-8. Shares behave as a step function when intervals are narrow (ISSUE-0157)

**Assessment.** Agreed. With a 2026 start and screening of everyone eligible, the 2030 liver-death decline has a
posterior spread of about 1.5 points, so the share above 65% flips with the hospital-care rate.

**Changes.**
- **Discussion ¶8:** the sentence "98% … at 25%; at 75%, none did" is replaced by the medians, 66.3% (65.2–66.6),
  61.7% (60.7–62.1) and 58.4% (57.5–58.8). It adds that the share moved from 98% to none because the spread is only
  about 1.5 points, and that the medians and their distance from the threshold are the informative quantities.
- **Methods, outcomes paragraph:** "Because the posterior spread of a 2030 reduction can be narrow, shares near 0% or
  100% can flip with small changes in a fixed input, so where that happens we also report the median reduction and its
  distance from the threshold."

**Status:** ADDRESSED.

### R3-9. `refit_summary.csv` from the pre-fix `audit_response.R` (ISSUE-0158)

This is rebuttal_reviewer2's output and script. It regenerated the file at the current code and reports the result
in its letter. rebuttal_reviewer2 reran `audit_response.R` at `fc9e8cf`. All nine outputs were
reproduced byte for byte, and no number in the text changed. Since then `refit_summary.csv` and `run_summary.csv` have gained
only the `ratio_of_ratios_S1000_acq` column and the formerly empty 2019 cells of the return-to-injecting rows. rebuttal_reviewer2 compared
them cell by cell against `fc9e8cf` and found no other change.

**Status:** ADDRESSED (by rebuttal_reviewer2).

---

### Reviewer 2 items on the same text

#### V2-02 / MAT-08. Absolute liver-death counts come from the main fit (ISSUE-0160, ISSUE-0012)

**Assessment.** Agreed. The cumulative liver-death counts came from the main fit. The refits with
different liver-progression inputs avert about a third fewer.

| Reference case, 1,000 appointments, F25 vs F75 | Liver deaths averted, 2026–2030 | 2026–2050 |
|---|---|---|
| Main | 3.7 (3.0–4.5) | 38.5 (28.3–51.4) |
| Liver progression refit | 2.3 (1.9–2.8) | 27.7 (19.4–36.7) |
| Revised targets refit | 2.3 (1.4–3.0) | 26.5 (11.1–35.3) |
| PSA | 3.2 (1.5–5.6) | 37.0 (15.8–62.2) |
| Range over all 12 refits | 1.5 (return 0.10) – 4.2 (cess 20 y) | 7.3 (return 0.10) – 45.8 (prison stock) |

**Changes.**
- **Abstract, Results:** after the cumulative counts, "with alternative liver-progression inputs the liver deaths
  averted were about a third fewer. The direction of this trade-off held in every refitted structural alternative."
- **Results, reference-case paragraph:** a new sentence gives, for every refit and the PSA, the medians of both 1,000
  contrasts (acquisitions 3.0–6.5 points, liver deaths 0.6–5.3, all 95% intervals excluding zero) and the liver deaths
  averted (1.5–4.2 over 2026–2030, 7–46 over 2026–2050, 2.3 and 27–28 with the liver or revised inputs), citing S8.4.
- **Discussion ¶1:** the closing figure now adds "(1.5–4.2 across refits)".

**Status:** ADDRESSED.

#### STR-02 residual. Discussion ¶1 "about 13 points" without its condition (ISSUE-0001, with UNC-02, ISSUE-0003)

**Changes.** Discussion ¶1 now reads: "earlier prison treatment narrowed the difference in prevention between
allocations by 13 percentage points at 1,000 annual appointments in the main fit, and by 6–13 points when people could
stop injecting without imprisonment, fewer resumed injecting after release, or people who had stopped later resumed (S8.4);
on a ratio scale the effect of
allocation was the same under both histories in every alternative." The condition is now in the lead sentence. The range
was 7–13 in round 2. With the reference-case refits (cess10 6.9, π 0.60 7.0, return at 0.10 a year 5.8; S8.4) it is
now 6–13.

**Status:** ADDRESSED.

#### V2-07. Contradiction in the note to Tables S9–S10 (ISSUE-0165)

**Changes.** The SI note now reads "Reassignment leaves the 25% rows unchanged at 600 appointments, leaves their medians
and intervals unchanged at 1,000–2,000 appointments, and changes them by less than 0.6 points at 5,000–8,000". We
checked the ledger: the 1,000 and 2,000 F25 medians and intervals are identical with and without reassignment, under
both histories.

**Status:** ADDRESSED.

#### V2-11. The X share is not set by π alone (ISSUE-0169)

**Changes.** Discussion ¶2: the share "is set mainly by the assumed proportion who stop injecting, and also by
mortality, liver progression and cessation outside prison (S3.4, S8.1), rather than estimated from the data."

**Status:** ADDRESSED.

---

### Carried items

| Item | ISSUE | Status |
|---|---|---|
| P1-6 / R2-6 provenance | ISSUE-0127 | Snapshot `fc9e8cf` now exists, and S7 cites it (R3-5, rebuttal_reviewer2). The tag and the replay log need the author: BLOCKED. |
| P1-7 / R2-8 Park 2025 overlap | ISSUE-0128 | BLOCKED (author). |
| P2-13 `[VERIFY]` markers and declarations | ISSUE-0142 | BLOCKED (author). 8 markers remain in the Manuscript, on 7 lines, unchanged from `fc9e8cf`; counting lines gives the reviewer's 7. 5 remain in the SI, down from 6: rebuttal_reviewer2 resolved the "pilot return rate" marker in S3.4 by documenting its source, a maximum-likelihood estimate from the re-imprisonment records (S2.2). |

### Verification

Final build and tests, 1 January 2027, after all edits from both rebuttal sessions:
- `python3 -B docs/result/review.py && python3 -B docs/result/build.py`: exit 0. The ledger, the SI tables (Table S12
  with the ratio-of-ratios column, including the return-to-injecting rows, 0.97 and 1.01) and the PDF and Word outputs were regenerated.
- `Rscript scripts/run_tests.R --scope all`: all 10 test files passed, 320 checks, 0 failures.
- Every number added this round was checked against the draw files or against
  `output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`.
- Nothing was committed.

# Part B. Response to round 3: Reviewer 2 (`rebuttal_reviewer2.md`)

## Response to Reviewer 2, round 3 (technical)

**Task:** T-R4-RB2. **Answers:** `review/rounds/round_003/reviewer2_feedback.md` and `reviewer2_issue_status.csv`.
**Starting snapshot:** `fc9e8cf`. **Date:** 1 January 2027.

Thank you for the second review, and for reproducing the refit, PSA and frontier numbers from the saved draws. We took your
verdict as the agenda. We ran the reference case on every refit posterior and on the PSA (V2-01), corrected the letter
claims you found unsupported (V2-12), and made the P3 corrections. The Abstract, reference-case Results and Discussion ¶1,
¶5 and ¶6 are reviewer 1's text in this round (`rebuttal_reviewer1.md`). We supplied the numbers for those paragraphs and
say below where each is answered.

Status vocabulary: **ADDRESSED** (changed or run, with the evidence named); **PARTIALLY_ADDRESSED** (part done, the rest
stated); **JUSTIFIED_NO_CHANGE** (current choice kept, with the reason); **DEFERRED** (not done in this round, with what
would close it); **BLOCKED** (needs data or a decision only the author or a data custodian can supply); **UNRESOLVED**.

### 1. The reference case on the refit and PSA posteriors (V2-01; STR-01 and STR-02 folded in)

We ran the reference case (prison treatment from 2019, hospital care at 0.5 from 2018, spare appointments reassigned) on all 12 refit posteriors, 500 draws each, and on the probabilistic analysis (PSA), 1,000 draws. Each was repeated with a 2026 prison start, giving Γ and the ratio of ratios. We also added the 2019-history runs for the two return-to-injecting refits (ω = 0.032 and 0.10 a year) that were missing from `refit_summary.csv` (STR-01). The batch ran from a frozen copy (`logs/ref_case_20270101.sh`; manifest `logs/frozen_20270101_ref/MANIFEST.txt`, differences from `fc9e8cf` listed). All 26 runs had every draw valid. Summaries are in `output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`, written by `scripts/audit_response.R`, which reproduces the main-fit Abstract numbers exactly. The new SI section S8.4 reports them. Attainment is given as draws out of N with Monte Carlo SE, as you asked.

**What holds.**
- *Direction of the trade-off at 1,000 appointments.* It holds in every posterior: both 95% intervals exclude zero in all 12 refits and in the PSA.
  - Acquisitions: −3.0 (−5.4 to −2.0) at ω = 0.10 to −6.5 (−18.0 to −3.6) with the dispersed *c* prior. Main fit −5.2 (−10.8 to −3.3); PSA −5.6 (−11.8 to −2.5).
  - Liver deaths: +0.6 (0.4–0.8) at ω = 0.10 to +5.3 (3.8–6.3) with the revised liver chain. Main fit +3.2; PSA +3.6.
- *Ratio of ratios.* It stays near 1 in every posterior: 0.90–1.02 across the 12 refits, with 0.97 (0.90–1.03) and 1.01 (0.97–1.05) for the return-to-injecting refits, and 0.94 (0.82–1.08) in the PSA. Every interval includes 1.
- *Earlier prison treatment narrows the contrast in every posterior.* Γ is positive throughout. It is 12.8 (9.0–15.0) in the main fit, 5.8 (3.6–8.3) at ω = 0.10, 6.9 with 10-year careers, 7.0 at π = 0.60, 9.3 at ω = 0.032, 10.0 with 20-year careers or the revised chain, 12.4–14.1 in the others, and 12.8 (6.8–16.5) in the PSA.
- *Return to injecting (STR-01).* This was the one mechanism you flagged as able to reverse the reference-case conclusion, because screening X can then prevent infection. The contrast at 1,000 keeps its sign but shrinks: at ω = 0.10 the liver-death gain is a fifth of the main fit's. Prioritising people still injecting still prevents more infections.

**What does not hold, and what we changed.**
- *"Allocation matters little above about 5,000 appointments" is a main-fit statement.*
  - At 5,000 with reassignment, the allocation contrast stays a few points wide with return to injecting or π = 0.85. Acquisitions: −2.3 (−6.8 to −0.5) at ω = 0.032, −3.3 (−7.2 to −0.3) at ω = 0.10 and −2.0 (−5.0 to −0.5) at π = 0.85. The liver-death upper bound is 3.7 to 4.0, and 3.1 in the PSA.
  - At 8,000 every median is within 0.5 points.
- *The 95% joint attainment at 5,000 is fragile, as your V2-01 suspected.*
  - The main-fit minimum over allocations is 1,899/2,000 (95.0%, MCSE 0.5).
  - Across the refits it is 181/500 (36.2%, MCSE 2.1) with 10-year careers, 331–392/500 (66–78%) for `jcount`, the liver and revised chains, 20-year careers and π = 0.60, 456/500 (91.2%) for dispersion, 479/500 (95.8%) for the *c* prior, and 499–500/500 with return to injecting or π = 0.85. The PSA gives 764/1,000 (76.4%, MCSE 1.3).
  - The shortfall is always the 2030 liver-death benchmark: acquisitions pass in at least 96% of draws from 2,000 appointments in every posterior.
  - In four refits attainment at 5,000 is identical across allocations, so it reflects capacity, not allocation.
  - At 8,000 the minimum is 469/500 (93.8%, MCSE 1.1) with 10-year careers, at least 98.2% in the other refits, and 955/1,000 (95.5%, MCSE 0.7) in the PSA.
- *Absolute liver-death counts (V2-02).*
  - Over 2026–2030 the transfer averts 3.7 (3.0–4.5) liver deaths in the main fit, against 2.3 (1.9–2.8) with the liver refit and 2.3 (1.4–3.0) with the revised refit.
  - Over 2026–2050: 38.5 (28.3–51.4), 27.7 and 26.5.
  - Across all refits: 1.5–4.2 over 2026–2030 and 7.3–45.8 over 2026–2050.

We sent these numbers and draft wording to reviewer 1, who owns the Abstract, reference-case Results and Discussion ¶1 in this round. Reviewer 1 adopted the following wording (`rebuttal_reviewer1.md`):
- The Abstract's 5,000-appointment sentence now says it holds "in 95% of main-fit projections". Where more people resumed injecting, allocation still changed the declines by about 2 points (up to 7 at the 95% bounds). At 8,000 the medians differed by less than 0.5 points in every refit.
- The Abstract adds that the liver deaths averted were about a third fewer with alternative liver-progression inputs, and that the direction of the trade-off held in every refitted alternative.
- The Conclusions now read "allocation matters little above about 5,000 appointments a year in the main fit and above about 8,000 under every structural alternative".
- The sentence in Results on reaching both benchmarks with prison treatment from 2019 is qualified as a main-fit result and cites the refit and PSA attainment (36–100% and 76% at 5,000; 94–100% and 96% at 8,000).
- The reference-case Results paragraph gives the refit ranges.
- Discussion ¶1 gives 6–13 points and the refit range of liver deaths averted.

Table S12 now also shows the ratio of ratios for the return-to-injecting refits: 0.97 (0.90–1.03) and 1.01 (0.97–1.05).

### 2. Substantive (P2) items

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0159 | V2-01 | ADDRESSED | See §1. |
| ISSUE-0002 | STR-01 | ADDRESSED | The two return-to-injecting refits now have 2019-history runs in both the Table S12 configuration (`scenarios_2026_relapse032_j2019`, `relapse10_j2019`) and the reference case (`_ref`, `_bg`). The reference-case conclusion keeps its direction under return to injecting. The liver-death gain from prioritising F shrinks to 1.7 (1.2–2.4) at ω = 0.032 and 0.6 (0.4–0.8) at ω = 0.10, and the acquisition loss stays −5.5 and −3.0 (§1, SI S8.4). |
| ISSUE-0001 | STR-02 | ADDRESSED | (b) The cessation refits now also run in the reference case: Γ is 6.9 (10-year careers) and 10.0 (20-year careers and revised), against 12.8 in the main fit. With return to injecting and π = 0.60 it is 5.8–9.3 (§1). (a) The Discussion's lead sentence is reviewer 1's text; we supplied the reference-case range and asked for it to be made conditional. The sentence now reads "by 13 percentage points … in the main fit, and by 6–13 points" under the alternatives, with the conditions named. |
| ISSUE-0160 | V2-02 | ADDRESSED (numbers; text by reviewer 1) | We computed the cumulative liver-death differences on the liver and revised posteriors in the reference case (§1). Reviewer 1 now gives the absolute figures in the Abstract and Discussion as a range from the main fit to these refits, and states that the main-fit counts come from a liver chain that overstates 2015 liver deaths. |
| ISSUE-0012 | MAT-08 | ADDRESSED (numbers; text by reviewer 1) | As V2-02. |
| ISSUE-0004 | DAT-01 | PARTIALLY_ADDRESSED | The conflict between the three scale data remains a reported finding; closing it needs detainee route data. On your point that the PPC omits the prison stock: S8.3 now reports the modelled-to-observed ratios beside the p-values. The main fit gives 0.50 (0.33–0.77) for antibody-positive people in prison (577 against 1,165), rising to 0.68 in `jcount`, and 2.4 (1.6–3.7) for first arrests. It also says that the stock enters the likelihood only in `jcount`. |
| ISSUE-0006, ISSUE-0009 | DAT-03, STR-03 | BLOCKED | The mapping of Teo 2019 to D+F+X can only be verified by the survey authors, whom we have not been able to consult. The manuscript reports D+F and the X share, and the Discussion says the capacity thresholds scale with this estimand. |
| ISSUE-0011 | STR-05 | DEFERRED | The heroin-era back-cast needs an entry series before 2000 that we do not have. It is disclosed with the direction of bias stated as uncertain. |
| ISSUE-0142 | MS-05 | BLOCKED | The 13 `[VERIFY]` markers (ethics, funding, Park 2025 overlap, prison uptake) are for the investigator. We removed one of them, the 0.032 source at SI S3.4, because the Methods now give the source (MS-13 below). |

### 3. New P3 items

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0155 | R3-5 | ADDRESSED | The sentence was complete in the Markdown and in the Word output; the globs in backticks probably garbled it in your view. S7 now names the folders (`p025`, `p025_j2019`, `p075`, `p075_j2019`; `pi060`, `pi060_j2019`, `pi085`, `pi085_j2019`) and cites `logs/frozen_20261231_second/MANIFEST.txt`. It states that the frozen `scripts/` and `data/` match `fc9e8cf` except for `audit_response.R` and one README. It also cites the new reference-case batch and its manifest. No tag exists yet; the investigator will create one at submission. |
| ISSUE-0158 | R3-9 | ADDRESSED | We reran `scripts/audit_response.R` at `fc9e8cf`. All nine outputs, including `refit_summary.csv` and `ppc_replicated.csv`, were byte-identical to the committed files, because the committed files had already been regenerated after both fixes (the `key` column and the per-fit seed). No number changes. The script has since gained two columns and two files (ratio of ratios; reference case), which leave the existing values unchanged. |
| ISSUE-0161 | V2-03 | ADDRESSED | PSA table: π main value corrected to 0.724. |
| ISSUE-0162 | V2-04 | ADDRESSED | You are right: our sentence was false for infections averted and misdescribed the method. S7 now says that one frontier is computed over all strategies of all families and capacities, for each history, horizon and benefit. With liver deaths averted over 2026–2050, every static allocation is dominated or extendedly dominated under both histories; the frontier is the sequenced rule at 600 and 1,000 appointments, the greedy rule and unlimited screening. With infections averted, the frontier is the sequenced rule at 600 and 1,000 and the static F75 allocation at 2,000 and 5,000. We checked this against `efficiency_frontier.csv`. The same error in our earlier letter (G08, ECO-05) is withdrawn. |
| ISSUE-0163 | V2-05 | ADDRESSED | `run_mcmc_reference.R` and `run_calibration.R` now compare the run root with the repository's top level. From a frozen copy they write "frozen copy outside the repository tree: see code_md5 and the batch MANIFEST.txt" instead of an empty list. Past run configs are unchanged; their `code_md5` fields remain the identification, as you found. |
| ISSUE-0164 | V2-06 | ADDRESSED | Your reading was correct. `preprocess.R` groups `positive`/`screened` by age at admission and `n_in_prison` by age on 31 Dec 2015. From the current extract, admission-age grouping gives 15/122 (12.3%), 191/995 (19.2%), 241/803 (30.0%), 361/747 (48.3%), 296/557 (53.1%) and 61/143 (42.7%). These are close to the stored 12.75/19.18/30.02/48.28/53.14/42.86%. Year-end-age grouping gives 6/102, 195/1,001, 237/806, 366/754, 296/557 and 65/147. So the stored targets appear to be admission-age proportions, and the <20 gap is mainly a difference in age definition, not in extract. SI S1.2 and `data/README.md` now say this. Because the model's prison ages are current ages, the year-end definition (as in `u20_6`) is the consistent one, and it changed nothing material. |
| ISSUE-0166 | V2-08 | ADDRESSED | S8.3 now calls the replicated check a consistency check under the assumed observation model (Beta precision 100, NB size 5, log SD 0.245) with little power against known misfits. It reports the first-arrest and prison-stock ratios beside it (DAT-01 above). The S8.1 sentence "as close to the targets as the main one" now reads "p-values 0.20–0.97, a range similar to the main fit's; … a consistency check, not a test of fit". |
| ISSUE-0167 | V2-09 | PARTIALLY_ADDRESSED | (a) Now stated in S8.2: the ranges for NC→CC and the GT3 cancer multiplier have the main value at their upper end, so part of the PSA shift (e.g. 25.9% against 29.1%) reflects the liver correction, not wider uncertainty. (b) We did not change the code, because the reported PSA runs, including the new reference-case PSA, used it. S8.2 states that ρ was redrawn with the cure probabilities held fixed, and bounds the effect: over ρ 0.74–0.82 the probabilities would change by at most 0.018 (DC without ribavirin), 0.002 (with ribavirin) and 0.0005 (no cirrhosis). (c) Already stated. |
| ISSUE-0168 | V2-10 | ADDRESSED | S8.1 now states that the cessation hazard moves never-imprisoned people from D into X. It gives your figures: 18%, 10% and 13% of the inflow to X (`cess10`, `cess20`, `revised`), and 8%, 4% and 5% of its chronically viraemic inflow. It adds that the share rises after prison treatment starts, that a release-record programme could not reach these people, so the X arm is slightly overstated, and that a later version could route them to an unscreened group. |
| ISSUE-0170 | V2-12 | ADDRESSED | Corrected here. CAL-09: the new refits did **not** use the main fit's chain length. They used 15,000 warm-up plus 15,000 retained evaluations per chain, against 20,000 plus 40,000, as SI S3.3 states; our "same chain length" was wrong. SCN-07 and STR-09 now have text in the SI (below). On "cess20 above 1.01": its largest R-hat is 1.0102, so S8's "four refits exceed 1.01, by at most 0.003" is literally true but could mislead. Reviewer 1's caveat (R3-4) now gives the range 1.010–1.013 with the shorter chains. |
| ISSUE-0171 | V2-13 | ADDRESSED | The Table S12 note now says that every refit row (Community 3,470 to Return 0.10, the fixed-π refits and the S8.1 refits) uses 500 draws from its own posterior, the S8.2 runs 1,000 and the rest 2,000. It gives the Monte Carlo SE of a share (at most 2.2, 1.6 and 1.1 points). S8.2 gives the MCSE of its shares (1.0 at 88%). |
| ISSUE-0172 | V2-15 | ADDRESSED | The guard in `sim.cpp` now bounds the summed exit rate of any compartment. It adds the largest HCV-state rate, treatment rates, movement, mortality, force of infection, liver progression, ageing, cessation and relapse, instead of taking the largest single rate. It stops if that bound times dt exceeds 2.5. It only stops runs, so outputs are unchanged, and the test suite passes (10 files, 320 PASS). |
| ISSUE-0165, ISSUE-0169, ISSUE-0173 | V2-07, V2-11, V2-14 | see reviewer 1's letter | Reassigned to reviewer 1 (Tables S9–S10 note; Methods attribution; Discussion ¶1 duplicate). |

### 4. Round-1 P3 items you found partial or unresolved

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0108 | CAL-09 | ADDRESSED | See V2-12: the letter claim is corrected, and the SI was already right. |
| ISSUE-0067 | SCN-07 | ADDRESSED | SI S4.1 now states the direction. Sampling is memoryless, so people screened negative earlier are as likely to be retested as people never screened. A programme with screening history would find prevalent infection sooner when the quota is below the stock. So the model, if anything, understates the benefit of appointments for X, whose stock exceeds its quota in most allocations. |
| ISSUE-0104 | STR-09 | ADDRESSED | SI S2.1 now says that the matrix is not reciprocal, that the row multipliers break any symmetry further, and that each row is read as relative exposure, not mutual sharing events. |
| ISSUE-0097 | SI-02 | ADDRESSED | New "Timeline" paragraph at the start of SI S4. It covers the 2015 equilibrium, the shared 2016–2025 history, prison treatment from 2019 or 2026, hospital care from 2018, programmes 2026–2050, the 2016 equilibrium check (incidence and liver deaths within 0.1% of 2015), and no use of observed 2016–2025 data. Eligibility depends on stratum and stage, not age. |
| ISSUE-0068 | SCN-08 | ADDRESSED | SI S5 now costs the omitted launch round: about S$0.2 million once at the 2015 equilibrium (1,733 antibody and 577 RNA tests). It is the same in every community strategy, so it changes no contrast. |
| ISSUE-0076 | MS-13 | ADDRESSED | The `[VERIFY]` at SI S3.4 is replaced with the source the Methods give: a maximum-likelihood estimate of the X→F hazard from a pilot analysis of the same re-imprisonment records. |
| ISSUE-0093 | MAT-05 | ADDRESSED | In S4.4 the RK4 step is now $\Delta t$, the weights $\nu_j$ and the event flux $g$. δ is kept only for the equilibrium log-change, w only for the injecting share, and b only for recorded drug use. |
| ISSUE-0094 | MAT-09 | ADDRESSED | The `setup.R` comment on `q` now reads "transmission coefficient per contact-matrix unit per year (effective; SI S2.1), not a per-event probability". |
| ISSUE-0100 | XA-09 | ADDRESSED | `GOAL.md` now describes the PSA as over the fixed inputs without refitting, and the strategy selection as the efficiency frontier (TOPSIS retired). `structured_prompt.md` labels the 11,000 target as current since 23 Dec. |
| ISSUE-0106 | STR-11 | ADDRESSED | SI S2.2 now states that people with DC or HCC keep injecting, being arrested and being released at their stratum's rates. |
| ISSUE-0103 | PAR-07 | PARTIALLY_ADDRESSED | SI S2.1 now states that q acts only through the prior centre, and that the 20–29 and 30–39 multipliers sit about two prior SDs (−2.9, −3.3; SD 1.5) below it. We did not re-centre, because these rows are well identified (posterior SD 0.27 and 0.35). |
| ISSUE-0059 | MAT-12 | PARTIALLY_ADDRESSED | SI S3 now discloses that reaching the check by year 150 depends on the infection seed: a tiny seed can fail, and such draws are rejected rather than accepted at a non-endemic state. No warm start was added. |
| ISSUE-0074 | MS-09 | ADDRESSED | S8.3 now gives the modelled-to-observed ratio for antibody-positive people in prison, 0.50 (0.33–0.77), beside the PPC. The Results sentence is reviewer 1's text; we asked for "reproduced prevalence in prison" to become a statement about the age pattern that also reports this ratio. The Results now say that the model "followed the age pattern of prison antibody prevalence, although the modelled prison held about half the observed antibody-positive detainees (posterior predictive ratio 0.50, 0.33–0.77; S8.3)". |
| ISSUE-0079 | MS-16 | BLOCKED | The ETT throughput `[VERIFY]` is for the investigator. |
| ISSUE-0088 | XA-08 | PARTIALLY_ADDRESSED | The calibration and MCMC configs record git state (now correct from frozen copies, V2-05). Scenario runs record the command in `draw_validity.txt` and are identified by the batch manifests; `scenarios_2026.R` itself still writes no code hash. |
| ISSUE-0086 | REP-06 | DEFERRED | `provenance.json` hashes outputs only. Adding code hashes needs a change to `build.py` (reviewer 1's build). Noted for the next version. |
| ISSUE-0044 | REP-02 | BLOCKED | The CI fix can be verified only after a push; pushing is the investigator's decision. |
| ISSUE-0045 | REP-03 | DEFERRED | No lockfile (renv) in this round. |
| ISSUE-0005 | DAT-02 | ADDRESSED | See V2-06. |
| ISSUE-0024 | MAT-06 | JUSTIFIED_NO_CHANGE | The hazards are used in `liver` and `revised`. The main fit keeps probabilities, following the author's decision of 31 December, and SI S2.3 states this. |
| ISSUE-0051, ISSUE-0052 | PAR-06, STR-04 | JUSTIFIED_NO_CHANGE | Corrected inside `revised` only, with the effects not separable (stated). The reference-case runs of `revised` (§1) now carry these corrections into the headline configuration. |
| ISSUE-0038 | ECO-05 | ADDRESSED | See V2-04. |
| ISSUE-0070, ISSUE-0071 | ECO-06, ECO-07 | JUSTIFIED_NO_CHANGE | The two discounting rules are stated. The frontier is a secondary analysis, and the greedy cell values are disclosed as learned on overlapping draws. We did not rerun the decision analysis in this round. |
| ISSUE-0096 | SCN-09 | JUSTIFIED_NO_CHANGE | The 22 Dec frontier/TOPSIS images are flagged as retired in `output/decision_analysis/README.md` and are not cited. |
| ISSUE-0098 | SI-03 | DEFERRED | The PSA table is in the SI. A full sourced input table in the SI, instead of `docs/assumption_justification.md`, is left for the submission version. |
| ISSUE-0017, ISSUE-0023, ISSUE-0031, ISSUE-0035, ISSUE-0053, ISSUE-0054, ISSUE-0055 | DAT-06, DAT-05, UNC-04, ECO-01, STR-08, PAR-05, STR-12 | DEFERRED / JUSTIFIED_NO_CHANGE as in round 2 | No change. These are disclosed and need record-level re-estimation or data we do not hold. |
| ISSUE-0110, ISSUE-0113, ISSUE-0114, ISSUE-0121 | COD-01, COD-04, COD-06, NUM-03 | DEFERRED | Refactoring of the scenario driver and a tail-draw step study are deferred. The guard change (V2-15) bounds the step more conservatively. |

### 5. Files changed in this round (reviewer 2's ownership)

- `scripts/audit_response.R`: ratio of ratios in `refit_summary.csv`; section 9, reference case (`reference_case_summary.csv`, `reference_case_attainment.csv`).
- `scripts/model/sim.cpp` (V2-15), `scripts/run_mcmc_reference.R` and `scripts/run_calibration.R` (V2-05), the `scripts/model/setup.R` comment (MAT-09).
- `logs/ref_case_20270101.sh`, `logs/frozen_20270101_ref/`, and the new scenario folders listed in `logs/README.md`.
- `docs/result/review.py` (audit block): the return-to-injecting 2019 pairs, giving their ratio of ratios in Table S12.
- SI S1.2, S2.1, S2.2, S3, S4 (Timeline, S4.1, S4.4), S5, S7 and S8 (including the new S8.4), and the Table S12 note; `data/README.md`, `GOAL.md`, `docs/structured_prompt.md`; `output/README.md` and `output/scenarios_2026_audit/README.md`.

# Appendix. Round-3 comment-to-issue map

Status is the registry status before round-4 review; the disposition given by the rebuttal letters is in Parts A and B.

| Reviewer | Comment | Issue | Severity | Registry status |
|---|---|---|---|---|
| reviewer1 | P1-6 | ISSUE-0127 | P3 | OPEN |
| reviewer1 | P1-7 | ISSUE-0128 | P2 | OPEN |
| reviewer1 | P2-13 | ISSUE-0142 | P2 | OPEN |
| reviewer1 | R3-1 | ISSUE-0152 | P2 | OPEN |
| reviewer1 | R3-2 | ISSUE-0153 | P2 | OPEN |
| reviewer1 | R3-3 | ISSUE-0154 | P2 | OPEN |
| reviewer1 | R3-4 (carried P2-12) | ISSUE-0141 | P2 | OPEN |
| reviewer1 | R3-5 | ISSUE-0155 | P3 | OPEN |
| reviewer1 | R3-6 | ISSUE-0173 | P3 | OPEN |
| reviewer1 | R3-7 | ISSUE-0156 | P3 | OPEN |
| reviewer1 | R3-8 | ISSUE-0157 | P3 | OPEN |
| reviewer1 | R3-9 | ISSUE-0158 | P3 | OPEN |
| reviewer2 | CAL-09 | ISSUE-0108 | P3 | OPEN |
| reviewer2 | COD-01 | ISSUE-0110 | P3 | OPEN |
| reviewer2 | COD-04 | ISSUE-0113 | P3 | OPEN |
| reviewer2 | COD-06 | ISSUE-0114 | P3 | OPEN |
| reviewer2 | DAT-01 | ISSUE-0004 | P2 | OPEN |
| reviewer2 | DAT-02 | ISSUE-0005 | P3 | OPEN |
| reviewer2 | DAT-03 | ISSUE-0006 | P2 | OPEN |
| reviewer2 | DAT-05 | ISSUE-0023 | P3 | OPEN |
| reviewer2 | DAT-06 | ISSUE-0017 | P3 | OPEN |
| reviewer2 | ECO-01 | ISSUE-0035 | P3 | OPEN |
| reviewer2 | ECO-05 | ISSUE-0038 | P3 | OPEN |
| reviewer2 | ECO-06 | ISSUE-0070 | P3 | OPEN |
| reviewer2 | ECO-07 | ISSUE-0071 | P3 | OPEN |
| reviewer2 | MAT-05 | ISSUE-0093 | P3 | OPEN |
| reviewer2 | MAT-06 | ISSUE-0024 | P3 | OPEN |
| reviewer2 | MAT-08 | ISSUE-0012 | P2 | OPEN |
| reviewer2 | MAT-09 | ISSUE-0094 | P3 | OPEN |
| reviewer2 | MAT-12 | ISSUE-0059 | P3 | OPEN |
| reviewer2 | MS-05 | ISSUE-0025 | P2 | MERGED |
| reviewer2 | MS-05 | ISSUE-0142 | P2 | OPEN |
| reviewer2 | MS-09 | ISSUE-0074 | P3 | OPEN |
| reviewer2 | MS-13 | ISSUE-0076 | P3 | OPEN |
| reviewer2 | MS-16 | ISSUE-0079 | P3 | OPEN |
| reviewer2 | NUM-03 | ISSUE-0121 | P3 | OPEN |
| reviewer2 | PAR-05 | ISSUE-0054 | P3 | OPEN |
| reviewer2 | PAR-06 | ISSUE-0051 | P3 | OPEN |
| reviewer2 | PAR-07 | ISSUE-0103 | P3 | OPEN |
| reviewer2 | REP-02 | ISSUE-0044 | P3 | OPEN |
| reviewer2 | REP-03 | ISSUE-0045 | P3 | OPEN |
| reviewer2 | REP-06 | ISSUE-0086 | P3 | OPEN |
| reviewer2 | SCN-07 | ISSUE-0067 | P3 | OPEN |
| reviewer2 | SCN-08 | ISSUE-0068 | P3 | OPEN |
| reviewer2 | SCN-09 | ISSUE-0096 | P3 | OPEN |
| reviewer2 | SI-02 | ISSUE-0097 | P3 | OPEN |
| reviewer2 | SI-03 | ISSUE-0098 | P3 | OPEN |
| reviewer2 | STR-01 | ISSUE-0002 | P2 | OPEN |
| reviewer2 | STR-02 | ISSUE-0001 | P2 | OPEN |
| reviewer2 | STR-03 | ISSUE-0009 | P2 | OPEN |
| reviewer2 | STR-04 | ISSUE-0052 | P3 | OPEN |
| reviewer2 | STR-05 | ISSUE-0011 | P2 | OPEN |
| reviewer2 | STR-08 | ISSUE-0053 | P3 | OPEN |
| reviewer2 | STR-09 | ISSUE-0104 | P3 | OPEN |
| reviewer2 | STR-11 | ISSUE-0106 | P3 | OPEN |
| reviewer2 | STR-12 | ISSUE-0055 | P3 | OPEN |
| reviewer2 | UNC-04 | ISSUE-0031 | P3 | OPEN |
| reviewer2 | V2-01 | ISSUE-0159 | P2 | OPEN |
| reviewer2 | V2-02 | ISSUE-0160 | P2 | OPEN |
| reviewer2 | V2-03 | ISSUE-0161 | P3 | OPEN |
| reviewer2 | V2-04 | ISSUE-0162 | P3 | OPEN |
| reviewer2 | V2-05 | ISSUE-0163 | P3 | OPEN |
| reviewer2 | V2-06 | ISSUE-0164 | P3 | OPEN |
| reviewer2 | V2-07 | ISSUE-0165 | P3 | OPEN |
| reviewer2 | V2-08 | ISSUE-0166 | P3 | OPEN |
| reviewer2 | V2-09 | ISSUE-0167 | P3 | OPEN |
| reviewer2 | V2-10 | ISSUE-0168 | P3 | OPEN |
| reviewer2 | V2-11 | ISSUE-0169 | P3 | OPEN |
| reviewer2 | V2-12 | ISSUE-0170 | P3 | OPEN |
| reviewer2 | V2-13 | ISSUE-0171 | P3 | OPEN |
| reviewer2 | V2-14 | ISSUE-0173 | P3 | OPEN |
| reviewer2 | V2-15 | ISSUE-0172 | P3 | OPEN |
| reviewer2 | XA-08 | ISSUE-0088 | P3 | OPEN |
| reviewer2 | XA-09 | ISSUE-0100 | P3 | OPEN |
