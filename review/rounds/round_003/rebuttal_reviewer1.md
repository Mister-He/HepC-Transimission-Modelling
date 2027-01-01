# Response to Reviewer 1, round 3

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

## R3-1. Attainment in the reference case depends only on the liver-death benchmark (ISSUE-0152)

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

## R3-2. Matched horizons (ISSUE-0153)

**Assessment.** Agreed. The Abstract and Results set 38 acquisitions over 2026–2030 beside 39 liver deaths over
2026–2050, which is the comparison we declined to make in round 2 (R2-4).

**Response and changes.** Both outcomes are now given on both horizons, in the Abstract and in the reference-case
Results paragraph: 38 (23–69) more acquisitions and 3.7 (3.0–4.5) fewer liver deaths over 2026–2030, and 60 (30–153)
and 39 (28–51) over 2026–2050. We recomputed these from `output/scenarios_2026_bgcare/p050_j2019/scenario_cumulative_draws.csv`
(paired by seed and draw): 37.8, 3.7, 59.7 and 38.5.

**Status:** ADDRESSED.

## R3-3. Lead with the stable ratio of ratios (ISSUE-0154)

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

## R3-4. Convergence caveat for the cessation and revised refits (ISSUE-0141, carried P2-12)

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

## R3-5. S7 sentence cut off; cite `fc9e8cf` (ISSUE-0155)

SI S7 is rebuttal_reviewer2's section under the agreed file ownership, and it answers this item in its own letter
(`rebuttal_reviewer2.md`). The cut-off sentence was ours, added in round 2; we have passed the reviewer's wording to
that session.

**Status:** ADDRESSED (by rebuttal_reviewer2). rebuttal_reviewer2 confirmed the sentence is complete in the source. It checked the
PDF and Word renderings, wrote the folder names out in full, and added the `fc9e8cf` citation to S7.

## R3-6. Discussion ¶1 says the same thing twice (ISSUE-0173, with V2-14)

**Changes.** We deleted the first of the two sentences ("Once capacity exceeded … could not be moved"). The remaining
sentence now gives the reference-case figure first: "3.7 (3.0–4.5) over 2026–2030 at 1,000 appointments in the
reference case, and 6.7 (5.5–8.1) without hospital care."

**Status:** ADDRESSED.

## R3-7. "18.1 points" appears only in the Abstract (ISSUE-0156)

**Changes.** The hospital-care sentence of the Discussion (¶8) now gives the acquisition contrasts: "while the
acquisition contrasts were almost unchanged, at 18.1 points (13.4–25.1) and 5.2 points (3.3–10.8) (Table S13)". The
Abstract keeps 18.1, labelled "with a 2026 prison start", in the reference configuration.

**Status:** ADDRESSED.

## R3-8. Shares behave as a step function when intervals are narrow (ISSUE-0157)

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

## R3-9. `refit_summary.csv` from the pre-fix `audit_response.R` (ISSUE-0158)

This is rebuttal_reviewer2's output and script. It regenerated the file at the current code and reports the result
in its letter. rebuttal_reviewer2 reran `audit_response.R` at `fc9e8cf`. All nine outputs were
reproduced byte for byte, and no number in the text changed. Since then `refit_summary.csv` and `run_summary.csv` have gained
only the `ratio_of_ratios_S1000_acq` column and the formerly empty 2019 cells of the return-to-injecting rows. rebuttal_reviewer2 compared
them cell by cell against `fc9e8cf` and found no other change.

**Status:** ADDRESSED (by rebuttal_reviewer2).

---

## Reviewer 2 items on the same text

### V2-02 / MAT-08. Absolute liver-death counts come from the main fit (ISSUE-0160, ISSUE-0012)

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

### STR-02 residual. Discussion ¶1 "about 13 points" without its condition (ISSUE-0001, with UNC-02, ISSUE-0003)

**Changes.** Discussion ¶1 now reads: "earlier prison treatment narrowed the difference in prevention between
allocations by 13 percentage points at 1,000 annual appointments in the main fit, and by 6–13 points when people could
stop injecting without imprisonment, fewer resumed injecting after release, or people who had stopped later resumed (S8.4);
on a ratio scale the effect of
allocation was the same under both histories in every alternative." The condition is now in the lead sentence. The range
was 7–13 in round 2. With the reference-case refits (cess10 6.9, π 0.60 7.0, return at 0.10 a year 5.8; S8.4) it is
now 6–13.

**Status:** ADDRESSED.

### V2-07. Contradiction in the note to Tables S9–S10 (ISSUE-0165)

**Changes.** The SI note now reads "Reassignment leaves the 25% rows unchanged at 600 appointments, leaves their medians
and intervals unchanged at 1,000–2,000 appointments, and changes them by less than 0.6 points at 5,000–8,000". We
checked the ledger: the 1,000 and 2,000 F25 medians and intervals are identical with and without reassignment, under
both histories.

**Status:** ADDRESSED.

### V2-11. The X share is not set by π alone (ISSUE-0169)

**Changes.** Discussion ¶2: the share "is set mainly by the assumed proportion who stop injecting, and also by
mortality, liver progression and cessation outside prison (S3.4, S8.1), rather than estimated from the data."

**Status:** ADDRESSED.

---

## Carried items

| Item | ISSUE | Status |
|---|---|---|
| P1-6 / R2-6 provenance | ISSUE-0127 | Snapshot `fc9e8cf` now exists, and S7 cites it (R3-5, rebuttal_reviewer2). The tag and the replay log need the author: BLOCKED. |
| P1-7 / R2-8 Park 2025 overlap | ISSUE-0128 | BLOCKED (author). |
| P2-13 `[VERIFY]` markers and declarations | ISSUE-0142 | BLOCKED (author). 8 markers remain in the Manuscript, on 7 lines, unchanged from `fc9e8cf`; counting lines gives the reviewer's 7. 5 remain in the SI, down from 6: rebuttal_reviewer2 resolved the "pilot return rate" marker in S3.4 by documenting its source, a maximum-likelihood estimate from the re-imprisonment records (S2.2). |

## Verification

Final build and tests, 1 January 2027, after all edits from both rebuttal sessions:
- `python3 -B docs/result/review.py && python3 -B docs/result/build.py`: exit 0. The ledger, the SI tables (Table S12
  with the ratio-of-ratios column, including the return-to-injecting rows, 0.97 and 1.01) and the PDF and Word outputs were regenerated.
- `Rscript scripts/run_tests.R --scope all`: all 10 test files passed, 320 checks, 0 failures.
- Every number added this round was checked against the draw files or against
  `output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`.
- Nothing was committed.
