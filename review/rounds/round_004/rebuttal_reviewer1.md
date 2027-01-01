# Response to Reviewer 1, round 4

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"

**Review answered:** `review/rounds/round_004/reviewer1_feedback.md` (snapshot `baf7bf7`), items R4-1 to R4-7. Two
items from Reviewer 2 touch the same text and are answered here too: V3-04 and V3-05. ISSUE IDs are from
`review/rounds/round_004/consolidated_issues.md`.

**State of the revision:** the uncommitted working tree on `review/liver-deaths-recalibration`, based on `baf7bf7`.
This round changed text only and ran no new model runs. All numbers come from
`output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`, as in round 3.

**Statuses:** ADDRESSED, PARTIALLY_ADDRESSED, JUSTIFIED_NO_CHANGE, DEFERRED, BLOCKED (needs the author) or UNRESOLVED.

We thank the reviewer for the §4.1 table, which made R4-1 quick to correct. We agree with every point. R4-4 and R4-7
concern SI S7 and S8, which rebuttal_reviewer2 owns, so that session answers them in `rebuttal_reviewer2.md`.

---

## R4-1. Which refits break the 1.5-point bound at 5,000 appointments (ISSUE-0174, = Reviewer 2 V3-03)

**Assessment.** Agreed. The sentence named three exceptions, but seven of the 13 posteriors exceed 1.5 points at one
or both 95% bounds. rebuttal_reviewer2 sent the bounds from `reference_case_summary.csv` (columns
`S5000_sp_contrast_{acq,ld}_pp`). They agree with §4.1 of the report and with our own reading:

| Posterior | Acquisitions (pp) | Liver deaths (pp) | Bound beyond 1.5 |
|---|---|---|---|
| Return 0.032 | −2.3 (−6.8 to −0.5) | 1.6 (0.1–3.7) | both |
| Return 0.10 | −3.3 (−7.2 to −0.3) | 0.5 (0.0–0.8) | acquisitions |
| π 0.85 | −2.0 (−5.0 to −0.5) | 1.9 (0.1–4.0) | both |
| Prison stock (jcount) | −0.4 (−1.9 to 0.0) | 0.9 (0.0–2.4) | both |
| Liver progression | 0.0 (−0.7 to 0.0) | 0.0 (0.0–2.2) | liver deaths |
| Weaker data (disp) | −0.1 (−1.4 to 0.0) | 0.2 (0.0–1.9) | liver deaths |
| PSA | −0.0 (−2.6 to 0.0) | 0.1 (0.0–3.1) | both |
| Main, cess10, cess20, π 0.60, cprior, revised | ≈0 | ≤1.5 | none |

One detail differs from the reviewer's suggested wording. The jcount liver-death median at 5,000 is 0.9, so "the
medians were within 0.5 points except where more people resumed injecting" would also be false. Our sentence
names jcount as a separate exception.

**Changes.** Manuscript, Results, reference-case paragraph. The sentence now reads: "At 5,000 appointments with
reassignment, the medians were within 0.5 points except where more people resumed injecting after stopping or after
release (medians −2.0 to −3.3 points for acquisitions and 0.5 to 1.9 for liver deaths) and, for liver deaths, with the
prison-stock target (0.9). The 95% bounds exceeded 1.5 points in six of the 11 refits (the two return-to-injecting
refits, 85% resuming after release, the prison-stock target, the liver-progression refit and the weaker-data refit)
and in the probabilistic analysis, reaching −7.2 points for acquisitions and 4.0 for liver deaths. At 8,000 every
median differed by at most 0.5 points (S8.4)."

The Abstract keeps "in 95% of main-fit projections, but by about 2 points where more people resumed injecting". That
is true of the medians. The bounds are in the main text. The Conclusions' "about 8,000 under every structural
alternative" is unchanged, and the reviewer confirmed it. rebuttal_reviewer2 made the same correction in S8.4; we
pointed out the jcount median to that session so that S8.4 matches.

**Status:** ADDRESSED.

## R4-2. "Less than 0.5 points" at 8,000 (ISSUE-0175)

**Changes.** The Abstract now says "at 8,000 medians differed by at most 0.5 points in every refit", and the Results
say "every median differed by at most 0.5 points". The relapse032 median is −0.5002. rebuttal_reviewer2 made the same
change in S8.4 ("at most 0.5 points from zero").

**Status:** ADDRESSED.

## R4-3. Refit attainment attributed to capacity (ISSUE-0176)

**Assessment.** Agreed. In every posterior the component that fails is the 2030 liver-death benchmark. The
acquisition benchmark passes in at least 96.6% of projections at 5,000, and joint attainment is within 1.5 points of
the liver-death pass rate. "Capacity" was the wrong explanation. It also reintroduced the attainment measure that the
Results had just set aside.

**Changes.** Results, attainment paragraph. We kept the numbers, because the reviewer allowed that as the second
option, and replaced the explanation: "…reached both benchmarks in 36–100% of projections and in 76% of the
probabilistic analysis, limited in every case by the 2030 liver-death benchmark, which hospital care depresses (see
Discussion), against 94–100% and 96% at 8,000 (S8.4). We therefore state the 5,000 and 8,000 boundaries from the
contrasts, not from these shares." The Abstract and Conclusions state the boundaries only from contrasts.

**Status:** ADDRESSED.

## R4-4. S8 preamble contradicts S8.4 (ISSUE-0177)

SI S8 is rebuttal_reviewer2's section. It added the sentence the reviewer suggested and answers this item in its letter.

**Status:** ADDRESSED (by rebuttal_reviewer2).

## R4-5. Null claim in the Abstract Conclusions (ISSUE-0178)

**Changes.** "The proportional effect of allocation does not depend on when prison treatment began" is replaced by
"Its ratio-scale effect on remaining acquisitions was similar under both prison histories in every fit." That is the
reviewer's sentence, shortened for the word limit. In the Abstract Results, "the effect was the same" became "the
ratio of ratios between histories was 0.94 (0.83–1.04), and 0.90–1.02 across refits". Discussion ¶1 and
the π paragraph now say "similar" instead of "the same" too.

**Status:** ADDRESSED.

## R4-6. Abstract length (ISSUE-0179)

**Changes.** The Abstract is now 343 words without headings, 347 with them, down from 461. We moved the refit detail
to the Results paragraph, where it is now stated in full. That detail is the return-to-injecting exceptions, the
bounds up to 7 points and the refit ranges of liver deaths averted. Every caveat the reviewers required in rounds 2–4
stays in the Abstract:

- matched horizons for both outcomes (R3-2);
- "about a third fewer deaths with alternative liver-progression inputs" (V2-02);
- "this direction held in every structural refit" (V2-01);
- the ≥5,000 statement limited to the main fit, with the resumed-injecting exception (R3-1, V2-01);
- "at most 0.5" at 8,000 (R4-2);
- the ratio of ratios with its refit range (R3-3, R4-5);
- the statement that the 2030 liver-death benchmark alone limits joint attainment under hospital care and penalises
  longer survival (R3-1);
- the three dependencies on assumptions in the Conclusions.

Two sentences were dropped. "With a 2026 prison start none reached it…" is in the Results and Discussion. The list of
stress tests in Methods is shortened to the two used in the Abstract.

**Status:** ADDRESSED.

## R4-7. S7 note on `fc9e8cf` vs `baf7bf7` (ISSUE-0180)

SI S7 is rebuttal_reviewer2's section. It added the sentence and the citation of
`review/technical_audit/checks/r3_bit_identity.log`, and answers this item in its letter.

**Status:** ADDRESSED (by rebuttal_reviewer2).

---

## Reviewer 2 items on the same text

### V3-04. "Shares unchanged" with the liver refit (ISSUE-0182)

**Changes.** Discussion, cessation and liver paragraph. The sentence is now scoped to its configuration, and the
reference-case figures are added: "Because the 2015 count sets the reference, without hospital care the rankings and
the shares of projections meeting the benchmarks were unchanged (Table S12), and the mortality benefit of the transfer
rose from 6.4 to 8.1 points. In the reference case the contrasts kept their sign and similar size, but the least
favourable allocation of 5,000 appointments met both benchmarks in 66.8% of projections instead of 95.0%, again
limited by the liver-death benchmark (S8.4)."

**Status:** ADDRESSED.

### V3-05. Γ from two configurations (ISSUE-0183)

**Changes.** Every Γ in the Discussion is now labelled with its configuration. The reference-case values come from
S8.4.

| Place | Before | Now |
|---|---|---|
| ¶1 | "13 … in the main fit, and 6–13" | "in the main fit of the reference case, and by 6–13 points in the reference case when…" |
| π ¶ | "fell to 7.2 points (3.0–11.8) from 13.3" | "without hospital care, … fell to 7.2 … from 13.3 (7.0 against 12.8 in the reference case; S8.4)" |
| π ¶ | "(Γ 7.2–12.9 points)" | "(Γ 7.2–12.9 points without hospital care, 7.0–12.4 in the reference case)" |
| Cessation ¶ | "10.3 points (5.8–14.0) instead of 13.3 (S8.1)" | "Without hospital care, … 10.3 … instead of 13.3 (S8.1); in the reference case the values were 10.0 and 12.8 (S8.4)" |
| Cessation ¶ | "7.1 points (2.7–12.2)" | "7.1 points (2.7–12.2; 6.9 in the reference case)" |

The Results stress-test section (13.3, Table S11) is already introduced as the configuration without hospital care.

**Status:** ADDRESSED.

---

## Author-only items

| Item | ISSUE | Status |
|---|---|---|
| P1-7 / R2-8 Park 2025 overlap | ISSUE-0128 | BLOCKED (author). Unchanged. |
| P2-13 `[VERIFY]` markers and Declarations | ISSUE-0142 | BLOCKED (author). Unchanged this round: 8 markers in the Manuscript on 7 lines, and 5 in the SI. The reviewer's "7" counts lines. |

The release tag for P1-6 also remains the author's to do.

## Verification

Single final build and tests, 1 January 2027, after all edits from both rebuttal sessions:
- `python3 -B docs/result/review.py && python3 -B docs/result/build.py`: exit 0. The ledger, the SI tables and the
  PDF and Word outputs were regenerated.
- `Rscript scripts/run_tests.R --scope all`: all 10 test files passed, 320 checks, 0 failures.
- Abstract: 343 words without headings.
- Every number in this letter was checked against `reference_case_summary.csv` and `reference_case_attainment.csv`.
- Nothing was committed.
