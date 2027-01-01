# Integrated response to reviewers: revision for review round 5

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study".
**Revised materials:** `docs/result/Manuscript.md`, `docs/result/Supplementary Information.md` and their PDF/Word builds; `data/README.md`; `scripts/run_calibration.R`, `scripts/run_mcmc_reference.R`, and a comment in `scripts/model/sim.cpp`. Snapshot: `refs/review/round5-baseline` (hash in `review/rounds/round_005/round_manifest.json`), based on `baf7bf7`.
**Compiled by:** review_coordinator, 1 Jan 2027, from the round-4 letters of `rebuttal_reviewer1` and `rebuttal_reviewer2`. The coordinator added no scientific claim. Parts A and B are the source letters verbatim, with headings demoted one level.

## Overview of substantive revisions

This round changed text only: no model was rerun, and no reported number changed.

1. **Robustness at 5,000 appointments (ISSUE-0174, reviewer1 R4-1 = reviewer2 V3-03).** The Results and S8.4 now name the six of the 11 refits whose 95% bounds at 5,000 exceed 1.5 points: the two return-to-injecting refits, π = 0.85, the prison-stock target, the liver-progression refit and the dispersion refit. The probabilistic analysis also exceeds it (−2.6 / 3.1). The jcount liver-death median is 0.9, so a "medians within 0.5" wording would also have been false, and jcount is named separately. The coordinator checked all of this against `reference_case_summary.csv`.
2. **Precision and scope.** The changes are:
   - "At most 0.5 points" at 8,000 (ISSUE-0175).
   - The liver-death benchmark, not capacity, limits refit attainment (ISSUE-0176).
   - The Abstract's null claim about prison timing is qualified (ISSUE-0178).
   - The "shares unchanged" statement for the liver refit is scoped to its configuration (ISSUE-0182).
   - The Γ configurations are labelled (ISSUE-0183).
   - The S8 preamble is corrected (ISSUE-0177).
   - S8.4 swapped F and X, now fixed (ISSUE-0181).
   - S8.4 now notes that the minimum over allocations is biased low (ISSUE-0186).
3. **Prison targets (ISSUE-0164 / ISSUE-0005, reviewer2 V3-02).** The round-3 explanation was wrong. SI S1.2 and `data/README.md` now state that the stored proportions equal 13/102, 192/1,001, 242/806, 364/754, 296/557 and 63/147, with year-end-age denominators.
4. **Abstract (ISSUE-0179)** cut to 343 words. The refit ranges moved to the main text.
5. **Provenance (ISSUE-0180, ISSUE-0185).**
   - S7 now says that the S8.4 runs used a frozen copy of `fc9e8cf`, and that the guard change is bit-identical (30/30).
   - The two calibration drivers share a `git_provenance()` helper.
   - The guard criterion is unchanged, with an explanatory comment (ISSUE-0184).

## Validation performed for this revision

See `review/rounds/round_004/validation_report.md`. In short:
- The coordinator reran all 10 test files: 0 `[FAIL]`.
- No placeholders remain.
- The builds are newer than their sources.
- "Less than 0.5" is gone, and the Abstract is 343 words.
- The ISSUE-0174 refit list matches the summary CSV.
- Where the two letters overlap, their statuses agree.

## Remaining limitations and open items (stated, not resolved)

- **Author-only (BLOCKED):**
  - `[VERIFY]` markers (8 in the Manuscript, 5 in the SI) and the declarations (ISSUE-0142);
  - the Park 2025 overlap (ISSUE-0128);
  - the D+F+X estimand of the 11,000 (ISSUE-0006, ISSUE-0009);
  - the treatment-unit throughput (ISSUE-0079);
  - CI on a pushed, tagged commit (ISSUE-0044).
- **Deferred:** the lockfile (ISSUE-0045), input and code hashes in provenance (ISSUE-0086, ISSUE-0088 partial), the full sourced input table (ISSUE-0098), refactoring (ISSUE-0110, 0113, 0114), and the tail-draw step-size study (ISSUE-0121).
- **Convergence:** the cess10, cess20 and revised refits are at R-hat 1.010–1.013. The caveat is added; the long-chain rerun is deferred.

## Cross-references for overlapping comments

| Item | Also raised by / answered with | Where |
|---|---|---|
| ISSUE-0174 | reviewer1 R4-1 = reviewer2 V3-03; numbers from RB2, text from RB1 | Part A R4-1; Part B §1–2 |
| ISSUE-0177, ISSUE-0180 (R4-4, R4-7) | Implemented by RB2 | Part A (status), Part B §3 |
| ISSUE-0175, ISSUE-0176 (R4-2, R4-3) | Abstract and Results by RB1, S8.4 by RB2 | Parts A and B §3 |
| ISSUE-0182, ISSUE-0183 (V3-04, V3-05) | Discussion by RB1, S8 by RB2 | Part A "Reviewer 2 items"; Part B §1 |
| ISSUE-0142 (P2-13 / MS-05) | Both reviewers | Part A author-only; Part B §4 |


# Part A. Response to round 4: Reviewer 1 (`rebuttal_reviewer1.md`)

## Response to Reviewer 1, round 4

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

### R4-1. Which refits break the 1.5-point bound at 5,000 appointments (ISSUE-0174, = Reviewer 2 V3-03)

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

### R4-2. "Less than 0.5 points" at 8,000 (ISSUE-0175)

**Changes.** The Abstract now says "at 8,000 medians differed by at most 0.5 points in every refit", and the Results
say "every median differed by at most 0.5 points". The relapse032 median is −0.5002. rebuttal_reviewer2 made the same
change in S8.4 ("at most 0.5 points from zero").

**Status:** ADDRESSED.

### R4-3. Refit attainment attributed to capacity (ISSUE-0176)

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

### R4-4. S8 preamble contradicts S8.4 (ISSUE-0177)

SI S8 is rebuttal_reviewer2's section. It added the sentence the reviewer suggested and answers this item in its letter.

**Status:** ADDRESSED (by rebuttal_reviewer2).

### R4-5. Null claim in the Abstract Conclusions (ISSUE-0178)

**Changes.** "The proportional effect of allocation does not depend on when prison treatment began" is replaced by
"Its ratio-scale effect on remaining acquisitions was similar under both prison histories in every fit." That is the
reviewer's sentence, shortened for the word limit. In the Abstract Results, "the effect was the same" became "the
ratio of ratios between histories was 0.94 (0.83–1.04), and 0.90–1.02 across refits". Discussion ¶1 and
the π paragraph now say "similar" instead of "the same" too.

**Status:** ADDRESSED.

### R4-6. Abstract length (ISSUE-0179)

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

### R4-7. S7 note on `fc9e8cf` vs `baf7bf7` (ISSUE-0180)

SI S7 is rebuttal_reviewer2's section. It added the sentence and the citation of
`review/technical_audit/checks/r3_bit_identity.log`, and answers this item in its letter.

**Status:** ADDRESSED (by rebuttal_reviewer2).

---

### Reviewer 2 items on the same text

#### V3-04. "Shares unchanged" with the liver refit (ISSUE-0182)

**Changes.** Discussion, cessation and liver paragraph. The sentence is now scoped to its configuration, and the
reference-case figures are added: "Because the 2015 count sets the reference, without hospital care the rankings and
the shares of projections meeting the benchmarks were unchanged (Table S12), and the mortality benefit of the transfer
rose from 6.4 to 8.1 points. In the reference case the contrasts kept their sign and similar size, but the least
favourable allocation of 5,000 appointments met both benchmarks in 66.8% of projections instead of 95.0%, again
limited by the liver-death benchmark (S8.4)."

**Status:** ADDRESSED.

#### V3-05. Γ from two configurations (ISSUE-0183)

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

### Author-only items

| Item | ISSUE | Status |
|---|---|---|
| P1-7 / R2-8 Park 2025 overlap | ISSUE-0128 | BLOCKED (author). Unchanged. |
| P2-13 `[VERIFY]` markers and Declarations | ISSUE-0142 | BLOCKED (author). Unchanged this round: 8 markers in the Manuscript on 7 lines, and 5 in the SI. The reviewer's "7" counts lines. |

The release tag for P1-6 also remains the author's to do.

### Verification

Single final build and tests, 1 January 2027, after all edits from both rebuttal sessions:
- `python3 -B docs/result/review.py && python3 -B docs/result/build.py`: exit 0. The ledger, the SI tables and the
  PDF and Word outputs were regenerated.
- `Rscript scripts/run_tests.R --scope all`: all 10 test files passed, 320 checks, 0 failures.
- Abstract: 343 words without headings.
- Every number in this letter was checked against `reference_case_summary.csv` and `reference_case_attainment.csv`.
- Nothing was committed.

# Part B. Response to round 4: Reviewer 2 (`rebuttal_reviewer2.md`)

## Response to Reviewer 2, round 4 (technical)

**Task:** T-R5-RB2. **Answers:** `review/rounds/round_004/reviewer2_feedback.md` and `reviewer2_issue_status.csv`.
**Starting snapshot:** `baf7bf7` (`refs/review/round4-baseline`). **Date:** 1 January 2027. No new model runs.

Thank you for recomputing every cell of the reference-case tables from the draws, and for the bit-identity check. We
accept all eight new items. The three factual errors (V3-01 to V3-03) and the two configuration labels (V3-04, V3-05)
are corrected in text. Of the nits, V3-06 is corrected in a code comment, V3-07 in code and V3-08 in S8.4. The
Abstract, Results and Discussion are reviewer 1's text in this round (`rebuttal_reviewer1.md`). We supplied the numbers
for them and say below where each item is answered.

Status vocabulary: **ADDRESSED** (changed, with the evidence named); **PARTIALLY_ADDRESSED** (part done, the rest
stated); **JUSTIFIED_NO_CHANGE** (kept, with the reason); **DEFERRED** (not done, with what would close it);
**BLOCKED** (needs the author or a data custodian); **UNRESOLVED**.

### 1. New items (V3-01 to V3-08)

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0181 | V3-01 F and X swapped in S8.4 | ADDRESSED | S8.4 now reads "from F to X", and the π = 0.85 sentence reads "25% or 50% for F and 51.2% (MCSE 2.2) with 75%". This matches S2000_F25 100%, F50 98.0% and F75 51.2% in `reference_case_attainment.csv`. |
| ISSUE-0164, ISSUE-0005 | V3-02 (V2-06, DAT-02) provenance of the prison targets | ADDRESSED | You are right, and our round-3 explanation was wrong. We re-checked: the stored proportions equal 13/102, 192/1,001, 242/806, 364/754, 296/557 and 63/147, with residuals of at most 3 × 10⁻¹³ in count. The denominators are the year-end-age counts (`n_in_prison` in `output/prison_2015_counts.csv`), the model's current-age definition. On those denominators the current extract gives 6, 195, 237, 366, 296 and 65 positives. The stored numerators therefore come from an earlier extract or positivity definition, and the gap is mainly below age 20 (13 against 6 of the same 102 people). Admission-age grouping comes within 0.5 points but never matches exactly. SI S1.2 and `data/README.md` now say this. The `u20_6` sensitivity is unchanged. |
| ISSUE-0174 | V3-03 (= reviewer 1 R4-1) robustness sentence at 5,000 | ADDRESSED (numbers and S8.4; Results text by reviewer 1) | We sent reviewer 1 the 95% bounds for all 13 posteriors (table in §2). The bounds exceed 1.5 points in six of the 11 refits (ω 0.032, ω 0.10, π 0.85, prison stock, liver hazards, weaker data) and in the PSA. Medians move beyond 0.5 points only in the three refits with more resumption, and for liver deaths with the prison-stock term (0.9). S8.4 lists them all. The Results sentence now names the same six refits and the PSA, with bounds up to −7.2 and 4.0. |
| ISSUE-0182 | V3-04 "shares unchanged" with the liver refit | ADDRESSED (text by reviewer 1) | The Discussion sentence is now scoped to the configuration without hospital care (Table S12). It adds the reference-case minimum at 5,000, 95.0% in the main fit against 66.8% with the liver refit (S8.4). The claim about relative comparisons is kept for the contrasts. |
| ISSUE-0183 | V3-05 Γ from two configurations | ADDRESSED (Discussion by reviewer 1; S8 by us) | Discussion ¶1 is labelled as the reference case. The π and cessation paragraphs give both configurations: 7.2 from 13.3 without hospital care, and 7.0 against 12.8 in the reference case; 10.3 / 10.0; 7.1 / 6.9. The S8 preamble now says that S8.1–S8.3 use the configuration without hospital care and S8.4 the reference case, with Γ 12.8 against 13.3 as the example (ISSUE-0177). |
| ISSUE-0184 | V3-06 guard criterion not sufficient | ADDRESSED (comment; criterion kept) | We tried the sufficient condition 2·total·Δt < 2.785. It stopped two test configurations that are stable in practice (Δt = 0.1 with a bound of 15.8 a year; a one-day step with 607 a year). The Gershgorin bound is conservative there. We kept the screen at total·Δt < 2.5 and rewrote the `sim.cpp` comment to call it a heuristic. The comment states the sufficient condition and notes that the checked draws meet it too: total·Δt is 0.047–0.055, so 2·total·Δt is at most 0.11. Only the comment changed, and the code is identical to `baf7bf7`. |
| ISSUE-0185 | V3-07 provenance message and git-unavailable case | ADDRESSED | `run_calibration.R` and `run_mcmc_reference.R` now share one helper, `git_provenance()`. It returns "git unavailable or not a repository" when `git` fails or returns nothing, instead of treating `NA` as a frozen copy. It returns "frozen copy, not the repository top level" when the top level differs from ROOT (true for `logs/frozen_*`, which lies inside the repository). Otherwise it returns `git status`. We checked all three cases: the live tree, `logs/frozen_20270101_ref` and a non-repository directory. |
| ISSUE-0186 | V3-08 minimum over allocations biased low | ADDRESSED | S8.4 now says that the minimum over allocations is the smallest of several correlated estimates, so it is biased low. The MCSE treats the thinned sampler rows as independent. Differences of one or two MCSE between posteriors should not be read as real. |

### 2. The 5,000-appointment bounds (ISSUE-0174)

Reference case, reassigned allocations, F25 − F75 in percentage points, median (2.5–97.5%), from
`output/scenarios_2026_audit/reference_case_summary.csv`. An asterisk marks a bound beyond ±1.5.

| Posterior | Acquisitions | Liver deaths |
|---|---|---|
| Main | −0.0 (−0.9 to 0.0) | 0.0 (0.0–1.5) |
| Return 0.032 | −2.3 (−6.8* to −0.5) | 1.6 (0.1–3.7*) |
| Return 0.10 | −3.3 (−7.2* to −0.3) | 0.5 (0.0–0.8) |
| Resuming 0.60 | 0.0 (0.0–0.0) | 0.0 (0.0–0.0) |
| Resuming 0.85 | −2.0 (−5.0* to −0.5) | 1.9 (0.1–4.0*) |
| Cessation 10 y | 0.0 (0.0–0.0) | 0.0 (0.0–0.0) |
| Cessation 20 y | 0.0 (−0.0 to 0.0) | 0.0 (0.0–0.0) |
| Liver hazards | 0.0 (−0.7 to 0.0) | 0.0 (0.0–2.2*) |
| Wide *c* prior | −0.0 (−0.8 to 0.0) | 0.0 (0.0–1.3) |
| Revised | 0.0 (−0.0 to 0.0) | 0.0 (0.0–0.1) |
| Prison stock | −0.4 (−1.9* to 0.0) | 0.9 (0.0–2.4*) |
| Weaker data | −0.1 (−1.4 to 0.0) | 0.2 (0.0–1.9*) |
| PSA | −0.0 (−2.6* to 0.0) | 0.1 (0.0–3.1*) |

### 3. Reviewer 1 items in our sections

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0175 | R4-2 "less than 0.5" at 8,000 | ADDRESSED | S8.4 now says "at most 0.5 points", with the largest median −0.50 for acquisitions at ω = 0.032 (−0.5002). Reviewer 1 made the same change in the Abstract and Results. |
| ISSUE-0176 | R4-3 attainment attributed to capacity | ADDRESSED | In S8.4, where attainment at 5,000 is the same for every allocation, the shortfall is now attributed to the liver-death benchmark at that number of appointments. The Results sentence is reviewer 1's. |
| ISSUE-0177 | R4-4 S8 preamble | ADDRESSED | See ISSUE-0183. |
| ISSUE-0180 | R4-7 S7 provenance of the S8.4 runs | ADDRESSED | S7 now says that the S8.4 runs used a frozen copy with no solver, driver or input differences from `fc9e8cf`. `baf7bf7` changes the model code only in the stability check, a setup comment and the provenance label. Five draws with defaults and with cessation, hospital care and return to injecting on gave identical outputs in 30 of 30 comparisons (`review/technical_audit/checks/r4_bit_identity.log`). The scenario driver's checksum warning on the stored posteriors is expected. We repeated the check against the current working tree after the round-4 edits, which changed only comments in `sim.cpp`, and again got 30 of 30 identical. |

### 4. Residual items (statuses restated; no new work)

| Issue | Comment | Status | Note |
|---|---|---|---|
| ISSUE-0006, ISSUE-0009 | DAT-03, STR-03 estimand of the 11,000 | BLOCKED | Only the survey authors can confirm the D+F+X mapping. The 5,000 and 8,000 thresholds scale with it, as the Discussion says. |
| ISSUE-0025 | MS-05 `[VERIFY]` markers | BLOCKED | Author-only submission blockers, in both the Manuscript and the SI. |
| ISSUE-0079 | MS-16 throughput of the treatment unit | BLOCKED | Author. |
| ISSUE-0044 | REP-02 CI on the pushed commit | BLOCKED | Needs the investigator to tag and push. |
| ISSUE-0004 | DAT-01 prison-stock conflict | JUSTIFIED_NO_CHANGE | Disclosed with the ratios 0.50 and 2.4. Closing it needs detainee route data. |
| ISSUE-0011 | STR-05 back-cast | JUSTIFIED_NO_CHANGE | Needs pre-2000 entry data. The liver refits bracket the absolute level. |
| ISSUE-0017, 0023, 0024, 0031, 0035, 0051, 0052, 0053, 0054, 0055, 0070, 0071, 0096; V2-09 | Accepted limitations | JUSTIFIED_NO_CHANGE | As stated in the SI. You accepted them in round 4. |
| ISSUE-0045 | REP-03 package lockfile | DEFERRED | Before submission. |
| ISSUE-0086 | REP-06 provenance hashes outputs only | DEFERRED | Adding input and code hashes to `provenance.json` would close it. |
| ISSUE-0088 | XA-08 scenario driver writes no code hash | PARTIALLY_ADDRESSED | The calibration configs record code hashes. For scenario runs, the batch manifests (`logs/frozen_*/MANIFEST.txt`) cover them. A hash in `scenarios_2026.R` output remains deferred. |
| ISSUE-0098 | SI-03 full sourced input table | DEFERRED | For submission. |
| ISSUE-0110, 0113, 0114 | COD-01, COD-04, COD-06 refactoring | DEFERRED | No reported number depends on it. |
| ISSUE-0121 | NUM-03 time-step study on tail draws | DEFERRED | The guard bound sits about 50-fold below its limit on the checked draws (ISSUE-0184). |

### 5. Files changed in this round (reviewer 2's ownership)

- SI S1.2 (V3-02), S7 (R4-7), the S8 preamble (R4-4) and S8.4 (V3-01, V3-03, V3-08, R4-2, R4-3); `data/README.md` (V3-02).
- `scripts/model/sim.cpp`: guard comment only (V3-06). `scripts/run_calibration.R` and `scripts/run_mcmc_reference.R`:
  `git_provenance()` (V3-07).
- Tests: `Rscript scripts/run_tests.R` gives 10 files, 320 PASS, 0 FAIL. Bit identity of the working `sim.cpp` against
  `fc9e8cf`: 30 of 30, using `review/technical_audit/checks/r4_bit_identity.R` with the new side pointed at the working file.

# Appendix. Round-4 comment-to-issue map

| Reviewer | Comment | Issue | Severity |
|---|---|---|---|
| reviewer1 | R4-1 | ISSUE-0174 | P2 |
| reviewer1 | R4-2 | ISSUE-0175 | P3 |
| reviewer1 | R4-3 | ISSUE-0176 | P3 |
| reviewer1 | R4-4 | ISSUE-0177 | P3 |
| reviewer1 | R4-5 | ISSUE-0178 | P3 |
| reviewer1 | R4-6 | ISSUE-0179 | P3 |
| reviewer1 | R4-7 | ISSUE-0180 | P3 |
| reviewer2 | V3-01 | ISSUE-0181 | P3 |
| reviewer2 | V3-02 | ISSUE-0164 | P3 |
| reviewer2 | V3-03 | ISSUE-0174 | P2 |
| reviewer2 | V3-04 | ISSUE-0182 | P3 |
| reviewer2 | V3-05 | ISSUE-0183 | P3 |
| reviewer2 | V3-06 | ISSUE-0184 | P3 |
| reviewer2 | V3-07 | ISSUE-0185 | P3 |
| reviewer2 | V3-08 | ISSUE-0186 | P3 |
