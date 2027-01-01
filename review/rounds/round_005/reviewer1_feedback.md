# Reviewer 1: round 5 feedback (T-R5-REV1)

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"

**Snapshot:** `refs/review/round5-baseline` = `9e48371` (parent `baf7bf7`), read-only, 1 Jan 2027.

**Read:**
- `git diff round4-baseline round5-baseline -- docs data scripts`: Manuscript and SI word diff, and every code change.
- The changed Manuscript paragraphs in context.
- SI S1.2, S7, the S8 preamble and S8.4.

**Not read:** `review/rounds/round_005/reviewer2_feedback.md`. I have not contacted reviewer 2.

**Standard:** each verdict below comes from the artefacts: the text at `9e48371`, `reference_case_summary.csv`, `reference_case_attainment.csv` and the draw files. It does not rest on the letter.

---

## 1. Verdict

**Accept on scientific grounds, subject to two P3 corrections. No P0, P1 or P2 issue remains.**

Submission still waits on the author-only items: the Park 2025 overlap, the Declarations, and the `[VERIFY]` markers (7 in the Manuscript, 5 in the SI). Reviewers cannot close these.

Every round-4 item is resolved in the artefacts. The one substantive correction, R4-1 (the list of refits exceeding the 1.5-point bound at 5,000 appointments), is now complete and consistent in three places:

| Document | Statement |
|---|---|
| Results | "six of the 11 refits … and the probabilistic analysis" |
| SI S8.4 | "seven of the 13 posteriors" |
| SI S8.4 | "within 1.5 points" list: main, two cessation refits, π = 0.60, c prior, revised |

All three agree with my recomputation (round-4 §4.1).

In this revision the code changed only in two places, neither affecting outputs:
- a comment in `sim.cpp`, which now correctly calls the RK4 guard a heuristic and states the sufficient Gershgorin condition;
- refactored provenance labelling in the two calibration scripts.

All 10 test files pass.

This is my fifth reading. The paper now claims what the outputs support and labels what is fragile. It defines its reference case and separates that case from the stress tests. I have no further scientific objections.

---

## 2. Status of round-4 items

| Item | Verdict | Evidence at `9e48371` |
|---|---|---|
| **R4-1** (P2) Incomplete exception list at 5,000 | **Resolved** | Results and S8.4 now name jcount ("prison-stock target"), liver and disp ("weaker data") alongside the relapse and π 0.85 refits. The probabilistic analysis is also named, with the extremes −7.2 and 4.0. The median statement was split from the bounds statement: "medians within 0.5 except …; for liver deaths, the prison-stock target (0.9)". All values match `reference_case_summary.csv`. |
| **R4-2** "less than 0.5" | **Resolved** | "At most 0.5" in the Abstract, Results and S8.4. S8.4 names the extreme case: −0.50, ω = 0.032. |
| **R4-3** Reference-case refit attainment attributed to "capacity" | **Resolved** | Results: "limited in every case by the 2030 liver-death benchmark, which hospital care depresses … We therefore state the 5,000 and 8,000 boundaries from the contrasts, not from these shares." S8.4 is reworded the same way. S8.4 adds that the minimum over allocations is biased low. |
| **R4-4** S8 preamble contradicted S8.4 | **Resolved** | "S8.1–S8.3 use … S8.4 instead uses the manuscript's reference case …", with the Γ 12.8 vs 13.3 example. |
| **R4-5** "does not depend" | **Resolved** | The Abstract Conclusions now say "Its ratio-scale effect on remaining acquisitions was similar under both prison histories in every fit". The Discussion says "similar" rather than "the same". |
| **R4-6** Abstract 461 words | **Resolved** | 351 words (`wc -w`). The cut material is now in Results and S8.4, and nothing in the Abstract lacks support in the main text. |
| **R4-7** S7 silent on which commit the S8.4 runs used | **Resolved** | S7 states that the S8.4 runs came from `frozen_20270101_ref` with no solver, driver or input differences from `fc9e8cf`. It also says `baf7bf7` differs only in the stability check, a comment and the provenance labels, and cites a five-draw bit-identity rerun. |

### Carried items

| Item | Verdict |
|---|---|
| P1-6 / R2-6 Provenance | **Resolved.** Both snapshots are committed refs, and every run since round 2 has a frozen manifest. The helper now also handles a missing git. A public release tag remains an author task. |
| P1-7 / R2-8 / P2-13 Park 2025, Declarations, `[VERIFY]` | **Unresolved (author).** Counts unchanged: Manuscript 7, SI 5. |
| All earlier round-1 to round-3 items | Resolved or acceptable; no regression found in the diff. |

The Discussion also gained extra reference-case values, which I verified against `reference_case_summary.csv`:
- Γ 7.0 vs 12.8 at π 0.60;
- Γ 7.0–12.4 across the π range;
- Γ 10.0 and 6.9 in the two cessation refits;
- 66.8% vs 95.0% attainment for the liver refit.

---

## 3. New issues (round 5)

| ID | Severity | Evidence status | Location | Problem | Required change |
|---|---|---|---|---|---|
| R5-1 | P3 | Confirmed from the SI itself | SI S1.2 (line ~70): "These denominators are the numbers in prison on 31 December 2015 grouped by age on that date" | The denominators 102, 1,001, 806, 754, 557 and 147 sum to 3,367, the number with a recorded screening result, not the 8,725 in custody. Line ~66 of S1.2 gives coverage as 102/112 below 20 and 557/2,242 at 50–59. The new explanation of the stored targets, current-age proportions with an earlier numerator, is otherwise correct: I checked the six fractions against the stored proportions (12.75, 19.18, 30.02, 48.28, 53.14, 42.86%) and the 1,170 and 1,165 totals. It supersedes the round-3 "age at admission" account without contradiction elsewhere. | Change to "the numbers **screened** among those in prison on 31 December 2015, grouped by age on that date". |
| R5-2 | P3 | Confirmed | Abstract Results: "but by about 2 points where more people resumed injecting" | The medians in those three refits are −2.0, −2.3 and −3.3 points for acquisitions, with 95% bounds to −7.2. "About 2" understates the largest. | "by 2–3 points where more people resumed injecting". |

No P0, P1 or P2 issues were found.

---

## 4. Verification performed

- **Code:** `git diff round4-baseline round5-baseline -- scripts/`. In `sim.cpp` only a comment changed (lines 519–525). `run_calibration.R` and `run_mcmc_reference.R` factor the provenance label into `git_provenance()` and add a case for a missing git; this is behaviour-preserving for model outputs.
- **Tests:** `Rscript scripts/run_tests.R --scope all` gives **10 test files pass**.
- **Numbers:** every new or changed figure in the Abstract, Results, Discussion and S8.4 was compared with `output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`. These are the same files I recomputed from the draw files in round 4, and they are unchanged in this diff.
- **S8.4 group label:** the π = 0.85 attainment at 2,000 appointments relabelled from X to F is correct. S2000_F25_sp is 100%, F50_sp 98.0% and F75_sp 51.2%.
- **Length:** the Abstract is 351 words.
- **Placeholders:** 7 `[VERIFY]` markers in the Manuscript and 5 in the SI.

---

## 5. Remaining author actions before submission (not reviewer items)

1. Park 2025: confirm shared code, targets and figures, and state them in the cover letter.
2. Declarations: ethics and data access, contributions, funding, competing interests, repository link.
3. The remaining `[VERIFY]` items:
   - national source for the injecting share;
   - prison treatment uptake since 2019;
   - ETT throughput;
   - archived aggregate draws.
4. A public release tag for the submitted snapshot.
5. R5-1 and R5-2, one line each.

I do not need to see the manuscript again for R5-1 and R5-2. A diff check by the coordinator is sufficient.
