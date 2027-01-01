# Final report: multi-session review of the HCV prison-treatment model

**Coordinator:** review_coordinator. **Date:** 1 January 2027. **Outcome:** terminated after round 5 under **Criterion B (recurrence-based stagnation)**.

This is a stagnation stop, not an acceptance. Both reviewers now recommend acceptance on their own grounds. Submission is still blocked by items that only the investigator can close.

## 1. Executive summary

| | |
|---|---|
| **Starting snapshot** | `acb4c0c` plus the uncommitted revision answering rounds 1–2. This was committed with investigator approval as `fc9e8cf` on local branch `review/round3-baseline`, and it was the round-3 baseline. |
| **Ending snapshot** | `refs/review/round5-baseline` = `9e48371` (tree `c7481177`). The working tree is identical at termination. Branch `review/liver-deaths-recalibration` still points at `fc9e8cf`. Rounds 3–5 are uncommitted in the working tree, and each is fingerprinted under `refs/review/`. |
| **Rounds completed** | 5 review rounds:<br>• rounds 1–2 were completed before the coordinator joined and were reconstructed from archives;<br>• rounds 3–5 were run by the coordinator. |
| **Round-5 verdicts** | reviewer1: accept on scientific grounds, subject to two P3 fixes.<br>reviewer2: accept on technical grounds once the author-only items are closed.<br>Neither found a P0, P1 or P2 issue. |
| **Why it terminated** | Neither reviewer raised a new substantive issue in round 5. Every outstanding substantive issue (ISSUE-0006, 0009, 0128, 0142) has at least 2 consecutive recurrences. All of them are blocked on the investigator or on unavailable data. |

## 2. Issue statistics (`review/issue_registry.json`)

| Measure | Count |
|---|---|
| Unique issues (3 further merged as duplicates) | 188 |
| Raised by reviewer2 / reviewer1 / external round-1 review | 147 / 46 / 1 |
| Raised independently by both reviewers | 6 |
| Resolved (accepted by the reviewer) | 152 |
| Accepted limitations (reviewer accepted the disclosure) | 16 |
| Open at termination | 19 |
| Awaiting re-review by a reviewer outside the cycle | 1 |
| Reopened during the cycle | 1 (ISSUE-0164, prison-target denominators; fixed in round 4, accepted in round 5) |
| Issues with ≥1 consecutive recurrence | 52 |
| Remaining P0/P1 | 0 |
| Remaining P2 | 4, all author- or data-blocked |

The 19 open issues break down as follows:

| Severity and status | Issues |
|---|---|
| 4 P2, blocked | ISSUE-0006, 0009, 0128, 0142 |
| 10 P3, deferred, blocked or partly addressed | ISSUE-0044, 0045, 0079, 0086, 0088, 0098, 0110, 0113, 0114, 0121 |
| 5 new round-5 P3 items | ISSUE-0187 to ISSUE-0191 |

The issue awaiting re-review is ISSUE-0151, which no managed reviewer owns.

## 3. Substantive revisions

- **Framing.** The title no longer promises an allocation rule. The paper leads with a realistic reference case: prison treatment from 2019, hospital care at 0.5 a year from 2018, and unused appointments reassigned. It also leads with the stable ratio of ratios rather than absolute attainment.
- **Structural robustness.** 12 refits were added:
  - injecting careers of 10 and 20 years;
  - return to injecting at 0.032 and 0.10;
  - π of 0.60 and 0.85;
  - liver progression, the revised chain, the contact prior, prison counts and dispersion.

  The reference case was also run on every refit posterior and on the PSA (26 runs, SI S8.4). The direction of the trade-off, a ratio of ratios near 1 (0.90–1.02) and Γ > 0 held everywhere.
- **Corrected headline.** "Reaching both benchmarks at 5,000 appointments in about 95% of projections" now applies to the main fit only. Across the refits it is 36–100%, and it is 76% in the PSA; at 8,000 it is at least 94%. The liver-death benchmark is what limits it. Absolute liver deaths averted are about a third fewer under alternative liver inputs (1.5–4.2 over 2026–2030).
- **Code.** The changes are:
  - the new model options are off by default and bit-identical at defaults (tested);
  - the MCMC prior overwrite is fixed;
  - a stability guard was added to `sim.cpp`;
  - the calibration drivers share a `git_provenance()` helper;
  - `audit_response.R` was corrected and its outputs regenerated (no number changed).
- **Data documentation.** The prison targets are documented as year-end-age proportions: 13/102 … 63/147. The pilot return rate now has a source.
- **Validation.** On the final snapshot, all 10 test files give 320 checks and 0 failures. reviewer2 independently reproduced every cell of the reference-case tables from the draws, with 0 mismatches across 13 posteriors.

## 4. Remaining unresolved issues

| Issue | Criticism | Reviewer(s) | Sev. | Rounds / consecutive | Attempts | Why unresolved | Needs |
|---|---|---|---|---|---|---|---|
| ISSUE-0142 | 13 `[VERIFY]` markers (8 in the Manuscript, 5 in the SI); ethics, data access, funding, competing interests, code availability | both | P2 | r1: 1–5 / 4; r2: 1,3,4,5 / 3 | Marked in every round; one SI marker resolved with a source | Only the author can supply these facts | Investigator |
| ISSUE-0128 | Overlap with the Park 2025 preprint not disclosed; novelty may be overstated | reviewer1 | P2 | 1,3,4,5 / 3 | Flagged as BLOCKED | Needs the author's knowledge of that work | Investigator |
| ISSUE-0006 / 0009 | What the Teo 2019 figure of 11,000 counts, and how it maps to D+F+X (X is 84% of it) | reviewer2 | P2 | 1,3,4,5 / 3 | Disclosed; the 3,470 variant was run | Only the survey authors can confirm the estimand | Data custodian / investigator |
| ISSUE-0079, 0044 | Treatment-unit throughput; CI on a pushed, tagged commit | reviewer2 | P3 | / 3 | — | Needs the investigator | Investigator |
| ISSUE-0045, 0086, 0088, 0098, 0110, 0113, 0114, 0121 | Lockfile, input and code hashes, sourced input table, refactoring, tail-draw step-size study | reviewer2 | P3 | / 3 | Deferred | Not needed for any reported number | Optional, before submission |
| ISSUE-0187 to 0191 | See the list below | both | P3 | 5 / 0 | None: raised in the final round | The cycle stopped before the revision | About 15 minutes of text and code edits |

The five round-5 P3 items are:
- ISSUE-0187: SI S1.2 should say "number screened", not "numbers in prison".
- ISSUE-0188: the Abstract should say "2–3 points", not "about 2".
- ISSUE-0189: refit labels are inconsistent between the Results and the SI headings.
- ISSUE-0190: the Abstract's "about a third fewer" sits on the 2026–2050 figures, where it is 28–31%.
- ISSUE-0191: in `run_calibration.R`, the `git_sha` call needs a `tryCatch`.

**Cause of stagnation:** missing investigator input and unavailable data. This is not a scientific disagreement, and nothing shows the rebuttals were inadequate.

**Convergence caveat (accepted, not resolved):** the cess10, cess20 and revised refits have R-hat 1.010–1.013 on short chains. The text carries the caveat, and the long-chain rerun was deferred.

## 5. Repository integrity

- **Git state.**
  - HEAD is `fc9e8cf` on `review/liver-deaths-recalibration`, and the local branch `review/round3-baseline` also points at `fc9e8cf`.
  - Rounds 3–5 are uncommitted in the working tree. They are fingerprinted as `refs/review/round4-baseline` (`baf7bf7`) and `refs/review/round5-baseline` (`9e48371`), without moving any branch.
  - **Nothing has been pushed.** The push of `review/round3-baseline` is still waiting for the investigator's go-ahead.
- **Main changes.**
  - Since `acb4c0c`, `scripts/` has 17 files changed (+790/−61).
  - The Manuscript and SI and their builds have changed.
  - New outputs: `output/scenarios_2026_*_ref`, `*_bg`, `*_j2019` and `output/scenarios_2026_audit/reference_case_*.csv`.
  - Round-by-round diffs: `git diff acb4c0c refs/review/round5-baseline` and the `refs/review/*` refs.
- **Validation performed.**
  - The coordinator reran the test suite after each revision: 0 failures every time.
  - Placeholder and `[VERIFY]` counts were checked.
  - Builds are newer than their sources.
  - The S8.4 counts and the ISSUE-0174 refit list were checked against the CSVs.
  - Batch logs show completion markers and no failed steps.
- **Not performed.** Long-chain MCMC for three refits, and the pre-submission reproducibility items listed above.
- **Stale or unverified outputs.** None are known. reviewer2 reports no `output/` or `logs/` change in round 5, and the reference-case tables reproduce.
- **Restricted data.** `data/sps.csv` and `output/cleaned_data.rds` are gitignored and appear in no snapshot.

## 6. Publication readiness

- **Ready for submission.** These findings survived every refit and the PSA, and both reviewers accept them:
  - the direction of the 1,000-appointment trade-off;
  - the ratio of ratios near 1, so timing does not change the proportional effect;
  - earlier prison treatment narrows the contrast by Γ of 6–13 points;
  - cumulative deaths are better than single-year liver-death benchmarks.
- **Publication risks.**
  - Attainment at 5,000 appointments depends on the model.
  - The results depend on the 11,000 population estimate.
  - The modelled prison is smaller than the real one.
  - The hospital-care rate is assumed.

  All four are disclosed in the paper.
- **Investigator decisions needed before submission:**
  - ISSUE-0142: declarations and `[VERIFY]` markers;
  - ISSUE-0128: Park 2025;
  - ISSUE-0006 and ISSUE-0009: the D+F+X estimand, or at least a stated position on it;
  - whether to commit the working tree, then push and tag it (ISSUE-0044).
- **Cannot be fixed by automated revision:** the missing Singapore data (detainee injecting share, prison DAA uptake, DAA price, injecting-career length, hospital DC/HCC treatment).

## 7. Operational summary

| | |
|---|---|
| **Usage interruptions** | None. The peak was 25% of the 5-hour limit and 11% of the weekly limit. The 95% pause threshold was never reached. |
| **Recovery events** | The coordinator joined mid-cycle, after round 2, and rebuilt its state from the archives. One context compaction, recovered from `review/state.json`. |
| **Session failures** | None. reviewer1 could not write to the main checkout, so the coordinator archived its files from its worktree (checksums match). |
| **Automation** | The background watcher (`review/checkpoints/watch.sh`) was stopped. No cron jobs were scheduled. |
| **Status line** | The usage status line (`review/usage/statusline.sh`) is still registered in `~/.claude/settings.json`; it only reads and records data. The previous settings are in `~/.claude/backups/settings.json.pre-review-statusline`. |
| **Managed sessions** | All four were told the cycle has ended and to stop work with nothing reverted. Their state at the close is recorded in `review/event_log.jsonl`. |
| **Records** | `review/rounds/round_001` to `round_005`: feedback, rebuttals, integrated letters, validation reports and summaries, all read-only once final. Also `review/issue_registry.json`, `decision_log.md`, `event_log.jsonl`, `state.json` and `checkpoints/`. |

## Addendum (1 Jan 2027, 20:05): round-5 P3 fixes made at the investigator's request

The investigator asked for ISSUE-0187 to ISSUE-0191 to be fixed after termination. The coordinator made the edits directly. No reviewer has re-reviewed them.

| Issue | Fix |
|---|---|
| ISSUE-0187 | SI S1.2 now says the denominators are the numbers *screened* among people in prison on 31 December 2015 (3,367 of the 8,725 held) |
| ISSUE-0188 | Abstract: "by 2–3 points (medians)" |
| ISSUE-0189 | The Results and S8.4 now use "liver-hazard refit" and "weaker-observation-model refit". The `build.py` table label is now "Weaker observation model" |
| ISSUE-0190 | Abstract: "with alternative liver-progression inputs, 28–38% fewer deaths were averted". This covers 38% over 2026–2030 and 28–31% over 2026–2050 |
| ISSUE-0191 | `run_calibration.R`: `git_sha` is NA when git is missing or ROOT is not a repository, instead of stopping the run. Tested for the repository, a non-repository directory and git off PATH |

**Checks after the fixes:**
- `python3 -B docs/result/build.py` exited 0, and the builds are newer than their sources.
- The tests still pass: all 10 files, 0 `[FAIL]`.
- The Abstract is 343 words.

The working tree now differs from `refs/review/round5-baseline`.

**ISSUE-0006/0009 (investigator decision, 1 Jan 2027).**
- The Methods section "Estimating the population at risk" now states the investigator's position: the pilot estimate of 11,000 is taken to count everyone in the community who had ever injected (D, F and X), not only people injecting currently.
- The Discussion adds one limitation sentence: if the pilot counted only people injecting currently, the model understates the number still injecting and overstates the share who had stopped.
- After the edit, the documents were rebuilt and the tests passed with 0 failures. No reviewer has re-checked it.
