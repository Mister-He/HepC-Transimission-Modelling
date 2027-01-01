# Reviewer 2 (technical), round 5

**Task:** T-R5-REV2. **Snapshot:** `refs/review/round5-baseline` = `9e48371` (parent `baf7bf7`), reviewed read-only.
**Inputs:** `review/rounds/round_004/integrated_rebuttal.md` (Part B, and the V3-04/V3-05 answers in Part A); the diff
`baf7bf7..9e48371`; Manuscript, SI, `data/README.md`, `scripts/model/sim.cpp`, `scripts/run_calibration.R` and
`scripts/run_mcmc_reference.R`; my round-4 feedback and status file. **Date:** 1 January 2027. I did not read reviewer
1's round-5 feedback.
**Per-issue status:** `reviewer2_issue_status.csv`, 148 rows: the 121 round-1 issues, V2-01 to V2-15, V3-01 to V3-08
and the new V4-01 to V4-04. **Checks:** `review/technical_audit/checks/r5_*`, plus `r4_recompute.py` rerun.

## Verdict

**Accept on technical grounds, once the author-only items are closed.** All eight round-4 items (V3-01 to V3-08) are
resolved, and so is V2-06/DAT-02. I found no reopened or recurring problem. The four new items are nits.

Three P2 items remain, unchanged and **BLOCKED** on the author, not on analysis:
- DAT-03 and STR-03: the mapping of the 11,000 survey estimate to D+F+X.
- MS-05: the `[VERIFY]` markers, still 8 in the Manuscript and 5 in the SI.

REP-02 (CI on a pushed commit) also needs the investigator. No further model runs are needed.

## 1. What changed, and whether the numbers still reproduce

| Check | Result | Evidence |
|---|---|---|
| Scope of the diff | No file under `output/` or `logs/` changed. Code changes are the `git_provenance()` helper in two run scripts and a comment in `sim.cpp`. | `git diff --stat baf7bf7 9e48371` |
| `sim.cpp` | Every changed line is a comment, so the compiled model is unchanged. The round-4 bit-identity result (30/30) therefore still applies. | diff filtered to non-comment lines: empty |
| Reference-case tables | `r4_recompute.py` rerun against the current outputs: 0 mismatches. | `r4_recompute.log` (unchanged) |
| Tests | 10 files, 320 PASS, 0 FAIL. The working tree matched the baseline afterwards, apart from the coordinator's state files. | `r5_tests.log` |
| `git_provenance()` | Extracted from both scripts and run in four cases. The repository root gives `git status`. `logs/frozen_20270101_ref` gives "frozen copy, not the repository top level". A non-repository directory and git removed from `PATH` both give "git unavailable or not a repository". | `r5_git_provenance.R`, `.log` |

I checked every number added in this round against `reference_case_summary.csv`, `refit_summary.csv` or the draws:

- **Results and S8.4, 5,000 appointments.** The 95% bounds go beyond ±1.5 points in six of the 11 refits and in the
  PSA, as stated.
  - The six: relapse032 (−6.8, 3.7), relapse10 (−7.2), π 0.85 (−5.0, 4.0), jcount (−1.9, 2.4), liver (2.2) and
    disp (1.9). The PSA's bounds are −2.6 and 3.1.
  - The bounds stay within ±1.5 in cess10, cess20, π 0.60, cprior and revised, with the main fit's upper bound at 1.5.
  - "Seven of the 13 posteriors" is correct. The extremes are −7.2 and 4.0.
  - Medians go beyond 0.5 only in the three resumption refits, plus jcount for liver deaths (0.9).
- **8,000 appointments.** "At most 0.5 points; largest −0.50 at ω = 0.032" is right. The exact median is −0.5002; as
  rounded, I accept it.
- **Discussion, Γ and ratio of ratios.** The Discussion now gives Γ in both configurations, and all pairs match:
  - main fit 13.3 / 12.8;
  - π 0.60: 7.2 / 7.0;
  - cessation: 10.3 / 10.0 and 7.1 / 6.9;
  - ranges: 7.2–12.9 / 7.0–12.4.

  The ratio of ratios for the other refits is 0.90–1.01 in both configurations.
- **Discussion, liver refit.** "66.8% instead of 95.0%" matches the minimum joint attainment at 5,000 appointments.
- **SI S1.2 and `data/README.md`.** The stored targets are 13/102, 192/1,001, 242/806, 364/754, 296/557 and 63/147, summing
  to 1,170. On the same denominators the current extract gives 6, 195, 237, 366, 296 and 65, summing to 1,165. This
  agrees with `r4_v206_ages.log`.

## 2. Round-4 items

| Item | Status | Note |
|---|---|---|
| V3-01 F and X swapped in S8.4 | RESOLVED | Both sentences corrected; they match the attainment file. |
| V3-02 provenance of the prison targets (V2-06, DAT-02) | RESOLVED | Now states year-end-age denominators with an earlier extract's numerators. |
| V3-03 robustness sentence at 5,000 | RESOLVED | See §1. Label nit in V4-01. |
| V3-04 "shares unchanged" with the liver refit | RESOLVED | Scoped to Table S12; adds the reference-case 66.8% against 95.0%. |
| V3-05 Γ from two configurations | RESOLVED | Both configurations labelled in the Discussion. The S8 preamble separates S8.1–S8.3 from S8.4. |
| V3-06 guard criterion | RESOLVED | Criterion kept, and the comment now calls it a heuristic and states the sufficient condition. The checked draws meet it (2·total·Δt ≤ 0.11). I accept the authors' report that the strict condition would stop stable test configurations; I did not rerun those. |
| V3-07 provenance message | RESOLVED | Tested, see §1. Residual nit V4-04. |
| V3-08 minimum-over-allocations bias | RESOLVED | Stated in S8.4. |

All residual round-1 items keep their round-4 status:
- BLOCKED: DAT-03/STR-03, MS-05, MS-16 and REP-02.
- ACCEPTED_LIMITATION: DAT-01, STR-05, the disclosed data and modelling items, and V2-09.
- DEFERRED: REP-03, REP-06, SI-03, COD-01/04/06 and NUM-03.
- PARTIAL: XA-08; the scenario driver still writes no code hash, but the batch manifests cover it.

None affects a reported number.

## 3. New items (round 5), all nits

**V4-01. Refit labels differ between sections.** The Results say "weaker-data refit" and S8.4 "refit with weaker data",
but the S8.1 heading is "Weaker observation model (`disp`)". The Results say "liver-progression refit" where S8.4 says
"liver-hazard refit". Use the S8.1 names throughout so readers can map each refit.

**V4-02. "About a third fewer".** The Abstract's "about a third fewer deaths with alternative liver-progression inputs"
now follows the 2026–2050 figures only. There the reduction is 28% (liver) to 31% (revised); over 2026–2030 it is 38%.
That is acceptable as "about", but "a quarter to a third" would be exact.

**V4-03. "About 2 points".** The Abstract's "by about 2 points where more people resumed injecting" understates the
range: the acquisition medians at 5,000 are 2.0–3.3. "About 2–3 points" would be exact.

**V4-04. The new "git unavailable" branch is unreachable in `run_calibration.R`.** That script still sets `git_sha`
with `system("git rev-parse HEAD", intern = TRUE)`, in the working directory and without `tryCatch`. Without git the
run stops there, before `git_provenance()` can report "git unavailable". `run_mcmc_reference.R` already wraps the call
and uses `-C ROOT`; do the same here. This predates the current revision.

## 4. Conditions for acceptance (technical)

1. Optional: fix V4-01 to V4-04 (text, and one line of code).
2. Author-only:
   - resolve the `[VERIFY]` markers (MS-05);
   - tag the snapshot and push so CI can confirm REP-02;
   - record the D+F+X mapping decision (DAT-03/STR-03);
   - confirm the treatment-unit throughput (MS-16).

## 5. Files

- `review/rounds/round_005/reviewer2_feedback.md` (this file) and `reviewer2_issue_status.csv`.
- Checks in `review/technical_audit/checks/`:
  - `r5_git_provenance.R` and `.log`;
  - `r5_tests.log`;
  - `r5_build_status.py`;
  - `r4_recompute.py`, rerun (0 mismatches).
- No research file was modified, and nothing was committed.
