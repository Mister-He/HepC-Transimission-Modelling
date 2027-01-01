# Decision log (review coordinator)

## 2026-12-31: recovery
- Found the cycle mid-revision. Round 1: reviewer1 (`adversarial_review.md`) and reviewer2 (`technical_audit/`), both at `acb4c0c`. An external review `docs/critical_review.md` (author not a managed session) is answered alongside round 1 by rebuttal_reviewer1. Round 2: reviewer1 alone (`second_round_review.md`). Recorded as an unsynchronised round; not repeated.
- Rebuttal sessions are waiting on four nohup batches (ETA 1 Jan 2027, ~03:00 to midday). Their own file-ownership split is sound and is adopted as is (see `state.json`). No intervention in running work.
- Next synchronised review is round 3 for both reviewers, after the barrier in `state.json`.
- Issue registry: reviewer2's 121 lead issues kept one-to-one; duplicates within reviewer2 stay as extra comment IDs. Cross-reviewer exact duplicates merged: P1-8/M6 with SCN-04, P2-9 with REP-01. Broader overlaps (e.g. P1-3 with DAT-01/03/04, IDN-02, STR-03, UNC-02) are recorded as `related_issues`, not merged, because they differ in substance.
- R2-1, R2-6, R2-8 are recorded as first recurrences of P1-2, P1-6, P2-13. P1-3 and P2-12 recur through partial resolution (reviewer1's R2 table).
- Usage monitoring: no status line existed, so `review/usage/statusline.sh` was registered in `~/.claude/settings.json` (backup kept).
- Open investigator decision B-1: commit/tag the revision for the round-3 baseline.

## 2026-12-31 23:30: baseline commit (B-1 resolved by investigator)
- Investigator approved a local commit pushed to a separate branch. Plan: at round-3 dispatch, create `review/round3-baseline` from the working tree, commit (no Co-Authored-By trailer, per user preference), `git push -u origin review/round3-baseline`. `review/liver-deaths-recalibration` is not pushed or rewritten. Repo is PUBLIC (told to investigator).
- Excluded: gitignored restricted data, nested worktrees (`logs/wt_*`, `.claude/worktrees/`). Large generated outputs listed to the investigator before pushing.

## 2027-01-01: round 3 consolidated
- Both reviewers: no P0/P1. Open P2: R3-1, R3-2, R3-3, R3-4 (= P2-12, reviewer1's 2nd recurrence), V2-01, V2-02; reviewer2 residual P2s STR-01, STR-02, MAT-08 (actionable) and DAT-01, DAT-03/STR-03, STR-05 (disclosed data limits); author-only P1-7, P2-13/MS-05.
- Termination: not met (new substantive issues from both reviewers).
- R3-4 vs reviewer2: no reruns; caveat in text plus correction of the letter's "same chain length" claim (V2-12). This is a routine resolution, supported by both reviewers' evidence.
- V2-01 requires new scenario runs. The coordinator asked RB2 for a run list and cost before launch (usage constraint).
- reviewer1 could not write to the main checkout. The coordinator archived its feedback from its worktree as part of normal archiving (sha256 recorded).

## 2027-01-01 13:xx: V2-01 outcome changes a headline claim
- The reference case on 11 refits plus PSA shows that joint attainment at 5,000 appointments is not robust: 36.2% (cess10) to 100% across refits and 76.4% in the PSA. The liver-death benchmark is always the one that fails. At 8,000 appointments it is at least 93.8% everywhere.
- The coordinator checked these against output/scenarios_2026_audit/reference_case_attainment.csv and they match.
- Decision: accept the evidence-based downgrade of "≥95% at ≥5,000 / allocation matters little above 5,000". RB1 adopts the wording in the Abstract, Conclusions, Results and Discussion. The findings that survive are the trade-off direction, the ratio-of-ratios and Γ>0. No investigator decision is needed because this is a correction, not a change of aim.

## 2027-01-01: round 4 consolidated
- Both reviewers say minor revision, with no P0 or P1. There is one new P2: ISSUE-0174 (reviewer1 R4-1 = reviewer2 V3-03, a false robustness sentence). It is merged because both comments point at the same sentence. Severity is P2, the higher of the two ratings.
- V3-02 is recorded as a recurrence on ISSUE-0164 (V2-06, reopened), not as a new issue. MS-05 in round 4 is credited to ISSUE-0142, the target of the earlier merge.
- Termination: not met, because ISSUE-0174 is new and substantive. The next round is text-only.
- If round 5 brings no new substantive issue, the remaining P2s (0006, 0009, 0128, 0142) are all author or data blockers with at least 2 consecutive recurrences. Criterion B would then apply.

## 2027-01-01: round 5 and termination (Criterion B)
- reviewer1 accepts on scientific grounds subject to two P3 fixes. reviewer2 accepts on technical grounds once the author-only items are closed. Neither found any P0, P1 or P2 issue.
- New items are P3 only: ISSUE-0187 (R5-1), ISSUE-0188 (R5-2 = V4-03), ISSUE-0189 (V4-01), ISSUE-0190 (V4-02) and ISSUE-0191 (V4-04).
- Outstanding substantive issues:
  - ISSUE-0142 ([VERIFY] markers and declarations): 4 consecutive recurrences for reviewer1, 3 for reviewer2.
  - ISSUE-0128 (Park 2025): 3 for reviewer1.
  - ISSUE-0006 and ISSUE-0009 (D+F+X estimand): 3 each for reviewer2.
- Criterion B is met, so the workflow is terminated. The stagnation is caused by items only the investigator or a data custodian can close. It does not mean a scientific disagreement, and it does not mean the paper is ready for submission.
- The five round-5 P3 items were not sent for revision, because the specification requires termination before the next revision dispatch. They are listed in the final report as a short optional task.
