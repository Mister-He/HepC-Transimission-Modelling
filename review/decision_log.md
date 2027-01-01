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
