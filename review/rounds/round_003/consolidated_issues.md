# Round 3: consolidated issues

Sources (originals, read-only): `reviewer1_feedback.md` (reviewer1, verdict: minor revision), `reviewer2_feedback.md` and `reviewer2_issue_status.csv` (reviewer2, verdict: minor-to-moderate revision). Both reviewed `fc9e8cf` independently; each confirmed it did not read the other's file. Permanent IDs are in `../../issue_registry.json`.

**Neither reviewer found a P0 or P1 issue.** Both reproduced the rebuttal numbers, and both report that the 10 test files pass.

## Open substantive (P2) issues

| Issue | Comments | Recurrence | Owner (collab.) | Core of the concern |
|---|---|---|---|---|
| ISSUE-0152 | R3-1 | new | RB1 (RB2) | Reference-case attainment is set entirely by the 2030 liver-death benchmark, which penalises survival; the Abstract headlines it |
| ISSUE-0153 | R3-2 | new | RB1 | 38 acquisitions (2026–30) set against 39 liver deaths (2026–50); the 2026–50 acquisition count is 60 |
| ISSUE-0154 | R3-3 | new | RB1 (RB2) | Ratio-of-ratios stable (0.90–1.02) in every refit; the text understates it; only additive Γ moves |
| ISSUE-0159 | V2-01 (+ STR-01 residual) | new | RB2 (RB1) | Reference case never run on refit or PSA posteriors, and relapse refits lack 2019 runs; "≥95% at ≥5,000" is exactly 95.0% on the main fit |
| ISSUE-0160 | V2-02 (+ MAT-08 residual) | new | RB1 (RB2) | Abstract absolute liver-death counts come from a main fit that overstates 2015 liver deaths about 2.5-fold (41.1 vs 16.5, liver refit) |
| ISSUE-0001 | STR-02 | R2: 1st recurrence | RB1 text / RB2 numbers | Discussion ¶1 still says "about 13 points" without the condition; refits not in the reference case (→ V2-01) |
| ISSUE-0002 | STR-01 | R2: 1st | RB2 | Relapse refits have no 2019-history runs (→ V2-01) |
| ISSUE-0012 | MAT-08 | R2: 1st | RB1 | Abstract/Results lead with main-fit absolute counts (→ V2-02) |
| ISSUE-0141 | P2-12 → R3-4 | R1: 2nd | RB1 (RB2) | cess10/cess20/revised (R-hat 1.010–1.013, half-length chains) are quoted in the Discussion without a caveat. *Reviewer2 judges convergence adequate; reviewer1 asks only for a caveat, not reruns.* |
| ISSUE-0004 | DAT-01 | R2: 1st | RB2 | Disclosed; cannot close without detainee route data. The PPC omits the prison-stock term |
| ISSUE-0006, -0009 | DAT-03, STR-03 | R2: 1st | RB2 | Disclosed; D+F+X mapping of Teo 2019 unverified |
| ISSUE-0011 | STR-05 | R2: 1st | RB2 | Disclosed; deferred (heroin-era back-cast) |
| ISSUE-0128 | P1-7 | R1: 1st | investigator | Park 2025 overlap `[VERIFY]`: author-only |
| ISSUE-0142 | P2-13 + MS-05 | R1: 2nd; R2: 1st | investigator | 13 `[VERIFY]` markers and the declarations: author-only |

## Open P3 issues

56 issues. The new ones are R3-5…R3-9 and V2-03…V2-15. R3-6 and V2-14 are the same issue (ISSUE-0167). The rest are reviewer2 round-1 P3 items still partial (see `reviewer2_issue_status.csv`).

## Cross-reviewer notes

- **R3-6 = V2-14:** the Discussion ¶1 sentence is repeated. It is raised independently by both reviewers.
- **P2-13 = MS-05:** the author-only `[VERIFY]` items. Merged.
- **Convergence (R3-4 vs reviewer2 §2):** both reviewers accept the numbers. Reviewer1 wants a caveat in the text. Reviewer2 also notes the letter wrongly claims "same chain length" (V2-12). Resolution: add the caveat and correct the letter. No reruns needed.
- **Reference case (R3-1, V2-01):** both reviewers question how robust the new reference-case headline is, from different angles (which benchmark binds vs. which posteriors were run).

## Termination check after round 3

- **Criterion A (convergence):** not met. Substantive P2 issues remain for both reviewers.
- **Criterion B (stagnation):** not met. Both reviewers raised new substantive issues (R3-1…R3-3, V2-01, V2-02).
- **Criterion C (blocker):** no workflow blocker. The author-only items (ISSUE-0128, ISSUE-0142) block submission, not revision.

**Decision:** proceed to revision, then round 4.
