# Round 4: consolidated issues

- **Snapshot reviewed:** `refs/review/round4-baseline` = `baf7bf7`, by both reviewers independently. Neither read the other's feedback.
- **Verdicts:**
  - reviewer1: minor revision, close to acceptance on scientific grounds, with no P0 or P1.
  - reviewer2: minor revision, with no P0 or P1 open for analysis. It confirmed that the S8.4 tables reproduce from the draws with 0 mismatches over 13 posteriors, that sim.cpp is bit-identical to the code that ran the batch, and that the tests give 320/0.
- **Round-3 items:**
  - reviewer1 found R3-1 to R3-9 and P1-6 resolved.
  - reviewer2 found V2-01 and V2-02 resolved. Of its 144 rows, 105 are resolved, 16 are accepted limitations, 7 deferred, 5 blocked and 3 partial, and 8 are new.

## New issues

| Issue | Reviewer comment(s) | Severity | Problem |
|---|---|---|---|
| ISSUE-0174 | reviewer1 R4-1 (P2) = reviewer2 V3-03 (P3) | P2 | The Results/S8.4 sentence "within 1.5 points at both 95% bounds at 5,000 except where more resumed injecting" is false: liver, jcount, disp and the PSA also exceed 1.5, and the PSA is omitted |
| ISSUE-0175 | R4-2 | P3 | "Less than 0.5 points" at 8,000: the relapse032 median is −0.5002 |
| ISSUE-0176 | R4-3 | P3 | Refit attainment is attributed to "capacity" in Results, but the liver-death benchmark is what limits it |
| ISSUE-0177 | R4-4 | P3 | The SI S8 preamble contradicts the S8.4 configuration |
| ISSUE-0178 | R4-5 | P3 | The Abstract says the effect "does not depend" on prison timing, which overstates a null result |
| ISSUE-0179 | R4-6 | P3 | The Abstract is 461 words |
| ISSUE-0180 | R4-7 | P3 | S7 should state that the S8.4 runs used the fc9e8cf tree and that baf7bf7 changes only the bit-identical guard |
| ISSUE-0181 | V3-01 | P3 | SI S8.4 swaps F and X twice |
| ISSUE-0182 | V3-04 | P3 | The Discussion's "shares unchanged" with the liver refit is untrue in the reference case (95.0% falls to 66.8%) |
| ISSUE-0183 | V3-05 | P3 | The Discussion mixes Γ from the reference and no-hospital-care configurations without labels |
| ISSUE-0184 to ISSUE-0186 | V3-06, V3-07, V3-08 | P3 (nits) | The stability-guard factor of 2, the provenance message wording and the minimum-over-allocations statistic |

## Recurring or reopened

| Issue | Reviewer | Status | Consecutive recurrences |
|---|---|---|---|
| ISSUE-0142 ([VERIFY] markers, declarations) | reviewer1 R1–R4; reviewer2 R1, R3, R4 | BLOCKED (author) | reviewer1 3, reviewer2 2 |
| ISSUE-0128 (Park 2025 overlap) | reviewer1 R1, R3, R4 | BLOCKED (author) | 2 |
| ISSUE-0006, ISSUE-0009 (D+F+X estimand) | reviewer2 R1, R3, R4 | BLOCKED (author/data) | 2 |
| ISSUE-0164 (V2-06 → V3-02: the prison targets use year-end-age denominators) | reviewer2 R3, R4 | Reopened (the round-3 answer was wrong) | 1 |
| ISSUE-0005 (DAT-02) | reviewer2 | PARTIAL, linked to ISSUE-0164 | 2 |
| ISSUE-0044, ISSUE-0079 | reviewer2 | BLOCKED | 2 |
| ISSUE-0045, ISSUE-0086, ISSUE-0098, ISSUE-0110, ISSUE-0113, ISSUE-0114, ISSUE-0121 | reviewer2 | DEFERRED (P3) | 2 |
| ISSUE-0088 | reviewer2 | PARTIAL (P3) | 2 |

## Termination check (after complete round-4 feedback)

- **A (convergence):** not met. ISSUE-0174 is a new substantive issue, and author-blocked P2s remain.
- **B (stagnation):** not met. ISSUE-0174 is genuinely new and substantive: reviewer1 rates it P2, so the higher severity applies.
- **C (blocker):** not met for the workflow. The author-only items are recorded as B-2 and do not prevent the round-4 revision.
- **Decision:** continue with the round-4 revision.

Note for the next check: if ISSUE-0174 is resolved and round 5 raises nothing new and substantive, every remaining outstanding P2 (0006, 0009, 0128, 0142) already has at least 2 consecutive recurrences. Criterion B would then apply.
