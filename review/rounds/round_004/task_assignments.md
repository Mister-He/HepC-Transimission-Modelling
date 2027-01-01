# Round 4 → revision tasks (for round 5)

- **Starting snapshot:** `baf7bf7`. This is a text-only round: there are no new model runs.
- **File ownership:** as in `state.json`. RB1 owns the Abstract and Results/Discussion wording. RB2 owns SI S1.2, S7 and S8, `data/README.md` and the code.
- **Build:** RB1 runs the single final build after RB2 sends its numbers and SI edits.
- **Deliverables:** `review/rounds/round_004/rebuttal_reviewer1.md` and `rebuttal_reviewer2.md`. Each gives point-by-point answers with ISSUE IDs and one of the six statuses.

## T-R5-RB2 (rebuttal_reviewer2)

1. **ISSUE-0174 numbers (R4-1 / V3-03):**
   - Send RB1 the exact 5,000-appointment 95% bounds for every refit and for the PSA, and say which ones exceed 1.5 points.
   - Do this first, because RB1 depends on it.
2. **SI fixes:**
   - ISSUE-0177: the S8 preamble.
   - ISSUE-0180: the S7 provenance note.
   - ISSUE-0181: the F/X swap in S8.4.
   - ISSUE-0164 / ISSUE-0005 (V3-02): correct SI S1.2 and `data/README.md` to the year-end-age denominators. Verify this against the stored targets first.
   - ISSUE-0175 in S8.4.
3. **Nits:** ISSUE-0184, 0185 and 0186. Change only what is warranted. If you change any code, rerun the tests and the bit-identity check.
4. **Residual items:** briefly restate the statuses of the residual deferred and blocked items. Do not redo that work.

## T-R5-RB1 (rebuttal_reviewer1)

1. **ISSUE-0174:** correct the Results and Discussion robustness sentence using RB2's numbers.
2. **Other text fixes:**
   - ISSUE-0175: "less than 0.5" in the Abstract and Results.
   - ISSUE-0176: which benchmark binds.
   - ISSUE-0178: the Abstract's null claim.
   - ISSUE-0182: "shares unchanged" with the liver refit.
   - ISSUE-0183: label the Γ configurations.
3. **ISSUE-0179 (Abstract length):** trim to ≤350 words by moving refit ranges into the main text, without dropping any caveat the reviewers required.
4. **Final step:** run the single final build and the full tests, then tell RB2 so it can re-check the numbers.
5. **Author-only items:** ISSUE-0128 and ISSUE-0142 stay BLOCKED. Restate their status only.
