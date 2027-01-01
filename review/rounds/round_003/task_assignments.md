# Round 3 → revision tasks (for round 4)

Snapshot the revision starts from: `fc9e8cf`. File ownership is unchanged from `state.json`, with one addition: rebuttal_reviewer1 owns the Abstract, Results reference-case paragraphs and Discussion ¶1, ¶5, ¶6 wording. rebuttal_reviewer2 supplies numbers for those paragraphs and owns SI S7/S8, the scripts and the outputs. One final build, run by rebuttal_reviewer1.

## T-R4-RB2 (rebuttal_reviewer2; primary for the computation)

1. **V2-01 / STR-01 / STR-02 (run first; RB1 depends on it):**
   - Run the reference case (2019 history, hospital care 0.5 from 2018, reassignment) on the structural refits (cess10, cess20, revised, liver, cprior, jcount, disp, pi060, pi085) and on the PSA.
   - Add 2019-history runs for the relapse refits (0.032, 0.10).
   - Report attainment at ≥5,000 with margins, and the reference-case contrast and Γ.
   - Keep to the smallest design that answers the question (500 draws as for the refits). If the cost is large, propose a subset to me before launching.
   - Use nohup and a frozen tree.
2. **R3-9:** regenerate `refit_summary.csv` with the fixed `audit_response.R`, and confirm whether any number changes.
3. **P3 fixes:** R3-5 (S7 sentence; cite `fc9e8cf`), V2-03 (π 0.724), V2-04, V2-05, V2-06, V2-08, V2-09, V2-10, V2-12 (correct the letter claims, including "same chain length"), V2-13, V2-15. For each, either fix it or state why no change is made.
4. **Numbers for RB1:** after item 1, send rebuttal_reviewer1 the reference-case refit results. Send them to rebuttal_reviewer1 before it finalises R3-1, R3-3 and V2-02 wording.

**Deliverable:** `review/rounds/round_003/rebuttal_reviewer2.md`, a new letter answering reviewer2_feedback.md point by point, with ISSUE IDs and one of the six statuses per item.

## T-R4-RB1 (rebuttal_reviewer1; primary for the text)

1. **R3-1, R3-2, R3-3, V2-02 / MAT-08, STR-02 (Discussion ¶1 condition), R3-4 (caveat):**
   - Revise the Abstract, Results and Discussion.
   - Say which benchmark binds.
   - Put matched horizons side by side.
   - Lead the robustness statement with the stable ratio-of-ratios.
   - Present absolute liver-death counts with the liver-refit range, or make clear that they come from the main fit.
   - Add the convergence caveat.
   - Finalise the numbers only after RB2's V2-01 results.
2. **P3 fixes:** R3-6 / V2-14, R3-7, R3-8, V2-07, V2-11.
3. **Final step:** run the single final `review.py`/`build.py` and the full tests. Tell RB2 so it can re-check its numbers.

**Deliverable:** `review/rounds/round_003/rebuttal_reviewer1.md`, a point-by-point answer to reviewer1_feedback.md, with ISSUE IDs and statuses.

## Investigator (no agent action)

- ISSUE-0128 (Park 2025 overlap)
- ISSUE-0142 (13 `[VERIFY]` markers, declarations)

## Completion criteria (barrier for round 4)

- Both letters are saved.
- No placeholders remain.
- The final build has run.
- Tests pass.
- RB2 has confirmed its numbers after the build.
- Each session has sent "… done" to review_coordinator.
