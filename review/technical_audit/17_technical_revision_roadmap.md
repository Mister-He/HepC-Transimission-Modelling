# 17 — Technical revision roadmap

Work is ordered by scientific dependency. Do not polish the manuscript until stage 7 is done. Groups
G01–G15 and issue IDs are those in `issue_register.csv`.

## Stage 0 — now, independent of science (hours)

- REP-01: commit `.dockerignore` or an explicit COPY allow-list. Confirm no record-level file is in an image.
- REP-02/REP-03: make CI fail on missing packages and align its R version; record package versions in run configs.
- REP-04, XA-07: track the batch `.sh` files (or record `commandArgs()` per run); cite the revision and file hashes that actually produced the posterior.
- ECO-03: fix the frontier tie/NaN handling in `decision_analysis.R:124-139` and rerun the script (outputs only).

## Stage 1 — structure and research framing (blocks everything below)

1. **Decide the cessation structure (G01).** Add a D/F → X hazard (E1). State whether X is
   "not re-imprisoned" or "stopped injecting", and make 1 − π a scenario axis, not a fixed estimate (E5).
2. **Reframe the estimand.** Report results as conditional on the explicit structural axes: cessation
   hazard, π, community-target mapping (D+F vs D+F+X) and prison coverage. Drop wording that presents
   the F/X trade-off as estimated.
3. Decide age structure fixes (STR-04) now, so that one refit covers stages 1–2.

## Stage 2 — data and parameterisation (needs stage 1 decisions)

4. Rebuild the prison seroprevalence targets from the current extract (DAT-02, E3). Decide how
   non-injecting detainees enter (DAT-01, E4).
5. Re-derive liver progression (MAT-08/PAR-01, PAR-02) and convert probabilities to hazards
   (MAT-06/07, PAR-03). Resolve the ψ_DC source (MS-05).
6. Settle the community-target estimand with the survey authors, or carry both mappings (DAT-03, STR-03).
   Record the first-arrest misfit as a finding (DAT-04).
7. Reduce free parameters: pool the 50+ contact and entry multipliers (IDN-04), and revisit the
   contact prior centre (PAR-07, IDN-03).

## Stage 3 — calibration and identifiability (needs stage 2)

8. Refit the main model and the retained variants. Run chains until R-hat ≤ 1.01 (CAL-09).
9. Prior sensitivity for c and the contacts; dispersion sensitivity (E7). Report contraction and correlation in the SI.
10. Use a replicated-data PPC (CAL-06) and a prison-stock check (CAL-01).

## Stage 4 — computational follow-ups (parallel with stage 3)

11. NUM-02 (fail on clipped mass), COD-03 (log swallowed errors), COD-02 (incidence cross-check test), COD-04 (derived calendar constants), REP-05 (warn when posterior and sim.cpp hashes differ).

## Stage 5 — reanalysis (needs stage 3)

12. Regenerate all scenario folders and cell values from the new posterior.
13. Background-care comparator (SCN-04, E8). Count its starts and costs (MAT-14).
14. Pooled-cap fix or bound (STR-07). Attendance and X-identification scenario (SCN-06).

## Stage 6 — uncertainty (needs stage 5)

15. PSA over fixed inputs (E6). Recompute benchmark shares with MCSE, and distance to threshold (UNC-01, UNC-03, UNC-05).
16. Refit-based structural sensitivities replace the posterior-mode tornado (UNC-04).

## Stage 7 — decision analysis (needs stage 6)

17. Report two-phase and greedy families with the corrected frontier (ECO-05), or justify dropping them in the SI.
18. Label economics as budget impact unless downstream costs and QALYs are added (ECO-02). Use a verified Singapore DAA price range (ECO-01). Apply one discounting rule (ECO-06).

## Stage 8 — manuscript and SI (needs stage 7)

19. Fix labels and attributions (XA-01, XA-03, XA-02). Report residual-relative contrasts (SCN-03) and absolute counts (SCN-11).
20. Describe the pooled-cap mechanics (MS-07) and the cessation structure. Resolve all `[VERIFY]` items (MS-05).
21. Make the SI self-sufficient (SI-02/03): equations, ageing, timeline, seeds and draw selection (MS-17).

## Stage 9 — reference documents and maintenance

22. Rewrite or retire `docs/equations.tex`; update `docs/AGENTS.md`, `docs/structured_prompt.md`, `MANUAL.md` §10 and `scripts/model/README.md` (G11).
23. COD-01/COD-06 refactors only after results are final (behaviour-preserving; verify by bit-identical draws).

## Dependency summary

```
Stage 0 ─────────────────────────────────────────────── (independent)
Stage 1 → Stage 2 → Stage 3 → Stage 5 → Stage 6 → Stage 7 → Stage 8 → Stage 9
                       └── Stage 4 (parallel)
```
