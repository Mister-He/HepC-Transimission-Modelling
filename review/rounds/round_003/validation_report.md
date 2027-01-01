# Validation report: round-3 revision (integration before round-4 review)

**Coordinator:** review_coordinator, 1 Jan 2027. **Snapshot validated:** working tree as fingerprinted in commit `baf7bf76f723fedb5d01f445a0a6d4c4df690acb` (tree `864289d3…`), held under the local ref `refs/review/round4-baseline`, with parent `fc9e8cf`. The branch was not moved and nothing was pushed.

| Check | Result | Evidence |
|---|---|---|
| Test suite (`Rscript scripts/run_tests.R --scope all`) | PASS: all 10 test files, 0 `[FAIL]` | Coordinator rerun 1 Jan 2027 ~13:10, after the final build |
| V2-01 batch (`logs/ref_case_20270101.sh`) | Completed with `REF_CASE_DONE` 12:54:56; 0 `FAILED` lines; 26 runs | `logs/ref_case_20270101.log` |
| S8.4 attainment counts | Match the CSV: 5,000 min cess10 181/500 (36.2%, MCSE 2.1); PSA 764/1000 (76.4%); main 1899/2000 (94.95%); 8,000 min cess10 469/500 (93.8%); PSA 955/1000 (95.5%) | `output/scenarios_2026_audit/reference_case_attainment.csv` |
| Old headline claim removed | The Abstract, Conclusions and Results l.114 now limit the 5,000 claim to the main fit and cite 36–100% / 76% (5,000) and 94–100% / 96% (8,000). "94" is the rounded 93.8. | `docs/result/Manuscript.md` |
| Placeholders (`{{`, `[pending]`, TODO, TBD) | 0 in both letters, Manuscript.md and SI.md | grep |
| `[VERIFY` markers (author-only) | 8 in the Manuscript (on 7 lines), 5 in the SI (one resolved by RB2 in S3.4 with a source) | grep -o; RB1 letter corrected |
| Build freshness | The .docx and .pdf (13:03) are newer than the .md sources (13:02–13:03) | stat |
| Cross-letter status consistency | Shared items (V2-02/MAT-08, STR-02, R3-5, R3-9, V2-07, V2-11, V2-14, ISSUE-0142) have the same disposition in both letters | Integrated letter, cross-reference table |
| π value | 0.724 is used in the SI; the remaining 0.78 values are the genotype-3 share ρ and are unrelated to V2-03 | grep |
| Restricted data in snapshot | None (`data/sps.csv`, `output/cleaned_data.rds`, worktrees and frozen trees excluded) | `git diff --name-only` |

**Not validated by the coordinator:**
- the scientific adequacy of the responses, which is for the reviewers;
- the full rerun of scenario batches, beyond the logs and CSV cross-checks;
- long-chain MCMC for cess10/cess20/revised (DEFERRED);
- the docx/PDF text, beyond the strings RB2 confirmed in its post-build check.
