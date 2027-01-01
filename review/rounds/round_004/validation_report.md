# Validation report: round-4 revision (integration before round-5 review)

**Coordinator:** review_coordinator, 1 Jan 2027, about 13:25.
**Snapshot validated:** `refs/review/round5-baseline` = `9e48371169c328b92543ae6bb745afff05acb827`, tree `c7481177…`, parent `baf7bf7`. The branch was not moved, and nothing was pushed.

| Check | Result | Evidence |
|---|---|---|
| Test suite (`Rscript scripts/run_tests.R --scope all`) | PASS: all 10 test files, 0 `[FAIL]` | Coordinator rerun after the final build |
| Placeholders (`{{`, `[pending]`, TODO, TBD) | 0 in both letters, Manuscript.md and SI.md | grep |
| `[VERIFY` markers (author-only) | 8 in the Manuscript and 5 in the SI, unchanged | grep -o |
| Build freshness | The .docx and .pdf (13:21:47–13:21:52) are newer than the .md files (13:20:39, 13:21:45) | stat |
| ISSUE-0174 claim ("six of the 11 refits" and the PSA exceed 1.5 points at the 5,000 bounds) | Confirmed: relapse032, relapse10, pi085, liver (2.2), jcount (2.4), disp (1.9) and the PSA (−2.6/3.1). The main fit is 1.5 exactly. jcount has a liver-death median of 0.9 | `output/scenarios_2026_audit/reference_case_summary.csv` |
| ISSUE-0175 | "less than 0.5" no longer appears in the Manuscript or SI | grep |
| ISSUE-0179 | Abstract is 343 words without headings | awk + wc |
| ISSUE-0164 / ISSUE-0005 | SI S1.2 and `data/README.md` give 13/102, 192/1,001, 242/806, 364/754, 296/557 and 63/147 | grep |
| Code changes since baf7bf7 | `sim.cpp` has a comment change only. `run_calibration.R` and `run_mcmc_reference.R` gained the `git_provenance()` helper. RB2 reports bit identity 30/30 | `git diff refs/review/round4-baseline` |
| Cross-letter status consistency | Shared items (0174, 0175, 0176, 0177, 0180, 0182, 0183, 0142) agree | Integrated letter |
| Restricted data in snapshot | None | name listing |

**Not validated by the coordinator:**
- The wording of each fix, beyond the checks above. That is for the reviewers.
- The docx/PDF content beyond RB2's post-build string check.
