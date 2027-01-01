# Adversarial technical audit (30 Dec 2026)

Reviewer-authored deliverables only. Nothing here changes research files.
Reviewed state: commit `acb4c0c` on `review/liver-deaths-recalibration` plus the uncommitted
working tree recorded in `checks/snapshot_start.txt`. Another agent was editing the repository
during this review, so check each finding against the current tree before acting on it.

Start with `00_executive_technical_verdict.md`, then `issue_register.csv` (the authoritative
issue list; IDs are used across every file) and `17_technical_revision_roadmap.md`.

| File | Content |
|---|---|
| `00_executive_technical_verdict.md` | Overall verdict, the strongest reasons for rejection, the required work |
| `01`–`03` | Independent model reconstruction, structure audit, mathematical audit |
| `04`, `05`, `06` | Data feasibility, parameters and identifiability, calibration and inference |
| `07`, `08`, `09` | Numerical verification, uncertainty and sensitivity, interventions and economics |
| `10`, `11` | Scientific code review, reproducibility |
| `12`, `13`, `14` | Manuscript, Supplementary Information, cross-artifact consistency |
| `15`, `16`, `17` | Required versus unnecessary analyses, defence questions, revision roadmap |
| `review_coverage.md` | What was inspected, run and not verified |
| `*.csv` | Issue register, parameter register, data feasibility matrix, mathematical and cross-artifact traceability |
| `checks/` | Verification scripts and logs written by the reviewers (prefix `a1_`… `a7_` gives the round-1 review pass; `r3_` and `r4_` are the round-3 and round-4 re-reviews, whose feedback is in `review/rounds/round_003` and `round_004`). Generated; rerun from the repository root |

**Issue IDs.** `issue_register.csv` is authoritative: one row per finding, with its root-cause group
(G01–G15), the lead severity and, for duplicates raised by two passes, `Duplicate of`. It is built
from the per-pass lists `checks/issues_*.psv` by `checks/build_issue_register.py`. Documents 12–14
also use aliases for some of the same findings. They map as follows: MS-01→XA-01, MS-02→XA-03,
MS-03→XA-05, MS-04 and SI-06→XA-04, MS-20→XA-10, SI-01→MS-17, SI-07→XA-02, SI-08→SCN-10,
SI-09→XA-07, SI-10→XA-11, SI-11→XA-06, SI-12→MS-11, SI-14→MS-05, SI-15→XA-13. XA-14 records
a consistency check that passed, not an issue.
