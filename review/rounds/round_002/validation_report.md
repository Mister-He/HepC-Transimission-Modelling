# Validation report: revision answering rounds 1–2 (before round-3 dispatch)

Coordinator checks, 1 Jan 2027. Each item shows what was run and what was only read.

| Check | Method | Result |
|---|---|---|
| Test suite | `Rscript scripts/run_tests.R --scope all` (coordinator rerun, ~10 s) | 10 files pass, 320 `[PASS]`, 0 `[FAIL]` |
| Batch completion | Logs `logs/audit_refits_20261231{,_A,_B,_revised,_cess10}.log`, `logs/second_round_20261231{,_A,_B}.log` | Markers AUDIT_REFITS_DONE 01:14, AUDIT_REVISED_DONE 04:19, AUDIT_CESS10_DONE 07:06, SECOND_ROUND_DONE 09:25. The only FAILED steps are the first sens_cess10 and sens_revised MCMC runs ("MCMC chain failure", caused by the prior_mean/prior_sd overwrite bug). Both were rerun successfully from the fixed frozen tree |
| Build | Reported by rebuttal_reviewer1 (`review.py && build.py` exit 0, no missing runs). Not rerun by the coordinator, because it overwrites tracked files | `.docx`/`.pdf` are newer than their `.md` sources |
| Placeholders | grep for `{{`, `[pending]` | 0 in the three rebuttal letters, Manuscript.md and SI |
| Author-only markers | grep `VERIFY` | Manuscript 7, SI 6, letters 14 mentions. All need the investigator |
| Headline numbers | Γ and contrasts in Manuscript/SI/letters compared with `output/scenarios_2026_audit/refit_summary.csv` | Match: main 13.3 (9.3–15.5); cess10 7.1; cess20 10.3; revised 10.1; pi060 7.2 (3.0–11.8); pi085 12.9; pi060/pi085 contrasts and R-hat 1.004 |
| Cross-letter consistency | Read both letters' π and X-share claims | Two different X-share quantities, defined differently (see integrated_rebuttal.md). No contradiction found |
| Ownership | Rebuttal sessions report edits stayed in the agreed split. A single final build was run by rebuttal_reviewer1, and rebuttal_reviewer2 re-checked its numbers afterwards | No conflicting edits reported. The coordinator did not diff each session's edits separately (there is no per-session history before the baseline commit) |

**Not validated by the coordinator:**
- Calibration and MCMC reruns. Too expensive; outputs were read instead.
- The mathematical derivations in SI S4.
- The literature and citation accuracy of new references.
- PDF/Word rendering fidelity.
- Whether the seven structural refits would change at main chain length (R-hat 1.010–1.013, DEFERRED).

**Stale or unverified outputs:**
- `docs/equations.tex` is marked superseded.
- `docs/result/Audit.md` and `docs/critical_review.md` are historical reviews, not current descriptions.
- Older scenario folders (for example `scenarios_2026_money`, `jcov`) predate the fixes. The letters state which results were rerun.
