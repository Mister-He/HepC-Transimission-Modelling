# TODO

Open work, most urgent first. Move items to `DONE.md` when finished. Last updated 2026-12-23.

## Finished (2027-01-01): round 4 → 5, T-R5-RB2 (text/SI only)

- Done: ISSUE-0174 bounds sent to RB1; SI S1.2/S7/S8 preamble/S8.4 fixed; data/README.md (year-end denominators);
  sim.cpp guard comment (criterion kept at 2.5: the 2x Gershgorin bound breaks stable test cases); git_provenance()
  helper; tests 320/0; bit identity 30/30. Letter `review/rounds/round_004/rebuttal_reviewer2.md` saved.
- Closed: RB1's final build re-checked in both docx files; "T-R5-RB2 done" sent to the coordinator.

## Finished (2027-01-01): round 3 → 4, T-R4-RB2

- Done: `REF_CASE_DONE` 12:55, 26 runs, all draws valid; `audit_response.R` rerun → `reference_case_{summary,attainment}.csv`;
  numbers + wording sent to rebuttal_reviewer1; SI S8.4 written; letter §1, STR-01, STR-02 filled.
- Key result: 1,000-appointment trade-off direction and ratio of ratios hold in every posterior; 95% joint attainment
  at 5,000 is main-fit only (36–100% across refits, 76% PSA); 8,000 gives ≥93.8% everywhere.
- Closed: RB1 rebuild checked (Table S12 Return rows, S8.4 in docx, manuscript wording); tests 320/0;
  "T-R4-RB2 done" sent to the coordinator. Not committed.

## Finished (2027-01-01): technical audit response

- All audit batches finished (AUDIT_REFITS_DONE 1 Jan 01:14, AUDIT_REVISED_DONE 04:19, AUDIT_CESS10_DONE 07:06;
  no failures). `audit_response.R` rerun; SI S8, the manuscript Discussion paragraph and every rebuttal slot are filled;
  tests pass (10/10).
- Final rebuild after `SECOND_ROUND_DONE` done (1 Jan 09:55, rebuttal_reviewer1); the rebuttal cites the repeated π refits;
  tests 10/10. Nothing open except the deferred items in §4 of the letter. Not committed.
- Peer session (normal_audit rebuttal) launches hospital-care 0.25/0.75 and π refits after the batch.

## Earlier (2026-12-29)

- **Rerun batch finished** 2026-12-25 15:53 (`logs/dfx11000_20261223.sh`), money run + decision rerun 19:47
  (`logs/dfx11000_money_after.sh`). Only failure: the inline money-budget step (fixed by hand).
- Script defaults and the integration test now point to `output/calibration/r_20261223_dfx11000/fit.rds`;
  all 9 test files pass. `figures.py` restricted to the 17 original strategies (families excluded); the
  two pre-redesign decision figures skip when the outputs have the new format. 21 figures redrawn.
- **Agents running:** manuscript numbers (91 RERUN markers, build guards, build); docs results (MANUAL,
  summaries, output READMEs).
- **Then:** brief author, commit (no co-author), protected docs (`docs/AGENTS.md`, `docs/equations.tex`) on OK.
- Backup of the pre-change uncommitted state: `logs/backup_20261223_preDFX11000/`.

## Decisions needed from the author

- [30 December software audit](docs/result/Audit.md) — exclude restricted records from Docker builds,
  resolve the prison denominators and release cutoff, and correct duplicate points on the economic
  frontier before releasing the decision analysis.

- **30 Dec 2026 adversarial reviews** (`docs/critical_review.md`, fuller
  `.claude/worktrees/adversarial-review/review/adversarial_review.md`): addressed in the drafts (see DONE).
  Overnight batch `logs/adv_refits_20261230.sh` finished 31 Dec 04:33 and is written into the drafts.
- **Second-round review**: done 1 Jan 2027 (see DONE.md). R2-6 commit + tag needs the author's go-ahead.
  Still open (author):
  - **Background-care hazard**: 0.5/yr is an assumption; supply a source or a range. With it, no 2026-start
    projection meets the 65% liver-death decline (Table S13), so the value matters.
  - **Prison count (M2/P1-3), scoped, not built.** Options: (a) a non-injecting detainee stratum in J fed by
    drug-consumption admissions without injecting, so the antibody targets apply to all detainees and J's
    size can be a target (8,725 held); needs the injecting share among detainees (SPS admission offence
    or urine data) and new J inflow/outflow rates; (b) a one-sided count term: J antibody positives ≥ the
    1,165 recorded among those screened, times the injecting share of detainees. (b) is a likelihood
    change only; (a) changes the state space (480 → 600+ compartments) and every test.
  - `[VERIFY]` items added to the drafts: prison treatment uptake since 2019 (Wong 2021 has no
    denominator), national source for the share of infections from injecting, `park2025` overlap
    disclosure, ψ_DC source (Pageaux 2022), ETT throughput.
  - Not done: incident chronic infections and the ≤2/100 PY absolute target (P2-5); fixed-budget
    comparison from `scenarios_2026_money` (P2-3); attendance below 100%; probabilistic analysis over
    natural history (merge `psa/seeds-100`, M4); `docs/equations.tex` (protected, marked superseded).
  - Refit R-hat: eight of ten refits exceed 1.01 (max 1.015); longer chains if Table S12 is kept.

0. **Liver deaths too low in the latest fit (2026-12-23).** MCMC rerun of 02:21 (uncommitted; community
   target D + F + X = 3,470) gives 21 (15–34) liver deaths/yr in 2015, 7,121 ever-PWID, J 1,130 vs 8,725 held
   (3,367 screened) and 340 viraemic in J vs 1,165 antibody positives in the prison audit. Rate per chronic
   infection unchanged (~15/1,000/yr); the population is too small. Options: prison size as a target or
   check; external liver-death check (cancer registry HCC deaths × HCV share 7–11%); 3,470 vs D + F only.
   Scenario outputs (21 Dec) still predate this fit.

1. **Merge `psa/seeds-100`?** (pushed; not in `review/liver-deaths-recalibration`). It adds the 100-seed
   probabilistic analysis, the 63-strategy capacity grid and multi-seed selection. The review branch has
   since been redesigned (community target 3,470, greedy/sequenced policy families, money budget), so a
   merge will conflict in `scripts/scenarios_2026.R`, `scripts/decision_analysis.R` and `docs/result/`.
   Options: rebase the PSA work onto the new design, or keep it as a separate branch.
2. **`recal/prison-pwid-target`** (prison PWID target, V6 committed; local 2 commits ahead of origin).
   Recommended: keep the current fit as main and run V7 (screened share 38.6%, community D + F + X) as a
   sensitivity analysis (~5–6 h). Not started.
3. **Stash `stash@{0}`**: uncommitted `docs/result/` + `docs/example/` edits left on the recal branch
   (2026-12-19). Review, then apply or drop.

## Follow-ups on the PSA branch

4. `docs/result/Response.md` and `rebuttal.md` still quote the 2,000-draw numbers (left as the
   referee-round record). Update if a new response round is sent.
5. Tornado (one-way) not rerun on the PSA seeds; it stays at the posterior mode to 2030.
6. Author checks flagged in S8.5: `q` not drawn (identified only with the contact scales); 7 of 107 seeds
   replaced (no 2015 equilibrium); 2015 fit loosens across seeds (seroprevalence RMSE 0.044 vs 0.023).

## Data and inputs

7. Ribavirin price (S$5.26/tablet, online retail, currency unstated): replace with a hospital price.
8. `output/scenarios_2026/cost_evidence.csv` rows 3–4 have unquoted commas; R `read.csv` fails.

## Housekeeping

9. Exploration leftovers (untracked): `output/calibration/r_20261215_prisonpwid/`,
   `r_20261216_v1_df/`, `r_20261216_v3_rates/`, `r_20261216_v4_u20/`, `r_20261217_v5_share/`,
   `r_20261217_v6_flatshare/`; worktrees `logs/wt_v2`, `logs/wt_v7`, `logs/wt_v8`. Delete when no longer
   needed (`git worktree remove`).
10. Run `gh auth setup-git` once so plain `git push` works (pushes currently use a one-off credential helper).
