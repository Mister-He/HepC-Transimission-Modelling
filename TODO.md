# TODO

Open work, most urgent first. Move items to `DONE.md` when finished. Last updated 2026-12-23.

## In progress (2026-12-29)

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
