# Done

Finished work, newest first. Each entry: date, branch, what changed, where the result is.

## 2026-12-23

- Pushed `review/liver-deaths-recalibration` (`33a379f..07c66bd`, author's 7 commits).
- Created GOAL.md / TODO.md / DONE.md.
- Liver-death plausibility check of the latest fit (see TODO 0).

## 2026-12-19 — `psa/seeds-100` (pushed; 6 commits from `8b6710f`)

- **Finer screening grid:** 21 capacities (500–10,000 by 500, plus 600) × F share 25/50/75% = 63 capped
  strategies. 37 meet the infection target at the median (from 2,500/yr at 75% F, 3,500 at 50%,
  7,000 at 25%); none meets the liver-death target (best 47.7% at 10,000/yr, 25% F). New S1 Fig B
  (`output/scenarios_2026/capacity_curves.png`).
- **Strategy selection** (`scripts/decision_analysis.R`): DEMOS-MISCAN-Lung method (paired t-test Pareto
  set over seeds, per-seed TOPSIS averaged, single-criterion optima, seed-subset and weight stability);
  linear min-max scaling (author decision), log scaling as sensitivity; vectorised paired tests. Uncapped
  screening with full prison coverage selected in both sets and every horizon. Median frontier and budget
  rule removed.
- **Probabilistic analysis** (`scripts/psa_draws.R`, `output/psa/`): 100 seeds, each one MCMC row (no
  refit) + every fixed input + prison rates + unit-price multipliers; `q` excluded; 7 of 107 seeds
  replaced. All 13 scenario runs rerun with `--psa-file`. Uncapped screening meets both targets in 83/100
  seeds.
- Manuscript and S1 (`docs/result/`) re-derived: new S8.5 and Table M, rewritten S7.1; build guards updated.
  MANUAL, summaries and folder guides updated.

## 2026-12-15 to 2026-12-17 — `recal/prison-pwid-target`

- Prison PWID target (3,367 screened, by age, negative binomial) tested without new parameters:
  V1 (D + F) prison 7,620; V2 (screened-subset rates) fails (re-arrest share 0.997); V5/V6 (screened share
  for entry and first arrests) prison 3,727; V7 (+ X in community) best, prison 3,483, community 20,098;
  under-20 prison misfit remains. Rate multipliers (V3/V4) rejected by the author. Fits in
  `output/calibration/r_2026121*` (untracked).

## 2026-12-08 to 2026-12-15 — `review/liver-deaths-recalibration`

- Repository clean-up: old notes and ggplot code removed, `docs/training.md` merged into `MANUAL.md` §10,
  `plot_calibration.R` → `check_calibration.R`.
- Sensitivity analyses: early liver stages only (`--stages early`) and regimen SOF/VEL vs SOF/VEL + RBV
  (`--regimen norbv|rbv`), with ribavirin cost; relabelled in the manuscript.
- `MANUAL.md` onboarding guide.

## 2026-12-30 — repository clean-up

- Removed old reviews (critical review plan, referee report and response), the Cambodia-era PWID
  handoff/evidence notes, the old paper build (`scripts/build_paper.py`, `scripts/paper/`, `docs/paper/`),
  `docs/example/` and scratch files; `docs/result/build.py` is the only manuscript build.
- `.gitignore` now excludes `logs/`, `scenario_cumulative_draws.csv`, Nelder–Mead traces and the
  superseded `r_20261215_prisonpwid` fit; the 23–25 Dec batch outputs are committed.
