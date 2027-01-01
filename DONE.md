# Done

Finished work, newest first. Each entry: date, branch, what changed, where the result is.

## 2027-01-01

- Round 4 → 5, T-R5-RB2 (text/SI only; not committed):
  - `review/rounds/round_004/rebuttal_reviewer2.md` is complete.
  - V3-01 to V3-08 and R4-2/3/4/7 fixed in SI S1.2, S7, the S8 preamble and S8.4, and in `data/README.md`. The prison targets are year-end-age proportions from an earlier extract.
  - The sim.cpp guard comment is rewritten (the criterion is unchanged), and calibration runs use the `git_provenance()` helper.
  - Tests 320/0; bit identity vs fc9e8cf 30/30.
- Round 3 → 4, T-R4-RB2 (branch review/liver-deaths-recalibration, not committed):
  - `review/rounds/round_003/rebuttal_reviewer2.md` is complete; every item has an ISSUE ID and a status.
  - V2-01: the reference case was run on 11 refits and the PSA (`logs/ref_case_20270101.sh`; 26 runs, all draws valid). Results are in SI S8.4 and `output/scenarios_2026_audit/reference_case_{summary,attainment}.csv`.
  - The 1,000-appointment trade-off and the ratio of ratios hold in every posterior.
  - 95% joint attainment at 5,000 holds in the main fit only: 36–100% across refits and 76% in the PSA, against ≥93.8% at 8,000. Reviewer 1 rewrote the Abstract, Conclusions and Results accordingly.
  - The return-to-injecting refits gained 2019 runs (STR-01) and their Table S12 ratio (`review.py` relapse_pairs).
  - P3 fixes: sim.cpp guard, git_dirty for frozen copies, and SI corrections. Tests: 320 pass, 0 fail.
- Second-round review answered (`review/normal_audit/response_to_second_round.md`, every item has a status). `logs/second_round_20261231.sh` finished 09:25: hospital care 0.25/0.75 (Table S13; Abstract, Results, Discussion, S6) and the π 0.60/0.85 refits with conditional λ3 and main-length chains (R-hat 1.004). At π 0.60 the prison-history narrowing Γ falls to 7.2 points; the Discussion now says Γ depends on π. Final `review.py`/`build.py` rebuild done; tests 10/10.
- Technical audit response completed (branch review/liver-deaths-recalibration): `revised` and `cess10` refits
  converged (R-hat 1.013 each); results in SI S8.1, the manuscript Discussion and `review/technical_audit/rebuttal_letter.md`
  (no slots left). `audit_response.R` now seeds the PPC per fit, so p-values no longer depend on which other fits exist.
  Under cessation the prison-history narrowing is 10.3 (20-y), 10.1 (revised) and 7.1 points (10-y) against 13.3.
  Final documents rebuilt 09:55 (rebuttal_reviewer1); letter cites the repeated π refits (narrowing 7.2 at π 0.60, 12.9 at 0.85).

## 2026-12-31

- Technical audit (`review/technical_audit/`) response, branch review/liver-deaths-recalibration.
  The main fit is unchanged; structural corrections are refitted sensitivity analyses (author decision).
  - Code, all default-off and bit-identical at defaults: `sim.cpp` cessation D/F→X, band ageing, counted
    background starts, RK4 stability, non-finite and one-year-cap guards; `model_params`, `prior_c_sd` and
    a prison-stock term in calibration; variants cess10/cess20/liver/cprior/disp/jcount/revised.
  - `scenarios_2026.R`: `--psa-seed`, `--screened-hazard`, `--attendance`, `--x-outreach-sgd`, clipped-mass
    stop, md5 warning, background starts costed apart. `decision_analysis.R`: frontier ties (rerun:
    main frontier rows 189 → 48; static F25/F75 dominated, two-phase and greedy form the frontier).
  - `scripts/audit_response.R` → `output/scenarios_2026_audit/` (PPC, residual-relative and cumulative
    contrasts, distance to threshold, identifiability).
  - Tests: new RHS/guard/incidence checks (fixed an off-by-one in three older test lines); 10/10 pass.
  - CI R 4.5.1 strict install; `.dockerignore` allow-list; tracked `logs/*.sh`; frozen-root manifests.
  - Manuscript/SI text corrections (G07–G11); SI S7 updated, new S8; reference docs synced; rebuttal
    drafted at `review/technical_audit/rebuttal_letter.md`.

## 2026-12-30

- Addressed both 30 Dec adversarial reviews (`docs/critical_review.md`, `adversarial_review.md`):
  retitled; 2019 history leads; `static_spill` beside every static result (Tables S9–S10 rows R);
  Γ on the ratio scale (Table S11: 0.94, 0.83–1.05); new Table S13 (2019 history at J coverage 0.9/0.5:
  loss 8.6 / 17.9 pp, Γ 14.6 / 13.7; ψ_HCC 0.88 → 8,000·25% meets both in 10% under 2026, 100% under
  2019); prison antibody-positive count 577 (384–896) vs 1,165 recorded (`antibody_positive_J`);
  whole-percent attainment; intervals relabelled; untreated-equilibrium baseline; X as analytical
  device; prior literature cited; S7 provenance; refit R-hat. Runs: `logs/adv_review_20261230.sh`.
- Code: `sim.cpp` optional uncapped `tau_background` and clipped-mass attributes, `alpha_DC` guard;
  `scenarios_2026.R --background-care`; variants `pi060`, `pi085`, `u20_6`; `git_dirty_files` in run
  configs; `.dockerignore` and R 4.5.1 image; `cost_evidence.csv` quoting; tests `test_allocation.R` and
  new solver checks (all 10 files pass). Two archived main draws reproduce bit-identically.
- Updated `docs/AGENTS.md` and `docs/structured_prompt.md` to the 23 Dec design (author approved).
- Overnight refits (31 Dec 04:33, all draws valid): π 0.60 → X share 79.7%, transfer −16.4/+8.1 pp;
  π 0.85 → X share 52.0%, J antibody-positive 1,008 (vs 1,165 recorded), −15.9/+3.9 pp; <20 6/102 → as
  reference. HCC 0.037 → as reference. Hospital care 0.5/yr from 2018 → liver-death contrast 3.5 pp and no
  2026-start projection meets the 65% decline. Drafts rebuilt; tests pass.
- Reviewed the drafts and software on `review/liver-deaths-recalibration` at `acb4c0c`.
  [Audit](docs/result/Audit.md) and [bounded checks](docs/result/audit.R) cover the paired results,
  transfer of unused appointments, the economic frontier, a one-draw replay and document rebuild.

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
- 2027-01-01: Round-3 Reviewer 1 answered (`review/rounds/round_003/rebuttal_reviewer1.md`). Abstract, Results and Discussion now match the reference-case results on the refits and PSA (SI S8.4). Table S12 has a ratio-of-ratios column. Build ran clean, and the tests passed (320 checks, 0 failures). Nothing committed.
