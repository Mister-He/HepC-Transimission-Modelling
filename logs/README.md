# logs/

Run material. Only the launch scripts (`*.sh`) and this guide are tracked (technical audit REP-04:
the scripts that produced every output are part of the record); logs, frozen copies, worktrees and
archives stay local.

| Item | What it is |
|---|---|
| `*.sh` | Launch scripts for detached (`nohup`) runs; each pairs with the `.log` of the same name |
| `*.log` | Console output of calibration, MCMC, scenario and figure runs, dated in the name |
| `frozen_YYYYMMDD*/` | Copies of the entry scripts frozen at launch so edits cannot affect a running job. From 31 Dec 2026 the whole `scripts/` and `data/` trees are frozen (record-level files excluded), `output/` is a symlink back, runs use `--root` on the frozen copy, and `MANIFEST.txt` holds the git revision, the uncommitted diff and md5 sums (audit XA-07) |
| `wt_v*/` | Git worktrees used for earlier recalibration experiments (`git worktree list`) |
| `check_*`, `explore_*`, `da_*`, `ms_update/`, `backup_cumdraws_review/` | Scratch outputs from earlier reviews |
| `archive_pre_pwid_recal_20261221.tar.gz` | Taken on 21 Dec 2026 before the PWID-share recalibration: the 12 untracked `scenario_cumulative_draws.csv` files from the previous analysis and the experimental fits `output/calibration/r_2026121{5,6,7}_*` (v1, v3–v6 removed from `output/` after archiving; `r_20261215_prisonpwid` left in place because `docs/result/build.py` reads it). Restore with `tar -xzf` from the repo root. |
| `recal_pwid_main_20261221.{sh,log}` | Main PWID-share recalibration: Nelder–Mead, MCMC, 2015 checks, all 13 scenario runs, decision analysis, tornado |
| `recal_pwid_sens_20261221.{sh,log}` | Kajang 7.34% sensitivity (in `wt_kajang/`), entry-prior SD 1 fit, MCMC SBC; copies Kajang outputs to `output/calibration/sens_pwid_kajang/` and `output/scenarios_2026_pwid_kajang/` |
| `wt_kajang/` | Worktree at the recalibration commit with only the Kajang share in `setup.R` and `data/calibration_targets.json` (uncommitted) |
| `review_20261222/` | 22 Dec 2026 critical review (Q1–Q6): investigator pilot scripts and outputs cited in `docs/critical_review_plan.md` |
| `redesign_20261223.sh` | Redesign batch of the 22 Dec 2026 specification (not yet launched): main fit `r_20261223_dfx3470` + MCMC (overwrites `mcmc_reference/`), five calibration variants into `output/calibration/sens_<variant>/{nm,mcmc}`, SBC, greedy cell values, all policy families per prison history, money mode, 2100 check, variant posteriors (500 draws), inherited sensitivities, decision analysis, tornado. Writes `redesign_20261223{,_A,_B,_C}.log`, `frozen_20261223/` and `archive_pre_redesign_20261223.tar.gz` (untracked per-draw CSVs it overwrites); about 40 h on 16 cores |
| `redesign_calib_20261223.{sh,log}`, `redesign_scen_20261223.{sh,log}` (+ `_A/_B/_C` lane logs) | 23 Dec 2026 redesign batch: calibration half (main + 5 variants, SBC), then scenario half launched automatically on CALIB_DONE (all families, histories, variants, money, 2100, decision analysis, tornado). `redesign_20261223.sh` is the original combined script, superseded. |
| `adv_review_20261230.{sh,log}`, `frozen_20261230_adv/` | 30 Dec 2026 runs for the adversarial review (`docs/critical_review.md` §7 items 2–3): 2019 history at J coverage 0.5/0.9 (`output/scenarios_2026_jcov/j2019_j0xx`) and ψ_HCC 0.88/1.0, φ_CC_HCC 0.5 under both histories (`output/scenarios_2026_postsvr/`). No refit |
| `adv_refits_20261230.{sh,log}` (+ `_A/_B` lane logs), `frozen_20261230_refits/` | 30 Dec 2026 refits for the adversarial reviews: `pi060`, `pi085`, `u20_6` (Nelder–Mead, MCMC, 500 scenario draws each), then background hospital care 0.5/yr from 2018 (`output/scenarios_2026_bgcare/`) and HCC rate 0.037 (`output/scenarios_2026_postsvr/hcc037*`) under both histories |
| `audit_refits_20261231.{sh,log}` (+ `_A/_B` lane logs), `frozen_20261231_audit/` | 31 Dec 2026 runs answering the technical audit (`review/technical_audit/`): structural refits `cess10`, `cess20`, `liver`, `cprior`, `revised`, `jcount`, `disp` (`output/calibration/sens_<variant>/`, scenarios under both prison histories in `output/scenarios_2026_<variant>[_j2019]/`), then on the main posterior the PSA over fixed inputs, ψ_DC = 1, screened-share start hazard, attendance 0.7 with X outreach cost and counted background care (`output/scenarios_2026_audit/`) |
| `decision_audit_20261231.log` | Rerun of `scripts/decision_analysis.R` after the frontier tie fix (audit ECO-03) |
| `second_round_20261231.{sh,log}` (+ `_A/_B` lane logs), `frozen_20261231_second/`, `rearrest_profile_20261231.log` | 31 Dec 2026 runs for the second-round review: hospital care at 0.25 and 0.75 (`output/scenarios_2026_bgcare/p025*`, `p075*`), then refits `pi060`/`pi085` with λ3 refitted at fixed π and main-fit chain lengths, both histories. Waits for the technical-audit batch before starting. The profile log is from `scripts/model/rearrest_profile.R` |
- `audit_refits_20261231_revised.sh` → `audit_refits_20261231_revised.log`: re-runs the `revised` refit from its saved
  Nelder–Mead fit after the main audit batch (its MCMC failed on a name clash in `run_mcmc_reference.R`, fixed).
- `audit_refits_20261231_cess10.sh` → `audit_refits_20261231_cess10.log`: the same for `cess10` (its MCMC started minutes
  before the fix), after the `revised` follow-up; ends with `AUDIT_CESS10_DONE`.
- `ref_case_20270101.sh` → `ref_case_20270101{,_A,_B}.log`, frozen tree `frozen_20270101_ref/` (round 3→4, V2-01): the
  reference case (2019 history, hospital care 0.5 from 2018, `_sp` reassignment) on the 11 refit posteriors
  (`output/scenarios_2026_<v>_ref/`) and the PSA (`output/scenarios_2026_audit/psa_ref/`); a 2026 start with hospital care
  (`_bg`, `psa_bg`) for Γ in that configuration; 2019 history for the relapse refits (`_j2019`). Ends with `REF_CASE_DONE`.
