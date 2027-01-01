# Review coverage and limitations

## Version reviewed

- HEAD `acb4c0c` on `review/liver-deaths-recalibration`, plus the uncommitted working tree
  (`checks/snapshot_start.txt`, 30 Dec 2026 ~22:10 SGT).
- At the end (`checks/snapshot_end.txt`), a concurrent agent fixing an earlier review had changed:
  - `scripts/{run_calibration,run_mcmc_reference,scenarios_2026}.R`
  - `scripts/calibration/targets.R`
  - `data/calibration_targets.json`
  - the manuscript and SI (Markdown, Word, PDF)
  - `docs/{AGENTS.md,structured_prompt.md,references.bib}`
  - the Dockerfile, three test files and two READMEs.

  It also added `.dockerignore` and started refits `sens_pi060/` and `sens_u20_6/`. `sim.cpp`,
  `setup.R`, `likelihood.R` and `preprocess.R` were unchanged throughout.
- Findings cite files as each reviewer read them. The manuscript/SI findings were re-checked against
  the edited ("v2") versions. Items already fixed are marked "fixed in v2" in the register.

## Method

Six independent passes ran in parallel. None read the earlier reviews (`docs/critical_review.md`,
`docs/result/Audit.md`, `review/dynamics.md`). The lead reviewer then merged and deduplicated them,
and verified the P0 in source (`sim.cpp:136-182`).

| Pass | Scope | Deliverables | Checks (`checks/`) |
|---|---|---|---|
| a1 Structure + mathematics | sim.cpp, setup.R, equations.tex, model.tex, SI S2/S4 | 01, 02, 03, mathematical_traceability.csv | a1_verify, a1_threshold, a1_sensitivity |
| a3 Data + parameters | data/, preprocess.R, Stan fits, setup.R sources, SI S1 | 04, data_feasibility_matrix.csv, parameter_register.csv | a3_rate_fits, a3_sps_aggregates(2), a3_derivations, a3_held2015 |
| a4 Inference + calibration | likelihood, MCMC, posterior, SBC, refits | 05, 06 | a4_posterior_geometry, a4_slices, a4_ppc, a4_policy_sensitivity |
| a5 Code + numerics + reproducibility | sim.cpp numerics, scenario driver, tests, CI, Docker, provenance | 07, 10, 11 | a5_dt_convergence, a5_invariants, a5_incidence_crosscheck, a5_provenance_check, a5_tests.log |
| a6 Scenarios + uncertainty + economics | scenarios_2026.R, cell_values.R, decision_analysis.R, tornado, outputs | 08, 09 | a6_contrasts(2), a6_sens, a6_psi, a6_residual, a6_cum, a6_tornado, a6_train_eval, a6_frontier |
| a7 Manuscript + SI + traceability | Both documents in full, ledgers, provenance | 12, 13, 14, cross_artifact_traceability.csv | a7_recompute (490 quantities), a7_newclaims |
| Lead | Synthesis | 00, 15, 16, 17, issue_register.csv, this file | build_issue_register.py, snapshot_start/end |

(Pass "a2" does not exist; the mathematical audit was merged into a1.)

## Executed and reproduced

- `Rscript scripts/run_tests.R --scope all`: PASS, 10/10 files, 276 checks. No repository file changed.
- An independent RHS matches the `sim.cpp` one-day step to 2e-16. deSolve lsoda (rtol 1e-10) agrees over a year to ≤5.5e-6.
- Step-size study (1/12 to 1/2920 yr, one draw, 17 strategies): production-step error ≤7.8e-5 relative; ~0.001 points on the allocation contrast.
- Invariants: mass balance, non-negativity, q = 0, zero entry, capacity 0 = no treatment, quota honoured to 1e-12 (19/19).
- Stored draw 1 (all 17 strategies) reproduced with current code to 4.7e-15. 50/50 provenance hashes match.
- R0 = 1.45 at the posterior median (1.40–1.80 in 5 draws). The endemic equilibrium is a unique attractor (different start, year 300).
- More than 150 manuscript/SI numbers recomputed from saved per-draw outputs; all match at the reported precision. Mislabelled items are listed under G09.
- Posterior contraction, correlations, eigen-structure, log-posterior slices and a replicated-data PPC computed from `mcmc_reference/`.
- Corrected efficiency frontier recomputed (9 rows vs 43).

## Not run or not verified

- No new calibration, MCMC or full scenario batch. Structural probes (MAT-08, STR-02, STR-03, STR-04) are **not recalibrated**, so their effect on 2030 results and rankings is directional only.
- The background-care runs, money mode, inflow, gt3 and refit scenario numbers were not recomputed. Table S12 refit values were checked by a7 only against saved summaries.
- Docker image not built (REP-01 rests on source inspection). CI checked through `gh run list` only.
- `docs/result/build.py` and `review.py` not run (they overwrite tracked files).
- The step-size study covered one draw. The greedy, two-phase and money families were not in it.
- Record-level SPS data were read locally for aggregates only. Nothing was sent externally. No route-of-injection field exists, so the injecting share among detainees could not be computed.

## External evidence consulted

Web searches used public citation terms only.

- **Verified:** Thein 2008 stage rates; Teo 2019 (11,000; 6,500–17,000; "intravenous drug users"); Quaye 2023 (3,470); Morgan 2013 HR 0.23; Dang 2020 HR 0.34.
- **Not verified:**
  - van Santen's 4.73; HK CRDA Table 3d counts; Boelen q = 0.0057; Wong 2019 price; Zhao 2019 78%; the 35–60 HCC-death range;
  - the full-text definitions in Teo and Quaye (pages would not load);
  - the ψ_DC source;
  - Chaillon's use of 11,000, ETT "~270 people", the Park 2025 overlap.

## Remaining uncertainties in this review

- STR-02's P0 is conditional on external evidence about injecting careers without arrest in Singapore.
- Two passes disagree on the size of the probability-as-hazard effect (MAT-06 +0.6% total liver deaths at equilibrium vs PAR-03 −23% on the HCC death hazard). Both are correct for what they measured.
- The concurrent edits may have fixed further items after the end snapshot.
