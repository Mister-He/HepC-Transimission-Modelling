# Task: replace the 86.1% PWID share and redo the analysis (21 Dec 2026)

Source: `docs/pwid_recalibration_handoff.md` (user prompts verbatim) and the grilling session of
21 Dec 2026. The previous task specification (2026 policy analysis, in Chinese) is still the
contract for the scenario design; read it with `git show 8b6710f:docs/structured_prompt.md`.
Nothing below changes the policy scenarios, costs or figure design.

## Goal

The 2015 entry into D and the first-arrest target both multiply CNB 2015 new drug abusers by
0.861, the share whose main drug was heroin or methamphetamine. That is the drug mix, not the
share who inject. Replace it with an age-specific injecting share, refit, and rerun every result
the manuscript and S1 Text use.

## Decisions (user, 21 Dec 2026)

| # | Decision |
|---|---|
| D1 | **Main share:** Cambodia 2012–13 national survey of people who used drugs ([BMC Infect Dis 2018, Table 1](https://link.springer.com/article/10.1186/s12879-018-3472-3)): PWID / all respondents 13/410 for ages 15–20, 56/788 for 21–29, 46/369 for 30+. A further search found no regional systematic review reporting the share of people who use drugs who inject, by age (Degenhardt 2023 *Lancet Glob Health* and related reviews use people who inject as the denominator); say so in S1 Text. 86.1% is dropped, not kept as a sensitivity. |
| D2 | **Age mapping:** 13/410 → <20; 56/788 → 20–29; 46/369 → 30–39, 40–49, 50–59 and 60+. Entry `beta` = CNB 2015 counts (257, 644, 292, 94, 21, 1) × share, unrounded (8.149, 45.766, 36.401, 11.718, 2.618, 0.125; total 104.78). First-arrest target = rounded (8, 46, 36, 12, 3, 0; total 105). |
| D3 | **Likelihood (approved earlier, Q2 of the handoff):** first arrests enter as a multinomial on their age composition, conditional on the target total. The absolute total is not fitted; report model vs 105 separately. Keep the six prison seroprevalence targets (Beta, φ = 100) and the community PWID target 11,000 (6,500–17,000) against D + F (log-normal, SD 0.2453). |
| D4 | **Entry-scale prior:** half-normal SD 2.5 on the log scale (was SD 1), bounds 1–100 unchanged. Other priors and bounds unchanged. Report the prior sensitivity (posterior mode under SD 1) in S1 Text. |
| D5 | **Sensitivity:** Kajang Prison, Malaysia, 187/2,549 = 7.34% at every age ([Al-Darraji thesis, Tables 3.1, 3.3](https://hdl.handle.net/10523/10729)); target (19, 47, 21, 7, 2, 0). Full refit (Nelder–Mead + MCMC) and the main scenario run. |
| D6 | **Rerun everything** on the main share, including the MCMC SBC. Untracked previous draws and experimental fits were archived to `logs/archive_pre_pwid_recal_20261221.tar.gz` (see `logs/README.md`). |
| D7 | One Conventional Commit per step on `review/liver-deaths-recalibration`; no co-author line; no push. |

## Code changes

1. `scripts/model/setup.R`: `beta` = CNB 2015 × the D2 shares, with the citation.
2. `data/calibration_targets.json`: `first_arrests` = D2 rounded counts; add `pwid_share_by_age`
   and its source; drop `first_arrests_nb_size`. `targets.R` validates the new fields.
3. `scripts/calibration/likelihood.R`: multinomial `nll_first_arrests()`; entry prior SD 2.5.
4. Propagate: `model_metrics.R`, `check_calibration.R` (target intervals = binomial margins of the
   age shares, plus an unfitted total row), `sbc_mcmc.R` (synthetic first arrests from
   `rmultinom`), `run_mcmc_reference.R` labels, `figures.py` (calibration panel B = age shares),
   tests (`test_targets.R`, `test_likelihood.R`, integration).
5. Kajang sensitivity runs from a git worktree under `logs/` whose only changes are the D5 share in
   `setup.R` and the target file; its outputs are copied to
   `output/calibration/sens_pwid_kajang/` and `output/scenarios_2026_pwid_kajang/`.

## Run order (detached with `nohup`, 16 cores)

1. `Rscript scripts/run_tests.R --scope all` passes.
2. Nelder–Mead into the existing run id `r_20261103_agepop` (every downstream default and
   `docs/result` read that path; old files stay in git). About 1 h.
3. Reference MCMC (about 2 h), MCMC SBC (about 2 h), `predict_2015_posterior.R`,
   `check_calibration.R`.
4. Scenarios: main, jcov 0/0.5/0.9, linkage 0.6/0.8, stages early, regimen norbv/rbv, j2019,
   inflow observed, `gt3_params.R` then gt3 10%/50% (about 3 h). Then `decision_analysis.R`, `tornado.R`.
5. Prior sensitivity: Nelder–Mead with entry SD 1 into `output/calibration/sens_entry_prior_sd1/`.
6. Kajang worktree: Nelder–Mead, MCMC, main scenarios.
7. Figures: `figures.py` (all), including `calibration_agepop`.

## Manuscript

Follow `docs/result/README.md`. Delete `docs/result/paired-outcomes.csv.gz` so `review.py`
rebuilds it. Replace hardcoded checks in `review.py` and `build.py` that encode the old results
(17 × 2000 draws stays; budget picks, totals, predictive first value, negative binomial size
50, tornado failures) with checks read from the new outputs. Rewrite every 86.1%, 1,127,
221/554/…, negative binomial and prior statement in `Manuscript.md` and
`Supplementary Information.md`; add the evidence paragraph (D1), the feasibility argument for
D3, the Kajang and prior sensitivities. Rebuild Word and PDF; verify every narrative number
against the new CSVs. Update `MANUAL.md` §10, `output/calibration/README.md` and `docs/AGENTS.md`
(likelihood and inflow sentences).

## Done when

Tests pass; MCMC R-hat ≤ 1.01 and bulk ESS ≥ 400; all scenario folders regenerated with the new
posterior; manuscript and SI build without assertion errors and contain no 0.861/86.1% or
negative-binomial statements; the final report lists headline changes against the old results.
