# Reviewer 2 (technical): round 3 feedback

**Task:** T-R3-RV2, my second review. **Snapshot:** commit `fc9e8cf` (`review/round3-baseline`). I checked that the working tree matched the commit under `scripts/`, `data/`, `output/` and `docs/`.
**Date:** 1 January 2027. **Inputs:** `review/rounds/round_002/integrated_rebuttal.md` (Part C), `validation_report.md`, SI S3.3/S7/S8, `output/scenarios_2026_audit/`, `output/calibration/sens_*`, refit scenario folders, `scripts/audit_response.R`, the changed code and the tests.
**Independence:** I wrote this before reading `review/rounds/round_003/reviewer1_feedback.md` or contacting reviewer 1.
**Method:** I judged every status from the artefacts, not from the letter.
- New check scripts are under `review/technical_audit/checks/r3_*` (all read-only), with their logs beside them.
- The per-issue table is `reviewer2_issue_status.csv` in this folder: 121 rows, with ISSUE-nnnn IDs.
- A helper pass checked the P3 items. I spot-checked its findings and overrode one (CAL-09).

---

## 1. Verdict

**Minor-to-moderate revision. The paper is no longer "major revision, bordering on reject".** The revision did the work the audit asked for:
- It ran refits for every structural objection and a probabilistic analysis of the fixed inputs.
- It made the code and provenance repairs, fixed the decision-analysis frontier, and reframed the reference case.
- The numbers built on this work are correct. I reproduced every headline refit quantity from the saved draws. I also confirmed that default-off bit-identity holds against the audited code, not only within the new code.

**No P0 or P1 issue remains.** The conditional P0 (STR-02) and all 15 P1 issues are resolved or reduced to P2.

**Substantive (P2) issues remain:**
- 8 carried over from round 1, partial or unresolved: STR-02, STR-01, DAT-01, DAT-03/STR-03, STR-05, MAT-08, MS-05.
- 2 new: V2-01 and V2-02.

Four of the carried-over P2s need data the authors do not have (DAT-01, DAT-03/STR-03, STR-05, MS-05). They are disclosed limitations, and I do not ask for more analysis on them. The remaining P2s can be closed without refitting:

1. **V2-01.** Run the existing refit posteriors in the new reference configuration. These are scenario runs only.
2. **V2-02.** Stop quoting main-fit absolute liver-death counts as headline numbers without the liver-refit range.
3. **STR-02/UNC-02.** Make the Discussion's lead sentence conditional: "13 points" → "7–13 points depending on cessation and π".

| Round-1 severity | Distinct | Resolved | Partial | Unresolved | Residual P2 |
|---|---|---|---|---|---|
| P0 (conditional) | 1 | 0 | 1 | 0 | 1 |
| P1 | 15 | 8 | 6 | 1 | 6 |
| P2 | 37 | 25 | 10 | 2 | 1 |
| P3 | 68 | 42 | 16 | 10 | 0 |
| **All** | **121** | **75** | **33** | **13** | **8** |

"Partial" often means the authors handled a structural point as a disclosed sensitivity analysis rather than a change to the main model. I accept that choice, which was the author's decision of 31 December. The residual severities reflect it.

---

## 2. Numerical verification of the new analyses

| Claim | Check | Result |
|---|---|---|
| Default-off options leave the main model bit-identical | `r3_bit_identity.R`: compiled `sim.cpp` at `acb4c0c` and at `fc9e8cf`. Ran 5 random main-posterior draws through a 150-year untreated burn-in, a stratum-capped year and a cell-capped year | **Confirmed.** `identical() = TRUE` and max\|diff\| = 0 in all 15 runs. The repository test only compares new code with and without each option, so this is the first check against the old code |
| Reference-case headline run comes from identified code | 30 Dec `bgcare/p050{,_j2019}` (no code hash) compared with the hashed 31 Dec rerun `audit/bgcare_p050{,_j2019}` on the 1,000 shared draws × 32 scenarios | **Confirmed.** Max\|diff\| = 0 |
| Abstract reference case: −5.2 (−10.8 to −3.3) acquisitions; +3.2 (2.1–4.4) liver deaths; ≥95% at ≥5,000; 77% at 75% hospital care | Recomputed from `bgcare/p050_j2019` and `p075_j2019` | **Confirmed.** −5.25 (−10.83 to −3.28), 3.18 (2.10–4.39). Minimum at 5,000 with reassignment is **95.0%** (F50/F75), exactly at the quoted bound; 77.1% at 75% hospital care |
| Γ and contrasts for all 10 paired runs (main, pi060, pi085, cess10, cess20, liver, cprior, revised, jcount, disp) | `r3_recompute.py`: pure-Python recomputation from `scenario_2030_draws.csv`, paired by (seed, draw) | **All match** `refit_summary.csv` to the printed digit, including Γ 13.3/7.2/12.9/7.1/10.3/13.1/14.5/10.1/13.7/13.4 and the S8000·F25 attainment shares. Pairing was complete (500/500; main 2,000/2,000) and all draws were valid |
| Convergence of the four refits with R-hat 1.010–1.013 | `mcmc_diagnostics.csv`, per-chain medians of the worst parameter | **Adequate for medians and 95% intervals.** The worst parameters are θ8 (cess10), θ3 (cess20, revised) and θ11 (cprior). Their per-chain medians span ≤0.13 on a posterior SD of about 0.29. The smallest tail ESS is 454 (revised θ3), so the tail quantiles of θ3 carry about ±2 percentage points of Monte Carlo error. The SI describes this correctly. The letter's CAL-09 statement that the new refits "use the same chain length" is wrong: they used 15k warm-up + 15k retained against the main fit's 20k + 40k, as SI S3.3 correctly states |
| π refits with λ3 profiled at fixed π | `output/rearrest_profile_pi.csv`; config `n_warmup 20000`, `max_evals 60000` | **Confirmed**, with main-length chains and R-hat 1.004. Note that the profile log-likelihood at π = 0.60 is 316 units below the free fit, and 229 units below at 0.85, so within the re-arrest model the data strongly reject both values. The manuscript says this correctly ("test an error in the proxy rather than a better-supported value") |
| Posterior predictive p-values | `ppc_replicated.csv` and the audit_response.R code | **Numbers match the text.** This check has limited power (see V2-08): it judges fit against the assumed dispersions, so 262 modelled first arrests against 108 observed gives p = 0.14 |
| `cprior`: c median 3.2, SD(log c) 1.01 | From `sens_cprior/mcmc/mcmc_draws.csv` | 3.23 and 1.012. **Confirmed** |
| IDN-03 contact ratio 137/66/87 | exp(median(θ1 − θ3)) | 136 / 67 / 87. **Confirmed** |
| Main-posterior runs (PSA, ψ_DC = 1, screened, attendance, counted hospital care) | `run_summary.csv`, `psa_input_rank_correlation.csv` | **All S8.2 numbers match**: 25.9%, 88%, 92.8%, Spearman −0.91/−0.62/−0.33/−0.47, 71.0%, 6.0, 4.2, 95%, S$50.8 m against S$54.5 m, 345 courses, S$11.0 m |
| Corrected frontier | `r3_frontier.py`: independent ties → dominance → extended dominance over all strategies per history × horizon × benefit | **Agrees in 77/80 groups.** The 3 differences (quaye3470, infections) come only from my absolute tie tolerance versus the code's relative one. ECO-03 is fixed |
| Refit provenance | `r3_provenance.py`: `code_md5` in each refit run config against files at `fc9e8cf` | **Match**, except `preprocess.R` and `rearrest_rate.stan` (not sourced by the refits) and `calibration_targets.json`, where only the pi060/pi085 entries changed and both were rerun. The refits can be reproduced from the commit |
| Test suite | `Rscript scripts/run_tests.R --scope all` | 10 files, 320 PASS, 0 FAIL. No repository change (`r3_tests.log`) |

---

## 3. Status of the P0–P2 issues

The full evidence for each issue is in `reviewer2_issue_status.csv`. Issues not listed below are **resolved**; the CSV gives each one's evidence line.

### Resolved and verified (selection)
- **UNC-02:** π refits with conditional λ3, both histories.
- **IDN-01, CAL-08:** `cprior` refit.
- **IDN-02, CAL-04:** `disp` refit.
- **IDN-03:** contact gradient partly compensated for the under-20 target.
- **UNC-01:** PSA (see V2-03 and V2-09 for residual caveats).
- **SCN-04:** hospital care is now in the reference case.
- **REP-01:** `.dockerignore` allow-list. The only restricted-derived files left in `output/` are aggregate; the Stan `.rds` files hold summaries and draws, no records.
- **REP-04, XA-07:** code hashes are tracked in the run configs and match the commit.
- **ECO-03:** frontier.
- **SCN-03, UNC-03:** residual-relative and cumulative contrasts.
- **SCN-06, STR-07:** attendance and screened-share runs.
- **XA-01–XA-04, SCN-01, SCN-10:** wording and tables corrected.
- **MAT-01–03:** `equations.tex` superseded banner; docs synchronised.

### Partially resolved or unresolved, with residual P2
| ID | Round 1 | Round-3 status | What remains |
|---|---|---|---|
| STR-02 | P0 (cond.) | Partial → **P2** | The cessation hazard and refits are sound: Γ falls to 10.3 (20-year careers), 10.1 (revised) and 7.1 (10-year careers), and the direction holds. Two gaps remain. (a) The Discussion's first paragraph still says earlier prison treatment "narrowed the difference … by about 13 percentage points" without the condition, which only comes four paragraphs later. (b) The refits were run only in the stress-test configuration, not the new reference case (V2-01) |
| STR-01 | P1 | Partial → P2 | The relapse refits (0.032, 0.10) have **no 2019-history runs** (`refit_summary.csv`: `draws_2019` empty), so the reference case has never been tested against relapse, the one mechanism under which screening X prevents infection. Fold into V2-01 |
| DAT-01 | P1 | Partial → P2 (disclosed) | The `jcount` refit shows that the three scale data cannot be reconciled in this structure. This is now reported as a finding. It cannot be closed without detainee route data. The PPC does not include the prison-stock term, so `jcount`'s fit to it is never reported as a p-value |
| DAT-03 / STR-03 | P1 | Partial → P2 (disclosed) | D+F (1,675) and the X share are reported, but the D+F+X mapping of Teo 2019 is still unverified. The manuscript's main operational statement ("allocation matters little above about 5,000 appointments") scales directly with D+F |
| STR-05 | P1 | Unresolved → P2 (disclosed) | Deferred. The text states that the direction of bias is uncertain |
| MAT-08 | P1 | Partial → P2 | The liver refit is reported, and the Discussion says absolute liver deaths are "likely overstated". The Abstract and Results nevertheless lead with main-fit absolute counts (V2-02) |
| MS-05 | P2 | Partial → P2 (author-only) | 13 `[VERIFY]` markers remain (ethics, funding, Park 2025 overlap, prison uptake, the source of the return rate). They block submission but are not a scientific defect |

### Residual P3 from P1/P2 issues
- **DAT-02:** only the <20 target was rebuilt (see V2-06).
- **DAT-04:** misfit disclosed.
- **DAT-05, DAT-06:** disclosed.
- **MAT-06:** hazards used in refits only.
- **PAR-06, STR-04:** corrected only inside `revised`.
- **UNC-04:** tornado kept.
- **ECO-01:** price range only.
- **ECO-05:** frontier reported in the SI only, with a misstatement (V2-04).
- **XA-02:** wording clash (V2-07).
- **REP-02:** the CI fix has not been pushed, so it is unverified; the last CI run, on `acb4c0c`, failed.
- **REP-03:** no lockfile.
- **SCN-05:** uptake still marked `[VERIFY]`.
- **STR-08:** deferred.

### P3 items (bulk)
Of 68, 42 are resolved, 16 partial and 10 unresolved. None were reopened and none are raised to P2. The unresolved ones are:
- deliberate deferrals (STR-12, PAR-07, NUM-03, COD-01/04/06);
- letter claims with no text behind them. **SCN-07**: the letter says the memoryless-resampling direction is stated in S4.1, but it is not. **STR-09**: the letter says non-reciprocity is now stated, but the only wording is the pre-existing "opposite orientation" note in S2.1. **SI-02**: no timeline text;
- **SCN-08**: the launch test round is still not costed.

The partial items are mostly stale text:
- MS-09 ("reproduced prevalence");
- MS-13: SI:424 still carries `[VERIFY]` on the 0.032 source although the Manuscript now cites it;
- MAT-05: δ and w are each still used for more than one quantity;
- MAT-09: the `setup.R` comment;
- XA-09: `GOAL.md` and `structured_prompt.md`;
- STR-11: DC/HCC people keep injecting and keep their arrest rates, and this is not stated.

---

## 4. New issues (introduced or exposed by the revision)

| ID | Severity | Location | Problem | Consequence | Minimal correction |
|---|---|---|---|---|---|
| **V2-01** | **P2** | MS Abstract, Conclusions; SI S8 | The reference case was redefined (2019 history + hospital care 50%/yr + reassignment) **after** the structural refits and the PSA were run. Every S8 analysis, including the relapse refits, is in the stress-test configuration. The headline claims therefore rest only on the main fit: "≥95% at ≥5,000" (observed minimum exactly 95.0%), transfer cost 5.2 / gain 3.2, and 39 fewer deaths 2026–2050. Partial evidence: with 2019 + reassignment but no hospital care, the minimum attainment at 5,000 across allocations is 96.0% (cess10), 97.0% (liver), 97.4% (pi060) and 98.2% (revised), against 99.8% for the main fit. The 1,000-appointment liver-death contrast rises to 7.1–7.7 in the liver and revised refits, against 5.3. Hospital care takes a further 4.8 points off attainment in the main fit (99.8 → 95.0), so the combination probably falls below 95% for some axes | The robustness the abstract implies has not been shown for its own headline. The liver-death gain is probably understated and the attainment overstated under the authors' own corrections | Run `scenarios_2026.R --background-care 0.5 --families static_spill --j-start 2019` on the existing posteriors of cess10, cess20, revised, liver, pi060, pi085, relapse032 and relapse10 (500 draws each; no refit), plus the PSA in that configuration. Report the reference-case contrasts and attainment per axis, and state the headline as a range |
| **V2-02** | **P2** | Abstract ("3.7 fewer liver deaths", "39 fewer 2026–2050"); Discussion ("about 400 to 361") | Absolute liver-death counts come from the main fit, whose liver chain the authors' own refit shows overstates 2015 liver deaths about 2.5-fold (41.1 against 16.5). The relative conclusions are robust; the absolute counts are not | Readers will take the absolute counts at face value | Quote absolute liver-death figures as a range across the main fit and the liver/revised refits, or give them relative to the 2015 reference only. Add one sentence to the Abstract |
| V2-03 | P3 | SI S8.2 PSA table | "Share resuming injecting π: main value **0.78**". The main value is 0.724 (`setup.R`:158); 0.78 is ρ | Table error | Correct to 0.724 |
| V2-04 | P3 | SI S7; letter G08 (ECO-05) | "The decision analysis … found the static allocations dominated or extendedly dominated in every capacity pool over 2026–2050." This is false for infections averted: S2000_F75 and S5000_F75 are on the frontier under both histories (`efficiency_frontier.csv`). The frontier is computed over all strategies, not per pool | Overstates the case against static rules and misdescribes the method | Restrict the sentence to liver deaths averted. Say that for infections averted the frontier is two-phase at 600–1,000 and static F75 at 2,000–5,000 |
| V2-05 | P3 | `run_mcmc_reference.R` `git_dirty_files` | Runs made from a frozen copy under the git-ignored `logs/` record `git_dirty_files: []` together with `git_sha acb4c0c`, although the code that ran was uncommitted at the time. The field reads as "clean" when it was not | Misleading provenance field. `code_md5`, correctly, identifies the code | Record the dirty list from the source repository at freeze time, or write "frozen copy: see code_md5" when `ROOT` is not the repository |
| V2-06 | P3 | SI S1.2, `data/README.md` (DAT-02) | The committed aggregate `output/prison_2015_counts.csv` gives 15 positives of **122 screened** below age 20, against `n_in_prison` 102. That is 12.3%, close to the stored 12.7% (13/102). So the stored target may reflect admission-age grouping rather than an "earlier extract"; the SI's "6/102 under either reconstructed definition" refers to screen-only versus composite, not to age definition | The explanation for DAT-02 may be wrong. The impact is small, since u20_6 changes nothing material | State which age definition each numerator uses. If the stored 13/102 is the admission-age proportion on a year-end denominator, say so |
| V2-07 | P3 | SI note to Tables S9–S10 | "Reassignment leaves the 25% rows unchanged at 600–2,000 appointments" is followed by "at 1,000 it … changes fewer than 1% of projections, by up to 4.8 points" | Internal contradiction | "Unchanged at 600; medians unchanged at 1,000–2,000 …" |
| V2-08 | P3 | SI S8.1/S8.3; letter G14 | The replicated-data PPC uses the same dispersions as the likelihood (NB size 5, Beta φ = 100, log SD 0.245). It is therefore nearly unable to flag the known misfits (first arrests 262 vs 108, p = 0.14; prison stock not checked at all). "Fitted the targets as well as the main fit" is weak evidence | Overstates goodness of fit | Call the PPC a consistency check under the assumed observation model. Report the first-arrest and prison-stock ratios beside it |
| V2-09 | P3 | `scenarios_2026.R` `psa_fixed_inputs()` | (a) NC→CC ~ U(0.0087, 0.027) and the GT3 cancer multiplier ~ U(1, 1.93) both have the main value at their **upper** end. The PSA centre therefore mixes a structural correction into "uncertainty", which is part of why the prison-only liver-death decline falls from 29.1% to 25.9%. (b) ρ is redrawn, but SVR `alpha_*`, which `setup.R` derives from ρ, is not recomputed. (c) PSA draws are not recalibrated, so 2015 fit quality is not checked (stated) | PSA shifts are partly by construction | State (a) in S8.2; recompute alpha from ρ, or hold ρ fixed |
| V2-10 | P3 | `sim.cpp` cessation | Cessation moves D (never imprisoned) straight into X, the post-release screening pool. At the refit modes, never-imprisoned people are 10–18% of the inflow to X and 4–8% of its chronic-viraemic inflow at 2015 (`r3_cessation_x.log`). After prison treatment starts, that viraemic share rises, because prison-treated inflow is mostly cured | Small inflation of the X arm in the cessation refits: a registry could not reach these people | State it in S8.1, or route D-origin cessation to a separate unscreened stratum in a later version |
| V2-11 | P3 | MS Methods/Discussion | "The share of viraemia in this group (about 70%) is set by the assumed proportion who stop injecting rather than estimated from the data." The liver refit moves it to 76.2% and cess10 to 84.1% (Table S7), so liver natural history and cessation also set it. The "six fits … 69.1–70.0%" statement is correct for the six population-target fits | Incomplete attribution | Add "and by mortality, liver progression and cessation outside prison" |
| V2-12 | P3 | Letter (Part C) | The letter's claims and the artefacts disagree in places: CAL-09 ("same chain length", actually half); SCN-07 and STR-09 (claimed as stated, not in the SI); SI S8 lists cess20 as above 1.01 (it is 1.0102) | Letter accuracy | Correct the letter in the next response |
| V2-13 | P3 | SI Table S12 caption, S8.2 | The caption still says only the rows from "Community 3,470" to "Return 0.10" are 500-draw refits; the S8 rows are refits too and the main-posterior rows use 1,000 draws. The S8.2 shares have no Monte Carlo SE (about 1.6 pp at 1,000 draws) | Presentation | Update the caption and add MCSE |
| V2-14 | P3 | Manuscript, Discussion paragraph 1 | "Once capacity exceeds the number of people still injecting after release …" repeats the previous sentence almost verbatim | Editing | Delete one of the two |
| V2-15 | P3 | `sim.cpp` RK4 guard | The guard takes the largest single rate rather than the sum of a compartment's exit rates, and its bound (2.5) is close to the real-axis limit (2.785). In practice every rate is at least 100 times below the bound at dt = 1 day, so this is a nit | A false "stable" is possible only at extreme inputs | Bound the sum of exit rates per compartment |

---

## 5. What would let me recommend acceptance

1. **V2-01:** reference-case runs on the existing refit and PSA posteriors, with the headline stated as a range across the structural axes. No refitting is needed.
2. **V2-02:** absolute liver-death counts qualified or given as a range.
3. **STR-02 / UNC-02:** the Discussion's lead sentence made conditional (Γ 7–13 points across cessation and π).
4. **P3 corrections:** V2-03, V2-04, V2-07 and the stale P3 text, all one-line fixes.
5. **Submission blockers:** the author-only `[VERIFY]` items (MS-05), and a green CI run on the pushed commit (REP-02).

The data-limited P2s (DAT-01, DAT-03/STR-03, STR-05) are acceptable as disclosed limitations. I do not ask for further analysis of them in this round.

---

### Files
- `reviewer2_issue_status.csv`: all 121 distinct issues, with ISSUE-nnnn, status, residual severity and evidence.
- Check scripts and logs (read-only), in `review/technical_audit/checks/`:
  - `r3_bit_identity.R`, `r3_recompute.py`, `r3_frontier.py`, `r3_provenance.py`, `r3_cessation_x.R`, `r3_build_status.py`;
  - `r3_p3_status.csv` (the helper pass);
  - `r3_tests.log` and the other `*.log` files.
