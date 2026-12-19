# Manual: HCV elimination model for people who inject drugs in Singapore

A starting point for someone new to this repository. It explains what the model does, how the
folders fit together, how to run each step, and where the results are. For more detail, follow the
links: every folder has its own `README.md`.

---

## 1. What this project is

The project is a mathematical model of **hepatitis C virus (HCV) among people who inject drugs (PWID)
in Singapore**. It asks one question: **which mix of prison treatment and community screening
reaches the WHO 2030 elimination targets**, and at what programme cost?

- **WHO 2030 targets** (against 2015):
  - new infections down 80%;
  - liver (decompensated cirrhosis and liver cancer) deaths down 65%.
- **Framing (PhD thesis, Chapter 2): risk-concentrated prevention.** Whom to target, through which
  delivery point (prison or community), and how intensively.
- **Strategy choice:** multi-seed Pareto set and TOPSIS ranking, the same decision approach as
  Chapter 1 (DEMOS-MISCAN-Lung).
- **Costs** are the programme budget only (tests, consultations, antiviral drugs). They do not
  include liver-disease care, or savings from disease averted. No QALYs.

The current [manuscript and supplementary information](docs/result/README.md) are available
in Word and PDF. Both use the archived aggregate results.

---

## 2. The model in one page

**Population groups** (each split by age into 6 groups):

| Code | Who | Infection can spread? | Can be treated? |
|---|---|---|---|
| D | Injecting, never imprisoned | yes | no |
| J | In prison (drug offences) | no | yes (prison treatment) |
| F | Released, still injecting | yes | yes (community screening) |
| X | Released, stopped injecting | no | yes (community screening) |

**Movement between groups:**
- New injectors enter D.
- Arrest moves people from D to J.
- Release moves people from J to F (about 72%, those who will be re-arrested) or to X (the rest).
- Re-arrest moves people from F back to J.

**HCV states:** susceptible, acute, chronic, on treatment, recovered.

**Liver stages:** non-cirrhotic, compensated cirrhosis, decompensated cirrhosis (DC), liver cancer
(HCC).

**Size of the model:** 4 × 4 × 5 × 6 = **480 compartments**. It is deterministic, written in C++
(`scripts/model/sim.cpp`), called from R through Rcpp, and solved with RK4 using a daily time step.

**Inputs:**

| Input | Source |
|---|---|
| Prison release and re-arrest rates | Singapore Prison Service records, fitted with Stan survival models |
| Inflow of new injectors | CNB 2015 new drug abusers × 0.861 (heroin + methamphetamine share) |
| Natural history, treatment efficacy, mortality | Published literature |

**Calibration:**
- 13 unknown parameters:
  - 6 contact (transmission) scales;
  - 6 entry scales;
  - a first-arrest multiplier `c`.
- Fitted to:
  - 2015 prison HCV antibody prevalence by age;
  - first arrests by age;
  - a community PWID estimate (Teo 2019, about 11,000).
- Method: Nelder–Mead finds the best fit, then an adaptive MCMC gives the posterior, the
  **production posterior**.

**Scenarios:**
- From 2026, 65 policies:
  - **J only**, prison treatment alone (the status quo);
  - **63 community screening policies**: 500 to 10,000 tests a year in steps of 500 (plus 600), with
    25%, 50% or 75% of the tests going to F (the rest to X);
  - **uncapped screening** of everyone in F and X.
- Each policy is run for each of 100 probabilistic seeds, from 2026 to 2050. A seed draws one row of the
  MCMC posterior plus every fixed input, the prison rates and the unit prices (`output/psa/`).
- Results are reported as the median with a 95% uncertainty interval (UI).

Full methods: `docs/summary_methods.md`. All assumptions: `docs/summary_assumptions.md`. Headline
results: `docs/summary_results.md`.

---

## 3. Folder map

| Folder | What is in it | Source or generated? |
|---|---|---|
| `scripts/model/` | Simulator (`sim.cpp`), parameters (`setup.R`), prison-record preprocessing and Stan rate models | source |
| `scripts/calibration/` | Targets, likelihood, prior, Nelder–Mead, MCMC sampler, equilibrium check, outcome counting | source |
| `scripts/` (top level) | Entry-point scripts for each pipeline step (table in §5) | source |
| `scripts/paper/` | Previous manuscript generator and evidence helpers | source |
| `data/` | Calibration targets, policy/cost config, SingStat tables | source (partly untracked, see §7) |
| `tests/` | Unit and integration tests | source |
| `output/` | All results: calibration, scenarios, sensitivity runs, decision analysis | generated |
| `figures/` | Calibration figure and checks | generated |
| `docs/` | Manuscript `.docx`, references, equations, model contract, summaries | mixed |
| `docs/result/` | Current drafts, editable sources, document build and provenance | mixed |
| `docs/paper/` | Legacy checklist and supporting records | mixed |
| `logs/` | Run logs and frozen script copies from long runs | generated, not tracked |

**Read first:**
1. `AGENTS.md`: working rules for this repo.
2. `docs/AGENTS.md`: the model contract.
3. This manual: §5 for the pipeline, §10 for every command, setting and result in detail.
4. `output/scenarios_2026/README.md`: the main results (in Chinese).

Older design notes, reviews and handoff logs were removed from the tree; they remain in the git
history.

---

## 4. Setting up

**R (4.4 or later).** Packages:

```r
install.packages(c("Rcpp", "RcppArmadillo", "jsonlite", "posterior", "writexl", "dplyr",
                   "lubridate"))
```

`cmdstanr`/CmdStan is needed only to refit the prison rate models (step 0).

**Python (3.11 or later)** for the figures and the manuscript:

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt     # matplotlib 3.11.2, pillow 12.3.0, pandas, scipy
```

`scripts/figures.py` also uses the `scientific-visualization` skill files
(`~/.claude/skills/scientific-visualization`, or pass `--skill-dir`).

**Docker (optional, R only):**

```bash
docker build -t hepc-model:r .
docker run --rm -v "$PWD":/workspace hepc-model:r
```

**Check the install:**

```bash
Rscript scripts/run_tests.R --scope all     # 9 test files; a few minutes
```

All files should report `0 failures` and the last line should say `All 9 test file(s) passed.`

---

## 5. Running the pipeline

Each step reads the previous step's output, and every step's results are already saved in `output/`.
**You do not need to rerun anything** to read results or rebuild the manuscript. Rerun a step only
after changing its inputs, then rerun everything after it.

| Step | Command | Time | Writes |
|---|---|---|---|
| 0. Prison rates (rarely) | `Rscript scripts/model/preprocess.R` then `Rscript scripts/model/update_rate_params.R` | ~5 min | `output/*_rate_fit.rds`, `setup.R` |
| 1. Best fit | `Rscript scripts/run_calibration.R --run-id <id> --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8` | ~2 h | `output/calibration/<id>/` |
| 2. Posterior (MCMC) | `Rscript scripts/run_mcmc_reference.R` | ~2–5 h | `output/calibration/mcmc_reference/` |
| 3. MCMC check (optional) | `Rscript scripts/sbc_mcmc.R --n-datasets 8 --cores 8` | ~2 h | `output/calibration/mcmc_sbc/` |
| 4. 2015 fit checks | `Rscript scripts/predict_2015_posterior.R --max-draws 4000 --cores 14` and `Rscript scripts/check_calibration.R --cores 14 --max-draws 2000` | ~10 min | `mcmc_reference/`, `figures/` |
| 5. Seeds | `Rscript scripts/psa_draws.R --root . --n 100 --cores 14` | ~10 s | `output/psa/` |
| 5a. Scenarios | `Rscript scripts/scenarios_2026.R --root . --psa-file output/psa/psa_draws.rds --cores 14` | ~1 min per run | `output/scenarios_2026/` |
| 5b. Strategy selection | `Rscript scripts/decision_analysis.R --root . --cores 14` | ~20 s | `output/decision_analysis/` |
| 6. Figures | `python scripts/figures.py .` | ~1 min | PNG + SVG next to each result |
| 7. Manuscript | `python3 docs/result/build.py` | ~1 min | Word and PDF drafts in `docs/result/` |

**Sensitivity runs (same script, different options):**

| Analysis | Extra options | Output folder |
|---|---|---|
| Prison coverage 0% / 50% / 90% | `--j-probability 0` (or `0.5`, `0.9`) | `output/scenarios_2026_jcov/j000` … |
| Linkage to care 60% / 80% | `--linkage 0.6` (or `0.8`) | `output/scenarios_2026_linkage/l060` … |
| Treat early liver stages only (NC + CC) | `--stages early` | `output/scenarios_2026_stages/early` |
| Regimen in DC/HCC: SOF/VEL (status quo) / SOF/VEL + RBV | `--regimen norbv` (or `rbv`) | `output/scenarios_2026_regimen/norbv` … |
| Prison treatment from 2019 | `--j-start-year 2019` | `output/scenarios_2026_j2019` |
| Observed 2016–2025 inflow | `--inflow observed` | `output/scenarios_2026_inflow` |
| Genotype 3 share 10% / 50% | `Rscript scripts/gt3_params.R --root .` first, then `--param-file …` | `output/scenarios_2026_gt3/` |
| One-way (tornado) | `Rscript scripts/tornado.R --root . --cores 14` | `output/tornado/` |

The decision analysis needs the main run and the three coverage runs. Full command list: §10.5.

**Practical tips:**
- **Shell:** in zsh, `$SC` does not split into words. Use `${=SC}` or run the command under `bash -c`.
- **Long runs:** start them with `nohup`, from a *copy* of the script. Rscript reads the file lazily,
  so editing a script while it runs changes the run.
- **Overwriting:** a scenario run replaces its output folder. Use `--out-dir` to keep a test run
  separate.
- **Figures:** all figures are drawn by `scripts/figures.py` (Python); the R scripts write only data.

---

## 6. Where to find results

| Question | File |
|---|---|
| Does policy X meet the WHO 2030 targets? | `output/scenarios_2026/scenario_2030_summary.csv` |
| Year-by-year infections and deaths to 2050 | `output/scenarios_2026/scenario_trajectories_long.csv` |
| Cumulative outcomes averted, budget, cost per death averted | `output/scenarios_2026/scenario_cumulative_summary.csv` |
| Which strategy to choose (multi-seed Pareto set, TOPSIS) | `output/decision_analysis/` (start with its `README.md`) |
| How good is the calibration? | `output/calibration/mcmc_reference/`, `figures/calibration_agepop.png` |
| Plain-language summary of everything | `docs/summary_results.md` |

**Column conventions:**
- `x` is the median, `x_lo` and `x_hi` the 95% UI bounds.
- `*_prob` is the share of seeds for which a condition holds.
- `*_text` is a formatted string, for example `"44.0 (95% UI: 41.4–45.9)"`.

**Headline results (2026–2050, median):**
- **J only:** misses both 2030 targets (infections −50.2%, liver deaths −21.4%).
- **Finite screening:** no capped policy meets the 2030 liver-death target. Uncapped screening is the
  only policy that meets both targets, in 83 of 100 seeds.
- **Decision analysis:** uncapped screening has the highest mean TOPSIS score over every horizon (first in
  83% of seeds through 2050), well ahead of 8,500–9,500 tests a year with 75% to F.
- **Timing:** about 93% of the liver deaths that prison treatment averts occur after 2030, which is
  why the horizon runs to 2050.

---

## 7. Data and privacy

- **Sensitive data (never shared or committed):**
  - `data/sps.csv` (individual prison records);
  - `output/cleaned_data.rds`.
  
  Only aggregates leave these files, for example `output/prison_2015_counts.csv`. Never paste
  record-level rows anywhere, and never send them to an external service or an LLM.
- **Untracked data:** `.gitignore` excludes all of `data/` apart from the files listed in
  `data/README.md`. A fresh clone therefore cannot rerun step 0, but every later step works from
  the tracked files.
- **Large untracked results:** the per-draw `scenario_cumulative_draws.csv` files (~23 MB each) are
  not in git. Rerun the scenario step to regenerate them before running `decision_analysis.R` on a
  fresh clone.

---

## 8. Changing things safely

- **Model or parameter change** (`sim.cpp`, `setup.R`, the likelihood): rerun calibration (steps
  1–2), then every later step.
  - Run the tests first.
  - The tests include an independent R version of the model equations, which catches C++ bugs.
- **Policy or cost change** (`data/scenario_policy_config.json`): rerun from step 5. No
  recalibration is needed.
- **Manuscript text** lives in the two Markdown sources in `docs/result/`. Review narrative
  numbers, figures and citations whenever results change. See §10.6 before rebuilding.
- **Commits:** `<type>(scope): description`, few commits; review the staged diff first.
- **Before a full rerun:** ask the project owner before running anything that overwrites the
  production results (the 100-seed scenario runs, the seed table, or the MCMC).

---

## 9. Glossary

| Term | Meaning |
|---|---|
| PWID | People who inject drugs |
| D / J / F / X | Never imprisoned / in prison / released and injecting / released and stopped |
| J only | Status quo: prison treatment only, no community screening |
| F25 / F50 / F75 | Share of community tests going to F (the rest to X) |
| S8000_F75 | 8,000 tests a year, 75% to F; SInf = uncapped screening |
| UI | Uncertainty interval (2.5th–97.5th percentile over the 100 seeds) |
| Joint pass | Meets both WHO 2030 targets |
| Programme budget | Testing + consultation + drug costs, discounted 3% a year to 2026 |
| Pareto-efficient | No other strategy is significantly better on one criterion and not significantly worse on any (paired tests over seeds) |
| TOPSIS | Ranks strategies by closeness to an ideal point across criteria |
| SBC | Simulation-based calibration: checks that the sampler recovers known parameters |
| ψ_DC, ψ_HCC | Residual liver-death risk after cure, in DC and HCC |

---

## 10. Technical reference (commands, settings, results)

Production calibration path:
1. **Nelder–Mead multi-start** finds the posterior mode (fixed prior + seroprevalence likelihood).
2. **Reference MCMC** gives the production posterior.
3. **Scenarios** run on draws from that posterior.

Check only (nothing here feeds the production path): a small direct simulation-based
calibration (SBC) of the MCMC. The NPE cross-validation was removed on 2026-10-30.

Outputs are in `output/calibration/` (see its `README.md`). Run the steps in this order; each step
reads the previous step's output. Design history (first-arrest multiplier, entry scales, PWID inflow
share) is in the git history of the removed `docs/*` change logs.

### 10.0 Rate fits (only after refitting the Stan rate models)

```bash
Rscript scripts/model/preprocess.R            # needs data/sps.csv (not tracked by git); ~5 min
Rscript scripts/model/update_rate_params.R    # writes lambda2, lambda3 and pi_recid into setup.R
```

- **Data:** everyone ever held for drug consumption. Stays are Lexis-split by age; a stay that
  crosses an age boundary carries its release event only in the age band where it ends. Screening (Dec 2014–Feb 2016) selects people
  in prison then, so in the screened subset every earlier release ends in re-arrest; the rates
  therefore use all consumption records.
- **`release_rate.stan`:** age-specific release hazard (Lexis-split stays). Both fits are saved as
  `list(summary, draws)`; `lambda2` and `lambda3` are the posterior means of `exp(log_lambda)`.
- **Also writes** `output/prison_2015_counts.csv`: the 2015 prison count of screened PWID and the
  screened seropositives by age group (aggregates only; not calibration targets).
- **`rearrest_rate.stan`:** cure-type survival model only (share `pi` who are ever re-arrested and
  age-specific re-arrest hazard `lambda3`). There is no prison steady-state block and no
  first-arrest flow. Fit 2026-10-22: `pi` 0.724, `lambda3` 0.548, 0.478, 0.469, 0.471, 0.384,
  0.265 per year, R-hat 1.00. Refit 2026-10-27 (after the `split_by_age` event fix): same values
  to 3 significant figures, so `setup.R` is unchanged.
- **First arrest** is not estimated from the records (they cannot identify true first offenders):
  `lambda1 = c_first × lambda3`, with `c_first` calibrated (θ13).
- **Idempotent:** on the stored fits `update_rate_params.R` leaves `setup.R` unchanged (checked
  by `tests/unit/test_rate_params.R`). After a change, rerun every step below.

### Shared posterior target (used by 10.1–10.3)

- **Parameters (13):** θ1–θ6 are log contact scales (relative to `C_contact` in `setup.R`);
  θ7–θ12 are log entry scales `s_i` (entry into D_i = `s_i` × `beta_i`, held constant in every
  year; `beta` in `setup.R` = CNB 2015 new drug abusers × 0.861, unrounded); θ13 is log `c`, the first-arrest multiplier (`build_params()` in
  `scripts/calibration/likelihood.R`).
- **Bounds:** contact scales 0.01–1,000; entry scales 1–100 (user decision: the CNB counts are a
  lower bound); `c` 0.5–100 (user decision: first arrest at least half the re-arrest rate).
- **Prior (fixed, not centred on any fit):** independent Normal, truncated to the bounds:
  θ1–θ6 ~ N(0, 1.5), θ7–θ12 ~ N(0, 1) truncated at 0 (half-normal), θ13 ~ N(0, 0.5)
  (`prior_spec()`; density `nlp()`, shared by Nelder–Mead and MCMC).
- **Likelihood (`nll_targets()`), three independent terms** (`data/calibration_targets.json`):
  - seroprevalence: each age group's observed 2015 prison seroprevalence is
    `Beta(p·φ, (1−p)·φ)` around the model value `p`, φ = 100 (`beta_precision`);
  - first arrests: CNB 2015 new drug abusers by age (257, 644, 292, 94, 21, 1) × 0.861, rounded
    (221, 554, 251, 81, 18, 1), are negative binomial around the model D → J flow `c·λ3_i·D_i`,
    size 50 (`first_arrests_nb_size`);
  - PWID share 0.861 = (heroin 113 + methamphetamine 1,014) / 1,309: the 2015 new drug abusers by
    main drug (SingStat M891521, `data/singstat_drug_abusers_by_drug.csv`); no age split, so the same
    share at every age (user decision 2026-10-30);
  - community PWID: Teo et al. 2019 (network scale-up, 2017 survey) 11,000 (6,500–17,000)
    injecting drug users in Singapore; log-normal around the model D + F, log SD 0.245
    (`community_pwid_log_sd`). The model value is the 2015 equilibrium, which also stands for
    2017 (constant entry, no treatment before 2019 in any analysis).
  - Seroprevalence is unchanged when all entry scales rise together (transmission depends on the
    infectious share), so entry is pinned by the two count targets. `c` is pinned by the tension
    between them: a low `c` keeps more people in D (raising D + F) but shifts first arrests to
    older ages.
- **Support:** draws outside the bounds and equilibrium failures are excluded (MCMC gives −∞).
- **Solver:** RK4 with `dt = 1/365`.
- **Mortality (2026-11-03):** each cause of death has one route. Non-liver deaths: general-population
  `mu` (2015; 60+ = ages 60–74, 10.14/1000) × the SMR of HCV-uninfected people who use drugs, 4.73
  (van Santen 2014), for u and r; viraemic people (a, c, t) also have the extrahepatic HR 1.47
  (Lee 2012), so 4.73 × 1.47. Liver deaths: `mu_DC`/`mu_HCC` in DC and HCC only, multiplied by ψ
  for cured people (r) only, not during treatment (2026-11-04): ψ_DC 0.40 (0.17–0.96, Pageaux 2022) and
  ψ_HCC 0.34 (0.13–0.88, Dang 2020), adjusted HRs of liver-related death. ψ cannot affect the 2015
  calibration (nobody is cured before treatment starts); the NM rerun reproduced the fit exactly.
- **WHO mortality outcome:** liver deaths (DC/HCC) only (`mortality`, `fx_mortality`). Liver plus the
  viraemic extrahepatic excess (`hcv_mortality`) is a secondary outcome.

### 10.1 Deterministic calibration (posterior mode)

```bash
Rscript scripts/run_calibration.R --run-id r_20261103_agepop \
  --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8   # ~2 h
```

- **Objective:** negative log posterior (`nll_targets()` + prior); every evaluation runs model
  time 0–150 and checks equilibrium over the last 10 years.
- **Starts (uninformative):** θ = 0 (contact scales 1, entry scales 1, `c` = 1) and 7 Normal perturbations of it
  (SD 0.9), clipped to the bounds, run in parallel.
- **Restarts:** each start reruns Nelder–Mead from its own solution while the objective still
  falls by more than 0.001 (`--nm-restarts`, at most 5 restarts).
- **Result (2026-11-03, mortality fix):** all 8 starts end within 1 of
  each other (objective 19.25–20.13). Best (`uninformative`, 19.25): seroprevalence RMSE 0.023, largest
  error 0.040 (60+ 0.468 vs 0.429; 50–59 0.493 vs 0.531); `c` 2.20; D + F 7,096 (Teo 11,000, 6,500–17,000).
    - Entry scales sit at about 1.0–1.13 (lower bound 1).
  - First arrests are too high at older ages (30–39 279 vs 251; 40–49 98 vs 81; 50–59 24 vs 18;
    60+ 3.4 vs 1): people who start injecting young age into the older groups before their first
    arrest, and entry cannot fall below the scaled CNB counts.
- **SMR sensitivity** (`output/calibration/smr_sensitivity/`) is from the 2026-10-22 7-parameter
  design and was not rerun.

### 10.2 Reference MCMC (production)

```bash
Rscript scripts/run_mcmc_reference.R   # about 5 hours on 8 cores
```

- **Defaults:**
  - 8 chains from independent prior draws, 8 cores;
  - warmup 20,000, with adaptation from proposal 5,000;
  - 60,000 evaluations per chain;
  - draws stored every 10th iteration (`--thin`);
  - seed 20261101;
  - fit `output/calibration/r_20261103_agepop/fit.rds` (used only to check that the model matches);
  - output to `output/calibration/mcmc_reference/`.
- **Sampler:** adaptive random-walk Metropolis (`arwm_budget` in `scripts/calibration/mcmc.R`). The
  initial proposal is `0.1² × diag(prior variance)`; adaptation uses the recent half of warmup
  only. Starts are truncated-prior draws.
- **Result (2026-11-04, 2.0 hours on 8 cores):**
  - R-hat ≤ 1.006;
  - bulk ESS 1,641–3,177 and tail ESS ≥ 1,490;
  - MCSE of the mean ≤ 0.026 posterior SD;
  - acceptance 0.12–0.13 (below the 0.15 flag; mixing is still adequate by ESS).
- **Posterior:** `c` median 2.71 (95% interval 1.54–5.23) against a prior median of about 1.05;
  posterior SD 0.72 × the truncated prior SD. Entry scales <20 to 50–59 have medians 1.08–1.15
  (upper 95% limits 1.39–1.61); 60+ is wider (median 1.49, up to 4.05).
- **Prior-dominated parameters** (posterior SD above 0.7 × the truncated prior SD): θ5 (50–59
  contact scale, 0.74) and θ13 (`c`, 0.72; its location still moves well above the prior). θ6
  (60+ contact) is at 0.66 and θ12 (60+ entry) at 0.63.
- `--targets` swaps the target file. The MCMC SBC uses it.

### 10.3 Optional: direct MCMC SBC

```bash
Rscript scripts/sbc_mcmc.R --n-datasets 8 --cores 8   # 15,000 warmup, 45,000 evaluations; about 1.8 hours
```

- The truths are the first 8 random prior draws (`prior_sampling.R`) that pass the equilibrium
  check (`theta_true.csv`), with synthetic targets drawn from the three likelihood terms. Each dataset gets one 45,000-evaluation chain.
- **Result (2026-11-04):** pooled cov95 0.952 and cov90 0.894 over 104 ranks; mean rank 0.507; max split
  R-hat 1.012 (one chain per dataset). Lowest per-parameter cov95: 7 of 8 (θ2, θ8, θ9, θ11, θ13).
- **Limitation:** 8 datasets are a check against gross miscalibration only, not a full SBC.

### 10.4 2015 predictions and calibration figure

```bash
Rscript scripts/predict_2015_posterior.R --max-draws 4000 --cores 14
Rscript scripts/check_calibration.R --cores 14 --max-draws 2000
python scripts/figures.py . --only calibration_agepop
```

- **Prediction outputs:** `output/calibration/mcmc_reference/model_prediction_2015_strata.*`.
  Ever-PWID 59,599 (95% interval: 53,968–69,269); D 1,000 (511–1,767); F 6,303 (5,736–7,296);
  D + F 7,332 (6,513–8,610) against the Teo target 11,000; J 8,768 (8,000–10,110). The prison
  size is not fitted; it is close to the 8,725 people held for drug consumption at the end of 2015
  (`n_held` in `output/prison_2015_counts.csv`). 3,367 of them had a screening result (`n_in_prison`).
- **Calibration figure** (drawn by `figures.py`): `figures/calibration_agepop.png` has three panels (seroprevalence,
  first arrests, community PWID). Each target is shown with the 95% range of its likelihood,
  against 95% posterior intervals of the model values (no observation noise) from the reference MCMC.
- **Overlap check:** `figures/calibration_interval_overlap.csv` records whether each 95% interval
  overlaps its target (MCMC: 13 of 13). The posterior medians of first
  arrests sit above the CNB counts at ages 30+, but within the negative binomial range.

### 10.5 2026 treatment scenarios

```bash
Rscript scripts/psa_draws.R --root . --n 100 --cores 14                 # the 100 seeds (output/psa/)
SC="--root . --psa-file output/psa/psa_draws.rds --cores 14"            # zsh: use ${=SC} (zsh does not split $SC)
Rscript scripts/scenarios_2026.R $SC                                    # main: J from 2026, coverage 99.995%, to 2050
Rscript scripts/scenarios_2026.R $SC --j-probability 0   --out-dir output/scenarios_2026_jcov/j000
Rscript scripts/scenarios_2026.R $SC --j-probability 0.5 --out-dir output/scenarios_2026_jcov/j050
Rscript scripts/scenarios_2026.R $SC --j-probability 0.9 --out-dir output/scenarios_2026_jcov/j090
Rscript scripts/scenarios_2026.R $SC --linkage 0.6 --out-dir output/scenarios_2026_linkage/l060   # sensitivity
Rscript scripts/scenarios_2026.R $SC --linkage 0.8 --out-dir output/scenarios_2026_linkage/l080   # sensitivity
Rscript scripts/scenarios_2026.R $SC --stages early --out-dir output/scenarios_2026_stages/early   # sensitivity: treat NC/CC only
Rscript scripts/scenarios_2026.R $SC --regimen norbv --out-dir output/scenarios_2026_regimen/norbv # sensitivity: DC/HCC SOF/VEL alone (status quo)
Rscript scripts/scenarios_2026.R $SC --regimen rbv --out-dir output/scenarios_2026_regimen/rbv     # sensitivity: DC/HCC SOF/VEL + RBV (+ ribavirin cost)
Rscript scripts/decision_analysis.R --root . --cores 14                 # after the main and J-coverage runs
Rscript scripts/scenarios_2026.R $SC --j-start-year 2019 --out-dir output/scenarios_2026_j2019   # sensitivity
Rscript scripts/scenarios_2026.R $SC --inflow observed --out-dir output/scenarios_2026_inflow       # sensitivity
# genotype 3 share 10% / 50%: write the --param-file inputs first (see output/scenarios_2026_gt3/README.md)
Rscript scripts/gt3_params.R --root .
Rscript scripts/scenarios_2026.R $SC --param-file output/scenarios_2026_gt3/rho010/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho010
Rscript scripts/scenarios_2026.R $SC --param-file output/scenarios_2026_gt3/rho050/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho050
```

- **Horizon (2026-11-12):** runs go to `end_year` in `data/scenario_policy_config.json` (2050; `--end-year`
  overrides). The WHO check stays in 2030 (`WHO_YEAR`), and every 2030 output is unchanged (16-draw runs before
  and after the change were byte-identical). Extra outputs: `scenario_cumulative_draws.csv` /
  `scenario_cumulative_summary.csv` (2026–2030, 2026–2040, 2026–2050: new infections and liver deaths, events
  averted vs J only and vs no treatment, discounted programme budget, treatment courses, cost per event averted
  with events discounted at 3%, NA when < 1 event averted) and `scenario_trajectories_long.csv`. About 9 min
  per run on 14 cores. Entry stays at the 2015 level to the end year (observed-inflow run: 2025 held).
- **Linkage sensitivity (`--linkage`):** only that share of the chronic infections found by F/X screening start
  treatment (main analysis 1 = ideal linkage).
- **Liver-stage sensitivity (`--stages early`, user decision 2026-11-25):** J, F and X treat only NC and CC;
  F/X treatment capacity counts only the NC/CC chronic infections found (tests are still spent on everyone).
- **Regimen sensitivity (`--regimen norbv|rbv`, user decision 2026-11-25):** DC and HCC share one SVR, RBV-free
  (`alpha_DC_neg`, 0.549) or with RBV (`alpha_DC_pos`, 0.882); NC/CC unchanged. The main analysis (`main`) keeps
  DC RBV-free and HCC with RBV. `rbv` adds `ribavirin_course_sgd` (S$2,209.2: 1,000 mg/day for 12 weeks at
  S$5.26 per 200 mg, Singapore online retail; `cost_evidence.csv`) per DC/HCC start, counted by the new
  `sim.cpp` event columns 494–497 (`advanced_stage_starts` in the process output).
- **Decision analysis:** `scripts/decision_analysis.R` reads `scenario_cumulative_draws.csv` from the main run
  and the three J-coverage runs (all `--psa-file` runs) and writes `output/decision_analysis/` (see its
  README): multi-seed Pareto set by paired t-tests, per-seed TOPSIS averaged, single-criterion optima,
  seed-subset and weight stability (DEMOS-MISCAN-Lung). `--scaling linear` drops the log transform. About 20 s.
- **Inflow sensitivity (`--inflow observed`, added by the 2026-11-03 review):** entry into D in 2016–2025
  follows the observed CNB new drug abusers by age (`data/singstat_new_drug_abusers.csv`) relative to 2015;
  2025 is held to 2030. The main analysis keeps entry constant.
- **Secondary death outcome:** every run also reports `hcv_mortality` (liver deaths plus the viraemic
  extrahepatic excess) and `hcv_mortality_reduction`. Pass/fail uses liver deaths.
- **One-way sensitivity (tornado):** `Rscript scripts/tornado.R --root . --cores 14` holds the 13
  parameters at the Nelder–Mead best fit and sets each fixed input to its low and high value
  (`output/tornado/ranges.csv`), running all 17 policies each time (`scenarios_2026.R --param-file`).

- **Seeds (2026-12-19):** `--psa-file output/psa/psa_draws.rds` runs the 100 probabilistic seeds of
  `scripts/psa_draws.R`: seed s calls set.seed(s), takes one row of the reference MCMC posterior (no refit),
  draws every fixed input (`output/psa/psa_distributions.csv`; `q` is not drawn because only q × contact is
  identified), one joint draw of each prison-rate fit and a Gamma(16, 16) multiplier per unit price. Seeds
  without a 2015 equilibrium are replaced (7 of 107). A `--param-file` override (genotype 3 runs) is applied
  on top. Without `--psa-file` the script still samples `--draws-per-seed` posterior draws with fixed
  inputs (the earlier design). Results are the median and 95% UI across seeds.
- **Design (user decision 2026-10-30):** main analysis = no treatment before 2026 (the model stays at
  the 2015 equilibrium; 2016–2025 within 0.05% of 2015), J treatment and F/X screening from 2026.
  `--j-start-year` (default `j_start_year` in `data/scenario_policy_config.json`, 2026) and
  `--j-probability` (default 0.99995) set the start and annual start probability of J treatment.
- **Options:**
  - `--posterior-files` accepts any CSV with `theta1..theta13`;
  - `--min-valid-share` sets the share of draws that must pass equilibrium.
- **Results (2026-12-19, 100 PSA seeds; mortality = liver deaths only):** main J only: incidence
  −50.2% (39.2–57.8), liver deaths −21.4% (16.7–27.5). 37 of 63 finite policies meet incidence at the median
  (from 2,500/yr F75%, 3,500/yr F50%, 7,000/yr F25%); none meets mortality (best 10,000/yr F25% 47.7%, joint 0%);
  only no cap meets both (70.6%, 58.2–80.9; joint in 83 of 100 seeds). Coverage grid: every reduction rises
  with J coverage; no finite policy meets mortality at any coverage; without J treatment no cap reaches
  64.5%, just below the target. Sensitivity (J from 2019): J only −83.8% / −40.2%; no finite policy meets
  mortality (best 10,000/yr F25% 58.7%); no cap meets both in 98 of 100 seeds (76.3%). Observed inflow: J only
  −54.5% / −21.5%; 42 finite policies meet incidence, none meets mortality. Genotype 3 share 10% / 50%:
  same pass sets as the main analysis (J only liver deaths −19.2% / −20.5%).
- **Tornado (2026-11-04):** `q` low and `smr` low have no 2015 equilibrium (HCV dies out / not converged
  at 150 years; `output/tornado/failed_runs.csv`). Liver-death reductions move most with `psi_DC`,
  `psi_HCC` and `p_HCC`; no cap fails the mortality target only with `psi_DC` high (0.96: 59.4%;
  `pass_flips.csv`).
- **Figures:** after the runs, `python scripts/figures.py .` (main, includes `jcov_heatmap`), then
  `python scripts/figures.py . --scen-dir output/scenarios_2026_j2019 --only scenario_target_trajectories paper_fig2_trajectories`
  (same command with `--scen-dir output/scenarios_2026_inflow` for the observed-inflow run).
- **More detail:** see `output/scenarios_2026/README.md`.

### 10.6 Manuscript

```bash
python3 docs/result/build.py
```

This command refreshes marked tables from the saved CSV summaries, embeds existing figures
and exports Word and PDF drafts. See [the document guide](docs/result/README.md) for
dependencies, author queries and verification limits. The older `scripts/build_paper.py`
recreates the retired drafts and checklist. Its checklist and registries refer to that version.

`figures.py` redraws all figures from the saved outputs with the `scientific-visualization` skill
(`~/.claude/skills/scientific-visualization`, or pass `--skill-dir`). It needs Python ≥ 3.11 with
`matplotlib==3.11.2 pillow==12.3.0 pandas scipy`. `--only <name> ...` redraws selected figures.
Run it after any step above that changes its inputs.
