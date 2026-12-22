# Manual: HCV elimination model for people who inject drugs in Singapore

A starting point for someone new to this repository. It explains what the model does, how the
folders fit together, how to run each step, and where the results are. For more detail, follow the
links: every folder has its own `README.md`.

---

## 1. What this project is

The project is a mathematical model of **hepatitis C virus (HCV) among people who inject drugs (PWID)
in Singapore**. It asks: **given a fixed post-release screening capacity, when should
case-finding move from people still injecting (F) to people who stopped (X), and how do
prison-treatment history, resource denominator and population scale change that?** The WHO 2030
elimination targets and programme cost are the constraints and costs of that choice.

- **WHO 2030 targets** (against 2015):
  - new infections down 80%;
  - liver (decompensated cirrhosis and liver cancer) deaths down 65%.
- **Framing (PhD thesis, Chapter 2): sequenced allocation.** Whom to screen after release, and
  in what order ("sequenced" or "phase-dependent", never "adaptive"). Because X neither
  transmits nor relapses in the main model, X tests avert no acquisitions by construction.
- **Strategy choice:** WHO 2030 targets as chance constraints (P(meet) ≥ 0.9), then minimum
  discounted cost; a λ* flip table gives the acquisitions-per-death exchange rate at which the
  preferred strategy changes. TOPSIS is kept only as an exploratory SI output.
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
- Relapse moves people from X back to F at rate `relapse_rate` (0 in the main analysis;
  0.032 and 0.1 a year in recalibrated sensitivity analyses).

**HCV states:** susceptible, acute, chronic, on treatment, recovered.

**Liver stages:** non-cirrhotic, compensated cirrhosis, decompensated cirrhosis (DC), liver cancer
(HCC).

**Size of the model:** 4 × 4 × 5 × 6 = **480 compartments**. It is deterministic, written in C++
(`scripts/model/sim.cpp`), called from R through Rcpp, and solved with RK4 using a daily time step.

**Inputs:**

| Input | Source |
|---|---|
| Prison release and re-arrest rates | Singapore Prison Service records, fitted with Stan survival models |
| Inflow of new injectors | CNB 2015 new drug abusers × age-specific injecting share (Cambodia 2012–13: 3.2%, 7.1%, 12.5% at 30+) |
| Natural history, treatment efficacy, mortality | Published literature |

**Calibration:**
- 13 unknown parameters:
  - 6 contact (transmission) scales;
  - 6 entry scales;
  - a first-arrest multiplier `c`.
- Fitted to:
  - 2015 prison HCV antibody prevalence by age;
  - first arrests: their age composition (multinomial) and their total, 105 a year (negative
    binomial, size 5);
  - a community PWID estimate, 3,470 (Quaye 2023, NSUM 2019), compared with D + F + X
    (sensitivity: 11,000, Teo 2019). The old target, D + F = 11,000, is retired.
- Method: Nelder–Mead finds the best fit, then an adaptive MCMC gives the posterior, the
  **production posterior**.

**Scenarios:**
- From 2026, at 600, 1,000, 2,000, 5,000 or 8,000 tests a year (or uncapped), on top of
  **J only** (prison treatment alone, the status quo):
  - **sequenced two-phase rules** (main): F share s1 ∈ {0.75, 1.0} for T ∈ {1, 2, 3, 5} years,
    then s2 ∈ {0.1, 0.25}; reversed order (X first) and equal-F-slot static rules as comparators;
  - **greedy cell rule GL(λ)** (main): each year tests go to the (F/X × age) cells with the
    highest out-of-sample value per test (value per course × the cell's expected yield on the
    rule's own path), λ ∈ {1, 2, 5, 10, ∞};
  - **static F shares** 25/50/75% (comparators), with and without spillover of unused slots.
- Each policy is run for each of 2,000 posterior draws, from 2026 to 2050 (WHO targets in 2030;
  a 2100 run checks truncation of liver deaths).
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
| 1, 2, 4 variants | steps 1, 2 and 4 with `--variant comm11000` (or `total_unfitted`, `burden`, `relapse032`, `relapse10`) and a `sens_<variant>` output folder; step 4 also takes `--fit output/calibration/sens_<v>/nm/fit.rds --posterior-files output/calibration/sens_<v>/mcmc/mcmc_draws.csv --out-dir output/calibration/sens_<v>/mcmc`. SBC (step 3) on the main variant only | as above | `output/calibration/sens_<variant>/` |
| 4. 2015 fit checks | `Rscript scripts/predict_2015_posterior.R --max-draws 4000 --cores 14` and `Rscript scripts/check_calibration.R --cores 14 --max-draws 2000` | ~10 min | `mcmc_reference/`, `figures/` |
| 4b. Cell values | `Rscript scripts/cell_values.R --root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005` (reproduces the evaluation sample and draws training rows from the rest; one run per prison history and variant, §10.5) | see §10.5 | `output/scenarios_2026/cell_values.csv` |
| 5. Scenarios | `Rscript scripts/scenarios_2026.R --root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005 --cell-values output/scenarios_2026/cell_values.csv` | ~15–20 min per run | `output/scenarios_2026/` |
| 5b. Strategy selection | `Rscript scripts/decision_analysis.R --root .` | ~20 s | `output/decision_analysis/` |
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
| Annual S$ budget instead of tests | `--budget-mode money` | `output/scenarios_2026_money` |
| Truncation check, liver deaths to 2100 | `--end-year 2100` | `output/scenarios_2026_end2100` |
| Recalibrated posteriors (relapse, community, total, burden) | `--posterior-files output/calibration/sens_<variant>/mcmc/mcmc_draws.csv` (and `--fit`) | `output/scenarios_2026_<variant>` |
| One-way (tornado) | `Rscript scripts/tornado.R --root . --fit <main fit> --cores 14` (the 17 original strategies, `--families legacy`) | `output/tornado/` |

The decision analysis needs the main run, the three coverage runs and the J-from-2019 run. Full
command list: §10.5.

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
| Which strategy to choose (chance-constrained minimum cost, λ* flip table; TOPSIS exploratory) | `output/decision_analysis/` (start with its `README.md`) |
| How good is the calibration? | `output/calibration/mcmc_reference/`, `figures/calibration_agepop.png` |
| Plain-language summary of everything | `docs/summary_results.md` |

**Column conventions:**
- `x` is the median, `x_lo` and `x_hi` the 95% UI bounds.
- `*_prob` is the share of posterior draws for which a condition holds.
- `*_text` is a formatted string, for example `"44.0 (95% UI: 41.4–45.9)"`.

**Headline results (2026–2050, median; from the 22 Dec 2026 outputs with the retired D + F = 11,000
target and static policies, to be updated after the rerun):**
- **J only:** misses both 2030 targets (infections −51.5%, liver deaths −22.1%).
- **Finite screening:** no capped policy meets the 2030 liver-death target. Uncapped screening is the
  only policy that meets both targets.
- **Decision analysis:**
  - TOPSIS ranks 8,000 tests a year with 75% to F first (99.2% of draws).
  - The efficiency frontier is the 75%-to-F policies, then 8,000 tests a year with 50% to F, then
    uncapped screening.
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
  production results (the 2,000-draw scenario runs, or the MCMC).

---

## 9. Glossary

| Term | Meaning |
|---|---|
| PWID | People who inject drugs |
| D / J / F / X | Never imprisoned / in prison / released and injecting / released and stopped |
| J only | Status quo: prison treatment only, no community screening |
| F25 / F50 / F75 | Share of community tests going to F (the rest to X) |
| S8000_F75 | 8,000 tests a year, 75% to F; SInf = uncapped screening |
| UI | Uncertainty interval (2.5th–97.5th percentile over posterior draws) |
| Joint pass | Meets both WHO 2030 targets |
| Programme budget | Testing + consultation + drug costs, discounted 3% a year to 2026 |
| Pareto-efficient | No other strategy is at least as good on every criterion and better on one |
| TOPSIS | Ranks strategies by closeness to an ideal point across criteria (exploratory, SI only) |
| Two-phase rule | F share s1 for the first T years from 2026, then s2 (sequenced allocation) |
| GL(λ) | Greedy cell rule: tests go to the cells with the highest liver deaths + acquisitions/λ averted per test (per course × expected courses per test) |
| Cell values | Posterior-mean deaths and acquisitions averted per course by cell and year, and the rule's own-path yields (`cell_values.csv`), from training draws |
| λ* | Acquisitions-per-death exchange rate at which the preferred strategy changes |
| η (`relapse_rate`) | Annual X → F relapse rate; 0 in the main analysis (ρ is the genotype-3 share) |
| Extended dominance | A strategy beaten by a mix of two neighbours on the cost–benefit frontier |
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
reads the previous step's output. The redesign of 22 Dec 2026 (`docs/structured_prompt.md`)
changes the likelihood, adds relapse and the new policy families. The **Result** bullets below
still describe the 21–22 Dec 2026 outputs (community target D + F = 11,000, first-arrest total
not fitted, static policies) and are to be updated after the rerun. Design history (first-arrest multiplier, entry scales, PWID inflow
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
  year; `beta` in `setup.R` = CNB 2015 new drug abusers × the age-specific injecting share, unrounded); θ13 is log `c`, the first-arrest multiplier (`build_params()` in
  `scripts/calibration/likelihood.R`).
- **Bounds:** contact scales 0.01–1,000; entry scales 1–100 (user decision: the CNB counts are a
  lower bound); `c` 0.5–100 (user decision: first arrest at least half the re-arrest rate).
- **Prior (fixed, not centred on any fit):** independent Normal, truncated to the bounds:
  θ1–θ6 ~ N(0, 1.5), θ7–θ12 ~ N(0, 2.5) truncated at 0 (half-normal; SD 1 before 2026-12-21,
  kept as a prior sensitivity via `--entry-prior-sd 1`), θ13 ~ N(0, 0.5)
  (`prior_spec()`; density `nlp()`, shared by Nelder–Mead and MCMC).
- **Likelihood (`nll_targets()`, main variant), independent terms** (`data/calibration_targets.json`):
  - seroprevalence: each age group's observed 2015 prison seroprevalence is
    `Beta(p·φ, (1−p)·φ)` around the model value `p`, φ = 100 (`beta_precision`);
  - first arrests: CNB 2015 new drug abusers by age (257, 644, 292, 94, 21, 1) × the injecting
    share, rounded (8, 46, 36, 12, 3, 0; total 105). Two terms: the **age composition**,
    multinomial conditional on the total, with probabilities equal to the model shares of the
    D → J flow `c·λ3_i·D_i`; and the **total**, negative binomial with mean = the model total and
    size 5 (user decision 2026-12-22; the size is an assumption that lets the total inform scale
    while tolerating the gap between injectors and all drug detainees, `docs/critical_review_plan.md` Q3);
  - injecting share (user decision 2026-12-21, replacing the heroin/methamphetamine main-drug
    share 0.861, which measured drug mix, not route): Cambodia 2012–13 national survey of people
    who used drugs (BMC Infect Dis 2018, doi:10.1186/s12879-018-3472-3, Table 1), PWID / all
    respondents 13/410 (15–20 → <20), 56/788 (21–29 → 20–29), 46/369 (30+ → each of the four older
    groups). No regional systematic review reports this quantity by age. Sensitivity: Kajang Prison,
    Malaysia, 187/2,549 = 7.34% at every age (`output/calibration/sens_pwid_kajang/`);
  - community PWID (user decision 2026-12-22): Quaye et al. 2023 (J Int AIDS Soc 26:e25973;
    network scale-up, 2019) 3,470 (95% CI 1,540–7,830); log-normal around the model
    **D + F + X**, log SD (ln 7830 − ln 1540)/(2 × 1.959964) = 0.41485. Quaye et al. do not say
    whether PWID means current or ever injecting, so X is included. The model value is the 2015
    equilibrium (constant entry, no treatment before 2019 in any analysis). The previous target,
    Teo 2019 11,000 against D + F, is retired.
- **Calibration variants (`--variant`, one consolidated batch):**

  | Variant | Change from main |
  |---|---|
  | `main` | as above; `relapse_rate` 0 |
  | `comm11000` | community target D + F + X = 11,000, log SD 0.2453 (Teo 2019) |
  | `total_unfitted` | first-arrest total not fitted (composition only; the 21 Dec likelihood) |
  | `burden` | adds log-normal total chronic viraemic (D + J + F + X, 2015) vs 3,855 (Chaillon 2021, 2019, all ever-PWID), log SD 0.5 |
  | `relapse032` | X → F relapse 0.032 a year (SPS re-arrest pilot MLE), recalibrated |
  | `relapse10` | X → F relapse 0.1 a year, recalibrated |

- **External burden (main: posterior predictive check only):** 2015 chronic viraemic in
  D + J + F + X against Chaillon 2021 (3,855), and HCC deaths a year among PWID against a national
  HCV-attributable HCC-death range of 35–60 a year. Both numbers are derived and unverified.
- **Relapse (`relapse_rate`, η):** X → F for every age, HCV state and liver stage; people keep
  their infection and liver state, and those on treatment keep treating (`docs/equations.tex`).
  X survival is unchanged.
- Seroprevalence is unchanged when all entry scales rise together (transmission depends on the
  infectious share), so entry is pinned by the count targets. `c` is pinned by the tension
  between the first-arrest age composition and the scale targets.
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
# next main fit (22 Dec 2026 targets): run id r_20261223_dfx3470 (logs/redesign_20261223.sh);
# r_20261103_agepop is the pre-variant fit to the retired D + F = 11,000 target
Rscript scripts/run_calibration.R --run-id r_20261223_dfx3470 \
  --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8   # ~2 h
# sensitivity variants (same settings), e.g.
Rscript scripts/run_calibration.R --variant relapse032 --out-dir output/calibration/sens_relapse032 \
  --run-id nm --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8
```

- **Objective:** negative log posterior (`nll_targets()` + prior); every evaluation runs model
  time 0–150 and checks equilibrium over the last 10 years.
- **Starts (uninformative):** θ = 0 (contact scales 1, entry scales 1, `c` = 1) and 7 Normal perturbations of it
  (SD 0.9), clipped to the bounds, run in parallel.
- **Restarts:** each start reruns Nelder–Mead from its own solution while the objective still
  falls by more than 0.001 (`--nm-restarts`, at most 5 restarts).
- **Result (2026-12-21, age-specific injecting share):** all 8 starts converged, objective
  2.980–2.984. Best (`perturb_4`, 2.9805): seroprevalence RMSE 0.023; largest first-arrest share
  error 0.008; `c` 0.98; D + F 9,937 (Teo 11,000, 6,500–17,000). Entry scales 15.0, 16.1, 13.0, 7.7,
  1.5, 1.0 (60+ at the lower bound). Model first arrests about 1,417 a year against the proxy total
  105 (not fitted).
  - Prior sensitivity (`output/calibration/sens_entry_prior_sd1/`, `--entry-prior-sd 1`): `c` 0.64,
    D + F 7,252, entry scales 8.4, 11.3, 8.1, 1.3, 1.0, 1.0.
  - Kajang share sensitivity (`output/calibration/sens_pwid_kajang/nm/`): objective 2.977, D + F 9,730.
- **SMR sensitivity** (`output/calibration/smr_sensitivity/`) is from the 2026-10-22 7-parameter
  design and was not rerun.

### 10.2 Reference MCMC (production)

```bash
Rscript scripts/run_mcmc_reference.R   # about 5 hours on 8 cores
Rscript scripts/run_mcmc_reference.R --variant relapse032 \
  --fit output/calibration/sens_relapse032/nm/fit.rds --out-dir output/calibration/sens_relapse032/mcmc
```

Acceptance for every variant: R-hat ≤ 1.01 and bulk ESS ≥ 400 for all 13 parameters.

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
- **Result (2026-12-21, 2.6 hours on 8 cores):**
  - R-hat ≤ 1.004;
  - bulk ESS 2,700–4,306 and tail ESS ≥ 2,147;
  - MCSE of the mean ≤ 0.024 posterior SD;
  - acceptance 0.138–0.166 (two chains below the 0.15 flag; mixing is adequate by ESS).
- **Posterior:** `c` median 1.00 (95% interval 0.55–2.39). Entry scales (natural scale) 14.7
  (6.0–31.7), 16.3 (9.8–27.2), 12.9 (6.2–24.4), 5.7 (1.1–21.4), 4.0 (1.1–24.9), 4.4 (1.1–62.7).
  Kajang posterior (`output/calibration/sens_pwid_kajang/mcmc/`): R-hat ≤ 1.006, bulk ESS ≥ 1,242.
- **Prior-dominated parameters:** the 50–59 and 60+ contact scales and the 40+ entry scales have wide
  posteriors (see `mcmc_parameter_summary.csv`).
- `--targets` swaps the target file. The MCMC SBC uses it.
- **Variant defaults:** outside main, `run_mcmc_reference.R` and `predict_2015_posterior.R`
  default to `output/calibration/mcmc_reference_<variant>/`, `sbc_mcmc.R` to
  `mcmc_sbc_<variant>/`, and `check_calibration.R` reads that folder's draws and writes its
  overlap CSV there (not `figures/`); main defaults are unchanged. The production batch passes
  `sens_<variant>/{nm,mcmc}` explicitly. Its prediction cache records `variant` and
  `relapse_rate` and is reused only when both match.
- **Pre-variant fits:** a `fit.rds` without `$variant` (e.g. `r_20261103_agepop`, fitted to the
  retired D + F = 11,000 target) is read as `main` with a warning until the main fit is redone.
- **Burden summaries:** chronic viraemic = c + t (acute excluded) summed over D + J + F + X at the
  2015 snapshot; HCC deaths a year among PWID. Both external numbers (3,855; 35–60) are
  UNVERIFIED.
- **Entry-scale boundary:** with the 3,470 target the entry scales may sit at their lower bound
  s_i = 1 (at θ = 0 the model gives D + F + X ≈ 2,660 and a first-arrest total ≈ 104), so the
  posterior can be truncated there. `posterior_summaries` flags this (`near_lo`, `near_hi`) and the
  NM fit reports `bounds_active`. SBC ranks of a truncated parameter pile up at the bound; read
  its coverage with that in mind.

### 10.3 Optional: direct MCMC SBC

```bash
Rscript scripts/sbc_mcmc.R --n-datasets 8 --cores 8   # 15,000 warmup, 45,000 evaluations; about 1.8 hours
```

- The truths are the first 8 random prior draws (`prior_sampling.R`) that pass the equilibrium
  check (`theta_true.csv`), with synthetic targets drawn from the three likelihood terms. Each dataset gets one 45,000-evaluation chain.
- **Result (2026-12-22):** pooled cov95 0.981 and cov90 0.933 over 104 ranks; mean rank 0.512; max split
  R-hat 1.016 (one chain per dataset). Lowest per-parameter cov95: 7 of 8 (θ5, θ11).
- **Limitation:** 8 datasets are a check against gross miscalibration only, not a full SBC.

### 10.4 2015 predictions and calibration figure

```bash
Rscript scripts/predict_2015_posterior.R --max-draws 4000 --cores 14
Rscript scripts/check_calibration.R --cores 14 --max-draws 2000
python scripts/figures.py . --only calibration_agepop
```

- **Prediction outputs:** `output/calibration/mcmc_reference/model_prediction_2015_strata.*`.
  Ever-PWID 64,139 (95% interval: 40,067–104,715); D 3,017 (1,393–5,834); F 6,979 (4,323–11,477);
  D + F 10,034 (6,485–15,811) against the Teo target 11,000; J 9,824 (6,101–16,294). The prison
  size is not fitted; compare the 8,725 people held for drug consumption at the end of 2015
  (`n_held` in `output/prison_2015_counts.csv`). 3,367 of them had a screening result (`n_in_prison`).
- **Calibration figure** (drawn by `figures.py`): `figures/calibration_agepop.png` has three panels (seroprevalence,
  first arrests, community PWID). Each target is shown with the 95% range of its likelihood,
  against 95% posterior intervals of the model values (no observation noise) from the reference MCMC.
- **Overlap check:** `figures/calibration_interval_overlap.csv` records whether each 95% interval
  overlaps its target (MCMC: 12 of 13; the 60+ first-arrest share target is exactly 0, so its range
  has zero width). The model first-arrest total, 1,443 (904–2,336), is reported in an unfitted row
  against the proxy 105.

### 10.5 2026 treatment scenarios

```bash
SC="--root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005"  # zsh: use ${=SC} (zsh does not split $SC)
# 1. cell values for the greedy rule, one file per posterior / fit / J history. $SC is passed so
#    cell_values.R can reproduce the evaluation sample and exclude it; training rows come from the
#    rest (cell_values.training_draws, training_seed in data/scenario_policy_config.json).
Rscript scripts/cell_values.R $SC --out-dir output/scenarios_2026
Rscript scripts/cell_values.R $SC --j-start-year 2019 --out-dir output/scenarios_2026_j2019
for d in j000:0 j050:0.5 j090:0.9; do
  Rscript scripts/cell_values.R $SC --j-probability ${d##*:} --out-dir output/scenarios_2026_jcov/${d%%:*}; done
for v in comm11000 total_unfitted burden relapse032 relapse10; do
  Rscript scripts/cell_values.R $SC --fit output/calibration/sens_$v/nm/fit.rds \
    --posterior-files output/calibration/sens_$v/mcmc/mcmc_draws.csv --out-dir output/scenarios_2026_$v; done
CV="--cell-values output/scenarios_2026/cell_values.csv"   # declared base path for runs that reuse main values
# 2. all families (static, static_spill, two_phase, two_phase_rev, static_equal_slot, greedy)
Rscript scripts/scenarios_2026.R $SC $CV                                # main: J from 2026, coverage 99.995%, to 2050
for d in j000:0 j050:0.5 j090:0.9; do o=output/scenarios_2026_jcov/${d%%:*}
  Rscript scripts/scenarios_2026.R $SC --cell-values $o/cell_values.csv --j-probability ${d##*:} --out-dir $o; done
Rscript scripts/scenarios_2026.R $SC --cell-values output/scenarios_2026_j2019/cell_values.csv \
  --j-start-year 2019 --out-dir output/scenarios_2026_j2019                                      # sensitivity
Rscript scripts/scenarios_2026.R $SC $CV --budget-mode money --out-dir output/scenarios_2026_money  # S$ cap
Rscript scripts/scenarios_2026.R $SC $CV --greedy-horizon 2100 --end-year 2100 --out-dir output/scenarios_2026_end2100  # truncation check
Rscript scripts/scenarios_2026.R $SC $CV --linkage 0.6 --out-dir output/scenarios_2026_linkage/l060   # sensitivity
Rscript scripts/scenarios_2026.R $SC $CV --linkage 0.8 --out-dir output/scenarios_2026_linkage/l080   # sensitivity
Rscript scripts/scenarios_2026.R $SC $CV --stages early --out-dir output/scenarios_2026_stages/early   # treat NC/CC only
Rscript scripts/scenarios_2026.R $SC $CV --regimen norbv --out-dir output/scenarios_2026_regimen/norbv # DC/HCC SOF/VEL alone
Rscript scripts/scenarios_2026.R $SC $CV --regimen rbv --out-dir output/scenarios_2026_regimen/rbv     # DC/HCC SOF/VEL + RBV
Rscript scripts/scenarios_2026.R $SC $CV --inflow observed --out-dir output/scenarios_2026_inflow       # sensitivity
# genotype 3 share 10% / 50%: write the --param-file inputs first (see output/scenarios_2026_gt3/README.md)
Rscript scripts/gt3_params.R --root .
Rscript scripts/scenarios_2026.R $SC $CV --param-file output/scenarios_2026_gt3/rho010/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho010
Rscript scripts/scenarios_2026.R $SC $CV --param-file output/scenarios_2026_gt3/rho050/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho050
# recalibrated posteriors, each with its own cell values
for v in comm11000 total_unfitted burden relapse032 relapse10; do o=output/scenarios_2026_$v
  Rscript scripts/scenarios_2026.R $SC --cell-values $o/cell_values.csv --fit output/calibration/sens_$v/nm/fit.rds \
    --posterior-files output/calibration/sens_$v/mcmc/mcmc_draws.csv --out-dir $o; done
Rscript scripts/decision_analysis.R --root .                            # after the main, coverage and j2019 runs
```

- **Families (scenario column `family`), capacities 600, 1,000, 2,000, 5,000, 8,000 tests a year
  plus uncapped:**
  - `static`: 25/50/75% of tests to F, rest to X, slots a stratum cannot use are lost
    (the previous policies; with `relapse_rate` 0 they reproduce the previous per-draw numbers
    exactly for the same θ);
  - `static_spill`: as `static`, with unused slots moved to the other stratum;
  - `two_phase`: F share s1 ∈ {0.75, 1.0} for the first T ∈ {1, 2, 3, 5} years from 2026, then
    s2 ∈ {0.1, 0.25};
  - `two_phase_rev`: the same grid with X first (comparator);
  - `static_equal_slot`: for each two-phase rule, the static share with the same nominal F slots
    over 2026–2050, (T·s1 + (25 − T)·s2)/25, identical for every draw;
  - `greedy`: GL(λ), λ ∈ {1, 2, 5, 10, Inf}. Each year the quota fills (F/X × age) cells in
    descending order of value per test = (deaths averted + acquisitions averted / λ) per course ×
    expected courses per test, up to each cell's eligible stock.
  - Spillover: every family except `static` moves slots one stratum cannot use to the other
    (`policy_families.spillover` in `data/scenario_policy_config.json`).
  - Treatment caps: stratum rules (all but `greedy`) set one pooled cap per stratum (people tested ×
    treatable share), used across ages; only `greedy` has per-cell tests and caps.
- **Cell values (`scripts/cell_values.R`), all on training draws that exclude the evaluation
  sample** (a different seed alone would share about 125 of 2,000 rows), so they are posterior
  means, not per-draw "oracle" values:
  - *Value per course* (capacity-free): a pulse of 100 extra tests in one cell in one pulse year
    (`cell_values.pulse_years`, 2026–2050) on the J-only path (no F/X screening), on the run's own
    posterior, fit and J history. Liver deaths and acquisitions averted (pulse minus base, same
    draw), from the pulse year to the greedy horizon (2050; `--greedy-horizon 2100` in the
    truncation run), discounted 3% a year to 2026, divided by the extra courses. On this path no
    later screening finds the same case, so a course gets the full benefit of treating it.
    Interpolated linearly between pulse years; after 2050 the 2050 pulse's 2100-horizon values.
  - *Yield on the rule's own path*: for each capacity, λ and horizon, the greedy rule is run on all
    training draws in lockstep (2026–2100). Each year it takes the posterior-mean expected courses
    per test of every cell (treatable chronic / eligible × linkage), ranks the cells by value per
    course × that yield, and applies the same allocation in every training draw. These mean yields
    track the depletion of the cells the rule tests.
  - The greedy ranks value per course × plan yield (`--greedy-value plan`, main; money mode: per
    S$, with the cost per test from the year-start stock). `--greedy-value lagged` (sensitivity)
    replaces the plan yield by the courses per test the rule observed in the cell the year before.
  - Why not values per test on a fixed base path (the first implementation): the model keeps no
    record of who was tested, so a cell's capacity is its whole eligible stock and the greedy
    re-tests the cells it has just swept. Per-test values from a fixed path (static F50) carry that
    path's yields and kept the greedy on emptied cells; on a screened base path a course is also
    credited only with bringing treatment forward. Under GL(∞) at 8,000 tests it put every test
    into X aged 40–49 every year while the realised courses per test fell from 0.18 (2026) to 0.02
    (2030); the F50 path it ranked by still showed 0.12.
  - *Check (2026-12-22; previous posterior `r_20261103_agepop`, 30 evaluation draws, 30 disjoint
    training draws; liver deaths / acquisitions averted vs J only to 2050, medians, paired):*
    at 8,000 tests the old per-test rule GL(1) averted 612 / 3,105 against 1,006 / 1,930 for F25;
    the plan rule GL(1) 1,125 / 3,118 (vs F25 +105 / +1,080, better on both in 93% of draws),
    GL(5) 1,190 / 2,791 (+176 / +770, 100%). At 2,000 tests GL(5) 498 / 1,938 against F25
    418 / 711 (+77 / +1,216, 100%) and GL(10) +108 / +952 (100%); GL(1) and GL(2) trade deaths for
    acquisitions (−152 and −51 deaths vs F25). To 2030 at 2,000 tests GL(5) and GL(10) avert 2
    fewer deaths than F25 (more acquisitions). GL(5) and GL(10) also beat the best two-phase rule
    (F 75% for 1 year, then 10%) on both outcomes to 2050 at 2,000 tests. `--greedy-value lagged`
    was worse than `plan` everywhere (8,000 tests GL(1): 837 deaths averted); ranking by each
    evaluation draw's own state yield (oracle, not allowed) differed from `plan` by about 1% for
    λ ≥ 5 (at 2,000 tests GL(1): 311 against 265 deaths averted).
  - The CSV records variant, posterior files, excluded sample (`--sample-seed`, `--draws-per-seed`),
    J history and discounting; `scenarios_2026.R` refuses a file that differs from the run in any
    of them, so run `cell_values.R` with exactly the scenario run's flags (training seed:
    `--training-seed`, default config `cell_values.training_seed`). Each prison history and each
    recalibrated variant has its own file (with relapse, X acquisitions averted are no longer 0);
    linkage, stages, regimen, inflow, genotype 3 and money runs reuse the main file as their
    declared inputs (the plan yields are those of the main tests-mode run).
- **Budget mode (`--budget-mode tests|money`):** `tests` (main) caps tests a year; `money` caps
  annual S$ spending on antibody and RNA tests, consultations and DAA courses at
  `money_budget_sgd` (the 2026 F + X spend of S{K}_F50 in tests mode). Tests bought = budget /
  expected cost per test from the year-start stock, capped at the stock.
- **Decision analysis (`scripts/decision_analysis.R`):** events and costs discounted at 3% (base
  2026) in every rule; WHO 2030 targets as chance constraints (P(meet) ≥ 0.9; 0.8 also reported),
  then minimum cost; λ* flip table by capacity × horizon × prison history; results per test and
  per treatment course / S$. `treatment_courses` is not a criterion and the w = 0.28 weight is
  removed. TOPSIS is an exploratory SI output only.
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
- **Decision analysis inputs:** `scripts/decision_analysis.R` reads `scenario_cumulative_draws.csv` from the main
  run, the three J-coverage runs and the J-from-2019 run and writes `output/decision_analysis/` (see its README).
- **Inflow sensitivity (`--inflow observed`, added by the 2026-11-03 review):** entry into D in 2016–2025
  follows the observed CNB new drug abusers by age (`data/singstat_new_drug_abusers.csv`) relative to 2015;
  2025 is held to 2030. The main analysis keeps entry constant.
- **Secondary death outcome:** every run also reports `hcv_mortality` (liver deaths plus the viraemic
  extrahepatic excess) and `hcv_mortality_reduction`. Pass/fail uses liver deaths.
- **One-way sensitivity (tornado):** `Rscript scripts/tornado.R --root . --cores 14` holds the 13
  parameters at the Nelder–Mead best fit and sets each fixed input to its low and high value
  (`output/tornado/ranges.csv`), running the policy set each time (`scenarios_2026.R --param-file`). Tornado
  runs have no cell values, so `scenarios_2026.R` skips the greedy family with a message; the original,
  spillover and two-phase families are run.

- **Draws:** 2,000 draws from the reference MCMC posterior (the default `--posterior-files`). The full
  analysis is run per draw, then summarised as the median and 95% UI.
- **Design (user decision 2026-10-30):** main analysis = no treatment before 2026 (the model stays at
  the 2015 equilibrium; 2016–2025 within 0.05% of 2015), J treatment and F/X screening from 2026.
  `--j-start-year` (default `j_start_year` in `data/scenario_policy_config.json`, 2026) and
  `--j-probability` (default 0.99995) set the start and annual start probability of J treatment.
- **Options:**
  - `--posterior-files` accepts any CSV with `theta1..theta13`;
  - `--min-valid-share` sets the share of draws that must pass equilibrium.
- **Results (2026-12-22, age-specific injecting share; retired D + F target and static policies, to be
  updated after the rerun):** main J only: incidence −50.5% (39.8–56.6),
  liver deaths −23.2% (22.1–24.3). Three finite policies meet incidence at the median (8,000/yr F50% and
  F75%; 5,000/yr F75%); none meets mortality (best 8,000/yr F25% 44.0%); only no cap meets mortality
  (71.3%, 70.1–71.6; joint 1,837 of 2,000 draws). Coverage grid: no finite policy meets mortality at any
  coverage; without J treatment no cap reaches 64.5%, just below the target. Sensitivity (J from 2019):
  J only −83.8% / −42.3%; all 15 finite policies meet incidence, none meets mortality (best 8,000/yr F25%
  56.7%); no cap 76.5%. Observed inflow: J only −54.5% / −23.3%; four finite policies meet incidence
  (adds 5,000/yr F50%). Genotype 3 share 10% / 50%: same pass sets as the main analysis (J only liver
  deaths −20.8% / −22.2%; 1,998 valid draws at 10%). Kajang share (`output/scenarios_2026_pwid_kajang/`):
  four finite policies meet incidence; same allocation trade-off in all 2,000 pairs.
- **Tornado (2026-12-22):** `q` low and `smr` low have no 2015 equilibrium (HCV dies out / not converged
  at 150 years; `output/tornado/failed_runs.csv`). `q` high (0.0105) removes the incidence pass from every
  passing policy; no cap loses the mortality target only with `psi_DC` high (0.96: 59.2%;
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
