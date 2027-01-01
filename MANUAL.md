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
| Inflow of new injectors | CNB 2015 new drug abusers × injecting share 8.22% at every age (Hong Kong CRDA 2015 drug-specific injecting shares weighted by Singapore's 2015 new abusers by main drug; `data/pwid_share_hk2015.csv`) |
| Natural history, treatment efficacy, mortality | Published literature (CC/DC → HCC 0.069 a year from untreated Japanese HCV cirrhosis cohorts, since 23 Dec 2026) |

**Calibration:**
- 13 unknown parameters:
  - 6 contact (transmission) scales;
  - 6 entry scales;
  - a first-arrest multiplier `c`.
- Fitted to:
  - 2015 prison HCV antibody prevalence by age;
  - first arrests: their age composition (multinomial) and their total, 108 a year (negative
    binomial, size 5);
  - a community PWID estimate, 11,000 (Teo 2019, NSUM 2017), compared with D + F + X
    (sensitivity: 3,470, Quaye 2023). Author decision 23 Dec 2026.
- With about 108 first arrests a year the 2015 equilibrium cannot match every count (feasibility
  tension, §10 shared target); the author chose to run as specified and report it. The fit reaches
  D + F + X 10,272 but gives 262 first arrests a year (proxy 108) and 1,733 in prison (8,725 held).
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
| `data/` | Calibration targets, policy/cost config, SingStat tables | source (partly untracked, see §7) |
| `tests/` | Unit and integration tests | source |
| `output/` | All results: calibration, scenarios, sensitivity runs, decision analysis | generated |
| `figures/` | Calibration figure and checks | generated |
| `docs/` | Manuscript `.docx`, references, equations, model contract, summaries | mixed |
| `docs/result/` | Current drafts, editable sources, document build and provenance | mixed |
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
Rscript scripts/run_tests.R --scope all     # 10 test files; about 10 s idle, about 1 min beside a batch
```

All files should report `0 failures` and the last line should say `All 10 test file(s) passed.`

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
| 1, 2, 4 variants | steps 1, 2 and 4 with `--variant quaye3470` (or any other name in `TARGET_VARIANTS`, `scripts/calibration/targets.R`; table in §10) and a `sens_<variant>` output folder; MCMC 30,000 evaluations, 15,000 warmup (`--max-evals 30000 --n-warmup 15000 --adapt-start 5000`); step 4 also takes `--fit output/calibration/sens_<v>/nm/fit.rds --posterior-files output/calibration/sens_<v>/mcmc/mcmc_draws.csv --out-dir output/calibration/sens_<v>/mcmc`. SBC (step 3) on the main variant only | as above | `output/calibration/sens_<variant>/` |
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
| Recalibrated posteriors (community target, injecting share, total, burden, relapse; 30–31 Dec review variants with `--families static_spill` under both prison histories, `_j2019` suffix; 500 draws) | `--posterior-files output/calibration/sens_<variant>/mcmc/mcmc_draws.csv` (and `--fit`) | `output/scenarios_2026_<variant>` |
| Technical-audit runs on the main posterior (31 Dec 2026) | `--psa-seed 20261231` (PSA over fixed inputs; writes `psa_inputs.csv`), `--screened-hazard`, `--attendance 0.7 --x-outreach-sgd 50`, `--param-file` with `psi_DC = 1`, `--background-care 0.5` (starts and costs counted in `background_starts`, `cost_background_sgd`) | `output/scenarios_2026_audit/<run>` |
| One-way (tornado) | `Rscript scripts/tornado.R --root . --fit <main fit> --cores 14` (the 17 original strategies, `--families legacy`) | `output/tornado/` |

The decision analysis needs the main run, the three coverage runs and the J-from-2019 run. Full
command list: §10.5. The authoritative command list of the 23 Dec 2026 rerun is the batch script
`logs/dfx11000_20261223.sh` (frozen script copies in `logs/frozen_20261223_dfx11000/`).

**Practical tips:**
- **Shell:** in zsh, `$SC` does not split into words. Use `${=SC}` or run the command under `bash -c`.
- **Long runs:** start them with `nohup`, from a *copy* of the script. Rscript reads the file lazily,
  so editing a script while it runs changes the run. Since 31 Dec 2026 a batch script copies the
  whole `scripts/` and `data/` trees (record-level files excluded) to `logs/frozen_<date>_<name>/`,
  links `output/` back into it, runs every step as `Rscript $F/scripts/<step>.R --root $F`, and
  writes `MANIFEST.txt` there (git revision, uncommitted diff, md5 sums). Example:
  `logs/audit_refits_20261231.sh`. Calibration and MCMC run configs record `code_md5` and
  `command_args`.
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

**Headline results (2026-12-23 design, batch of 23–25 Dec 2026; medians, 95% UI):**
- **Calibration (2015):** D + F + X 10,272 (6,830–15,617) against the target 11,000. The tension
  moved to the unfitted or loosely fitted counts: first arrests 262 (177–399) a year against the
  proxy 108, and prison 1,733 (1,176–2,631) against 8,725 held. Liver deaths 41 (27–65) a year.
- **J only:** misses both 2030 targets (infections −51.4%, liver deaths −29.1%).
- **Finite screening:** with about 9,700 people eligible in F + X each year, 8,000 tests a year is
  close to uncapped screening. 8,000/yr 25% F: liver deaths −72.7% (uncapped −73.2%), both targets in
  98.2% of draws (uncapped 98.3%). No policy below 5,000 tests a year meets the mortality target.
- **Decision analysis (2026–2050):** the cheapest strategy meeting both targets in ≥ 90% of draws is
  5,000/yr 25% F (P 0.902, S$87.8M discounted); at 8,000/yr, 50% F (P 0.945). The greedy GL(1) is
  preferred at 8,000/yr for every λ.
- **Timing:** about 92% of the liver deaths that prison treatment averts occur after 2030, which is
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
1. **Nelder–Mead multi-start** finds the posterior mode (fixed prior + the full likelihood:
   seroprevalence, first-arrest composition and total, community PWID).
2. **Reference MCMC** gives the production posterior.
3. **Scenarios** run on draws from that posterior.

Check only (nothing here feeds the production path): a small direct simulation-based
calibration (SBC) of the MCMC. The NPE cross-validation was removed on 2026-10-30.

Outputs are in `output/calibration/` (see its `README.md`). Run the steps in this order; each step
reads the previous step's output. The redesign of 22 Dec 2026 (`docs/structured_prompt.md`)
changes the likelihood, adds relapse and the new policy families; the author's changes of 23 Dec
2026 set the main community target (Teo 11,000 on D + F + X), the injecting share (Hong Kong 2015 ×
Singapore drug mix, 8.22%) and CC/DC → HCC 0.069 a year, and are run by `logs/dfx11000_20261223.sh`.
The **Result** bullets below describe that batch (23–25 Dec 2026; `logs/dfx11000_20261223*.log`).
Design history (first-arrest multiplier, entry scales, PWID inflow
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
  year; `beta` = CNB 2015 new drug abusers × the variant's injecting share `pwid_share_by_age`, unrounded,
  set by `variant_params()` in `scripts/calibration/targets.R`, equal to `setup.R` in main); θ13 is log `c`, the first-arrest multiplier (`build_params()` in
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
    share, rounded (21, 53, 24, 8, 2, 0; total 108). Two terms: the **age composition**,
    multinomial conditional on the total, with probabilities equal to the model shares of the
    D → J flow `c·λ3_i·D_i`; and the **total**, negative binomial with mean = the model total and
    size 5 (user decision 2026-12-22; the size is an assumption that lets the total inform scale
    while tolerating the gap between injectors and all drug detainees, from the 22 Dec 2026 critical review, in git history);
  - injecting share (author decision 2026-12-23, replacing the Cambodia 2012–13 age-specific
    share of 21 Dec, now variant `share_cambodia`): Hong Kong Central Registry of Drug Abuse 2015
    (65th report, Table 3d), share of reported users of each drug who injected it (heroin 42.8%,
    methamphetamine 4.8%, cannabis 3.0%, ketamine 0.9%, cocaine 2.3%; triazolam/midazolam/zopiclone
    46.7% used for nimetazepam; ecstasy and NPS not injected), weighted by Singapore's 2015 new
    drug abusers by main drug (SingStat M891521): 107.6/1,309 = 8.22% at every age
    (`data/pwid_share_hk2015.csv`). Variants `share_cambodia` (3.2%, 7.1%, 12.5% at 30+; proxy 8,
    46, 36, 12, 3, 0) and `share_kajang` (Kajang Prison, Malaysia, 7.34%; proxy 19, 47, 21, 7, 2, 0)
    change entry and the proxy together;
  - community PWID (author decision 2026-12-23): Teo et al. 2019 (Sex Transm Infect 95:602–607;
    network scale-up, 2017) 11,000 (95% CI 6,500–17,000); log-normal around the model
    **D + F + X** (everyone in the community who has injected), log SD 0.2453. The model value is
    the 2015 equilibrium (constant entry, no treatment before 2019 in any analysis). Quaye et al.
    2023 (NSUM 2019) 3,470 (1,540–7,830; log SD 0.41485) on D + F + X is the variant `quaye3470`;
    11,000 against D + F remains retired.
  - **Feasibility tension (reported, not resolved):** with about 108 first arrests a year the
    constant-entry 2015 equilibrium cannot reach 11,000 in D + F + X. A pre-batch test with the
    Cambodian share reached about 9,850, overshot the first-arrest proxy about 2.5×, held about
    1,800 people in prison (8,725 held for drug consumption at end 2015) and gave about 33 liver
    deaths a year. The likely cause is that constant entry omits the heroin-era injecting cohort
    (1970s–1990s). The author chose to run as specified and report the tension. Main posterior
    (§10.4): D + F + X 10,272, first arrests 262 a year (2.4× the proxy), prison 1,733, liver deaths
    41 a year.
- **Calibration variants (`--variant`, one consolidated batch):**

  | Variant | Change from main |
  |---|---|
  | `main` | as above; `relapse_rate` 0 |
  | `quaye3470` | community target D + F + X = 3,470, log SD 0.41485 (Quaye 2023, NSUM 2019) |
  | `share_cambodia` | Cambodia 2012–13 age-specific injecting share; entry `beta` and proxy (8, 46, 36, 12, 3, 0) |
  | `share_kajang` | Kajang 7.34% at every age; entry `beta` and proxy (19, 47, 21, 7, 2, 0) |
  | `total_unfitted` | first-arrest total not fitted (composition only; the 21 Dec likelihood) |
  | `burden` | adds log-normal total chronic viraemic (D + J + F + X, 2015) vs 3,855 (Chaillon 2021, 2019, all ever-PWID), log SD 0.5 |
  | `relapse032` | X → F relapse 0.032 a year (SPS re-arrest pilot MLE), recalibrated |
  | `relapse10` | X → F relapse 0.1 a year, recalibrated |
  | `pi060`, `pi085` | share resuming injecting after release `pi_recid` 0.6 / 0.85 (30 Dec 2026) |
  | `u20_6` | <20 antibody target 6/102 from the current screening extract (30 Dec 2026) |
  | `cess10`, `cess20` | injecting cessation outside prison D, F → X at 0.1 / 0.05 a year (`cessation_rate`; 31 Dec 2026) |
  | `liver` | NC → CC from infection onset 0.0087 (−log(1 − 0.16)/20), annual probabilities converted to hazards, no GT3 HCC multiplier |
  | `cprior` | log `c` prior N(0, 1.5) instead of N(0, 0.5) |
  | `disp` | Beta precision 50, NB size 2 |
  | `jcount` | one-sided term: model antibody-positive J ≥ 1,165 (log SD 0.25) |
  | `revised` | cessation 1/15 + `liver` + band-specific ageing (`age_rate`, <20 at 0.2) and 60+ mortality including 75+ + `u20_6` |

  A variant's `model_params` replace `setup.R` parameters (`variant_params()`); `prior_c_sd` /
  `prior_c_mean` replace the log `c` prior (`prior_sd()`, `prior_mean()` in `likelihood.R`). The
  31 Dec variants are run by `logs/audit_refits_20261231.sh` (results pending); the main fit is kept.

- **External burden (main: posterior predictive check only):** 2015 chronic viraemic in
  D + J + F + X against Chaillon 2021 (3,855), and HCC deaths a year among PWID against a national
  HCV-attributable HCC-death range of 35–60 a year. Both numbers are derived and unverified.
- **Relapse (`relapse_rate`, η):** X → F for every age, HCV state and liver stage; people keep
  their infection and liver state, and those on treatment keep treating (`docs/equations.tex`).
  X survival is unchanged.
- Seroprevalence is unchanged when all entry scales rise together (transmission depends on the
  infectious share), so entry is informed only by the count targets. `c` is weakly identified: its
  posterior SD (0.41 on the log scale) is 96% of the truncated prior's (0.43), so the prior sets
  it (the `cprior` variant tests this).
- **Support:** draws outside the bounds and equilibrium failures are excluded (MCMC gives −∞).
- **Solver:** RK4 with `dt = 1/365`.
- **Mortality (2026-11-03):** each cause of death has one route. Non-liver deaths: general-population
  `mu` (2015; 60+ = ages 60–74, 10.14/1000) × the SMR of HCV-uninfected people who use drugs, 4.73
  (van Santen 2014), for u and r; viraemic people (a, c, t) also have the extrahepatic HR 1.47
  (Lee 2012), so 4.73 × 1.47. Liver deaths: `mu_DC`/`mu_HCC` in DC and HCC only, multiplied by ψ
  for cured people (r) only, not during treatment (2026-11-04): ψ_DC 0.40 (0.17–0.96, Pageaux 2022) and
  ψ_HCC 0.34 (0.13–0.88, Dang 2020), adjusted HRs of liver-related death. ψ cannot affect the 2015
  calibration (nobody is cured before treatment starts); the NM rerun reproduced the fit exactly.
  The SMR 4.73 is kept on 23 Dec 2026 (justification in `docs/assumption_justification.md`).
- **CC/DC → HCC (2026-12-23):** `p_CC_HCC` = `p_DC_HCC` = 0.069 a year (other genotype; untreated
  Japanese HCV cirrhosis, 5-year HCC incidence 30%, Fattovich 2004 review), replacing 0.014 (Lim
  2018). Tornado range 0.045 (Ikeda 1993) to 0.094, Beta(28.3, 381.8). The base contact matrix
  (northern Vietnam, Smith 2018) is kept.
- **WHO mortality outcome:** liver deaths (DC/HCC) only (`mortality`, `fx_mortality`). Liver plus the
  viraemic extrahepatic excess (`hcv_mortality`) is a secondary outcome.

### 10.1 Deterministic calibration (posterior mode)

```bash
# main fit (23 Dec 2026 design): run id r_20261223_dfx11000 (logs/dfx11000_20261223.sh).
# r_20261223_dfx3470 (Quaye main, Cambodian share) is retired; r_20261103_agepop is the
# pre-variant fit to the retired D + F = 11,000 target
Rscript scripts/run_calibration.R --root . --variant main --run-id r_20261223_dfx11000 \
  --out-dir output/calibration \
  --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8   # ~1.4 h
# sensitivity variants (same settings): quaye3470 share_cambodia share_kajang total_unfitted
# burden relapse032 relapse10, e.g.
Rscript scripts/run_calibration.R --root . --variant quaye3470 --out-dir output/calibration/sens_quaye3470 \
  --run-id nm --maxit 5000 --nm-restarts 5 --n-starts 8 --sd-perturb 0.9 --seed 20261001 --cores 8
```

- **Objective:** negative log posterior (`nll_targets()` + prior); every evaluation runs model
  time 0–150 and checks equilibrium over the last 10 years.
- **Starts (uninformative):** θ = 0 (contact scales 1, entry scales 1, `c` = 1) and 7 Normal perturbations of it
  (SD 0.9), clipped to the bounds, run in parallel.
- **Restarts:** each start reruns Nelder–Mead from its own solution while the objective still
  falls by more than 0.001 (`--nm-restarts`, at most 5 restarts).
- **Result (`r_20261223_dfx11000`, 23 Dec 2026):** all 8 starts converged, objective 6.8605–6.9063
  (7 of 8 within 0.011 of the best). Best (`perturb_5`, 6.8605): seroprevalence RMSE 0.021; largest
  first-arrest share error 0.0035; `c` 1.15; D + F + X 9,190 (Teo 11,000); model first arrests 231 a
  year against the fitted total 108; liver deaths 36 a year. Entry scales 2.47, 2.40, 1.71, 1.36,
  1.00, 1.00 (50–59 and 60+ at the lower bound, `bounds_active`). Objective components: seroprevalence
  −12.68, first-arrest composition 8.27 and total 5.95, community −0.22.
  - Variants (`sens_<variant>/nm/`, best objective; `c`; D + F + X; first arrests): `quaye3470` 6.485;
    1.38; 4,807; 124 (entry 30–39 and older at the bound) · `share_cambodia` 7.175; 1.18; 9,012; 249 ·
    `share_kajang` 6.923; 1.12; 9,011; 226 · `total_unfitted` 0.718; 1.16; 10,691; 270 · `burden`
    8.286; 1.16; 10,584; 268 · `relapse032` 7.146; 1.13; 9,003; 267 · `relapse10` 8.029; 1.08; 8,813; 303.
  - Prior sensitivity (`output/calibration/sens_entry_prior_sd1/`, `--entry-prior-sd 1`) is from the
    21 Dec design and was not rerun.
- **SMR sensitivity** (`output/calibration/smr_sensitivity/`) is from the 2026-10-22 7-parameter
  design and was not rerun.

### 10.2 Reference MCMC (production)

```bash
Rscript scripts/run_mcmc_reference.R --root . --fit output/calibration/r_20261223_dfx11000/fit.rds \
  --out-dir output/calibration/mcmc_reference --cores 8          # ~2.6 hours on 8 cores
# variants: shorter chains (30,000 evaluations, 15,000 warmup); the variant is read from the fit
Rscript scripts/run_mcmc_reference.R --root . --fit output/calibration/sens_quaye3470/nm/fit.rds \
  --out-dir output/calibration/sens_quaye3470/mcmc --cores 8 --max-evals 30000 --n-warmup 15000 --adapt-start 5000
```

Acceptance for every variant: R-hat ≤ 1.01 and bulk ESS ≥ 400 for all 13 parameters.

- **Defaults:**
  - 8 chains from independent prior draws, 8 cores;
  - warmup 20,000, with adaptation from proposal 5,000;
  - 60,000 evaluations per chain;
  - draws stored every 10th iteration (`--thin`);
  - seed 20261101;
  - fit `output/calibration/r_20261223_dfx11000/fit.rds` (script default; used to check that the
    model matches and to set the variant);
  - output to `output/calibration/mcmc_reference/`.
- **Sampler:** adaptive random-walk Metropolis (`arwm_budget` in `scripts/calibration/mcmc.R`). The
  initial proposal is `0.1² × diag(prior variance)`; adaptation uses the recent half of warmup
  only. Starts are truncated-prior draws.
- **Result (main, 9,339 s = 2.6 hours on 8 cores):**
  - R-hat ≤ 1.004;
  - bulk ESS 2,121–4,217 and tail ESS ≥ 1,495;
  - MCSE of the mean ≤ 0.024 posterior SD;
  - acceptance 0.150–0.173 (chain 7 at 0.1499 is flagged; mixing is adequate by ESS).
- **Posterior:** `c` median 1.34 (95% interval 0.65–3.29); posterior SD of log `c` 0.41, 96% of the
  truncated prior's 0.43 (prior-dominated). Entry scales (natural scale) 2.67 (1.51–4.73), 2.62 (1.62–4.31), 1.85 (1.06–3.60),
  1.69 (1.03–4.07), 1.96 (1.03–6.40), 3.88 (1.06–42.1).
- **Variants (`sens_<variant>/mcmc/`, 30,000 evaluations):** bulk ESS 804–1,070 (≥ 400), but the
  largest R-hat is 1.008 (`share_cambodia`) to 1.015 (`total_unfitted`): 6 of 7 variants miss the
  R-hat ≤ 1.01 criterion. Read variant intervals as approximate.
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
- **Entry-scale boundary:** in `quaye3470` the entry scales may sit at their lower bound s_i = 1
  (with the Cambodian share, θ = 0 gave D + F + X ≈ 2,660 and a first-arrest total ≈ 104), so the
  posterior can be truncated there; in main the 11,000 target pushes entry up against the
  first-arrest total (feasibility tension, shared target above). In the batch the best NM fits have
  the 50–59 and 60+ entry scales at the bound in main and every scale from 30–39 up in `quaye3470`.
  `posterior_summaries` flags this (`near_lo`, `near_hi`) and the
  NM fit reports `bounds_active`. SBC ranks of a truncated parameter pile up at the bound; read
  its coverage with that in mind.

### 10.3 Optional: direct MCMC SBC

```bash
Rscript scripts/sbc_mcmc.R --root . --fit output/calibration/r_20261223_dfx11000/fit.rds \
  --out-dir output/calibration/mcmc_sbc --n-datasets 8 --cores 8   # 15,000 warmup, 45,000 evaluations; about 1.8 hours
```

- The truths are the first 8 random prior draws (`prior_sampling.R`) that pass the equilibrium
  check (`theta_true.csv`), with synthetic targets drawn from the three likelihood terms. Each dataset gets one 45,000-evaluation chain.
- **Result (main fit `r_20261223_dfx11000`):** pooled cov95 0.962 and cov90 0.913 over 104 ranks;
  mean rank 0.500; max split R-hat 1.019 (one chain per dataset). Lowest per-parameter cov95: 6 of 8
  (θ4), then 7 of 8 (θ1, θ5).
- **Limitation:** 8 datasets are a check against gross miscalibration only, not a full SBC.

### 10.4 2015 predictions and calibration figure

```bash
FIT=output/calibration/r_20261223_dfx11000/fit.rds; POST=output/calibration/mcmc_reference/mcmc_draws.csv
Rscript scripts/predict_2015_posterior.R --root . --fit $FIT --posterior-files $POST \
  --out-dir output/calibration/mcmc_reference --max-draws 4000 --cores 8
Rscript scripts/check_calibration.R --root . --fit $FIT --mcmc-file $POST --out-dir figures --max-draws 2000 --cores 8
# variants: --max-draws 2000 / 1000, output in output/calibration/sens_<variant>/mcmc
python scripts/figures.py . --only calibration_agepop
```

- **Prediction outputs:** `output/calibration/mcmc_reference/model_prediction_2015_strata.*`.
  Main posterior, 4,000 draws (`model_prediction_2015_draws.csv`, `_ppc.csv`): ever-PWID 12,001
  (95% interval: 8,020–18,217); D 412 (143–970); J 1,733 (1,176–2,631); F 1,246 (842–1,894); X 8,569
  (5,741–13,108). **D + F + X 10,272 (6,830–15,617)** against the Teo target 11,000 (97% of draws
  inside its 95% range). **First arrests 262 (177–399) a year** against the fitted proxy 108 (range
  33–224; 22% of draws inside). Liver deaths 41 (27–65) and HCC deaths 35 (23–55) a year (unverified
  check 35–60); chronic viraemic 1,858 (1,218–2,910) (unverified check 3,855). The prison size is not
  fitted: the model J (1,733) is about a fifth of the 8,725 people held for drug consumption at the end
  of 2015 (`n_held` in `output/prison_2015_counts.csv`); 3,367 of them had a screening result
  (`n_in_prison`).
- **Calibration figure** (drawn by `figures.py`): `figures/calibration_agepop.png` has three panels (seroprevalence,
  first arrests, community PWID). Each target is shown with the 95% range of its likelihood,
  against 95% posterior intervals of the model values (no observation noise) from the reference MCMC.
- **Overlap check:** `figures/calibration_interval_overlap.csv` records whether each 95% interval
  overlaps its target (MCMC, 2,000 draws: 13 of 14 fitted targets; the 60+ first-arrest share target
  is exactly 0, so its range has zero width; model 0.006). The fitted first-arrest total, 259
  (178–401), overlaps the wide negative-binomial range of the proxy 108 (33–224) only at its lower end.

### 10.5 2026 treatment scenarios

```bash
# As run by logs/dfx11000_20261223.sh (8 cores per lane there; 16 in its final phase).
SC="--root . --fit output/calibration/r_20261223_dfx11000/fit.rds \
  --posterior-files output/calibration/mcmc_reference/mcmc_draws.csv \
  --draws-per-seed 2000 --cores 14 --sample-seed 20261005"  # zsh: use ${=SC} (zsh does not split $SC)
VARIANTS="quaye3470 share_cambodia share_kajang total_unfitted burden relapse032 relapse10"
# 1. cell values for the greedy rule, one file per posterior / fit / J history. $SC is passed so
#    cell_values.R can reproduce the evaluation sample and exclude it; training rows come from the
#    rest (cell_values.training_draws, training_seed in data/scenario_policy_config.json).
Rscript scripts/cell_values.R $SC --out-dir output/scenarios_2026
Rscript scripts/cell_values.R $SC --j-start-year 2019 --out-dir output/scenarios_2026_j2019
for d in j000:0 j050:0.5 j090:0.9; do
  Rscript scripts/cell_values.R $SC --j-probability ${d##*:} --out-dir output/scenarios_2026_jcov/${d%%:*}; done
for v in $VARIANTS; do   # 500 evaluation draws, 50 training draws per variant
  Rscript scripts/cell_values.R --root . --fit output/calibration/sens_$v/nm/fit.rds \
    --posterior-files output/calibration/sens_$v/mcmc/mcmc_draws.csv --sample-seed 20261005 \
    --draws-per-seed 500 --cores 8 --training-draws 50 --out-dir output/scenarios_2026_$v; done
CV="--cell-values output/scenarios_2026/cell_values.csv"   # declared base path for runs that reuse main values
# 2. all families (static, static_spill, two_phase, two_phase_rev, static_equal_slot, greedy)
Rscript scripts/scenarios_2026.R $SC $CV                                # main: J from 2026, coverage 99.995%, to 2050
for d in j000:0 j050:0.5 j090:0.9; do o=output/scenarios_2026_jcov/${d%%:*}
  Rscript scripts/scenarios_2026.R $SC --cell-values $o/cell_values.csv --j-probability ${d##*:} --out-dir $o; done
Rscript scripts/scenarios_2026.R $SC --cell-values output/scenarios_2026_j2019/cell_values.csv \
  --j-start-year 2019 --out-dir output/scenarios_2026_j2019                                      # sensitivity
# before the money run the batch rewrites money_budget_sgd in data/scenario_policy_config.json
# from the new main run (2026 F + X cost of S{K}_F50)
Rscript scripts/scenarios_2026.R $SC $CV --budget-mode money --out-dir output/scenarios_2026_money  # S$ cap
Rscript scripts/scenarios_2026.R $SC $CV --draws-per-seed 500 --greedy-horizon 2100 --end-year 2100 --out-dir output/scenarios_2026_end2100  # truncation check, 500 draws
# inherited sensitivities below: the batch adds --families legacy (the 17 original strategies)
Rscript scripts/scenarios_2026.R $SC $CV --linkage 0.6 --out-dir output/scenarios_2026_linkage/l060   # sensitivity
Rscript scripts/scenarios_2026.R $SC $CV --linkage 0.8 --out-dir output/scenarios_2026_linkage/l080   # sensitivity
Rscript scripts/scenarios_2026.R $SC $CV --stages early --out-dir output/scenarios_2026_stages/early   # treat NC/CC only
Rscript scripts/scenarios_2026.R $SC $CV --regimen norbv --out-dir output/scenarios_2026_regimen/norbv # DC/HCC SOF/VEL alone
Rscript scripts/scenarios_2026.R $SC $CV --regimen rbv --out-dir output/scenarios_2026_regimen/rbv     # DC/HCC SOF/VEL + RBV
Rscript scripts/scenarios_2026.R $SC $CV --inflow observed --out-dir output/scenarios_2026_inflow       # sensitivity
# genotype 3 share 10% / 50%: write the --param-file inputs first (see output/scenarios_2026_gt3/README.md)
Rscript scripts/gt3_params.R --root . --fit output/calibration/r_20261223_dfx11000/fit.rds
Rscript scripts/scenarios_2026.R $SC $CV --param-file output/scenarios_2026_gt3/rho010/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho010
Rscript scripts/scenarios_2026.R $SC $CV --param-file output/scenarios_2026_gt3/rho050/gt3_params.rds --out-dir output/scenarios_2026_gt3/rho050
# recalibrated posteriors, each with its own cell values
for v in $VARIANTS; do o=output/scenarios_2026_$v
  Rscript scripts/scenarios_2026.R --root . --fit output/calibration/sens_$v/nm/fit.rds \
    --posterior-files output/calibration/sens_$v/mcmc/mcmc_draws.csv --sample-seed 20261005 \
    --draws-per-seed 500 --cores 8 --cell-values $o/cell_values.csv --out-dir $o; done
# decision analysis over main, histories, 2100, money and every variant run
RUNS="main=output/scenarios_2026,j2019=output/scenarios_2026_j2019,jcov_j000=output/scenarios_2026_jcov/j000"
RUNS="$RUNS,jcov_j050=output/scenarios_2026_jcov/j050,jcov_j090=output/scenarios_2026_jcov/j090"
RUNS="$RUNS,main@2100=output/scenarios_2026_end2100,money=output/scenarios_2026_money"
for v in $VARIANTS; do RUNS="$RUNS,$v=output/scenarios_2026_$v"; done
Rscript scripts/decision_analysis.R --root . --out-dir output/decision_analysis --runs "$RUNS"
Rscript scripts/tornado.R --root . --fit output/calibration/r_20261223_dfx11000/fit.rds --out-dir output/tornado --cores 16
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
- **One-way sensitivity (tornado):** `Rscript scripts/tornado.R --root . --fit <main fit> --cores 16` holds the 13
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
  - `--posterior-files` accepts any CSV with `theta1..theta13` (a warning if its run config's
    `sim_cpp_md5`/`setup_md5` differ from the current files);
  - `--min-valid-share` sets the share of draws that must pass equilibrium;
  - technical-audit options (31 Dec 2026, off by default): `--attendance a` (share of F/X
    appointments attended), `--x-outreach-sgd c` (added cost per X antibody test),
    `--screened-hazard` (F/X start rate scaled by the share screened), `--psa-seed S` (one draw of
    the fixed natural-history, mortality, prison-rate, `pi` and price inputs per posterior draw, not
    refitted; `psa_inputs.csv`). Background-care starts are counted and costed apart
    (`background_starts`, `cost_background_sgd`; never in the programme total).
  - `decision_analysis.R` marks exact ties on the efficiency frontier `tied` (audit ECO-03).
- **Results (main, 287 policies × 2,000 draws, all valid; medians):**
  - J only: incidence −51.4% (39.8–58.1), liver deaths −29.1% (28.1–30.1); fails both.
  - Static (15): 12 meet incidence (not 600 or 1,000/yr F25%, 600/yr F50%); 3 meet mortality:
    8,000/yr F25% −72.7% (69.4–73.4; joint 98.2% of draws), 8,000/yr F50% −70.0% (94.5%),
    5,000/yr F25% −69.3% (90.2%). Uncapped −73.2% (71.9–73.4), joint 98.3%. About 9,700 people in
    F + X are eligible a year, so 8,000 tests nearly match uncapped screening.
  - All families (285 finite): 218 meet incidence, 111 mortality, 79 both with P ≥ 0.9 (all at
    5,000 or 8,000/yr). None below 5,000/yr meets mortality; best at 2,000/yr GL(5) −64.1% (joint 42.5%)
    vs F25% −54.7%. 8,000/yr GL(1)/GL(2) −73.2%.
  - 2026–2050 vs J only: uncapped 305 (203–495) extra liver deaths averted for S$44.7M; 8,000/yr F25%
    298 for S$39.5M (~S$173,000 per death averted); 600 and 1,000/yr F75% budget-neutral. J only averts
    517 (347–826) liver deaths vs no treatment, about 92% after 2030.
  - Coverage grid: J 0% — nothing meets both targets in 90% of draws (uncapped joint 85.1%, liver
    deaths −66.0%; 8,000/yr F25% is the only static policy meeting mortality at the median, −65.1%);
    J 50% / 90% — 3 static policies meet mortality, 9 / 12 incidence.
  - J from 2019: J only −84.4% / −50.8%; all 15 static meet incidence, 7 meet mortality (from
    2,000/yr F25%); uncapped −79.1%.
  - Money mode (caps = 2026 spend of S{K}_F50, S$5.30M–34.77M a year): 14 static meet incidence and 8
    mortality; 167 finite policies meet both with P ≥ 0.9. The batch's budget-rewrite step logged a
    failure, but `money_budget_sgd` equals the new main 2026 spend, so the caps are current.
  - Truncation run to 2100 (500 draws): same 2030 pass sets.
  - Linkage 80% / 60%: 3 / 1 static meet mortality (8,000/yr F25% −71.5% / −68.5%); uncapped −73.1% /
    −71.8%, still meets both. Early stages only: J only −26.6%; uncapped −70.4% still meets; only
    8,000/yr F25% among static. Regimen SOF/VEL alone / + RBV: same pass sets; uncapped −74.2% / −73.0%,
    budget 2026–2050 S$98.1M / S$95.8M. Observed inflow: J only −55.9% / −29.4%; 13 static meet
    incidence, 3 mortality. Genotype 3 share 10% / 50%: J only liver deaths −25.5% / −27.7%; same pass
    sets as main.
  - Recalibrated variants (500 draws): uncapped and 8,000/yr F25% meet both targets in ≥ 97% of draws
    in every variant; 5,000/yr F25% in 74% (`total_unfitted`) to 99.6% (`quaye3470`). Relapse 0.032 /
    0.1 a year: J only liver deaths −39.2% / −48.9%.
- **Tornado (main NM fit `r_20261223_dfx11000`; 54 of 55 runs):** `q` low has no 2015 equilibrium
  (`output/tornado/failed_runs.csv`). 29 pass/fail changes (`pass_flips.csv`). Uncapped keeps both
  targets in every run (lowest ψ_HCC high, 0.88: 65.0%); 8,000/yr F25% loses mortality only with ψ_HCC
  high (64.3%). `q` high (0.0105) cuts J-only incidence to −9.3% and removes the incidence pass from
  the 600–2,000/yr policies near the threshold.
- **Decision analysis (`output/decision_analysis/`, 2026–2050, discounted means):** both targets at
  P ≥ 0.9: 80 of 287 strategies feasible, cheapest 5,000/yr F25% (P 0.902, S$87.8M); none at 600–2,000/yr;
  8,000/yr pool F50% (P 0.945, S$88.5M); uncapped P 0.983, S$99.8M. Incidence only: 1,000/yr X-first
  one year then F25% (`S1000_TR100_1y_025`, S$49.9M); mortality only: `S5000_TP075_1y_025` (S$87.7M).
  P ≥ 0.8: `S5000_F75_sp`. λ*: GL(1) best at 8,000/yr for all λ; at 2,000/yr GL(5) above λ 46, GL(2)
  to 1.7, GL(1) below. Liver-death frontier ends 8,000/yr GL(2) → uncapped (~S$1.19M per extra discounted
  death averted). J from 2019: `S2000_GL1` (P 0.918, S$30.1M); J 0%: nothing feasible. TOPSIS
  (exploratory): `S5000_GL1` first.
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
dependencies, author queries and verification limits.

`figures.py` redraws all figures from the saved outputs with the `scientific-visualization` skill
(`~/.claude/skills/scientific-visualization`, or pass `--skill-dir`). It needs Python ≥ 3.11 with
`matplotlib==3.11.2 pillow==12.3.0 pandas scipy`. `--only <name> ...` redraws selected figures.
Run it after any step above that changes its inputs.
