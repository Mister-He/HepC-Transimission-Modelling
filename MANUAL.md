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
- **Strategy choice:** Pareto efficiency plus TOPSIS ranking, the same decision approach as
  Chapter 1.
- **Costs** are the programme budget only (tests, consultations, antiviral drugs). They do not
  include liver-disease care, or savings from disease averted. No QALYs.

The written outputs are a PLOS Medicine-style manuscript, `docs/main.docx`, and its supplement,
`docs/Supplementary Information.docx`. Both are built from the saved results by code.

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
- From 2026, 17 policies:
  - **J only**, prison treatment alone (the status quo);
  - **15 community screening policies**: 600 to 8,000 tests a year, with 25%, 50% or 75% of the
    tests going to F (the rest to X);
  - **uncapped screening** of everyone in F and X.
- Each policy is run for each of 2,000 posterior draws, from 2026 to 2050.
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
| `scripts/paper/` | Manuscript text (`main_text.py`, `si_text.py`) and the number reader (`facts.py`) | source |
| `data/` | Calibration targets, policy/cost config, SingStat tables | source (partly untracked, see §7) |
| `tests/` | Unit and integration tests | source |
| `output/` | All results: calibration, scenarios, sensitivity runs, decision analysis | generated |
| `figures/` | Calibration figure and checks | generated |
| `docs/` | Manuscript `.docx`, references, method notes, summaries, design records | mixed |
| `docs/paper/` | Evidence registries (claims ↔ sources) for the manuscript | generated |
| `logs/` | Run logs and frozen script copies from long runs | generated, not tracked |

**Read first:**
1. `AGENTS.md`: working rules for this repo.
2. `docs/AGENTS.md`: the model contract.
3. `docs/training.md`: every command, in order, with run times. **This is the operating manual.**
4. `claude.md`: dated handoff log; the last section is the current state.
5. `output/scenarios_2026/README.md`: the main results (in Chinese).

**Historical notes:** files like `docs/first_arrest_multiplier.md`, `docs/lambda1_revert.md`,
`docs/redesign_prompt.md` and `REVIEW_REPORT.md` record why the model looks the way it does.
They describe past states and are not instructions.

---

## 4. Setting up

**R (4.4 or later).** Packages:

```r
install.packages(c("Rcpp", "RcppArmadillo", "jsonlite", "posterior", "writexl", "dplyr",
                   "lubridate", "ggplot2", "patchwork", "scales", "tidyr", "viridisLite"))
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
| 4. 2015 fit checks | `Rscript scripts/predict_2015_posterior.R --max-draws 4000 --cores 14` and `Rscript scripts/plot_calibration.R --cores 14 --max-draws 2000` | ~10 min | `mcmc_reference/`, `figures/` |
| 5. Scenarios | `Rscript scripts/scenarios_2026.R --root . --draws-per-seed 2000 --cores 14 --sample-seed 20261005` | ~15–20 min per run | `output/scenarios_2026/` |
| 5b. Strategy selection | `Rscript scripts/decision_analysis.R --root .` | ~20 s | `output/decision_analysis/` |
| 6. Figures | `python scripts/figures.py .` | ~1 min | PNG + SVG next to each result |
| 7. Manuscript | `python3 scripts/build_paper.py .` | ~1 min | `docs/main.docx`, `docs/Supplementary Information.docx`, `docs/S1_Checklist.docx` |

**Sensitivity runs (same script, different options):**

| Analysis | Extra options | Output folder |
|---|---|---|
| Prison coverage 0% / 50% / 90% | `--j-probability 0` (or `0.5`, `0.9`) | `output/scenarios_2026_jcov/j000` … |
| Linkage to care 60% / 80% | `--linkage 0.6` (or `0.8`) | `output/scenarios_2026_linkage/l060` … |
| Treat early liver stages only (NC + CC) | `--stages early` | `output/scenarios_2026_stages/early` |
| Regimen in DC/HCC: no RBV / with RBV | `--regimen norbv` (or `rbv`) | `output/scenarios_2026_regimen/norbv` … |
| Prison treatment from 2019 | `--j-start-year 2019` | `output/scenarios_2026_j2019` |
| Observed 2016–2025 inflow | `--inflow observed` | `output/scenarios_2026_inflow` |
| Genotype 3 share 10% / 50% | `Rscript scripts/gt3_params.R --root .` first, then `--param-file …` | `output/scenarios_2026_gt3/` |
| One-way (tornado) | `Rscript scripts/tornado.R --root . --cores 14` | `output/tornado/` |

The decision analysis needs the main run and the three coverage runs. Full command list:
`docs/training.md` §5.

**Practical tips:**
- **Shell:** in zsh, `$SC` does not split into words. Use `${=SC}` or run the command under `bash -c`.
- **Long runs:** start them with `nohup`, from a *copy* of the script. Rscript reads the file lazily,
  so editing a script while it runs changes the run.
- **Overwriting:** a scenario run replaces its output folder. Use `--out-dir` to keep a test run
  separate.
- **Figures:** run `figures.py` last. The old R plotting code writes the same file names.

---

## 6. Where to find results

| Question | File |
|---|---|
| Does policy X meet the WHO 2030 targets? | `output/scenarios_2026/scenario_2030_summary.csv` |
| Year-by-year infections and deaths to 2050 | `output/scenarios_2026/scenario_trajectories_long.csv` |
| Cumulative outcomes averted, budget, cost per death averted | `output/scenarios_2026/scenario_cumulative_summary.csv` |
| Which strategy to choose (Pareto, frontier, TOPSIS) | `output/decision_analysis/` (start with its `README.md`) |
| How good is the calibration? | `output/calibration/mcmc_reference/`, `figures/calibration_agepop.png` |
| Plain-language summary of everything | `docs/summary_results.md` |

**Column conventions:**
- `x` is the median, `x_lo` and `x_hi` the 95% UI bounds.
- `*_prob` is the share of posterior draws for which a condition holds.
- `*_text` is a formatted string, for example `"44.0 (95% UI: 41.4–45.9)"`.

**Headline results (2026–2050, median):**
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
- **Manuscript text:** edit `scripts/paper/main_text.py` or `si_text.py`, then rebuild. Do not edit
  the `.docx` files by hand; the next build overwrites them.
  - Every number in the text is read from `output/` through `facts.py`.
  - `checks()` stops the build if a result the text describes has changed. That is deliberate:
    update the text and the check together.
- **Commits** follow `commit_rule.md`: `<type>(scope): description`, few commits, and review the
  staged diff first.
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
| TOPSIS | Ranks strategies by closeness to an ideal point across criteria |
| Extended dominance | A strategy beaten by a mix of two neighbours on the cost–benefit frontier |
| SBC | Simulation-based calibration: checks that the sampler recovers known parameters |
| ψ_DC, ψ_HCC | Residual liver-death risk after cure, in DC and HCC |
