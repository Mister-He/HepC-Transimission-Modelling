# Goal

Progress tracking: `GOAL.md` (what we are aiming for), `TODO.md` (open work, next first),
`DONE.md` (finished work, newest first). Update all three at the end of every task.

## Project goal

The [30 December audit](docs/result/Audit.md) assesses which parts of the goal the current evidence supports.

A defensible HCV transmission model for people who inject drugs in Singapore (PhD thesis, Chapter 2)
that answers: **which mix of prison treatment and community screening after release reaches the WHO
2030 targets** (new infections −80%, liver deaths −65% vs 2015), at what programme cost, and how a
fixed number of screening appointments should be split between people still injecting (F) and people
who stopped (X).

## Deliverables

1. Calibrated model with documented uncertainty (MCMC posterior; probabilistic analysis over all inputs).
2. Scenario results to 2050 with sensitivity analyses (prison coverage and timing, linkage, liver stages,
   regimen, inflow, genotype 3).
3. Strategy selection (multi-seed Pareto set + TOPSIS, as in Chapter 1 / DEMOS-MISCAN-Lung).
4. PLOS Medicine-style manuscript and S1 Supplementary Information (`docs/result/`), built from saved outputs.

## Ground rules

- Report aggregates only from `data/sps.csv` and `output/cleaned_data.rds`; never send them to external
  services.
- Ask before runs that overwrite production results; long runs use nohup and frozen script copies.
- Commits: `<type>(scope): description`, no Co-Authored-By line; commit or push only when asked.
- If a step is unclear, stop and ask.
