# Singapore PWID HCV transmission model

Read the [hepatitis C elimination manuscript and supplement](docs/result/README.md).

New here? Start with [`MANUAL.md`](MANUAL.md): what the model does, the folder map, how to run
each step (with every command in §10), and where the results are.

- `scripts/`: model (`model/`), calibration (`calibration/`), pipeline entry points, figures and
  manuscript build.
- `data/`: calibration targets and policy/cost config (record-level data are not tracked).
- `output/`, `figures/`: generated results; `docs/`: manuscript, references, equations.
- `tests/`: unit and integration tests (`Rscript scripts/run_tests.R --scope all`).

Read `AGENTS.md` and the `README.md` in each folder before changing files.

Progress tracking: [`GOAL.md`](GOAL.md) (the current goal), [`TODO.md`](TODO.md) (open work),
[`DONE.md`](DONE.md) (finished work).
