# One-way sensitivity analysis (tornado)

Written by `Rscript scripts/tornado.R --root . --fit output/calibration/r_20261223_dfx11000/fit.rds --cores 16`
(added by the 2026-11-03 review; rerun by `logs/dfx11000_20261223.sh`, 25 Dec 2026).
The 13 calibrated parameters are held at the Nelder–Mead best fit (`output/calibration/r_20261223_dfx11000`);
each fixed input is set to the low and then the high end of its range, without refitting, and
`scripts/scenarios_2026.R --param-file` runs all 17 policies for that single parameter set.

- `ranges.csv`: every input varied, its base, low and high values and the source of the range (the
  Notation table of `Hepc_modelling_technical_details.pdf`, otherwise the cited literature or the Stan
  rate fits).
- `best_theta.csv`: the 13 calibrated parameters used in every run.
- `tornado_results.csv`: 2030 reductions (incidence, liver deaths, liver + extrahepatic deaths) and
  pass/fail for every run and policy; `run = base` is the result at the best fit.
- `pass_flips.csv`: runs in which a policy's pass/fail differs from the base run.
- `failed_runs.csv`: runs whose 2015 snapshot was not at equilibrium after the 150-year burn-in.
- `runs/<input>_<low|high>/`: the full scenario output, the override (`override.rds`) and the log.
- `tornado.png/.svg`: drawn by `python scripts/figures.py . --only tornado` (S1 Text Fig G).

Results (2030, at the best fit): 54 of 55 runs reached equilibrium (`q` low did not). 29 pass/fail
changes. Base: J only −54.3% incidence / −29.1% liver deaths; uncapped −73.1%; 8,000/yr F25% −73.0%.
Uncapped screening meets both targets in every run (lowest: ψ_HCC high 0.88, −65.0%). 8,000/yr F25%
loses the mortality target only with ψ_HCC high (−64.3%). `q` high (0.0105) cuts the J-only fall in
infections to 9.3% and removes the incidence pass from 600/yr F50%, F75%, 1,000/yr F50%, F75% and
2,000/yr F25%.
