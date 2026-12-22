# Unit tests guide

Unit tests cover metrics, equilibrium checks, likelihood bounds and the prior
centre (first-arrest composition and negative binomial total, burden term, bound reporting, the SBC data generator,
variant-aware `check_fit_current` with stubbed simulation), target loading and
every calibration variant, pre-variant fits and per-variant output folders (`test_targets.R`), the rate-fit handoff into `setup.R`, and the adaptive Metropolis sampler on known
targets and the near-bound shares of the posterior summary (`test_mcmc.R`), and the decision rules of `scripts/decision_analysis.R` (`test_decision.R`:
3% discounting and the discounted-event back-out, chance-constrained minimum cost on a toy table,
the lambda* flip envelope, budget rule, efficiency frontier, the exploratory Pareto/TOPSIS, and the input
layer on a fake run directory: families, pools, discounted columns, per-test/per-course metrics, static lambda set), without requiring the
full pipeline.
