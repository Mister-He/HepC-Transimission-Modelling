# Integration tests guide

Integration tests compile and exercise the simulator, including recovery,
reinfection, treatment/SVR flows, constant entry, output thinning, per-stratum and per-cell
treatment quotas, X -> F relapse, and likelihood wiring. `test_sim_and_pipeline.R` also checks the
policy machinery of `scenarios_2026.R` in library mode (spillover, two-phase shares, greedy and
money-mode ranking, the cell values reader and provenance check, training/evaluation disjointness).
`test_independent_rhs.R` checks a full `sim.cpp` step against an independently derived R right-hand
side (with and without relapse, with cessation D, F -> X, band-specific ageing and background care),
the liver/excess split of HCV deaths and the whole-step count. It also checks that `cessation_rate`
0, `age_rate` 0.1 and `tau_background` 0 are bit-identical to omitting them, that background starts
are counted in the `background_starts` attribute and not as quota starts, the clipped-mass record,
the `alpha_DC` guard, the rejection of a capped run longer than one year and the stop on an
unstable step.
