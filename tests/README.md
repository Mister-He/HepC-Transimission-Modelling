# Tests guide

Tests are divided into `unit/` checks for pure model/calibration logic and
`integration/` checks for compilation, state flows, and pipeline wiring. Run
all tests with `Rscript scripts/run_tests.R --scope all`: 10 files (8 unit, 2 integration),
about 10 s on an idle machine; each file runs in its own R session. `helper.R` holds the shared
check functions.
