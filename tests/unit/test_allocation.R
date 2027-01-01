# =============================================================================
# tests/unit/test_allocation.R — stratum_tests() in scripts/scenarios_2026.R: static shares and
# static shares with spillover (static_spill) agree while neither stratum is saturated and differ
# once one is (critical review, 30 Dec 2026, M1: unused slots are lost under static).
# =============================================================================
args0 <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", args0[grepl("^--file=", args0)])
root <- normalizePath(file.path(dirname(normalizePath(file_arg)), "..", ".."))
source(file.path(root, "tests/helper.R"))
# Evaluate only the stratum_tests definition (the driver itself runs a full analysis when sourced).
exprs <- parse(file.path(root, "scripts/scenarios_2026.R"))
def <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("stratum_tests")), exprs)
stopifnot(length(def) == 1); eval(def[[1]])

u <- c(1, 1)  # tests mode: one budget unit per test
# 1,000 tests, F share 0.25, both strata larger than their quotas: spillover changes nothing.
check_equal(stratum_tests(c(250, 750), u, c(1200, 8500), FALSE), c(250, 750), "static below saturation")
check_equal(stratum_tests(c(250, 750), u, c(1200, 8500), TRUE), c(250, 750), "spill equals static below saturation")
# 8,000 tests, F share 0.75, F eligible 1,233: static loses 4,767 slots, spill moves them to X.
st <- stratum_tests(c(6000, 2000), u, c(1233, 8500), FALSE)
sp <- stratum_tests(c(6000, 2000), u, c(1233, 8500), TRUE)
check_equal(st, c(1233, 2000), "static: F saturated, its unused slots are lost")
check_equal(sp, c(1233, 6767), "spill: F's unused slots go to X")
check_equal(sum(sp), 8000, "spill uses the whole capacity while anyone is eligible")
# Both saturated: spill cannot exceed the eligible stocks.
check_equal(stratum_tests(c(6000, 2000), u, c(1233, 1500), TRUE), c(1233, 1500), "spill capped by eligible stocks")
# The reverse direction: X saturated, its unused slots go to F.
check_equal(stratum_tests(c(2000, 6000), u, c(8500, 1233), TRUE), c(6767, 1233), "spill: X's unused slots go to F")
n_fail <- test_report("test_allocation.R")
if (n_fail > 0) quit(status = 1)
