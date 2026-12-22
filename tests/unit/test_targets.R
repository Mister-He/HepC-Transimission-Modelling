# =============================================================================
# tests/unit/test_targets.R — unit tests for loading the 2015 calibration targets, their variants
# (read_targets(path, variant), variant_params()) and the CNB data.
# =============================================================================

args0 <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", args0[grepl("^--file=", args0)])
root <- normalizePath(file.path(dirname(normalizePath(file_arg)), "..", ".."))
source(file.path(root, "tests/helper.R"))
source(file.path(root, "scripts/calibration/targets.R"))
targets <- read_targets(file.path(root, "data/calibration_targets.json"))

check_equal(targets$target_year, 2015, "targets describe the 2015 snapshot")
check_equal(length(targets$age_groups), 6, "six age groups are loaded")
check_true(all(targets$seroprevalence > 0 & targets$seroprevalence < 1),
           "six seroprevalence targets in (0, 1)")
check_true(targets$beta_precision > 0, "the Beta likelihood has a positive fixed precision")
check_true(is.null(targets$population) && is.null(targets$x_prev),
           "no prison population or screened-count fields")
sg <- read.csv(file.path(root, "data/singstat_new_drug_abusers.csv"))
dr <- read.csv(file.path(root, "data/singstat_drug_abusers_by_drug.csv"))
new <- dr[dr$year == 2015 & dr$abuser_group == "new", ]
check_equal(new$count[new$main_drug == "Total"], sum(sg$new_drug_abusers[sg$year == 2015]),
            "drug-type total equals the age-split total of 2015 new drug abusers")
pwid_share <- targets$pwid_share_by_age
check_equal(pwid_share, c(13 / 410, 56 / 788, rep(46 / 369, 4)), tol = 1e-12,
            "age-specific injecting share = Cambodia 2012-13 survey, Table 1 (30+ shared by four age groups)")
check_identical(targets$variant, "main", "the default variant is main")
check_true(is.null(targets$variants), "the resolved targets drop the variants object")
check_identical(targets$first_arrests_mode, "composition_and_total",
                "main fits the first-arrest composition and total")
check_equal(targets$first_arrests_nb_size, 5, "first-arrest total: negative binomial size 5 (assumption)")
check_equal(sum(targets$first_arrests), 105, "first-arrest total target is 105")
check_equal(targets$first_arrests, round(sg$new_drug_abusers[sg$year == 2015] * pwid_share),
            "first-arrest target = CNB 2015 new drug abusers x injecting share, rounded")
setup_env <- new.env(); old <- setwd(file.path(root, "scripts/model")); sys.source("setup.R", setup_env); setwd(old)
check_equal(setup_env$params$beta, sg$new_drug_abusers[sg$year == 2015] * pwid_share, tol = 1e-12,
            "entry into D (setup.R beta) = CNB 2015 new drug abusers x PWID share, unrounded")
check_equal(targets$community_pwid, 3470, "main community PWID target (D + F + X) = Quaye 2023 NSUM 2019")
check_equal(targets$community_pwid_log_sd, (log(7830) - log(1540)) / (2 * 1.959964), tol = 1e-4,
            "main community log SD = 0.41485, from the 1,540-7,830 interval")
check_equal(targets$community_pwid_log_sd, 0.41485, tol = 1e-4, "main community log SD is 0.41485")
check_true(targets$relapse_rate == 0 && !targets$burden_term, "main: no relapse, no burden term")
check_true(targets$burden_chronic_viraemic == 3855 && identical(as.numeric(targets$burden_hcc_deaths_range), c(35, 60)),
           "burden check numbers: 3,855 chronic viraemic, 35-60 HCC deaths/yr")

# Every variant resolves and overrides only its own fields.
path <- file.path(root, "data/calibration_targets.json")
raw <- jsonlite::fromJSON(path)
check_identical(sort(names(raw$variants)), sort(TARGET_VARIANTS), "the targets file lists exactly the six variants")
tv <- lapply(setNames(TARGET_VARIANTS, TARGET_VARIANTS), function(v) read_targets(path, v))
check_true(all(vapply(TARGET_VARIANTS, function(v) identical(tv[[v]]$variant, v), logical(1))),
           "every variant resolves and records its name")
same <- function(a, b, skip) { k <- setdiff(union(names(a), names(b)), c("variant", skip)); identical(a[k], b[k]) }
check_true(tv$comm11000$community_pwid == 11000 && abs(tv$comm11000$community_pwid_log_sd - 0.2453) < 1e-4 &&
             same(tv$comm11000, targets, c("community_pwid", "community_pwid_log_sd", "community_pwid_year",
                                           "community_pwid_source")),
           "comm11000: D + F + X = 11,000 (log SD 0.2453), nothing else changes")
check_true(tv$total_unfitted$first_arrests_mode == "composition" &&
             same(tv$total_unfitted, targets, "first_arrests_mode"), "total_unfitted: composition only")
check_true(tv$burden$burden_term && same(tv$burden, targets, "burden_term"), "burden: burden term on")
check_true(tv$relapse032$relapse_rate == 0.032 && tv$relapse10$relapse_rate == 0.1 &&
             same(tv$relapse10, targets, "relapse_rate"), "relapse variants set relapse_rate 0.032 and 0.1")
check_error(read_targets(path, "nope"), "an unknown variant is an error")
check_equal(variant_params(list(a = 1), tv$relapse032)$relapse_rate, 0.032, "variant_params sets relapse_rate")
check_equal(variant_params(list(a = 1), list())$relapse_rate, 0, "variant_params: relapse_rate 0 when absent")
# A resolved copy (fit outputs, SBC synthetic targets) is not overridden a second time.
tmp <- tempfile(fileext = ".json")
x <- tv$comm11000; x$community_pwid <- 5000
jsonlite::write_json(x, tmp, auto_unbox = TRUE, digits = NA)
check_equal(read_targets(tmp, "comm11000")$community_pwid, 5000, "a resolved file keeps its own values")
check_error(read_targets(tmp, "main"), "a resolved file cannot be read as another variant")
check_true(!"release_sero_2017_target" %in% names(targets),
           "the former 47 percent target is absent")
check_true(is.null(targets$entry) && is.null(targets$population_sigma_log),
           "no entry or population likelihood settings")
check_true(file.exists(file.path(root, "data/singstat_new_drug_abusers.csv")),
           "SingStat new drug abuser data (Table S2 source) are versioned in the repository")

# Pre-variant fits are read as main with a warning; non-main default folders get a suffix.
check_true(identical(suppressWarnings(fit_variant(list())), "main") &&
             inherits(tryCatch(fit_variant(list()), warning = function(w) w), "warning"),
           "a fit without $variant is read as main, with a warning")
check_true(identical(fit_variant(list(variant = "relapse032")), "relapse032"), "a fit's variant is kept")
check_true(identical(variant_dir("out/mcmc", "main"), "out/mcmc") &&
             identical(variant_dir("out/mcmc", "relapse10"), "out/mcmc_relapse10"),
           "non-main variants default to their own output folder")

n_fail <- test_report("tests/unit/test_targets.R")
if (n_fail > 0) quit(status = 1)
