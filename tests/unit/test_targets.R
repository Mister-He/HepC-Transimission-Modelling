# =============================================================================
# tests/unit/test_targets.R — unit tests for loading the 2015 calibration targets, their variants
# (read_targets(path, variant), variant_params()) and the CNB data.
# =============================================================================

args0 <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", args0[grepl("^--file=", args0)])
root <- normalizePath(file.path(dirname(normalizePath(file_arg)), "..", ".."))
source(file.path(root, "tests/helper.R"))
source(file.path(root, "scripts/calibration/targets.R"))
source(file.path(root, "scripts/calibration/likelihood.R"))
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
hk <- read.csv(file.path(root, "data/pwid_share_hk2015.csv"))
hk_share <- sum(hk$sg_new_2015 * ifelse(is.na(hk$hk_injecting_2015), 0, hk$hk_injecting_2015 / hk$hk_users_known_method_2015)) / 1309
check_equal(hk_share, (113 * 1880 / 4393 + 1014 * 101 / 2116 + 156 * 10 / 331 + 3 * 17 / 1951 + 2 * 13 / 576 +
                       13 * 452 / 968) / 1309, tol = 1e-6, "HK 2015 drug-specific shares x SG 2015 mix (derivation file)")
check_equal(sum(hk$sg_new_2015), new$count[new$main_drug == "Total"], "the derivation covers all 1,309 new drug abusers")
check_equal(pwid_share, rep(hk_share, 6), tol = 1e-6, "main injecting share = 8.22% at every age (HK 2015, SG drug mix)")
check_identical(targets$variant, "main", "the default variant is main")
check_true(is.null(targets$variants), "the resolved targets drop the variants object")
check_identical(targets$first_arrests_mode, "composition_and_total",
                "main fits the first-arrest composition and total")
check_equal(targets$first_arrests_nb_size, 5, "first-arrest total: negative binomial size 5 (assumption)")
check_equal(sum(targets$first_arrests), 108, "first-arrest total target is 108")
check_equal(targets$first_arrests, round(sg$new_drug_abusers[sg$year == 2015] * pwid_share),
            "first-arrest target = CNB 2015 new drug abusers x injecting share, rounded")
setup_env <- new.env(); old <- setwd(file.path(root, "scripts/model")); sys.source("setup.R", setup_env); setwd(old)
check_equal(setup_env$params$beta, sg$new_drug_abusers[sg$year == 2015] * pwid_share, tol = 1e-12,
            "entry into D (setup.R beta) = CNB 2015 new drug abusers x PWID share, unrounded")
check_equal(targets$community_pwid, 11000, "main community PWID target (D + F + X) = Teo 2019 NSUM 2017")
check_equal(targets$community_pwid_log_sd, (log(17000) - log(6500)) / (2 * 1.959964), tol = 1e-3,
            "main community log SD = 0.2453, from the 6,500-17,000 interval")
check_true(grepl("D \\+ F \\+ X", targets$community_pwid_definition), "main community target is D + F + X")
check_true(targets$relapse_rate == 0 && !targets$burden_term, "main: no relapse, no burden term")
check_true(targets$burden_chronic_viraemic == 3855 && identical(as.numeric(targets$burden_hcc_deaths_range), c(35, 60)),
           "burden check numbers: 3,855 chronic viraemic, 35-60 HCC deaths/yr")

# Every variant resolves and overrides only its own fields.
path <- file.path(root, "data/calibration_targets.json")
raw <- jsonlite::fromJSON(path)
check_identical(sort(names(raw$variants)), sort(TARGET_VARIANTS), "the targets file lists exactly the variants in TARGET_VARIANTS")
tv <- lapply(setNames(TARGET_VARIANTS, TARGET_VARIANTS), function(v) read_targets(path, v))
check_true(all(vapply(TARGET_VARIANTS, function(v) identical(tv[[v]]$variant, v), logical(1))),
           "every variant resolves and records its name")
same <- function(a, b, skip) { k <- setdiff(union(names(a), names(b)), c("variant", skip)); identical(a[k], b[k]) }
check_true(tv$quaye3470$community_pwid == 3470 && abs(tv$quaye3470$community_pwid_log_sd - 0.414849) < 1e-5 &&
             same(tv$quaye3470, targets, c("community_pwid", "community_pwid_log_sd", "community_pwid_year",
                                           "community_pwid_source")),
           "quaye3470: D + F + X = 3,470 (log SD 0.4148), nothing else changes")
check_true(isTRUE(all.equal(tv$share_cambodia$pwid_share_by_age, c(13 / 410, 56 / 788, rep(46 / 369, 4)))) &&
             identical(as.numeric(tv$share_cambodia$first_arrests), round(sg$new_drug_abusers[sg$year == 2015] *
                                                                    tv$share_cambodia$pwid_share_by_age)) &&
             same(tv$share_cambodia, targets, c("pwid_share_by_age", "first_arrests", "pwid_share_source")),
           "share_cambodia: Cambodia 2012-13 age shares, first arrests 8, 46, 36, 12, 3, 0")
check_true(isTRUE(all.equal(tv$share_kajang$pwid_share_by_age, rep(187 / 2549, 6))) &&
             identical(as.numeric(tv$share_kajang$first_arrests), round(sg$new_drug_abusers[sg$year == 2015] * 187 / 2549)) &&
             same(tv$share_kajang, targets, c("pwid_share_by_age", "first_arrests", "pwid_share_source")),
           "share_kajang: Malaysia Kajang 7.34% at every age")
check_equal(variant_params(list(a = 1), tv$share_cambodia)$beta, sg$new_drug_abusers[sg$year == 2015] *
              tv$share_cambodia$pwid_share_by_age, tol = 1e-12, "variant_params sets entry from the variant's share")
check_equal(variant_params(setup_env$params, targets)$beta, setup_env$params$beta, tol = 1e-12,
            "main: variant_params leaves setup.R entry unchanged")
check_true(tv$total_unfitted$first_arrests_mode == "composition" &&
             same(tv$total_unfitted, targets, "first_arrests_mode"), "total_unfitted: composition only")
check_true(tv$burden$burden_term && same(tv$burden, targets, "burden_term"), "burden: burden term on")
check_true(tv$relapse032$relapse_rate == 0.032 && tv$relapse10$relapse_rate == 0.1 &&
             same(tv$relapse10, targets, "relapse_rate"), "relapse variants set relapse_rate 0.032 and 0.1")
check_true(tv$pi060$pi_recid == 0.6 && tv$pi085$pi_recid == 0.85 &&
             same(tv$pi085, targets, c("pi_recid", "pi_recid_note", "model_params")), "pi variants set pi_recid 0.6 and 0.85 (and their lambda3) only")
check_equal(variant_params(list(a = 1, pi_recid = 0.724, lambda3 = rep(0.4, 6)), tv$pi060)$pi_recid, 0.6, "variant_params sets pi_recid")
check_equal(variant_params(setup_env$params, tv$pi085)$lambda3, c(0.458, 0.367, 0.353, 0.366, 0.291, 0.191), tol = 1e-12,
            "pi085: lambda3 refitted at fixed pi (rearrest_profile.R)")
check_equal(variant_params(list(a = 1, pi_recid = 0.724), targets)$pi_recid, 0.724, "main: pi_recid unchanged")
check_true(isTRUE(all.equal(tv$u20_6$seroprevalence, c(6 / 102, targets$seroprevalence[-1]))) &&
             same(tv$u20_6, targets, c("seroprevalence", "seroprevalence_note")), "u20_6: <20 target 6/102 only")
# Technical-audit structural variants (30 Dec 2026): model_params replace setup.R inputs.
vp <- function(v) variant_params(setup_env$params, tv[[v]])
check_true(vp("cess10")$cessation_rate == 0.1 && vp("cess20")$cessation_rate == 0.05 &&
             same(tv$cess10, targets, c("model_params", "model_params_note")), "cess variants set the cessation hazard only")
check_true(isTRUE(all.equal(vp("liver")$p_NC_CC, -log(0.84) / 20, tolerance = 1e-4)) &&
             isTRUE(all.equal(vp("liver")$mu_HCC, -log(0.57), tolerance = 1e-4)) && vp("liver")$r3_CC_HCC == 1 &&
             vp("liver")$p_CC_DC == setup_env$params$p_CC_DC, "liver: onset NC->CC, hazards, no GT3 HCC multiplier")
check_true(tv$cprior$prior_c_sd == 1.5 && same(tv$cprior, targets, c("prior_c_sd", "prior_note")), "cprior: log c prior SD 1.5 only")
main_targets <- targets
sd_main <- prior_sd()[IDX_C]; targets <- tv$cprior; sd_cp <- prior_sd()[IDX_C]; targets <- main_targets
check_true(sd_cp == 1.5 && sd_main == 0.5, "prior_sd() follows the loaded targets")
check_true(tv$disp$beta_precision == 50 && tv$disp$first_arrests_nb_size == 2, "disp: weaker dispersions")
j_main <- nll_jcount(577); targets <- tv$jcount; j_hi <- nll_jcount(2000); j_lo <- nll_jcount(577); targets <- main_targets
check_true(tv$jcount$j_antibody_positive_min == 1165 && j_hi == 0 && j_lo > 0 && j_main == 0,
           "jcount: one-sided antibody-positive stock term, off in main")
check_true(identical(vp("revised")$age_rate, c(0.2, 0.1, 0.1, 0.1, 0.1)) && vp("revised")$mu[6] == 0.02188 &&
             isTRUE(all.equal(tv$revised$seroprevalence, tv$u20_6$seroprevalence)), "revised: combined structure")
check_error(read_targets(path, "nope"), "an unknown variant is an error")
check_equal(variant_params(list(a = 1), tv$relapse032)$relapse_rate, 0.032, "variant_params sets relapse_rate")
check_equal(variant_params(list(a = 1), list())$relapse_rate, 0, "variant_params: relapse_rate 0 when absent")
# A resolved copy (fit outputs, SBC synthetic targets) is not overridden a second time.
tmp <- tempfile(fileext = ".json")
x <- tv$quaye3470; x$community_pwid <- 5000
jsonlite::write_json(x, tmp, auto_unbox = TRUE, digits = NA)
check_equal(read_targets(tmp, "quaye3470")$community_pwid, 5000, "a resolved file keeps its own values")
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

# prior_mean()/prior_sd() are functions nlp() calls; a driver that assigns those names breaks every
# posterior evaluation (the 31 Dec `revised` MCMC failed this way).
for (f in list.files(file.path(root, "scripts"), "\\.R$", recursive = TRUE, full.names = TRUE)) {
  if (basename(f) == "likelihood.R") next
  hit <- grep("(^|[;{ ])prior_(mean|sd)\\s*<-", readLines(f, warn = FALSE), value = TRUE)
  hit <- hit[!grepl("^\\s*#", hit)]
  check_true(length(hit) == 0, paste("no script overwrites prior_mean/prior_sd:", basename(f)))
}
