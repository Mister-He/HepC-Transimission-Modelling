# =============================================================================
# targets.R — loads the 2015 calibration targets from JSON: the six observed prison
# seroprevalences (Beta likelihood, fixed precision phi), the proxy first arrests by age (CNB 2015
# new drug abusers x pwid_share_by_age, rounded; multinomial age composition plus, in the main
# mode, a negative binomial total), the community PWID estimate against model D + F + X
# (log-normal SD) and the optional burden term (chronic viraemic, log-normal; off in main).
#
# One targets file holds every calibration variant: its "variants" object lists, per variant,
# only the fields it overrides (main = none). read_targets(path, variant) returns the resolved
# targets with $variant set and $variants dropped, so a resolved copy written back to JSON (fit
# outputs, the SBC's synthetic targets) is not overridden a second time when it is re-read.
# variant_params() carries the model-side overrides (relapse_rate, X -> F; entry share) into the parameters.
# =============================================================================

TARGET_VARIANTS <- c("main", "quaye3470", "share_cambodia", "share_kajang", "total_unfitted", "burden",
                     "relapse032", "relapse10")
# CNB/SingStat 2015 new drug abusers by age (data/singstat_new_drug_abusers.csv); entry into D is
# these counts x pwid_share_by_age x the calibrated entry scales.
CNB_NEW_2015 <- c(257, 644, 292, 94, 21, 1)
FIRST_ARREST_MODES <- c("composition", "composition_and_total")

read_targets <- function(path, variant = "main") {
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("Package jsonlite is required to read calibration_targets.json")
  x <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  if (!is.null(x$variants)) {
    if (!variant %in% names(x$variants)) stop("unknown calibration variant: ", variant)
    for (nm in names(x$variants[[variant]])) x[[nm]] <- x$variants[[variant]][[nm]]
    x$variants <- NULL; x$variant <- variant
  } else if (!identical(x$variant %||% "main", variant)) {
    # An already-resolved file (no variants object) can only be read as the variant it holds.
    stop("targets file ", path, " holds variant ", x$variant %||% "main", ", not ", variant)
  } else x$variant <- variant
  # Defaults keep older resolved files (written before 22 Dec 2026) readable.
  x$first_arrests_mode <- x$first_arrests_mode %||% "composition"
  x$relapse_rate <- x$relapse_rate %||% 0
  x$burden_term <- isTRUE(x$burden_term)
  stopifnot(length(x$age_groups) == 6L, length(x$seroprevalence) == 6L,
            all(x$seroprevalence > 0 & x$seroprevalence < 1),
            length(x$beta_precision) == 1L, x$beta_precision > 0,
            length(x$first_arrests) == 6L, all(x$first_arrests >= 0), sum(x$first_arrests) > 0,
            all(x$first_arrests == round(x$first_arrests)),
            length(x$pwid_share_by_age) == 6L, all(x$pwid_share_by_age > 0 & x$pwid_share_by_age <= 1),
            x$first_arrests_mode %in% FIRST_ARREST_MODES,
            x$first_arrests_mode == "composition" || isTRUE(x$first_arrests_nb_size > 0),
            length(x$community_pwid) == 1L, x$community_pwid > 0,
            length(x$community_pwid_log_sd) == 1L, x$community_pwid_log_sd > 0,
            length(x$relapse_rate) == 1L, x$relapse_rate >= 0,
            !x$burden_term || isTRUE(x$burden_chronic_viraemic > 0 && x$burden_chronic_viraemic_log_sd > 0))
  x
}

# setup.R parameters for the targets' variant: relapse_rate (annual X -> F rate, read by sim.cpp;
# 0 in main, so the main model is unchanged), always set so every fit's base_params records it; and
# entry beta = CNB 2015 new drug abusers x the variant's pwid_share_by_age (main: equal to setup.R),
# so a share variant moves entry and the first-arrest proxy together.
variant_params <- function(base_params, targets) {
  base_params$relapse_rate <- targets$relapse_rate %||% 0
  if (!is.null(targets$pwid_share_by_age)) base_params$beta <- CNB_NEW_2015 * targets$pwid_share_by_age
  base_params
}

# Variant a fit was calibrated under. Fits made before variants existed (no $variant, e.g.
# r_20261103_agepop) were fitted to the retired D + F = 11,000 target with the first-arrest total
# unfitted, so they are read as main only with a warning: their posterior is not the main fit.
fit_variant <- function(fit) {
  if (is.null(fit$variant))
    warning("pre-variant fit: calibrated to the retired D + F = 11,000 target with the ",
            "first-arrest total unfitted; read as variant main until it is recalibrated", call. = FALSE)
  fit$variant %||% "main"
}

# Default output folder of a variant: <path>_<variant> outside main, so a non-main run without
# --out-dir never overwrites the production main posterior, SBC or check outputs.
variant_dir <- function(path, variant) if (identical(variant, "main")) path else paste0(path, "_", variant)
