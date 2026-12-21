# =============================================================================
# targets.R — loads the 2015 calibration targets from JSON: the six observed prison
# seroprevalences (Beta likelihood, fixed precision phi), the proxy first arrests by age (CNB 2015
# new drug abusers x pwid_share_by_age, rounded; multinomial on the age composition) and the
# community PWID estimate (log-normal SD).
# =============================================================================

read_targets <- function(path) {
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("Package jsonlite is required to read calibration_targets.json")
  x <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  stopifnot(length(x$age_groups) == 6L, length(x$seroprevalence) == 6L,
            all(x$seroprevalence > 0 & x$seroprevalence < 1),
            length(x$beta_precision) == 1L, x$beta_precision > 0,
            length(x$first_arrests) == 6L, all(x$first_arrests >= 0), sum(x$first_arrests) > 0,
            all(x$first_arrests == round(x$first_arrests)),
            length(x$pwid_share_by_age) == 6L, all(x$pwid_share_by_age > 0 & x$pwid_share_by_age <= 1),
            length(x$community_pwid) == 1L, x$community_pwid > 0,
            length(x$community_pwid_log_sd) == 1L, x$community_pwid_log_sd > 0)
  x
}
