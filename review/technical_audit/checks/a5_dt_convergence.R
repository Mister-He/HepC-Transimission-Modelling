# a5_dt_convergence.R — reviewer A5 (computational verification). READ-ONLY w.r.t. research files.
# Step-size convergence of the full scenario pipeline (scripts/scenarios_2026.R, library mode,
# 17 original strategies) on ONE posterior draw, plus a reproduction check of that draw against the
# stored main run, plus the clipped-negative-mass record of every run_sim call.
# Usage: Rscript review/technical_audit/checks/a5_dt_convergence.R [draw_row=1] [dts=52,365,730,1460]
# Writes only to review/technical_audit/checks/a5_dt_convergence_*.csv and the scratchpad.
a <- commandArgs(TRUE)
ROW <- if (length(a) >= 1) as.integer(a[1]) else 1L
STEPS <- if (length(a) >= 2) as.numeric(strsplit(a[2], ",")[[1]]) else c(52, 365, 730, 1460)
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
CHK <- file.path(ROOT, "review/technical_audit/checks")
SCR <- "/private/tmp/claude-503/s/233213874556/scratchpad/a5_scen"
# Library mode in the global environment (the script source()s helpers into globalenv, which read
# `targets` there), with commandArgs overridden.
sc <- globalenv()
commandArgs <- function(trailingOnly = FALSE) c("--root", ROOT, "--families", "legacy", "--out-dir", SCR)
suppressWarnings(sys.source(file.path(ROOT, "scripts/scenarios_2026.R"), envir = sc))
rm(commandArgs)
clip <- new.env(); clip$mass <- 0; clip$share <- 0; clip$calls <- 0
run_sim_cpp <- run_sim
run_sim <- function(pm, d) {           # wrapper: record clipping, then the compiled run_sim
  z <- run_sim_cpp(pm, d)
  clip$mass <- clip$mass + attr(z, "clipped_mass")
  clip$share <- max(clip$share, attr(z, "max_clipped_share")); clip$calls <- clip$calls + 1
  z
}
theta <- as.numeric(sc$draw_table[ROW, sc$theta_cols])
ids <- sc$scenario_table$scenario_id
res <- list()
for (n in STEPS) {
  sc$setup_env$data$dt <- 1 / n
  clip$mass <- 0; clip$share <- 0; clip$calls <- 0
  t0 <- proc.time()[["elapsed"]]
  r <- sc$evaluate_draw(theta)
  el <- proc.time()[["elapsed"]] - t0
  stopifnot(!isTRUE(r$invalid))
  cu <- r$cumulative; ep <- r$endpoint; tr <- r$trajectories
  t30 <- tr[tr$year == 2030, ]
  res[[as.character(n)]] <- data.frame(steps_per_year = n, scenario_id = ids,
    new_infections_2026_2030 = cu$new_infections_2026_2030[match(ids, cu$scenario_id)],
    liver_deaths_2026_2030 = cu$liver_deaths_2026_2030[match(ids, cu$scenario_id)],
    liver_deaths_2026_2050 = cu$liver_deaths_2026_2050[match(ids, cu$scenario_id)],
    treatment_courses_2026_2030 = cu$treatment_courses_2026_2030[match(ids, cu$scenario_id)],
    incidence_2030 = t30$incidence[match(ids, t30$scenario_id)],
    liver_deaths_2030 = t30$mortality[match(ids, t30$scenario_id)],
    incidence_reduction = ep$incidence_reduction[match(ids, ep$scenario_id)],
    mortality_reduction = ep$mortality_reduction[match(ids, ep$scenario_id)],
    cost_2026_2030 = ep$total_discounted_cost_2026_2030_sgd[match(ids, ep$scenario_id)],
    clipped_mass_total = clip$mass, max_clipped_share = clip$share, run_sim_calls = clip$calls,
    elapsed_sec = el)
  cat(sprintf("steps/yr %5d: %.1f s, clipped mass %.3g, max clipped share %.3g\n", n, el, clip$mass, clip$share))
}
out <- do.call(rbind, res)
write.csv(out, file.path(CHK, sprintf("a5_dt_convergence_draw%d.csv", ROW)), row.names = FALSE)

# Errors relative to the finest step, and the F25 - F75 allocation contrast at each capacity.
ref <- out[out$steps_per_year == max(STEPS), ]
metrics <- c("new_infections_2026_2030", "liver_deaths_2026_2030", "liver_deaths_2026_2050",
             "incidence_2030", "liver_deaths_2030", "incidence_reduction", "mortality_reduction",
             "treatment_courses_2026_2030", "cost_2026_2030")
err <- do.call(rbind, lapply(setdiff(STEPS, max(STEPS)), function(n) {
  x <- out[out$steps_per_year == n, ]
  data.frame(steps_per_year = n, metric = metrics,
    max_abs_err = sapply(metrics, function(m) max(abs(x[[m]] - ref[[m]]))),
    max_rel_err = sapply(metrics, function(m) max(abs(x[[m]] - ref[[m]]) / pmax(abs(ref[[m]]), 1e-12))))
}))
con <- do.call(rbind, lapply(STEPS, function(n) {
  x <- out[out$steps_per_year == n, ]
  do.call(rbind, lapply(c(600, 1000, 2000, 5000, 8000), function(K) {
    f25 <- x[x$scenario_id == sprintf("S%d_F25", K), ]; f75 <- x[x$scenario_id == sprintf("S%d_F75", K), ]
    data.frame(steps_per_year = n, K = K,
      d_mortality_reduction_pp = 100 * (f25$mortality_reduction - f75$mortality_reduction),
      d_incidence_reduction_pp = 100 * (f25$incidence_reduction - f75$incidence_reduction),
      d_liver_deaths_2026_2030 = f25$liver_deaths_2026_2030 - f75$liver_deaths_2026_2030,
      d_new_infections_2026_2030 = f25$new_infections_2026_2030 - f75$new_infections_2026_2030)
  }))
}))
write.csv(err, file.path(CHK, sprintf("a5_dt_convergence_err_draw%d.csv", ROW)), row.names = FALSE)
write.csv(con, file.path(CHK, sprintf("a5_dt_convergence_contrast_draw%d.csv", ROW)), row.names = FALSE)
print(err, digits = 3); print(con, digits = 4)

# Reproduction: the dt = 1/365 result against the stored main run (same draw index; 2000/2000 valid,
# so stored draw i is draw_table row i).
if (365 %in% STEPS && ROW == 1L) {
  f <- file.path(ROOT, "output/scenarios_2026/scenario_cumulative_draws.csv")
  hdr <- strsplit(readLines(f, n = 1), ",")[[1]]
  lines <- system(sprintf("awk -F, '$1==\"%d\" && $2==\"1\"' '%s'", ROW, f), intern = TRUE)
  st <- read.csv(text = c(paste(hdr, collapse = ","), lines), stringsAsFactors = FALSE)
  st <- st[st$scenario_id %in% ids, ]
  x <- out[out$steps_per_year == 365, ]
  cmp <- data.frame(scenario_id = st$scenario_id,
    stored_liver_deaths = st$liver_deaths_2026_2030, rerun_liver_deaths = x$liver_deaths_2026_2030[match(st$scenario_id, x$scenario_id)],
    stored_new_inf = st$new_infections_2026_2030, rerun_new_inf = x$new_infections_2026_2030[match(st$scenario_id, x$scenario_id)],
    stored_cost = st$programme_cost_sgd_2026_2030, rerun_cost = x$cost_2026_2030[match(st$scenario_id, x$scenario_id)])
  cmp$max_rel_diff <- with(cmp, pmax(abs(stored_liver_deaths / rerun_liver_deaths - 1), abs(stored_new_inf / rerun_new_inf - 1),
                                     abs(stored_cost / pmax(rerun_cost, 1e-9) - 1) * (rerun_cost > 0)))
  write.csv(cmp, file.path(CHK, "a5_reproduce_draw1_vs_stored.csv"), row.names = FALSE)
  cat("Reproduction vs stored main run, max relative difference:", max(cmp$max_rel_diff), "\n")
}
cat("sha256 at run time:\n"); cat(system(sprintf("cd '%s' && shasum -a 256 scripts/model/sim.cpp scripts/scenarios_2026.R scripts/model/setup.R scripts/calibration/*.R", ROOT), intern = TRUE), sep = "\n")
