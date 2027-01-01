# Aggregate audit for the 29 December draft. Run from the repository root.
# Optional --replay compiles the model and checks one draw. No production writes.
interval <- function(x) round(quantile(x, c(.025, .5, .975), names = FALSE), 6)
ordered <- function(d) {
  stopifnot(!anyDuplicated(d[c("seed", "draw", "scenario_id")]))
  d[order(d$seed, d$draw), ]
}
pair <- function(d, n, suffix = "") {
  take <- function(f) d[d$scenario_id == paste0("S", n, "_F", f, suffix), ]
  a <- take(25)
  b <- take(75)
  stopifnot(nrow(a) == 2000, identical(a$seed, b$seed), identical(a$draw, b$draw))
  list(a = a, b = b)
}

root <- "output/scenarios_2026"
read_history <- function(path) {
  x <- read.csv(file.path(path, "scenario_2030_draws.csv"))
  stopifnot(all(x$who_joint_pass == (x$incidence_reduction >= .8 & x$mortality_reduction >= .65)))
  x <- ordered(x[grepl("^S[0-9]+_F(25|75)(_sp)?$", x$scenario_id), ])
  cat(path, "rows in contrasts", nrow(x), "\n")
  x
}
main <- read_history(root)
early <- read_history(paste0(root, "_j2019"))
archive <- ordered(read.csv("docs/result/paired-outcomes.csv.gz"))
stopifnot(nrow(archive) == 34000, all(table(archive$scenario_id) == 2000))
for (n in c(600, 1000, 2000, 5000, 8000)) {
  for (suffix in c("", "_sp")) {
    p <- pair(main, n, suffix)
    e <- pair(early, n, suffix)
    stopifnot(identical(p$a$seed, e$a$seed), identical(p$a$draw, e$a$draw))
    contrast <- function(z) cbind(
      I = 100 * (z$a$incidence_reduction - z$b$incidence_reduction),
      M = 100 * (z$a$mortality_reduction - z$b$mortality_reduction),
      cost_m = (z$a$total_discounted_cost_2026_2030_sgd - z$b$total_discounted_cost_2026_2030_sgd) / 1e6)
    d <- contrast(p)
    f <- contrast(e)
    cat(n, suffix, "passes F25/F75", sum(p$a$who_joint_pass), sum(p$b$who_joint_pass),
        "loss >0.01/>1 pp", sum(d[,1] < -.01), sum(d[,1] < -1), "\n")
    estimates <- cbind(d, f, f - d)
    colnames(estimates) <- paste(rep(c("simultaneous", "early", "interaction"), each = 3),
                                 colnames(estimates), sep = "_")
    print(apply(estimates, 2, interval))
  }
  z <- pair(archive, n)
  for (k in grep("_2026_", names(archive), value = TRUE)) {
    x <- z$a[[k]] - z$b[[k]]
    cat(n, k, interval(x), "count >1", sum(x > 1), "max", max(x), "\n")
  }
}

cal <- "output/calibration/mcmc_reference"
p15 <- read.csv(file.path(cal, "model_prediction_2015_draws.csv"))
print(interval(p15$population_current_PWID))
print(interval(p15$population_X / p15$community_pwid_DFX))
print(interval(p15$hcc_deaths_per_year / p15$liver_deaths_per_year))
print(mean(pnbinom(108, size = 5, mu = p15$first_arrests_total)))
post <- read.csv(file.path(cal, "mcmc_draws.csv"))[paste0("theta", 1:13)]
set.seed(20261005)
ix <- sample.int(nrow(post), 2000)
for (dir in c(root, paste0(root, "_j2019"))) {
  tr <- unique(read.csv(file.path(dir, "cell_values_draws.csv"))$posterior_row)
  cat(dir, "training rows, shared indices, shared parameter vectors",
      length(tr), length(intersect(tr, ix)), nrow(merge(unique(post[ix, ]), unique(post[tr, ]))), "\n")
}

source("scripts/decision_analysis.R")
print(efficiency_frontier(letters[1:4], c(0,10,10,12), c(0,1,1,2)))
tab <- read.csv("output/decision_analysis/efficiency_frontier.csv")
ff <- subset(tab, status == "frontier")
violations <- function(d) {
  u <- unique(d[order(d$cost, d$effect), c("cost", "effect")])
  if (nrow(u) < 3) return(0)
  j <- 2:(nrow(u)-1)
  saving <- with(u, cost[j] - cost[j-1] - (cost[j+1] - cost[j-1]) *
                   (effect[j] - effect[j-1]) / (effect[j+1] - effect[j-1]))
  sum(saving > 1 & diff(u$effect)[j-1] > 0 & diff(u$effect)[j] > 0)
}
counts <- vapply(split(ff, ff[c("history", "horizon", "benefit")], drop = TRUE), violations, 0)
cat("frontiers, affected, local violations", length(counts), sum(counts > 0), sum(counts), "\n")

if ("--replay" %in% commandArgs(TRUE)) {
  source("scripts/scenarios_2026.R")
  stopifnot(draw_rows[[1]][1] == ix[1])
  # An isolated acute cohort at the oldest age, with entry and all mortality off.
  p <- setup_env$params
  p$beta[] <- p$mu[] <- 0
  p$mu_DC <- p$mu_HCC <- 0
  data_test <- setup_env$data
  data_test$y0[] <- 0
  ac_index <- idx(3, 1, 1, 5) - 1
  data_test$y0[ac_index] <- 100
  data_test$t_end <- 1
  out <- state_from(run_sim(p, data_test))
  expected <- 100 * exp(-1/p$iota1)
  stopifnot(abs(out[ac_index] - expected) < 1e-8, abs(sum(out) - 100) < 1e-8)
  cat("isolated cohort, acute at 1 year, total", out[ac_index], sum(out), "\n")
  # This invalid input should be rejected. Record how the checked revision handles it.
  p$kappa <- 1.1
  cat("invalid kappa, total", tryCatch(sum(state_from(run_sim(p, data_test))),
                                      error = function(e) conditionMessage(e)), "\n")
  th <- as.numeric(post[ix[1], ])
  ids <- c("J_only", "S1000_F25", "S1000_F75", "S5000_F25", "S8000_F25", "S8000_F75", "SInf")
  for (h in c(2026, 2019)) {
    J_START <- h
    ref <- read.csv(file.path(if (h == 2026) root else paste0(root, "_j2019"), "scenario_2030_draws.csv"))
    env <- evaluate_draw(th, setup_only = TRUE)
    for (id in ids) {
      r <- subset(ref, draw == 1 & seed == 1 & scenario_id == id)
      path <- env$run_policy(subset(scenario_table, scenario_id == id), years = 2026:2030)
      error <- c(1 - path$trajectory$incidence[5] / env$base_rates$incidence - r$incidence_reduction,
                 1 - path$trajectory$mortality[5] / env$base_rates$mortality - r$mortality_reduction,
                 sum(path$process$discounted_cost_total_sgd) - r$total_discounted_cost_2026_2030_sgd)
      stopifnot(nrow(r) == 1, all(abs(error) < c(1e-8, 1e-8, .01)))
      cat(h, id, "errors", error, "\n")
    }
  }
  J_START <- 2026
  for (dt in 1/c(365,730)) {
    setup_env$data$dt <- dt
    env <- evaluate_draw(th, setup_only = TRUE)
    pm <- env$fx_pm
    ac <- state_cols(0:3, 1)
    for (id in ids[2:4]) {
      y <- env$common_2026_state
      for (year in 2026:2030) {
        plan <- allocate(subset(scenario_table, scenario_id == id), year, y)
        z <- run_year(y, year, pm, plan$cap)
        stopifnot(all(is.finite(z)), min(z[,2:481]) >= 0, all(diff(z[,484]) >= 0), all(diff(z[,485]) >= 0))
        y <- state_from(z)
      }
      acute <- rowSums(z[,ac])
      ratio <- sum((head(acute,-1) + tail(acute,-1)) * diff(z[,1])/2) / sum(env$initial[ac-1])
      events <- annual_events(z, pm)
      cat(dt, id, "acquisition, chronic onset, liver reductions",
          100 * (1 - c(events[1]/env$base_rates$incidence, ratio, events[2]/env$base_rates$mortality)), "\n")
    }
  }
}
