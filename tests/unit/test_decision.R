# =============================================================================
# tests/unit/test_decision.R — unit tests for the decision-analysis rules in scripts/decision_analysis.R
# (Pareto efficiency, 0-1 normalisation, exploratory TOPSIS, efficiency frontier, budget rule) and
# the main rules: consistent 3% discounting, chance-constrained minimum cost, lambda* flip table,
# and the input layer (read_run, draw_table, per-test/per-course metrics, lambda_tables) on a fake run.
# =============================================================================

args0 <- commandArgs(FALSE)
file_arg <- sub("^--file=", "", args0[grepl("^--file=", args0)])
root <- normalizePath(file.path(dirname(normalizePath(file_arg)), "..", ".."))
source(file.path(root, "tests/helper.R"))
source(file.path(root, "scripts/decision_analysis.R"))  # functions only; main block runs under Rscript

# Benefit (max) and cost (min): A cheap/low, B dominated by C, C dear/high, D equals A on both.
M <- cbind(benefit = c(1, 2, 3, 1), cost = c(1, 5, 4, 1))
check_identical(pareto_efficient(M, c(TRUE, FALSE)), c(TRUE, FALSE, TRUE, TRUE),
                "Pareto: strictly worse row is dominated; ties are not")
N <- normalise01(M, c(TRUE, FALSE))
check_equal(N[, "benefit"], c(0, .5, 1, 0), "normalise01: benefit scaled 0-1")
check_equal(N[, "cost"], c(1, 0, .25, 1), "normalise01: cost reverse-coded")
check_equal(normalise01(cbind(c(2, 2)), TRUE), c(1, 1), "normalise01: constant column is 1")
cl <- topsis(rbind(c(1, 1), c(0, 0), c(.5, .5)), c(1, 1))
check_equal(cl, c(1, 0, .5), "TOPSIS: ideal 1, anti-ideal 0, midpoint 0.5")
check_equal(topsis(rbind(c(1, 0), c(0, 1)), c(3, 1))[1] > .5, TRUE, "TOPSIS: weights favour the heavier criterion")
tp <- topsis_pareto(M, c(TRUE, FALSE), c(1, 1))
check_true(is.na(tp[2]) && all(!is.na(tp[-2])), "TOPSIS is computed only on the Pareto set")

# Frontier: O (0,0), A (10,1), B (30,2) is extendedly dominated by A-C mix, C (40,4), D (50,3) dominated.
fr <- efficiency_frontier(c("O", "A", "B", "C", "D"), c(0, 10, 30, 40, 50), c(0, 1, 2, 4, 3))
check_identical(fr$status, c("frontier", "frontier", "extendedly dominated", "frontier", "dominated"),
                "frontier: strong and extended dominance flagged")
check_equal(fr$icer_vs_previous[c(2, 4)], c(10, 10), "frontier: ICERs vs previous frontier strategy")
# Exact ties (technical audit ECO-03): the duplicate is "tied", the loop is not stopped by a NaN ICER,
# and a point beaten by a mix of its neighbours is still removed.
fr2 <- efficiency_frontier(c("O", "A", "A2", "B", "C"), c(0, 10, 10, 30, 40), c(0, 1, 1, 1.5, 4))
check_identical(fr2$status, c("frontier", "frontier", "tied", "extendedly dominated", "frontier"),
                "frontier: exact ties are tied, not frontier, and extended dominance still runs")
check_true(all(is.finite(fr2$icer_vs_previous[fr2$status == "frontier"][-1])), "frontier: no NaN ICERs")
fr3 <- efficiency_frontier(c("O", "A", "B"), c(0, 10, 12), c(0, 1, 1))
check_identical(fr3$status, c("frontier", "frontier", "dominated"), "frontier: same effect at higher cost is dominated")
check_identical(best_within_budget(c("O", "A", "C"), c(0, 10, 40), c(0, 1, 4), 20), "A",
                "budget rule: most benefit within the cap")
check_true(is.na(best_within_budget("A", 10, 1, 5)), "budget rule: NA when nothing is affordable")

check_identical(best_within_budget(c("O", "A", "C"), c(0, 10, 40), c(0, 1, 4), 50, c(TRUE, TRUE, FALSE)), "A",
                "budget rule: chance feasibility overrides cost <= cap")

# Discounting: 3%/yr to 2026, the same factor for events, tests and costs.
check_equal(disc_factor(2026:2028), c(1, 1 / 1.03, 1 / 1.03^2), "discount factor 3% to 2026")
check_equal(disc_sum(c(100, 100, 100, 100), 2025:2028, 2027), 100 + 100 / 1.03, "discounted sum: 2026..h only")
# Back-out: cost / (cost per discounted event) recovers the discounted count; NA -> strategy ratio.
und <- c(10, 20, 10, 20); dis <- c(9, 18, 8, 16); cost <- c(90, 180, 80, 160)
cpa <- cost / dis; cpa[2] <- NA
check_equal(disc_averted(und, cost, cpa, c("a", "a", "b", "b")), c(9, 18, 8, 16),
            "discounted events: exact back-out, NA filled by the strategy's ratio")
check_equal(disc_averted(und, cost, cpa, rep("a", 4), explicit = dis), dis, "discounted events: explicit column wins")

# Chance-constrained minimum cost on a toy per-draw table (4 draws, 3 strategies in 2 pools).
toy <- data.frame(draw = rep(1:4, each = 3), strategy = rep(c("A", "B", "C"), 4),
  family = "static", pool = rep(c("p1", "p1", "p2"), 4),
  cost = rep(c(10, 20, 30), 4) + rep(c(0, 1, -1, 0), each = 3),
  ld_disc = rep(c(1, 2, 3), 4), inf_disc = rep(c(5, 4, 3), 4),
  pass = c(1, 1, 1,  0, 1, 1,  1, 1, 1,  1, 0, 1), stringsAsFactors = FALSE)  # P: A .75, B .75, C 1
cc <- chance_choice(toy, "pass", 0.9)
check_identical(cc$chosen_strategy, c("C", NA, "C"), "chance rule p=0.9: only C qualifies (all, p1 none, p2)")
check_equal(cc$max_p_meet[2], 0.75, "chance rule reports the best attainable P when infeasible")
cc8 <- chance_choice(toy, "pass", 0.75)
check_identical(cc8$chosen_strategy[1:2], c("A", "A"), "chance rule p=0.75: cheapest feasible is A")
check_equal(cc8$p_chosen_cheapest_feasible[1], 1, "chance rule: A cheapest feasible in every draw")
check_identical(chance_min_cost(c("A", "B"), c(.9, .9), c(5, 5), c(1, 2), .9), "B",
                "chance rule: cost ties broken by more benefit")

# Lambda flips (score = deaths + infections / lambda). X (10, 0), Y (8, 10), Z (5, 40): X beats Z
# while 10 > 5 + 40/l, i.e. l > 8; Y beats X only for l < 5, where Z already wins, so Y never leads.
fl <- lambda_flips(c("X", "Y", "Z"), c(10, 8, 5), c(0, 10, 40))
check_identical(fl$strategy, c("X", "Z"), "lambda flips: a strategy under the envelope is skipped")
check_equal(fl$lambda_min, c(8, 0), "lambda flips: flip at lambda* = 8")
# X (10, 0), Y (9, 10), Z (0, 60): X -> Y at l = 10, Y -> Z at 9 = 50/l, l = 50/9.
fl2 <- lambda_flips(c("X", "Y", "Z"), c(10, 9, 0), c(0, 10, 60))
check_identical(fl2$strategy, c("X", "Y", "Z"), "lambda flips: three segments in order of falling lambda")
check_equal(fl2$lambda_max, c(Inf, 10, 50 / 9), "lambda flips: segment upper ends")
check_equal(fl2$lambda_min, c(10, 50 / 9, 0), "lambda flips: segment lower ends")
check_identical(lambda_flips(c("X", "Y"), c(10, 9), c(5, 4))$strategy, "X", "lambda flips: dominant strategy alone")

# read_run / draw_table / summarise_strategies / lambda_tables on a fake run directory with the
# column names scenarios_2026.R writes (discounted_*_2026_<h>, fx_antibody_tests_2026_<h>,
# fx_treatment_courses_2026_<h>), a family column with an NA row, a money row and an uncapped row.
fr_dir <- file.path(tempdir(), "fake_decision_run"); dir.create(fr_dir, showWarnings = FALSE)
ids <- c("J_only", "S600_F25", "S600_F75", "S600_TP", "M50k", "SInf")
write.csv(data.frame(scenario_id = ids, screening_total = c(0, 600, 600, 600, 600, Inf),
  scenario_type = c("control", "finite", "finite", "finite", "finite", "ideal"),
  family = c("control", NA, "static", "two_phase", "static", NA),
  budget_mode = c("tests", "tests", "tests", "tests", "money", "money"),
  annual_budget_sgd = c(NA, NA, NA, NA, 50000, NA)), file.path(fr_dir, "scenario_definitions.csv"), row.names = FALSE)
writeLines("j_annual_start_probability 0.5", file.path(fr_dir, "draw_validity.txt"))
ld <- c(1, 11, 1, 10, 3, 12); inf <- c(1, 1, 61, 11, 2, 70); courses_fx <- c(0, 20, 40, 30, 10, 50)
fd <- data.frame(draw = rep(1:3, each = 6), scenario_id = rep(ids, 3), who_joint_pass = TRUE,
  infections_averted_vs_no_treatment_2026_2030 = rep(inf, 3) * 1.1,
  liver_deaths_averted_vs_no_treatment_2026_2030 = rep(ld, 3) * 1.1,
  programme_cost_sgd_2026_2030 = rep(c(0, 100, 200, 150, 120, 900), 3) + rep(0:2, each = 6),
  treatment_courses_2026_2030 = rep(courses_fx + 100, 3),
  cost_per_infection_averted_vs_no_treatment_sgd_2026_2030 = NA,
  cost_per_liver_death_averted_vs_no_treatment_sgd_2026_2030 = NA,
  fx_antibody_tests_2026_2030 = rep(c(0, 3000, 3000, 3000, 2000, 9000), 3),
  fx_treatment_courses_2026_2030 = rep(courses_fx, 3),
  discounted_infections_averted_vs_no_treatment_2026_2030 = rep(inf, 3),
  discounted_liver_deaths_averted_vs_no_treatment_2026_2030 = rep(ld, 3))
write.csv(fd, file.path(fr_dir, "scenario_cumulative_draws.csv"), row.names = FALSE)
rr <- read_run(fr_dir)
check_identical(rr$horizons, 2030L, "read_run: horizons from programme_cost columns")
check_identical(rr$d$family[1:6], c("control", "static", "static", "two_phase", "static", "ideal"),
                "read_run: NA family filled from scenario_type (finite -> static, ideal -> ideal)")
check_identical(rr$d$pool[1:6], c("J only", "600 tests/yr", "600 tests/yr", "600 tests/yr", "S$50000/yr", "uncapped"),
                "read_run: pools by capacity, money cap, uncapped (no S$NA/yr)")
ct <- draw_table(rr, 2030)
check_equal(ct$ld_disc[1:6], ld, "draw_table: scenarios_2026.R discounted_* columns are used")
flat <- sum(disc_factor(2026:2030)) / 5
check_equal(ct$tests_disc[2], 3000 * flat, "tests: per-draw count x flat discount ratio")
check_identical(ct$tests_source[1], "per-draw count x flat discount ratio", "tests_source labelled")
check_equal(ct$ld_disc_vs_j[1:6], ld - 1, "draw_table: events vs J within the draw")
cs <- summarise_strategies(ct)
check_equal(cs$liver_deaths_averted_vs_j_per_100_courses[cs$strategy == "S600_F25"], 100 * 10 / (20 * flat),
            "per-course metric: discounted events vs J per discounted F/X course")
check_equal(cs$liver_deaths_averted_vs_j_per_1000_tests[cs$strategy == "S600_F25"], 1000 * 10 / (3000 * flat),
            "per-test metric: discounted events vs J per 1,000 discounted F/X tests")
lt <- lambda_tables(ct)
a6 <- subset(lt$segments, pool == "600 tests/yr" & strategy_set == "all")
check_identical(a6$strategy, c("S600_F25", "S600_TP", "S600_F75"), "lambda_tables: envelope over all families")
check_equal(a6$lambda_star, c(10, 50 / 9, NA), "lambda_tables: flip points")
check_identical(a6$to_strategy, c("S600_TP", "S600_F75", NA), "lambda_tables: to_strategy names the next segment")
s6 <- subset(lt$segments, pool == "600 tests/yr" & strategy_set == "static")
check_identical(s6$strategy, c("S600_F25", "S600_F75"), "lambda_tables: static set excludes two_phase")
check_equal(s6$lambda_star[1], 6, "lambda_tables: static flip at 10 = 60 / lambda")
check_equal(nrow(lt$grid), 2 * length(LAMBDAS), "lambda grid: all + static sets for the one multi-strategy pool")
# Old-run fallback without fx_* columns: never nominal capacity in money mode; courses vs J.
rr2 <- rr; rr2$d$fx_antibody_tests_2026_2030 <- NULL; rr2$d$fx_treatment_courses_2026_2030 <- NULL
t2 <- tests_disc(rr2, 2030)
check_true(is.na(t2$x[5]) && is.na(t2$x[6]) && abs(t2$x[2] - 600 * 5 * flat) < 1e-8,
           "tests fallback: nominal capacity for tests mode only (NA for money and uncapped)")
check_equal(fx_disc(rr2, 2030, "treatment_starts")$x[1:6], courses_fx * flat, "courses fallback: incremental vs J x flat")

n_fail <- test_report("test_decision.R")
if (n_fail > 0) quit(status = 1)
