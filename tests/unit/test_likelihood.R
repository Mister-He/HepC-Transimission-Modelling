# =============================================================================
# tests/unit/test_likelihood.R — unit tests for the 13-parameter likelihood, prior and parameterisation
# (likelihood.R). Run: Rscript tests/unit/test_likelihood.R
# =============================================================================

.args0 <- commandArgs(FALSE)
.file_arg <- sub("^--file=", "", .args0[grepl("^--file=", .args0)])
root <- normalizePath(file.path(dirname(normalizePath(.file_arg)), "..", ".."))
source(file.path(root, "tests", "helper.R"))
source(file.path(root, "scripts", "calibration", "targets.R"))
targets <- read_targets(file.path(root, "data", "calibration_targets.json"))
source(file.path(root, "scripts", "calibration", "likelihood.R"))

# Synthetic base parameters: the unit test exercises the parameterisation
# (exp transforms, bounds, likelihoods), not the fitted values.
base_params <- list(
  C_contact = matrix(1, nrow = 6, ncol = 6),
  beta = c(10, 300, 100, 50, 20, 1), lambda3 = rep(0.5, 6), c_first = 1
)

check_equal(N_THETA, 13, "exactly 13 fitted parameters (six contact scales, six entry scales and c)")
check_true(all(CONTACT_LO > 0 & CONTACT_LO < CONTACT_HI) && C_LO > 0 && C_LO < C_HI &&
             all(ENTRY_LO == 1 & ENTRY_HI > ENTRY_LO),
           "contact, entry and c bounds are valid; entry scales are at least 1")

# theta = 0  =>  all scales = 1, c = 1  =>  params unchanged
pm0 <- build_params(rep(0, N_THETA), base_params)
check_equal(pm0$C_contact, base_params$C_contact,
            "theta = 0 leaves C_contact unchanged")
check_equal(pm0$c_first, 1, "theta = 0 gives c = 1")
check_equal(pm0$beta, base_params$beta, "theta = 0 keeps entry at the CNB counts")

# exp transform: a single unit shift scales one row by e; theta8 scales entry of age group 2 only;
# theta13 sets c and nothing else
th1 <- rep(0, N_THETA); th1[1] <- 1
pm1 <- build_params(th1, base_params)
check_equal(pm1$C_contact[1, ], exp(1) * base_params$C_contact[1, ],
            "theta[1] = 1 scales contact row 1 by e")
check_equal(pm1$C_contact[2, ], base_params$C_contact[2, ],
            "other contact rows unchanged")
th8 <- rep(0, N_THETA); th8[8] <- log(2)
pm8 <- build_params(th8, base_params)
check_equal(pm8$beta, base_params$beta * c(1, 2, 1, 1, 1, 1), "theta[8] = log 2 doubles entry at age 20-29 only")
check_equal(pm8$C_contact, base_params$C_contact, "entry scales leave the contact matrix unchanged")
th13 <- rep(0, N_THETA); th13[13] <- log(0.6)
pm13 <- build_params(th13, base_params)
check_equal(pm13$c_first, 0.6, "theta[13] = log c sets the first-arrest multiplier")
check_equal(pm13$beta, base_params$beta, "theta[13] leaves entry unchanged")
check_equal(pm13$lambda3, base_params$lambda3, "theta[13] leaves the re-arrest rate unchanged")

# bounds
check_true(within_bounds(rep(0, N_THETA)), "zero theta is within bounds")
check_true(!within_bounds(rep(50, N_THETA)), "large theta is out of bounds")
check_true(!within_bounds(c(rep(0, 12), log(0.49))) && within_bounds(c(rep(0, 12), log(0.5))),
           "c must be at least 0.5")
check_true(!within_bounds(c(rep(0, 6), -0.01, rep(0, 6))), "an entry scale below 1 is out of bounds")

# Fixed prior (not centred on any fit): log contact scales Normal(0, 1.5), log entry scales
# Normal(0, 2.5) truncated at 0 (half-normal), log c Normal(0, 0.5).
ps <- prior_spec()
check_equal(ps$mean, rep(0, N_THETA), "prior means are 0 (no data-dependent centre)")
check_equal(ps$sd, c(rep(1.5, 6), rep(2.5, 6), 0.5), "prior SDs: 1.5 contact, 2.5 entry, 0.5 log c")
check_equal(nlp(c(rep(0, 12), 1)), 2, "the prior term is 0.5 * sum((theta / sd)^2)")
check_equal(nlp(c(1.5, rep(0, 12))), 0.5, "a contact scale one prior SD from 0 adds 0.5")

# Beta likelihood with fixed precision phi: the observed value maximises it, and it matches dbeta.
y <- targets$seroprevalence; phi <- targets$beta_precision
check_true(nll_prev(y) < nll_prev(pmin(y + 0.05, 0.99)) && nll_prev(y) < nll_prev(y - 0.05),
           "the Beta NLL is lower at the observed seroprevalence than 0.05 away")
check_equal(nll_prev(rep(0.3, 6)), -sum(dbeta(y, 0.3 * phi, 0.7 * phi, log = TRUE)),
            "nll_prev is the Beta(p * phi, (1 - p) * phi) negative log density")
check_true(!exists("nll_pop") && !exists("pattern_penalty") && !exists("prior_centre"),
           "no population likelihood, pattern penalty or fit-centred prior")

# First arrests (main): multinomial on the age composition + negative binomial total (size 5,
# mean = model total); community PWID (D + F + X): log-normal; burden term off in main.
fa <- targets$first_arrests; n <- sum(fa)
m6 <- fa * 1.2 + 1
check_equal(nll_fa_composition(m6), -dmultinom(fa, prob = m6 / sum(m6), log = TRUE),
            "the composition term is the multinomial negative log density")
check_equal(nll_fa_total(m6), -dnbinom(n, size = 5, mu = sum(m6), log = TRUE),
            "the total term is the negative binomial (size 5, mean = model total) negative log density")
check_equal(nll_first_arrests(m6), nll_fa_composition(m6) + nll_fa_total(m6),
            "main first-arrest NLL = composition + total")
check_equal(nll_fa_composition(fa * 7), nll_fa_composition(fa), tol = 1e-10,
            "scaling the model first arrests leaves the composition term unchanged")
check_true(nll_first_arrests(fa * 7) > nll_first_arrests(fa) + 1,
           "main: a model total 7 times the target is penalised")
check_true(nll_fa_total(fa) < nll_fa_total(fa * 0.8) && nll_fa_total(fa) < nll_fa_total(fa * 1.25),
           "the total term is lowest near the target total")
check_true(nll_first_arrests(fa + 1e-6) < nll_first_arrests(fa + c(5, 0, 0, 0, 0, 0)) &&
             nll_first_arrests(fa + 1e-6) < nll_first_arrests(rev(fa) + 1),
           "the first-arrest NLL is lowest at the observed age composition")
m <- targets$community_pwid; sdl <- targets$community_pwid_log_sd
check_equal(nll_community(m), -dnorm(0, 0, sdl, log = TRUE), "nll_community is the log-normal density at the estimate")
check_equal(nll_community(m * exp(sdl)) - nll_community(m), 0.5, "one log SD away adds 0.5")
check_equal(nll_burden(1000), 0, "main: no burden term")
cs_t <- list(p_sero = targets$seroprevalence, first_arrests = fa, community_pwid = m, chronic_viraemic = 1000)
check_equal(nll_targets(cs_t), nll_prev(targets$seroprevalence) + nll_first_arrests(fa) + nll_community(m),
            "main nll_targets sums seroprevalence, first arrests and community")

# Variants: total_unfitted drops the total term; burden adds log-normal(log 3,855, 0.5).
main_targets <- targets
targets <- read_targets(file.path(root, "data", "calibration_targets.json"), "total_unfitted")
check_equal(nll_fa_total(fa * 7), 0, "total_unfitted: no total term")
check_equal(nll_first_arrests(fa * 7), nll_first_arrests(fa), tol = 1e-10,
            "total_unfitted: scaling the model first arrests leaves the NLL unchanged")
targets <- read_targets(file.path(root, "data", "calibration_targets.json"), "burden")
check_equal(nll_burden(3855), -dnorm(0, 0, 0.5, log = TRUE), "burden: log-normal density at 3,855, SD 0.5")
check_equal(nll_burden(3855 * exp(0.5)) - nll_burden(3855), 0.5, "burden: one log SD away adds 0.5")
check_equal(nll_targets(cs_t) - nll_burden(1000), nll_targets(within(cs_t, chronic_viraemic <- 3855)) - nll_burden(3855),
            "burden: nll_targets adds the burden term")
targets <- main_targets

# Bound reporting: active_bounds names parameters at a bound.
check_identical(active_bounds(rep(0, N_THETA)), "entry1_lo;entry2_lo;entry3_lo;entry4_lo;entry5_lo;entry6_lo",
                "theta = 0 puts every entry scale at its lower bound s_i = 1")
check_identical(active_bounds(c(rep(0, 6), rep(1, 6), 0)), "", "no active bound in the interior")
check_identical(active_bounds(c(rep(0, 6), rep(1, 6), log(C_LO))), "c_lo", "c at its lower bound")

# build_params rejects the wrong number of parameters
check_error(build_params(rep(0, 7), base_params),
            "build_params rejects length-7 theta")

# SBC generator: NB total with mean = model total, multinomial composition, log-normal community.
x_sbc <- c(rep(0.4, 6), c(10, 20, 30, 20, 15, 5), 3000, 4000)
set.seed(1); syn <- replicate(2000, synthetic_targets(targets, x_sbc), simplify = FALSE)
tot <- vapply(syn, function(t) sum(t$first_arrests), numeric(1))
check_true(abs(mean(tot) - 100) < 3 && abs(var(tot) - (100 + 100^2 / targets$first_arrests_nb_size)) / 2100 < 0.15 &&
             all(tot > 0), "SBC total ~ NB(mu = model total, size), never 0")
check_true(abs(mean(vapply(syn, function(t) t$first_arrests[3], numeric(1))) / mean(tot) - 0.3) < 0.01,
           "SBC first arrests follow the model age shares")
check_true(abs(mean(log(vapply(syn, `[[`, numeric(1), "community_pwid"))) - log(3000)) < 0.03,
           "SBC community PWID is log-normal around the model value")
tg_c <- targets; tg_c$first_arrests_mode <- "composition"
check_true(all(vapply(1:20, function(i) sum(synthetic_targets(tg_c, x_sbc)$first_arrests), numeric(1)) ==
                 sum(targets$first_arrests)), "composition mode keeps the observed total")
tg_b <- targets; tg_b$burden_term <- TRUE
check_true(is.finite(synthetic_targets(tg_b, x_sbc)$burden_chronic_viraemic) &&
             identical(synthetic_targets(targets, x_sbc)$burden_chronic_viraemic, targets$burden_chronic_viraemic),
           "burden value is redrawn only when the burden term is on")

# check_fit_current applies the fit's own variant: a relapse fit (stored relapse_rate 0.032)
# passes against raw setup params; a fit whose stored relapse_rate disagrees with its targets fails.
# Stubs replace the simulation: only the parameter comparison is under test here.
cfc <- check_fit_current; environment(cfc) <- list2env(list(
  equilibrium_data = function(d) d, run_sim = function(pm, d) pm,
  J_summary_final = function(out) list(p_sero = rep(0.5, 6)), build_params = function(th, b) b),
  parent = environment(check_fit_current))
raw <- base_params; tr <- list(relapse_rate = 0.032)
fit_ok <- list(targets = tr, base_params = variant_params(raw, tr), data = list(dt = 1),
               best = list(theta = rep(0, N_THETA)), predictions = list(seroprevalence_hat = rep(0.5, 6)))
check_true(isTRUE(cfc(fit_ok, raw, list())), "relapse-variant fit passes against raw setup params")
fit_bad <- fit_ok; fit_bad$base_params$relapse_rate <- 0
check_error(cfc(fit_bad, raw, list()), "fit whose stored relapse_rate disagrees with its targets is rejected")
fit_old <- fit_ok; fit_old$targets <- NULL; fit_old$base_params <- raw
check_true(isTRUE(cfc(fit_old, raw, list())), "pre-variant fit (no relapse_rate stored) reads as relapse 0")

# summary_ok: a non-finite chronic viraemic is outside the support only when the burden term is fitted.
sok <- function(tg) { f <- summary_ok; environment(f) <- list2env(list(targets = tg,
  J_summary_final = function(out) list(N_hat = rep(1, 6))), parent = environment(summary_ok)); f }
cs_na <- list(p_sero = rep(0.5, 6), first_arrests = rep(1, 6), community_pwid = 1, chronic_viraemic = NA)
check_true(sok(targets)(NULL, cs_na) && !sok(tg_b)(NULL, cs_na),
           "summary_ok rejects a non-finite chronic viraemic only in the burden variant")

# Nelder-Mead restarts never end worse and count every evaluation in the history.
source(file.path(root, "scripts", "calibration", "calibrate_nm.R"))
rosen <- function(x) sum(100 * (x[-1] - x[-N_THETA]^2)^2 + (1 - x[-N_THETA])^2)
nm0 <- run_nm_start(rep(-1, N_THETA), rosen, maxit = 500)
nm3 <- run_nm_start(rep(-1, N_THETA), rosen, maxit = 500, restarts = 3)
check_true(nm3$objective <= nm0$objective && nm3$fn_evaluations == nrow(nm3$history),
           "Nelder-Mead restarts do not worsen the fit and log every evaluation")

n_fail <- test_report("tests/unit/test_likelihood.R")
if (n_fail > 0) quit(status = 1)
