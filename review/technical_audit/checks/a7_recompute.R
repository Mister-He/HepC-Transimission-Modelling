# a7_recompute.R -- reviewer A7 (manuscript/SI cross-artifact audit), read-only.
# Recomputes principal numeric claims of docs/result/Manuscript.md and Supplementary Information.md
# from saved aggregate outputs. Writes only review/technical_audit/checks/a7_recomputed.csv.
# Run from repo root:  Rscript review/technical_audit/checks/a7_recompute.R
suppressPackageStartupMessages(library(data.table))
OUT <- "review/technical_audit/checks/a7_recomputed.csv"
q3 <- function(x) { x <- x[is.finite(x)]; c(med = median(x), lo = unname(quantile(x, .025, type = 7)),
                                             hi = unname(quantile(x, .975, type = 7)), n = length(x)) }
res <- list()
add <- function(id, claim, src, v, reported) {
  res[[length(res) + 1]] <<- data.table(id = id, claim = claim, source = src,
    med = v[["med"]], lo = v[["lo"]], hi = v[["hi"]], n = v[["n"]], reported = reported)
}
addv <- function(id, claim, src, x, reported) add(id, claim, src, c(med = x, lo = NA, hi = NA, n = NA), reported)

## ---- 2015 posterior predictions --------------------------------------------------------------
p15 <- function(dir) fread(file.path(dir, "model_prediction_2015_draws.csv"))
m <- p15("output/calibration/mcmc_reference")
S <- "output/calibration/mcmc_reference/model_prediction_2015_draws.csv"
add("P01", "community D+F+X 2015", S, q3(m$community_pwid_DFX), "10,272 (6,830-15,617)")
add("P02", "population J", S, q3(m$population_J), "1,733 (1,176-2,631)")
add("P03", "antibody-positive J", S, q3(m$antibody_positive_J), "577 (384-896)")
addv("P04", "draws with antibody_positive_J >= 1165", S, sum(m$antibody_positive_J >= 1165), "3 of 4,000 (MS: 1,165)")
addv("P04b", "draws with antibody_positive_J >= 1156", S, sum(m$antibody_positive_J >= 1156), "3 of 4,000 (SI: 1,156)")
add("P05", "first imprisonments / yr", S, q3(m$first_arrests_total), "262 (177-399)")
addv("P05b", "ratio median first arrests / 108", S, median(m$first_arrests_total) / 108, "2.4")
add("P06", "ever injected all settings", S, q3(m$population_ever_PWID), "12,001 (8,020-18,217)")
add("P07", "liver deaths / yr 2015", S, q3(m$liver_deaths_per_year), "41.1 (27.0-64.6)")
add("P08", "HCC deaths / yr 2015", S, q3(m$hcc_deaths_per_year), "34.9 (22.9-54.9)")
add("P09", "chronic c+t all settings", S, q3(m$chronic_viraemic_ever_PWID), "1,858 (1,218-2,910)")
add("P10", "viraemic prevalence F %", S, q3(100 * m$active_hcv_F / m$population_F), "34.1 (29.4-39.3)")
add("P11", "viraemic prevalence X %", S, q3(100 * m$active_hcv_X / m$population_X), "11.5 (9.5-13.7)")
add("P12", "population F", S, q3(m$population_F), "1,246 (842-1,894)")
add("P13", "population X", S, q3(m$population_X), "8,569 (5,741-13,108)")
xs <- function(d) 100 * d$active_hcv_X / (d$active_hcv_F + d$active_hcv_X)
add("P14", "X share of viraemia after release %", S, q3(xs(m)), "69.9 (68.2-71.4)")
addv("P15", "n draws main 2015", S, nrow(m), "4,000")
vars <- c(quaye3470 = "6,373 / 69.5", share_cambodia = "9,765 / 69.1", share_kajang = "9,871 / 69.9",
          total_unfitted = "11,771 / 70.0; FA 298", burden = "11,377 / 70.0; chronic 2,109",
          relapse032 = "9,918 / 55.3", relapse10 = "9,509 / 40.1")
for (v in names(vars)) {
  d <- p15(file.path("output/calibration", paste0("sens_", v), "mcmc"))
  s <- sprintf("output/calibration/sens_%s/mcmc/model_prediction_2015_draws.csv", v)
  add(paste0("R_", v, "_DFX"), paste(v, "community D+F+X"), s, q3(d$community_pwid_DFX), vars[[v]])
  add(paste0("R_", v, "_Xsh"), paste(v, "X share %"), s, q3(xs(d)), vars[[v]])
  add(paste0("R_", v, "_F"), paste(v, "population F"), s, q3(d$population_F), "Table S7")
  add(paste0("R_", v, "_X"), paste(v, "population X"), s, q3(d$population_X), "Table S7")
  if (v == "total_unfitted") add("R_tu_FA", "total_unfitted first arrests", s, q3(d$first_arrests_total), "298 (196-460)")
  if (v == "burden") add("R_burden_chr", "burden chronic c+t", s, q3(d$chronic_viraemic_ever_PWID), "2,109 (1,405-3,189)")
  addv(paste0("R_", v, "_n"), paste(v, "n draws 2015"), s, nrow(d), "2,000")
}

## ---- 2030 endpoint draws ---------------------------------------------------------------------
rd <- function(path) {
  d <- fread(path, select = c("draw", "seed", "scenario_id", "incidence_reduction", "mortality_reduction",
                               "who_joint_pass", "total_discounted_cost_2026_2030_sgd"))
  d[, `:=`(I = 100 * incidence_reduction, M = 100 * mortality_reduction, C = total_discounted_cost_2026_2030_sgd / 1e6)]
  d
}
f <- function(x) file.path("output", x, "scenario_2030_draws.csv")
H <- list(h26 = rd(f("scenarios_2026")), h19 = rd(f("scenarios_2026_j2019")))
contrast <- function(d, Q, var, a = "F25", b = "F75", sp = "") {
  x <- d[scenario_id == paste0("S", Q, "_", a, sp)][order(draw)]
  y <- d[scenario_id == paste0("S", Q, "_", b, sp)][order(draw)]
  stopifnot(identical(x$draw, y$draw))
  setNames(x[[var]] - y[[var]], x$draw)
}
marg <- function(d, sid, var) d[scenario_id == sid][[var]]
joint <- function(d, sid) 100 * mean(d[scenario_id == sid]$who_joint_pass)
s26 <- f("scenarios_2026"); s19 <- f("scenarios_2026_j2019")
add("E01", "2019 S1000 dI (F25-F75)", s19, q3(contrast(H$h19, 1000, "I")), "-5.5 (-11.2 to -3.4)")
add("E02", "2019 S1000 dM", s19, q3(contrast(H$h19, 1000, "M")), "5.3 (3.5-7.2)")
add("E03", "2026 S1000 dI", s26, q3(contrast(H$h26, 1000, "I")), "-18.8 (-25.8 to -13.9)")
add("E04", "2026 S1000 dM", s26, q3(contrast(H$h26, 1000, "M")), "6.4 (3.8-9.4)")
g <- function(Q, var, A = H$h19, B = H$h26) { a <- contrast(A, Q, var); b <- contrast(B, Q, var)
  stopifnot(identical(names(a), names(b))); a - b }
for (Q in c(600, 1000, 2000, 5000, 8000)) {
  add(paste0("G_I_", Q), paste("Gamma acquisitions", Q), "both histories", q3(g(Q, "I")), "Table S11")
  add(paste0("G_M_", Q), paste("Gamma liver deaths", Q), "both histories", q3(g(Q, "M")), "Table S11")
  add(paste0("G_C_", Q), paste("Gamma cost", Q), "both histories", q3(g(Q, "C")), "Table S11")
}
add("E05", "2019 S600 dI", s19, q3(contrast(H$h19, 600, "I")), "-5.6 (-11.3 to -3.5)")
add("E06", "2026 S600 dI", s26, q3(contrast(H$h26, 600, "I")), "-18.6 (-25.2 to -13.1)")
add("E07", "2026 J_only I", s26, q3(marg(H$h26, "J_only", "I")), "51.4 (39.8-58.1)")
add("E08", "2026 J_only M", s26, q3(marg(H$h26, "J_only", "M")), "29.1 (28.1-30.1)")
add("E09", "2026 S1000_F75 I", s26, q3(marg(H$h26, "S1000_F75", "I")), "93.5 (75.4-99.1)")
add("E10", "2026 S1000_F25 I", s26, q3(marg(H$h26, "S1000_F25", "I")), "73.7 (58.4-83.2)")
add("E11", "2026 S8000 dM", s26, q3(contrast(H$h26, 8000, "M")), "12.5 (6.7-16.3)")
add("E12", "2019 S8000 dM", s19, q3(contrast(H$h19, 8000, "M")), "8.7 (4.6-11.4)")
add("E12b", "2026 S8000 dI", s26, q3(contrast(H$h26, 8000, "I")), "no difference")
add("E13", "2026 S8000 spill dM", s26, q3(contrast(H$h26, 8000, "M", sp = "_sp")), "-0.3 (-0.5 to 0.0)")
add("E13b", "2026 S8000 spill dI", s26, q3(contrast(H$h26, 8000, "I", sp = "_sp")), "same")
add("E13c", "2026 S5000 spill dM", s26, q3(contrast(H$h26, 5000, "M", sp = "_sp")), "nearly same")
add("E13d", "2026 S5000 spill dI", s26, q3(contrast(H$h26, 5000, "I", sp = "_sp")), "nearly same")
for (h in c("h26", "h19")) for (Q in c(600, 1000, 2000, 5000, 8000)) for (fs in c("F25", "F50", "F75")) {
  sid <- paste0("S", Q, "_", fs); d <- H[[h]]
  add(paste0("T_", h, "_", sid, "_I"), paste(h, sid, "I"), ifelse(h == "h26", s26, s19), q3(marg(d, sid, "I")), "Table S9/S10")
  add(paste0("T_", h, "_", sid, "_M"), paste(h, sid, "M"), ifelse(h == "h26", s26, s19), q3(marg(d, sid, "M")), "Table S9/S10")
  add(paste0("T_", h, "_", sid, "_C"), paste(h, sid, "C"), ifelse(h == "h26", s26, s19), q3(marg(d, sid, "C")), "Table S9/S10")
  addv(paste0("T_", h, "_", sid, "_J"), paste(h, sid, "joint %"), ifelse(h == "h26", s26, s19), joint(d, sid), "Table S9/S10")
  if (Q >= 2000) addv(paste0("T_", h, "_", sid, "_sp_J"), paste(h, sid, "spill joint %"), ifelse(h == "h26", s26, s19), joint(d, paste0(sid, "_sp")), "MS: 98% every allocation (8,000)")
}
for (h in c("h26", "h19")) for (sid in c("J_only", "SInf")) {
  d <- H[[h]]
  add(paste0("T_", h, "_", sid, "_I"), paste(h, sid, "I"), "", q3(marg(d, sid, "I")), "Table S9/S10")
  add(paste0("T_", h, "_", sid, "_M"), paste(h, sid, "M"), "", q3(marg(d, sid, "M")), "Table S9/S10")
  add(paste0("T_", h, "_", sid, "_C"), paste(h, sid, "C"), "", q3(marg(d, sid, "C")), "Table S9/S10")
  addv(paste0("T_", h, "_", sid, "_J"), paste(h, sid, "joint %"), "", joint(d, sid), "Table S9/S10")
}
addv("E14", "2026 max joint passes over programmes <=2000 (count)", s26,
     max(H$h26[grepl("^S(600|1000|2000)_F\\d+$", scenario_id), sum(who_joint_pass), by = scenario_id]$V1), "at most 1 of 2,000")
addv("E14b", "2026 max joint passes incl _sp <=2000 (count)", s26,
     max(H$h26[grepl("^S(600|1000|2000)_F", scenario_id), sum(who_joint_pass), by = scenario_id]$V1), "at most 1 of 2,000")
# pairing check: same draw -> same seed across histories
pk <- merge(unique(H$h26[, .(draw, seed)]), unique(H$h19[, .(draw, seed)]), by = "draw")
addv("E15", "draws whose seed differs between histories", "both", sum(pk$seed.x != pk$seed.y), "0 (paired)")
addv("E15b", "distinct seed values in 2026 file", s26, uniqueN(H$h26$seed), "?")

## ---- variant runs (simultaneous start unless *_j2019) ------------------------------------------
vr <- c(jcov_j000 = "scenarios_2026_jcov/j000", jcov_j050 = "scenarios_2026_jcov/j050", jcov_j090 = "scenarios_2026_jcov/j090",
        jcov19_j050 = "scenarios_2026_jcov/j2019_j050", jcov19_j090 = "scenarios_2026_jcov/j2019_j090",
        l060 = "scenarios_2026_linkage/l060", l080 = "scenarios_2026_linkage/l080", early = "scenarios_2026_stages/early",
        norbv = "scenarios_2026_regimen/norbv", rbv = "scenarios_2026_regimen/rbv", inflow = "scenarios_2026_inflow",
        rho010 = "scenarios_2026_gt3/rho010", rho050 = "scenarios_2026_gt3/rho050",
        quaye3470 = "scenarios_2026_quaye3470", share_cambodia = "scenarios_2026_share_cambodia",
        share_kajang = "scenarios_2026_share_kajang", total_unfitted = "scenarios_2026_total_unfitted",
        burden = "scenarios_2026_burden", relapse032 = "scenarios_2026_relapse032", relapse10 = "scenarios_2026_relapse10",
        psi088 = "scenarios_2026_postsvr/psi088", psi088_19 = "scenarios_2026_postsvr/psi088_j2019",
        psi100 = "scenarios_2026_postsvr/psi100", psi100_19 = "scenarios_2026_postsvr/psi100_j2019",
        phi050 = "scenarios_2026_postsvr/phi050", phi050_19 = "scenarios_2026_postsvr/phi050_j2019")
V <- list()
for (v in names(vr)) {
  V[[v]] <- d <- rd(f(vr[[v]])); s <- f(vr[[v]])
  add(paste0("V_", v, "_dI"), paste(v, "S1000 dI"), s, q3(contrast(d, 1000, "I")), "Table S12/S13")
  add(paste0("V_", v, "_dM"), paste(v, "S1000 dM"), s, q3(contrast(d, 1000, "M")), "Table S12/S13")
  add(paste0("V_", v, "_dC"), paste(v, "S1000 dC"), s, q3(contrast(d, 1000, "C")), "Table S12")
  addv(paste0("V_", v, "_SInfJ"), paste(v, "SInf joint %"), s, joint(d, "SInf"), "Table S12/S13")
  addv(paste0("V_", v, "_8k25J"), paste(v, "S8000_F25 joint %"), s, joint(d, "S8000_F25"), "Table S13")
  add(paste0("V_", v, "_SInfM"), paste(v, "SInf M"), s, q3(marg(d, "SInf", "M")), "psi088: 65.2 (63.8-65.5)")
  addv(paste0("V_", v, "_n"), paste(v, "n draws"), s, uniqueN(d$draw), "2,000 or 500")
  if (v %in% c("relapse10", "relapse032")) {
    add(paste0("V_", v, "_8k_dI"), paste(v, "S8000 dI"), s, q3(contrast(d, 8000, "I")), "-5.3 (-12.3 to -1.0)")
    add(paste0("V_", v, "_8k_dM"), paste(v, "S8000 dM"), s, q3(contrast(d, 8000, "M")), "0.3 (0.0-1.1)")
  }
  if (v == "quaye3470") addv("V_quaye_5k25J", "quaye S5000_F25 joint %", s, joint(d, "S5000_F25"), ">99%")
  if (v == "early") addv("V_early_SInfJ2", "early SInf joint", s, joint(d, "SInf"), "98%")
}
# interactions under reduced coverage: 2019 coverage-x minus 2026 coverage-x
add("G90", "Gamma acquisitions at 90% coverage", "jcov j2019_j090 - j090", q3(g(1000, "I", V$jcov19_j090, V$jcov_j090)), "14.6 (10.2-16.5)")
add("G50", "Gamma acquisitions at 50% coverage", "jcov j2019_j050 - j050", q3(g(1000, "I", V$jcov19_j050, V$jcov_j050)), "13.7 (9.0-15.6)")
# psi/phi histories
for (v in c("psi088", "psi100", "phi050")) {
  add(paste0("G_", v), paste("Gamma acquisitions", v), "postsvr", q3(g(1000, "I", V[[paste0(v, "_19")]], V[[v]])), "Table S13 (empty)")
}

## ---- cumulative paired outcomes -------------------------------------------------------------
po <- fread("docs/result/paired-outcomes.csv.gz")
addv("C00", "paired-outcomes rows / strategies", "docs/result/paired-outcomes.csv.gz", nrow(po), paste(uniqueN(po$scenario_id), "strategies"))
cc <- function(Q, col) { x <- po[scenario_id == paste0("S", Q, "_F25")][order(draw)]; y <- po[scenario_id == paste0("S", Q, "_F75")][order(draw)]
  stopifnot(identical(x$draw, y$draw)); x[[col]] - y[[col]] }
P <- "docs/result/paired-outcomes.csv.gz"
add("C01", "S1000 extra acquisitions 2026-30", P, q3(cc(1000, "new_infections_2026_2030")), "135 (95-183)")
add("C02", "S1000 liver deaths averted 2026-30", P, q3(-cc(1000, "liver_deaths_2026_2030")), "6 (4-7)")
add("C03", "S1000 extra cost S$m 2026-30", P, q3(cc(1000, "programme_cost_sgd_2026_2030") / 1e6), "8.5 (6.9-10.3)")
add("C04", "S8000 extra acquisitions 2026-30", P, q3(cc(8000, "new_infections_2026_2030")), "none")
add("C05", "S8000 liver deaths averted 2026-30", P, q3(-cc(8000, "liver_deaths_2026_2030")), "32 (18-50)")
add("C06", "S8000 extra cost S$m 2026-30", P, q3(cc(8000, "programme_cost_sgd_2026_2030") / 1e6), "14.7 (7.2-27.5)")
add("C07", "S1000 extra acquisitions 2026-50", P, q3(cc(1000, "new_infections_2026_2050")), "211 (128-362)")
add("C08", "S1000 liver deaths averted 2026-50", P, q3(-cc(1000, "liver_deaths_2026_2050")), "66 (48-88)")
add("C09", "S1000 extra cost 2026-50", P, q3(cc(1000, "programme_cost_sgd_2026_2050") / 1e6), "15.5 (10.9-21.9)")
add("C10", "S8000 liver deaths averted 2026-50", P, q3(-cc(8000, "liver_deaths_2026_2050")), "49 (22-105)")
add("C11", "S8000 extra cost 2026-50", P, q3(cc(8000, "programme_cost_sgd_2026_2050") / 1e6), "13.3 (9.1-21.4)")
# cost in paired-outcomes vs 2030 endpoint file (same quantity?)
mm <- merge(po[, .(draw, scenario_id, pc = programme_cost_sgd_2026_2030)], H$h26[, .(draw, scenario_id, C)], by = c("draw", "scenario_id"))
addv("C12", "max |paired-outcomes cost - 2030 draws cost| (S$)", "both", max(abs(mm$pc - mm$C * 1e6)), "0")

## ---- 2026 services (annual summaries) ------------------------------------------------------
sv <- function(h) fread(file.path("output", h, "scenario_annual_services_costs.csv"))
for (h in c("scenarios_2026", "scenarios_2026_j2019")) {
  d <- sv(h)
  for (st in c("F", "X")) for (sid in c("S8000_F75", "S8000_F25")) {
    r <- d[scenario_id == sid & year == 2026 & stratum == st]
    if (nrow(r)) {
      add(paste0("S8_", h, st, sid, "_elig"), paste(h, sid, st, "eligible 2026"), h, c(med = r$screening_eligible, lo = r$screening_eligible_lo, hi = r$screening_eligible_hi, n = NA), "Table S8")
      add(paste0("S8_", h, st, sid, "_chr"), paste(h, sid, st, "chronic 2026"), h, c(med = r$chronic_stock_start, lo = r$chronic_stock_start_lo, hi = r$chronic_stock_start_hi, n = NA), "Table S8")
      add(paste0("S8_", h, st, sid, "_starts"), paste(h, sid, st, "starts 2026"), h, c(med = r$treatment_starts, lo = r$treatment_starts_lo, hi = r$treatment_starts_hi, n = NA), "Table S8")
      add(paste0("S8_", h, st, sid, "_scr"), paste(h, sid, st, "screened 2026"), h, c(med = r$actual_screened, lo = r$actual_screened_lo, hi = r$actual_screened_hi, n = NA), "S8 note: 1,233 used")
      add(paste0("S8_", h, st, sid, "_quota"), paste(h, sid, st, "quota 2026"), h, c(med = r$screening_quota, lo = r$screening_quota_lo, hi = r$screening_quota_hi, n = NA), "")
    }
  }
}
out <- rbindlist(res)
fwrite(out, OUT)
cat("wrote", OUT, nrow(out), "rows\n")
