# a7_newclaims.R: checks claims added to the manuscript after the review snapshot (read-only)
suppressPackageStartupMessages(library(data.table))
rd <- function(p) fread(p, select=c("draw","scenario_id","incidence_reduction","mortality_reduction"))
for (h in c("scenarios_2026","scenarios_2026_j2019")) {
 d <- rd(file.path("output",h,"scenario_2030_draws.csv"))
 g <- function(s) d[scenario_id==s][order(draw)]
 dI5 <- 100*(g("S5000_F25")$incidence_reduction - g("S5000_F75")$incidence_reduction)
 cat(h, "S5000 draws with dI < -1:", sum(dI5 < -1), "\n")
 m <- function(a,b) median(100*(g(a)$mortality_reduction - g(b)$mortality_reduction))
 cat(h, "S2000 dM static", round(m("S2000_F25","S2000_F75"),2), " F25 vs F75_sp", round(m("S2000_F25","S2000_F75_sp"),2), " F25_sp vs F75_sp", round(m("S2000_F25_sp","S2000_F75_sp"),2), "\n")
 rem <- function(s) 1 - g(s)$incidence_reduction
 assign(paste0("rr_",h), rem("S1000_F25")/rem("S1000_F75"))
}
r <- rr_scenarios_2026_j2019 / rr_scenarios_2026
cat("ratio of ratios S1000:", round(quantile(r,c(.5,.025,.975)),2), "\n")
