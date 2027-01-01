# a6: allocation contrast scaled by the residual acquisitions/deaths under prison-only (floor-effect check)
root <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
q <- function(v) sprintf("%.1f (%.1f to %.1f)",100*median(v),100*quantile(v,.025),100*quantile(v,.975))
for (h in c("scenarios_2026","scenarios_2026_j2019","scenarios_2026_jcov/j2019_j050","scenarios_2026_jcov/j050")) {
 x <- read.csv(file.path(root,"output",h,"scenario_2030_draws.csv")); g <- function(id,c) x[x$scenario_id==id,c]
 for (K in c(600,1000,2000)) {
  for (c in c("incidence_reduction","mortality_reduction")) {
   d <- g(sprintf("S%d_F25",K),c)-g(sprintf("S%d_F75",K),c); res <- 1-g("J_only",c)
   cat(sprintf("%-28s K=%d %-20s contrast %s | residual under J_only %s | contrast/residual %s\n",h,K,c,q(d),q(res),q(d/res)))
 }}}
