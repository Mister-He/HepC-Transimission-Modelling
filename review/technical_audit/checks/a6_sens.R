root <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
q <- function(v) sprintf("%.1f (%.1f to %.1f)",100*median(v),100*quantile(v,.025),100*quantile(v,.975))
dirs <- c(main="output/scenarios_2026", j2019="output/scenarios_2026_j2019",
  j000="output/scenarios_2026_jcov/j000", j050="output/scenarios_2026_jcov/j050", j090="output/scenarios_2026_jcov/j090",
  j2019_j050="output/scenarios_2026_jcov/j2019_j050", j2019_j090="output/scenarios_2026_jcov/j2019_j090",
  psi088="output/scenarios_2026_postsvr/psi088", psi088_j2019="output/scenarios_2026_postsvr/psi088_j2019",
  psi100="output/scenarios_2026_postsvr/psi100", psi100_j2019="output/scenarios_2026_postsvr/psi100_j2019",
  phi050="output/scenarios_2026_postsvr/phi050", phi050_j2019="output/scenarios_2026_postsvr/phi050_j2019",
  linkage060="output/scenarios_2026_linkage/linkage060", stages="output/scenarios_2026_stages/early")
for (n in names(dirs)) { f <- file.path(root,dirs[n],"scenario_2030_draws.csv"); if (!file.exists(f)) { cat(n,"missing", f,"\n"); next }
  x <- read.csv(f); g <- function(id,col) x[x$scenario_id==id,col]
  if (!"S1000_F25" %in% x$scenario_id) { cat(n,"no S1000\n"); next }
  vf <- readLines(file.path(root,dirs[n],"draw_validity.txt"))
  cat(sprintf("%-13s n=%d dInc %s dMort %s | joint S8000_F25 %.1f%% SInf %.1f%% | %s\n", n, length(unique(x$draw)),
    q(g("S1000_F25","incidence_reduction")-g("S1000_F75","incidence_reduction")),
    q(g("S1000_F25","mortality_reduction")-g("S1000_F75","mortality_reduction")),
    100*mean(g("S8000_F25","who_joint_pass")),100*mean(g("SInf","who_joint_pass")), paste(grep("param|j_|linkage|stages",vf,value=TRUE),collapse="; ")))
}
