# a6: recompute paired allocation contrasts from saved per-draw endpoints (read-only)
root <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
rd <- function(d) { x <- read.csv(file.path(root, d, "scenario_2030_draws.csv")); x }
q <- function(v) sprintf("%.1f (%.1f to %.1f)", 100*median(v), 100*quantile(v,.025), 100*quantile(v,.975))
ctr <- function(x, a, b, col) { A <- x[x$scenario_id==a,]; B <- x[x$scenario_id==b,]
  stopifnot(identical(A$draw,B$draw)); A[[col]]-B[[col]] }
m <- rd("output/scenarios_2026"); j <- rd("output/scenarios_2026_j2019")
cat("n draws main", length(unique(m$draw)), "j2019", length(unique(j$draw)), "\n")
for (K in c(600,1000,2000,5000,8000)) {
  a <- sprintf("S%d_F25",K); b <- sprintf("S%d_F75",K)
  for (col in c("incidence_reduction","mortality_reduction")) {
    dm <- ctr(m,a,b,col); dj <- ctr(j,a,b,col)
    cat(K, col, " 2026:", q(dm), " 2019:", q(dj), " DiD(2019-2026):", q(dj-dm), "\n")
  }
  for (sfx in c("_sp")) { a2 <- paste0(a,sfx); b2 <- paste0(b,sfx)
    if (a2 %in% m$scenario_id) for (col in c("incidence_reduction","mortality_reduction"))
      cat(K, "spill", col, " 2026:", q(ctr(m,a2,b2,col)), " 2019:", q(ctr(j,a2,b2,col)), "\n") }
}
jp <- function(x) { a <- aggregate(who_joint_pass ~ scenario_id, x, mean); a }
pm <- jp(m); pj <- jp(j)
ids <- c("J_only","S1000_F25","S1000_F75","S2000_F25","S5000_F25","S5000_F50","S5000_F75","S8000_F25","S8000_F50","S8000_F75","S8000_F25_sp","S8000_F50_sp","S8000_F75_sp","S5000_F25_sp","S5000_F75_sp","SInf")
print(data.frame(id=ids, joint_2026=pm$who_joint_pass[match(ids,pm$scenario_id)], joint_2019=pj$who_joint_pass[match(ids,pj$scenario_id)]))
for (id in c("SInf","S8000_F25","S8000_F25_sp","S1000_F75","S1000_F25","J_only")) cat(id, "2026 inc", q(m$incidence_reduction[m$scenario_id==id]), "mort", q(m$mortality_reduction[m$scenario_id==id]), "| 2019 inc", q(j$incidence_reduction[j$scenario_id==id]), "mort", q(j$mortality_reduction[j$scenario_id==id]),"\n")
# same draw ordering across histories? compare J_only cost proxies are different; check seeds
cat("draw ids identical:", identical(sort(unique(m$draw)), sort(unique(j$draw))), "\n")
# MC SE of shares
p <- pm$who_joint_pass; cat("max MCSE (2000 draws):", round(100*max(sqrt(p*(1-p)/2000)),2), "\n")
# dominance by medians: count scenarios where SInf vs S8000_F25 joint pass share
cat("unique scenarios:", length(unique(m$scenario_id)), "\n")
print(table(sub("_.*","",unique(m$scenario_id))))
