root <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
for (n in c("psi088","psi100")) { x <- read.csv(file.path(root,"output/scenarios_2026_postsvr",n,"scenario_2030_draws.csv"))
 for (id in c("SInf","S8000_F25","J_only")) { v <- x$mortality_reduction[x$scenario_id==id]
  cat(n,id,"mort median",round(100*median(v),2),"q2.5",round(100*quantile(v,.025),2),"q97.5",round(100*quantile(v,.975),2),"P(>=.65)",mean(v>=.65),"P(inc>=.8)",mean(x$incidence_reduction[x$scenario_id==id]>=.8),"\n") }
 p <- readRDS(file.path(root,"output/scenarios_2026_postsvr",paste0(n,".rds"))); print(p) }
m <- read.csv(file.path(root,"output/scenarios_2026_postsvr/psi088/scenario_2030_draws.csv")); k <- read.csv(file.path(root,"output/scenarios_2026_postsvr/psi100/scenario_2030_draws.csv"))
a <- m[m$scenario_id=="SInf",]; b <- k[k$scenario_id=="SInf",]; d <- b$mortality_reduction-a$mortality_reduction
cat("paired psi100 - psi088 SInf mortality reduction: min",min(d),"median",median(d),"max",max(d)," share >0:",mean(d>0),"\n")
