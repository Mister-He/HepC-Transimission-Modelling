root <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
m <- read.csv(file.path(root,"output/scenarios_2026/scenario_2030_draws.csv"))
j <- read.csv(file.path(root,"output/scenarios_2026_j2019/scenario_2030_draws.csv"))
g <- function(x,id,col) x[x$scenario_id==id,col]
q3 <- function(v) sprintf("%.2f (%.2f to %.2f)",100*median(v),100*quantile(v,.025),100*quantile(v,.975))
for (x in list(m,j)) {
 cat("F25sp-F75sp mort", q3(g(x,"S8000_F25_sp","mortality_reduction")-g(x,"S8000_F75_sp","mortality_reduction")),"\n")
 cat("F25 - F75sp mort", q3(g(x,"S8000_F25","mortality_reduction")-g(x,"S8000_F75_sp","mortality_reduction")),"\n")
 cat("F25 - F25sp mort", q3(g(x,"S8000_F25","mortality_reduction")-g(x,"S8000_F25_sp","mortality_reduction")),"\n")
 cat("F25sp - F75 mort", q3(g(x,"S8000_F25_sp","mortality_reduction")-g(x,"S8000_F75","mortality_reduction")),"\n")
 cat("SInf - S8000_F25 mort", q3(g(x,"SInf","mortality_reduction")-g(x,"S8000_F25","mortality_reduction")),"\n")
 cat("SInf - S8000_F25_sp", q3(g(x,"SInf","mortality_reduction")-g(x,"S8000_F25_sp","mortality_reduction")),"\n")
 cat("S5000 F25sp-F75sp mort", q3(g(x,"S5000_F25_sp","mortality_reduction")-g(x,"S5000_F75_sp","mortality_reduction")), " inc ", q3(g(x,"S5000_F25_sp","incidence_reduction")-g(x,"S5000_F75_sp","incidence_reduction")),"\n")
 cat("S2000 F25sp-F75sp inc", q3(g(x,"S2000_F25_sp","incidence_reduction")-g(x,"S2000_F75_sp","incidence_reduction")),"\n")
}
a <- read.csv(file.path(root,"output/scenarios_2026/scenario_annual_services_costs.csv"))
s <- a[a$scenario_id %in% c("S8000_F75","S8000_F25","S2000_F75","S5000_F75","S2000_F50") ,c("scenario_id","year","stratum","screening_quota","screening_eligible","actual_screened","treatment_capacity","treatment_starts","chronic_stock_start")]
print(s[s$stratum!="J",], row.names=FALSE)
