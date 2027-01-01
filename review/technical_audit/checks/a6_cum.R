S <- "/private/tmp/claude-503/s/233213874556/scratchpad"
q <- function(v,s=1,d=0) sprintf(paste0("%.",d,"f (%.",d,"f to %.",d,"f)"),s*median(v),s*quantile(v,.025),s*quantile(v,.975))
for (h in c("scenarios_2026","scenarios_2026_j2019")) { x <- read.csv(file.path(S,paste0("a6_cum_",h,".csv")))
 for (K in c(1000,8000)) { a <- x[x$scenario_id==sprintf("S%d_F25",K),]; b <- x[x$scenario_id==sprintf("S%d_F75",K),]; stopifnot(identical(a$draw,b$draw))
  cat(h,K,"2030: extra acq",q(a$new_infections_2026_2030-b$new_infections_2026_2030)," deaths averted",q(b$liver_deaths_2026_2030-a$liver_deaths_2026_2030),
      " extra cost S$m",q(a$programme_cost_sgd_2026_2030-b$programme_cost_sgd_2026_2030,1e-6,1),"\n")
  cat(h,K,"2050: extra acq",q(a$new_infections_2026_2050-b$new_infections_2026_2050)," deaths averted",q(b$liver_deaths_2026_2050-a$liver_deaths_2026_2050),
      " extra cost S$m",q(a$programme_cost_sgd_2026_2050-b$programme_cost_sgd_2026_2050,1e-6,1),"\n")
  r <- (a$programme_cost_sgd_2026_2050-b$programme_cost_sgd_2026_2050)/(b$liver_deaths_2026_2050-a$liver_deaths_2026_2050)
  cat("   implied undiscounted-event ratio S$ per liver death averted 2050 (F25 vs F75):",q(r,1e-3,0),"k\n")
 } }
