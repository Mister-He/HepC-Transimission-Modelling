root <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
t <- read.csv(file.path(root,"output/tornado/tornado_results.csv"))
cat("runs:", length(unique(t$run)), "\n")
con <- function(K) { a <- t[t$scenario_id==sprintf("S%d_F25",K),]; b <- t[t$scenario_id==sprintf("S%d_F75",K),]
  m <- merge(a,b,by=c("run","input","side")); data.frame(run=m$run,input=m$input,side=m$side,
   dinc=100*(m$incidence_reduction.x-m$incidence_reduction.y), dmort=100*(m$mortality_reduction.x-m$mortality_reduction.y)) }
for (K in c(1000,8000)) { d <- con(K); b <- d[d$run=="base",]
  cat("\nK",K,"base dinc",round(b$dinc,2),"dmort",round(b$dmort,2),"\n")
  d$swing_inc <- d$dinc-b$dinc; d$swing_mort <- d$dmort-b$dmort
  w <- aggregate(cbind(abs(swing_inc),abs(swing_mort))~input,d[d$run!="base",],max)
  names(w)[2:3] <- c("max_abs_swing_inc","max_abs_swing_mort")
  print(head(w[order(-w$max_abs_swing_mort),],8),row.names=FALSE)
  print(head(w[order(-w$max_abs_swing_inc),],6),row.names=FALSE)
  cat("sign reversal of mortality contrast:", any(sign(d$dmort)!=sign(b$dmort)), " of incidence contrast:", any(sign(d$dinc)!=sign(b$dinc) & abs(d$dinc)>0.01),"\n")
}
f <- read.csv(file.path(root,"output/tornado/pass_flips.csv")); cat("\npass flips rows:",nrow(f),"\n"); print(table(f$input))
s <- t[t$scenario_id %in% c("SInf","S8000_F25") & t$input %in% c("base","psi_HCC","psi_DC","phi_CC_HCC","mu_HCC","p_HCC","pi_recid","smr"),c("run","scenario_id","incidence_reduction","mortality_reduction","who_joint_pass")]
s$incidence_reduction <- round(100*s$incidence_reduction,1); s$mortality_reduction <- round(100*s$mortality_reduction,1); print(s,row.names=FALSE)
