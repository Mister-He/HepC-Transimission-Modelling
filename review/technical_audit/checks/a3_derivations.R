# a3: hand re-derivation of fixed inputs (no repo writes)
hk <- read.csv("data/pwid_share_hk2015.csv"); w <- sum(hk$sg_new_2015*hk$hk_share_injecting)
cat("HK-weighted injecting count", round(w,2), "/", sum(hk$sg_new_2015), "=", round(w/sum(hk$sg_new_2015),5), "\n")
cat("share sensitivity: heroin-only contribution", round(113*1880/4393,1), "; meth", round(1014*101/2116,1), "; nimetazepam", round(13*452/968,1), "\n")
b <- c(257,644,292,94,21,1); fa <- b*w/1309; cat("first arrests unrounded", round(fa,2), " total", round(sum(fa),2), " rounded", round(fa), "sum", sum(round(fa)), "\n")
cat("Teo log SD", round(log(17000/6500)/(2*qnorm(.975)),4), " lower-half", round(log(11000/6500)/qnorm(.975),4), " upper-half", round(log(17000/11000)/qnorm(.975),4), " geo-mean of CI", round(sqrt(6500*17000)), "\n")
cat("Quaye log SD", round(log(7830/1540)/(2*qnorm(.975)),6), "\n")
cat("SVR: NC", .78*.976+.22*.988, " DC+", .78*.87+.22*.92, " DC-", .78*.45+.22*.90, "\n")
cat("mu60+", (6.5*240493+10.4*182425+18.2*102631)/525549, "\n")
# probability-as-rate
for (p in c(.027,.039,.069,.13,.43)) cat(sprintf("p=%.3f hazard=%.5f; used-as-hazard annual prob=%.4f\n", p, -log(1-p), 1-exp(-p)))
# Thein 2008 stage-specific rates (F0-1,F1-2,F2-3,F3-4) -> collapsed single exponential
th <- c(0.117,0.085,0.120,0.116); cat("1/sum(1/rates) =", round(1/sum(1/th),4), "\n")
hypo <- function(t, r) { # P(sum of exponentials <= t), distinct rates
  s <- 0; for (i in seq_along(r)) { pr <- prod(r[-i]/(r[-i]-r[i])); s <- s + pr*exp(-r[i]*t) }; 1-s }
gt3 <- .78*1.36+.22
for (t in c(10,20,30)) cat(sprintf("t=%d y: P(cirrhosis) 4-stage Thein %.3f | model exp(0.027) %.3f | model with GT3 x%.3f %.3f | 4-stage with GT3 %.3f\n",
   t, hypo(t,th), 1-exp(-.027*t), gt3, 1-exp(-.027*gt3*t), hypo(t, th*gt3)))
# effective HCC from CC, ignoring background death
hh <- .069*(.78*1.93+.22); hd <- .039*gt3; cat("effective CC->HCC", round(hh,4), " CC->DC", round(hd,4), "\n")
H <- hh+hd; cat("5-y cumulative direct HCC from CC (competing DC only):", round(hh/H*(1-exp(-5*H)),3), "\n")
# SMR applied to young ages
cat("non-liver death rate, <20 and 20-29 with SMR 4.73:", 4.73*c(.0002,.00025), "\n")
# 60+ band residence
cat("mean residence 60+ (no liver disease, uninfected):", round(1/(4.73*0.0101386),1), "years\n")
# cost
cat("SOF/VEL USD", 2577*12, " SGD", 2577*12*1.3066, "; abstract 32325 USD ->", 32325*1.3066, "SGD\n")
