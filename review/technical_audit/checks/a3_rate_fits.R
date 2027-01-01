# a3: summarise the stored SPS rate fits and compare with setup.R values (read-only)
for (f in c("output/release_rate_fit.rds","output/rearrest_rate_fit.rds")) {
  x <- readRDS(f); cat("==", f, "\n"); print(as.data.frame(x[[1]]), digits=4)
  d <- x[[2]]; m <- matrix(d, ncol=dim(d)[3], dimnames=list(NULL, dimnames(d)[[3]]))
  ll <- m[, grep("^log_lambda", colnames(m))]
  cat("posterior mean exp(log_lambda):", signif(colMeans(exp(ll)),3), "\n")
  cat("2.5/97.5%:\n"); print(signif(apply(exp(ll),2,quantile,c(.025,.975)),3))
  if ("pi_raw" %in% colnames(m)) { p <- plogis(m[,"pi_raw"]); cat("pi mean", signif(mean(p),3), "CI", signif(quantile(p,c(.025,.975)),3), "\n") }
  cat("draw dims:", dim(d), "\n")
}
