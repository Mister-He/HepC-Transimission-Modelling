root <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
p <- read.csv(file.path(root,"output/calibration/mcmc_reference/mcmc_draws.csv"))
th <- p[,paste0("theta",1:13)]
cat("posterior rows", nrow(p), " unique theta rows", nrow(unique(th)), "\n")
set.seed(20261005); ev <- sample.int(nrow(th), 2000)
set.seed(1); pool <- setdiff(seq_len(nrow(th)), ev); tr <- pool[sample.int(length(pool), 100)]
cat("row overlap", length(intersect(ev,tr)), "\n")
key <- apply(round(th,12),1,paste,collapse="|")
cat("training thetas identical to an evaluation theta:", sum(key[tr] %in% key[ev]), "of 100\n")
cat("eval duplicated thetas within eval:", sum(duplicated(key[ev])), "\n")
if ("chain" %in% names(p)) { cat("chains:", length(unique(p$chain)), "\n") }
print(names(p))
# adjacency: training rows within +-1 of an eval row (same chain, consecutive thinned samples)
cat("training rows adjacent (+-1) to an eval row:", sum((tr+1) %in% ev | (tr-1) %in% ev), "\n")
