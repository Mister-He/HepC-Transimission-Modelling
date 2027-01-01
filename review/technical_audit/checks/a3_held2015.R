# a3: 31 Dec 2015 custody counts (unique persons) with/without CURRENT_DRUG filter; aggregates only
x <- read.csv("data/sps.csv"); x$adm <- as.Date(x$ADM_DT,"%Y/%m/%d"); x$rel <- as.Date(x$PERM_REL_DATE,"%Y/%m/%d")
x$cp <- ave(x$CONSUMPTION, x$IDENTIFER, FUN=max); t <- as.Date("2015-12-31")
h <- x[x$cp==1 & x$adm<=t & (is.na(x$rel) | x$rel>=t),]
cat("ever-consumption persons in custody 31/12/2015 (raw records, unique IDs):", length(unique(h$IDENTIFER)), "\n")
cat("  restricted to CURRENT_DRUG==1 records:", length(unique(h$IDENTIFER[h$CURRENT_DRUG==1])), "\n")
cat("  restricted to CONSUMPTION==1 records:", length(unique(h$IDENTIFER[h$CONSUMPTION==1])), "\n")
cat("records with CURRENT_DRUG==0 among kept persons:", sum(x$cp==1 & x$CURRENT_DRUG==0), "of", sum(x$cp==1), "\n")
