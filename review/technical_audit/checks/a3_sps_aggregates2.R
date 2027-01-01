# a3: further aggregate checks (cure-model plausibility, foreigners, non-consumption spells, screening flag)
suppressMessages({library(dplyr); library(lubridate)})
x <- read.csv("data/sps.csv")
scr <- trimws(x$Result.from.screening.exercise..Dec.2014.Feb2016.)
cat("screening values (trimmed):"); print(table(scr, useNA="ifany"))
x$cons_person <- ave(x$CONSUMPTION, x$IDENTIFER, FUN=max)
p <- x %>% group_by(IDENTIFER) %>% summarise(cons=max(CONSUMPTION), scr=first(trimws(Result.from.screening.exercise..Dec.2014.Feb2016.)), nat=first(NATIONALITY))
cat("kept persons screened (known result):", sum(p$cons==1 & p$scr!=""), "of", sum(p$cons==1), "\n")
d <- readRDS("output/cleaned_data.rds")
cat("cleaned persons by nationality:"); print(table(d %>% distinct(IDENTIFER, NATIONALITY) %>% pull(NATIONALITY)))
# cure-model check: Kaplan-Meier style share re-arrested by follow-up for release cohorts
rel <- d %>% arrange(IDENTIFER, start) %>% group_by(IDENTIFER) %>% mutate(nxt=lead(start)) %>% ungroup() %>%
  filter(!is.na(end), end < as.Date("2017-12-31")) %>%
  mutate(t = ifelse(is.na(nxt), as.numeric(as.Date("2017-12-31")-end), as.numeric(nxt-end))/365.25, ev = !is.na(nxt))
km <- function(t, e, at) { o <- order(t); t <- t[o]; e <- e[o]; n <- length(t); s <- 1
  for (i in seq_len(n)) { if (t[i] > at) break; if (e[i]) s <- s*(1-1/(n-i+1)) }; 1-s }
cat("\nKM cumulative re-arrest (all post-release intervals): 1y", round(km(rel$t,rel$ev,1),3), " 3y", round(km(rel$t,rel$ev,3),3),
    " 5y", round(km(rel$t,rel$ev,5),3), " 8y", round(km(rel$t,rel$ev,8),3), " 9.5y", round(km(rel$t,rel$ev,9.5),3), "\n")
cat("model (pi=0.724, lambda3 ~0.47): 1y", round(0.724*(1-exp(-0.47)),3), " 3y", round(0.724*(1-exp(-1.41)),3), " 5y", round(0.724*(1-exp(-2.35)),3), " 8y", round(0.724*(1-exp(-3.76)),3), "\n")
first <- rel %>% group_by(IDENTIFER) %>% slice(1) %>% ungroup()
cat("KM first observed release per person: 5y", round(km(first$t,first$ev,5),3), " 8y", round(km(first$t,first$ev,8),3), "\n")
loc <- rel %>% filter(NATIONALITY=="LOCAL"); fo <- rel %>% filter(NATIONALITY!="LOCAL")
cat("KM 5y locals", round(km(loc$t,loc$ev,5),3), " foreigners", round(km(fo$t,fo$ev,5),3), " n foreign intervals", nrow(fo), "\n")
cat("intervals per person (released people): mean", round(nrow(rel)/n_distinct(rel$IDENTIFER),2), "\n")
# share of in-custody time from spells containing no consumption offence is not recoverable after merge (CONSUMPTION dropped) -> report raw
k <- x[x$cons_person==1,]; k$adm <- as.Date(k$ADM_DT,"%Y/%m/%d"); k$rel <- as.Date(k$PERM_REL_DATE,"%Y/%m/%d")
dur <- as.numeric(pmin(k$rel, as.Date("2017-12-31"), na.rm=TRUE) - k$adm)
cat("raw kept records: share of custody days in non-consumption records:", round(sum(dur[k$CONSUMPTION==0],na.rm=T)/sum(dur,na.rm=T),3), "\n")
cat("DRC_IND share of kept records:", round(mean(k$DRC_IND==1),3), "\n")
# ages at first observed admission vs CNB new abuser ages
fa <- d %>% group_by(IDENTIFER) %>% slice(1) %>% ungroup()
cat("age group at first observed admission (cleaned):"); print(round(prop.table(table(fa$adm_age_grp)),3))
cat("CNB new abusers 2015 age shares:", round(c(257,644,292,94,21,1)/1309,3), "\n")
