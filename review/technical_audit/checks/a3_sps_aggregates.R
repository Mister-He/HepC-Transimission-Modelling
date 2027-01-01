# a3: aggregate-only checks of SPS records and preprocess.R choices (read-only; prints counts only)
suppressMessages({library(dplyr); library(lubridate)})
x <- read.csv("data/sps.csv")
x$adm <- as.Date(x$ADM_DT, "%Y/%m/%d"); x$rel <- as.Date(x$PERM_REL_DATE, "%Y/%m/%d")
hc <- x$Hep.C.Database..as.of.Dec.2017.
cat("HepC db exact values:", paste0("[", names(table(hc)), "]=", table(hc), collapse="; "), "\n")
cat("records", nrow(x), " persons", n_distinct(x$IDENTIFER), "\n")
cat("records with CONSUMPTION==1:", sum(x$CONSUMPTION==1), "; persons with any consumption:", n_distinct(x$IDENTIFER[x$CONSUMPTION==1]), "\n")
x$cons_person <- ave(x$CONSUMPTION, x$IDENTIFER, FUN=max)
k <- x[x$cons_person==1,]
cat("kept records", nrow(k), "; of which CONSUMPTION==0 (non-consumption spells kept):", sum(k$CONSUMPTION==0), "\n")
cat("\nAdmission year x release missing (kept records):\n")
print(table(adm_year=cut(year(k$adm), c(1999,2004,2007,2010,2013,2015,2017)), rel_missing=is.na(k$rel)))
cat("release dates after 2017-12-31 (treated as observed events):", sum(k$rel > as.Date("2017-12-31"), na.rm=TRUE), "\n")
cat("release before admission:", sum(k$rel < k$adm, na.rm=TRUE), "\n")
cat("YEAR_OF_BIRTH NA:", sum(is.na(k$YEAR_OF_BIRTH)), " range:", range(k$YEAR_OF_BIRTH, na.rm=TRUE), "\n")
# screening sample
scr <- x$Result.from.screening.exercise..Dec.2014.Feb2016.
cat("persons screened (any record with screening result):", n_distinct(x$IDENTIFER[scr!=""]), "\n")
per <- x %>% group_by(IDENTIFER) %>% summarise(screened=any(Result.from.screening.exercise..Dec.2014.Feb2016.!=""),
  first_adm=min(adm), cons=max(CONSUMPTION), nrec=n(), scr_vals=n_distinct(Result.from.screening.exercise..Dec.2014.Feb2016.))
cat("persons by screened x any consumption:\n"); print(table(screened=per$screened, cons=per$cons))
cat("persons with >1 distinct screening value across records:", sum(per$scr_vals>1), "\n")
cat("first admission year distribution of kept persons:\n"); print(table(cut(year(per$first_adm[per$cons==1]), c(1999,2004,2007,2010,2013,2015,2017))))
# was anyone in sample never in custody during Dec2014-Feb2016?
inwin <- x %>% mutate(ov = adm <= as.Date("2016-02-29") & (is.na(rel) | rel >= as.Date("2014-12-01"))) %>% group_by(IDENTIFER) %>% summarise(ov=any(ov), cons=max(CONSUMPTION))
cat("kept persons with a spell overlapping Dec2014-Feb2016:", sum(inwin$ov[inwin$cons==1]), "of", sum(inwin$cons==1), "\n")
# cleaned data
d <- readRDS("output/cleaned_data.rds")
cat("\ncleaned rows", nrow(d), " persons", n_distinct(d$IDENTIFER), " censored (end NA)", sum(is.na(d$end)), "\n")
cat("censored spells by admission year:\n"); print(table(cut(year(d$start[is.na(d$end)]), c(1999,2004,2007,2010,2013,2015,2017))))
cat("t_injail (days) of censored spells: summary\n"); print(summary(d$t_injail[is.na(d$end)]))
cat("observed release events with end > 2017-12-31:", sum(d$end > as.Date("2017-12-31"), na.rm=TRUE), "\n")
# HEPC_IND logic: Date_diagnosed long before admission => Negative
dd <- as.Date(d$Date_diagnosed, "%m/%d/%Y")
diff <- as.numeric(d$start - dd)
cat("rows with a diagnosis date:", sum(!is.na(dd)), "; diagnosed >90d BEFORE admission (coded Negative unless screen+):",
    sum(diff > 90 & d$Screening_result!="Positive", na.rm=TRUE), "; >90d AFTER:", sum(diff < -90 & d$Screening_result!="Positive", na.rm=TRUE), "\n")
# re-arrest intervals by era: share ending in re-arrest
by <- d %>% arrange(IDENTIFER, start) %>% group_by(IDENTIFER) %>% mutate(nxt = lead(start)) %>% ungroup() %>% filter(!is.na(end), end < as.Date("2017-12-31"))
by$era <- cut(year(by$end), c(1999,2007,2010,2013,2014,2015,2016,2017))
cat("\nreleases by year of release: share followed by a re-admission (by 2017-12-31)\n")
print(by %>% group_by(era) %>% summarise(n=n(), rearrested=mean(!is.na(nxt))))
# seroprevalence reconstructions (2015 snapshot)
te <- as.Date("2015-12-31")
h <- d %>% filter(start <= te, is.na(end) | end >= te)
s <- h %>% filter(Screening_result != "Not Known") %>% group_by(IDENTIFER) %>% slice(n()) %>% ungroup() %>%
  mutate(age15 = cut(2015 - YEAR_OF_BIRTH, c(0,20,30,40,50,60,Inf), right=FALSE), ageadm = adm_age_grp)
cat("\n2015 screened-in-custody: by age in 2015: HEPC_IND positive / n ; screening-only positive / n\n")
print(s %>% group_by(age15) %>% summarise(n=n(), pos_HEPC=sum(HEPC_IND=="Positive"), pos_screen=sum(Screening_result=="Positive"),
  prev_HEPC=round(mean(HEPC_IND=="Positive"),3), prev_screen=round(mean(Screening_result=="Positive"),3)))
cat("by age at admission:\n")
print(s %>% group_by(ageadm) %>% summarise(n=n(), pos_HEPC=sum(HEPC_IND=="Positive"), pos_screen=sum(Screening_result=="Positive")))
cat("overall screened all (raw file, persons):\n")
sp <- x %>% filter(scr!="") %>% group_by(IDENTIFER) %>% slice(1) %>% ungroup()
cat("persons", nrow(sp), " reactive incl borderline", sum(sp$Result.from.screening.exercise..Dec.2014.Feb2016. %in% c("Reactive","Borderline Reactive")),
    " of whom ever CONSUMPTION", sum(sp$cons_person==1), "\n")
cat("screened persons: share with any CONSUMPTION record:", round(mean(sp$cons_person==1),3), "\n")
