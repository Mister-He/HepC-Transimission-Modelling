# 16 — Adversarial technical defence questions

"Answered?" gives whether the repository currently provides a convincing answer: Yes, Partly or No.

## Model structure

| # | Question | Why it matters | Answered? | Evidence needed |
|---|---|---|---|---|
| Q1 | Why can people stop injecting only by being imprisoned? What share of Singapore PWID are never imprisoned? | Determines whether prison treatment reaches everyone by construction (STR-02) | No | Cessation hazard from the literature; refit E1 |
| Q2 | X is "never re-imprisoned". Why is that permanent cessation, when it includes deportation, death and undetected injecting? | X's non-transmission produces the trade-off (STR-01, PAR-04) | Partly (relapse refits) | π refits excluding foreigners and deaths (E5) |
| Q3 | Why is the 2015 population an untreated 150-year equilibrium with constant entry, when Singapore's heroin-era cohort is older and larger? | Baseline for every WHO ratio (STR-05) | Partly (acknowledged) | Back-cast entry |
| Q4 | A <20 band with 10-year dwell and an absorbing 60+ band with 60–74 mortality: how much of X is artefact? | X is 84% of the fitted community (STR-04) | No | Ageing 1/width; 75+ mortality |
| Q5 | Courses are capped by expected diagnoses but given to any chronic person in the stratum. Why is that not test-then-treat? | Inflates programme yield (STR-07) | No | Diagnosed flag or screened-share scaling |

## Mathematics and parameters

| # | Question | Why | Answered? | Evidence |
|---|---|---|---|---|
| Q6 | Your NC→CC rate gives 24% cirrhosis 10 years after infection. Thein gives 2–5%. Which do you defend? | Liver deaths (MAT-08/PAR-01) | No | Re-derived rate; refit |
| Q7 | Why are annual probabilities of death and progression used as hazards? | μ_HCC understated by 23% (PAR-03) | Partly (SI admits it) | Convert |
| Q8 | GT3 × 1.93 on a Japanese GT1b-dominant HCC base gives 0.119/yr from CC. Is that double counting? | HCC burden (PAR-02) | No | Source-consistent base rate |
| Q9 | ψ_DC: the cited source reports no association. Why apply a reduction? | X mortality benefit (MS-05) | No | Source or ψ_DC = 1 run |

## Inference and identifiability

| # | Question | Why | Answered? | Evidence |
|---|---|---|---|---|
| Q10 | 13 parameters, about 9 informative data points. Which parameters does the data identify? | Credibility of posterior (IDN-*) | Partly (05 computed it; not in SI) | Report contraction and correlation in SI |
| Q11 | c's posterior is its prior, yet it moves the headline contrast by 5 points. Why is that prior right? | IDN-01 | No | Prior sensitivity (E7) |
| Q12 | The model cannot match both 11,000 and 108 first arrests. Why should the compromise set by assumed dispersions be the scale? | IDN-02 | Partly (disclosed misfit) | Dispersion sensitivity; structural fix |
| Q13 | The contact multipliers imply a 140-fold FOI gradient between <20 and 30–39. Is this biology or compensation? | Where prevention happens (IDN-03) | No | Refit with rebuilt <20 target (E3) |
| Q14 | Can the stored seroprevalence targets be regenerated from the data you hold? | DAT-02 | No | Rebuild; refit |
| Q15 | Prevalence among all screened detainees is fitted to injectors only. What is the injecting share among detainees? | DAT-01 | No | Route variable or scenario range |

## Computation and reproducibility

| # | Question | Why | Answered? | Evidence |
|---|---|---|---|---|
| Q16 | Is the integrator accurate enough? | Numerical artefacts | **Yes** (07: 1e-5; lsoda agreement) | — |
| Q17 | Which code produced the posterior? The SI cites 07c66bd, the run recorded acb4c0c-era files | XA-07 | No | Cite revision and hashes; track batch scripts |
| Q18 | Why has CI failed on every push since 19 Dec? | REP-02 | No | Green CI |
| Q19 | Can a Docker image built from this repo contain record-level prison data? | REP-01 | Partly (uncommitted fix) | Committed .dockerignore; image listing |

## Validation, decisions and economics

| # | Question | Why | Answered? | Evidence |
|---|---|---|---|---|
| Q20 | What has the model predicted that it was not fitted to? | Predictive validity | No | Any held-out quantity (e.g., later prison screening years) |
| Q21 | "98% of projections" holds 13 parameters uncertain and ψ_HCC fixed. What is it with ψ_HCC uncertain? | UNC-01 | No | PSA (E6) |
| Q22 | Why report static F25/F75 rules when your own two-phase and greedy rules dominate them? | ECO-05 | No | Report families and frontier |
| Q23 | 13.3 points of narrowing, or 39% vs 37% of residual? Which is the estimand? | SCN-03 | No | Report both; justify |
| Q24 | Why does ψ_HCC = 1.0 give a larger 2030 decline than 0.88 in every draw? | UNC-03 | No | Cumulative endpoint |
| Q25 | Costs without downstream care or QALYs: in what sense is any rule "cost-effective"? | ECO-02 | Partly (manuscript avoids ICERs; code computes them) | Label as budget impact |
| Q26 | How would a programme identify and invite people who have stopped injecting, and what would that cost? | SCN-06 | Partly (acknowledged) | Recall-arm scenario |
