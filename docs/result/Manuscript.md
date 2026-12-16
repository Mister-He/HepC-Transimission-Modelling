---
title: "How allocating hepatitis C screening after prison release affects infections and liver deaths in Singapore"
subtitle: "An age-structured modelling study"
---

**Research article · Draft for author review**

# Abstract

Hepatitis C virus (HCV) disproportionately affects people who inject drugs (PWID). Incarceration provides an opportunity for screening and treating individuals with chronic HCV infection in correctional facilities. Upon release, both those who resume injecting and those who stop may require treatment. We examined how the allocation of community screening appointments between these groups affects progress towards hepatitis C elimination in Singapore.

We developed a dynamic, age-structured compartmental model capturing HCV transmission, liver disease progression and incarceration cycles. We used Singapore Prison Service records, drug arrest statistics and a community survey to estimate model parameters. We compared 17 screening and treatment strategies across 2,000 posterior draws. Community screening began in 2026. We assumed near-universal annual treatment initiation in prison in the absence of competing events, beginning in either 2026 or 2019.

With no treatment before 2026, reallocating 4,000 of 8,000 annual appointments from people still injecting to people assumed to have stopped permanently resulted in a projected 43 fewer liver deaths (95% uncertainty interval [UI] 35–53), 804 more HCV acquisitions including reinfections (637–1,030) and S$77.3 million more in discounted programme spending (64.4–91.5 million) through 2030. The reallocation reduced the projected decline in annual acquisitions by 14.2 percentage points and increased the decline in annual liver deaths by 10.8 points. With prison treatment from 2019, these differences were 3.8 and 8.9 points. Prison treatment alone reduced annual acquisitions by 51.5% and 85.0%, respectively, relative to 2015.

Under both treatment histories, allocating more appointments to people who had stopped injecting prevented more liver deaths at the cost of more new infections. The estimates depend on how closely re-arrest reflects resumption of injecting, the definition of a positive prison screen, the rates of liver disease progression and the number of people who had stopped injecting.

**Keywords**  Hepatitis C, elimination, people who inject drugs, prison health, screening, Singapore

# Author summary

Treating hepatitis C can prevent liver disease years after a person stops injecting drugs. For people who continue injecting, treatment can also prevent transmission through shared equipment. How should a service divide limited screening appointments between these groups?

We compared two programmes in Singapore. One offered 6,000 of 8,000 annual screening appointments to people who continued injecting after prison release. The other offered 6,000 to people who had stopped. When prison and community treatment both began in 2026, we projected 43 fewer liver deaths and 804 more infections over five years with the second programme. It also cost about S$77 million more. When prison treatment began seven years earlier, the difference in new infections in 2030 was smaller.

Our model assumed that people who stopped injecting would never resume. A service cannot know this when it books an appointment. Recording recent injecting, previous treatment and the severity of liver disease at attendance would help services assess whom they reach and what care people need.

# Introduction

People who inject drugs (PWID) are at particularly high risk of hepatitis C virus (HCV) infection through sharing injecting equipment. Globally, people aged 15–64 years who had injected in the preceding year accounted for an estimated 8.5% (95% uncertainty interval [UI] 4.6–13.1) of people living with viraemic HCV infection in 2015 [@grebely2019]. In Singapore, Chaillon and colleagues reported that most people living with HCV had a history of injecting drugs [@chaillon2021]. This broader population includes people who stopped injecting years earlier and remain at risk of cirrhosis and hepatocellular carcinoma (HCC) [@vandermeer2012; @morgan2013; @pageaux2022].

Although HCV infection is curable with direct-acting antiviral (DAA) therapy, access to diagnosis and treatment remains a challenge. In Singapore, successive prison stays create repeated points of contact with the healthcare system, providing opportunities for screening and treatment. When Singapore expanded access to DAAs in prison in 2019, one hospital treated 681 patients in that year compared with 320 during 2013–2018. Sustained virological response increased from 83.8% to 98.2% by intention to treat and from 92.1% to 99.1% per protocol [@prison2021]. A correctional health review estimated that around 2,000 people had been treated and achieved sustained response since 2019 [@kumar2025]. Neither report provides annual national coverage.

After release, community programmes such as Educate, Test, Treat! connect halfway house residents with hospital care [@moh2025ett]. In a Singapore pilot study, 107 of 351 halfway house residents screened positive for HCV antibodies [@hsiang2022]. For people who resume injecting, treatment can interrupt transmission as well as reduce the risk of liver disease. For those who stop, the consequences of an infection acquired before incarceration may emerge many years after release.

Earlier Singapore modelling examined how prioritising treatment by injecting status or cirrhosis affects the number of courses needed for elimination [@chaillon2021]. A subsequent preprint by Park and colleagues modelled treatment in prison and the community using nine age groups and eight infection states [@park2025]. It described 5,086 people screened during 2014–2016. Our study used a year-end cohort with 3,367 known screening results from an overlapping period of surveillance. Individual overlap remains unknown.

We examined how allocating a fixed number of screening appointments between people who resumed injecting after release and those who stopped affected HCV transmission, liver-related mortality and programme costs in Singapore. We also assessed how these outcomes depended on when treatment began in prison.

# Methods

We developed a deterministic age-structured compartmental model to simulate HCV transmission and disease progression among people who have injected drugs in Singapore. As shown in Fig 1, the model comprised three components representing incarceration dynamics, HCV transmission and liver disease progression. Each compartment was stratified into six age groups (under 20, 20–29, 30–39, 40–49, 50–59 and 60 years or older), with ageing explicitly modelled to allow transitions into successive age groups over time. We adjusted age-specific baseline mortality from the Singapore Department of Statistics for excess mortality among people who use drugs and for viraemia [@singstat_m810141; @singstat_m810011; @vansanten2014; @lee2012].

All individuals entered the model as uninfected, non-cirrhotic PWID who had never been incarcerated (D). Upon incarceration, they entered J, where we assumed that injecting ceased. Upon release, individuals either resumed injecting (F) and could return to prison, or stopped injecting permanently (X). We assumed that 72.4% resumed injecting at each release, irrespective of age. This proportion was estimated from susceptibility to re-arrest as the prison records did not measure injecting behaviour after release. Only individuals in D and F could acquire or transmit HCV through sharing injecting equipment (Fig 1A).

Individuals were further stratified by HCV infection status and stage of liver disease. Susceptible individuals ($u$) who acquired HCV entered the acute stage ($a$). After a mean of 180 days, they either spontaneously cleared the infection (26%) and entered the recovered state ($r$), remaining antibody positive, or progressed to chronic infection ($c$) [@micallef2006; @fasano2024]. An individual infected before incarceration could therefore develop chronic infection in prison and leave prison with established liver disease. At admission and release, individuals retained their HCV status and liver stage and continued any treatment ($t$) in progress (Fig 1B–C).

We modelled four stages of liver disease, comprising no cirrhosis (NC), compensated cirrhosis (CC), decompensated cirrhosis (DC) and HCC. Individuals with untreated chronic infection could progress from NC to CC and subsequently to DC or directly to HCC. HCC could also develop following decompensation. We used published annual progression probabilities as numerical hazards and adjusted them for an assumed genotype 3 prevalence of 78% [@lim2018; @zhao2019; @kanwal2014]. We examined alternative values of 10% and 50% in sensitivity analyses. We applied excess liver mortality in DC and HCC. The four incarceration and injecting groups, five HCV states, four liver stages and six age groups yielded 480 compartments. Section S2 of S1 Supplementary Information gives the equations and quantifies the effect of using annual probabilities as hazards.

![People move through prison and the community while retaining their HCV state and liver stage. Only D and F contribute to transmission.](docs/result/model.png){width=100%}

**Fig 1. Simplified model schematic for incarceration dynamics, HCV transmission and liver disease progression.** Each individual occupies one state in each panel. A person with compensated cirrhosis who starts treatment in prison may complete treatment after release (A, J to F or X). Successful treatment moves that individual from treatment to recovery (B) with compensated cirrhosis (C). Reinfection is possible in F, while liver complications remain possible in both F and X. Age-specific entry, ageing and background mortality are omitted.

For individuals in D and F, the annual hazard of first infection or reinfection in age group $i$ was

$$
\gamma_i(t)=q e^{\theta_i}\sum_{j=1}^6 C_{ij}\frac{A_j(t)+B_j(t)}{N_j(t)}.
$$

Here $N_j$ denotes the number of individuals currently injecting in age group $j$, of whom $A_j$ had acute infection and $B_j$ had untreated chronic infection. We used the directional sharing matrix $C_{ij}$ to describe contacts between individuals in age group $i$ and partners in age group $j$. We scaled the frequency of sharing by an infection estimate per event $q$ and estimated an age-specific multiplier $e^{\theta_i}$ for effective exposure [@smith2018; @boelen2014]. Individuals ceased to contribute to transmission on starting treatment and became infectious again if treatment failed.

We estimated age-specific release and re-arrest rates from Singapore Prison Service records of 33,557 stays among 20,720 individuals admitted during 2000–2017. For individuals ever incarcerated for drug consumption, we included all stays irrespective of the reason for admission. We counted recorded end dates as releases, including dates after 2017, and censored stays with missing end dates on 31 December 2017. Of 8,725 cohort members in custody at the end of 2015, 3,367 had a known HCV screening result. We used this subset to audit the age-specific antibody proportions used for calibration (Tables A and B in S1 Supplementary Information).

We calibrated the model within a Bayesian framework using Markov chain Monte Carlo. For each parameter set we ran the compartmental model to equilibrium without treatment, taking 2015 as the reference year. We estimated six age-specific exposure multipliers, six entry multipliers and a common ratio of first imprisonment to re-arrest rates. Calibration targets comprised six prison HCV antibody proportions, six age-specific proxies for first imprisonment derived from drug arrest statistics and an estimate of 11,000 PWID (95% credible interval 6,500–17,000) from a 2017 Singapore survey [@singstat_drug; @singstat_m891521; @teo2019]. We applied the survey estimate to D and F combined and compared replicated observations with each target. Section S3 describes the posterior predictive checks and an alternative calibration including X.

The modelled interventions included screening and treating individuals with chronic HCV infection using the pan-genotypic DAAs sofosbuvir and velpatasvir. Treatment lasted a mean of 12 weeks. We held liver stage fixed during acute infection and treatment. Individuals who achieved sustained virological response entered the recovered state and remained susceptible to reinfection if they resumed injecting. Following recovery, individuals without cirrhosis had no further disease progression while they remained uninfected. Those with CC progressed to DC or HCC at reduced rates, and those with DC or HCC had improved survival [@pageaux2022; @dang2020]. We varied treatment response by liver stage and examined alternative regimens with and without ribavirin for advanced disease (Table D and Section S8.2). Individuals could start another course after treatment failure or reinfection.

We compared 17 strategies under two hypothetical histories in which prison treatment began in either 2019 or 2026. Within each history, all strategies shared the same population on 1 January 2026, when community screening began. We compared prison treatment alone, annual screening of everyone eligible after release and 15 programmes allocating 25%, 50% or 75% of 600, 1,000, 2,000, 5,000 or 8,000 annual appointments to F and the remainder to X. The smallest capacity reflected a one-year screening goal announced for Educate, Test, Treat! [@moh2025ett]. Eligibility in F and X was independent of time since release. In the absence of competing events, annual treatment initiation probabilities were 99.995% in J and 99% in F and X while capacity remained. Individuals in D received no treatment.

For a group with $N$ individuals off treatment at the beginning of the year, $B$ eligible for treatment of chronic infection and $Q$ appointments, we counted $\min(Q,N)$ screening encounters. Each encounter included an antibody test followed by an RNA test for those expected to test positive. The number of treatment starts available was $\eta\min(Q,N)B/N$ for $N>0$ and zero otherwise. We assumed $\eta=1$ and examined 0.8 and 0.6 in sensitivity analyses. People entering later in the year or requiring retreatment could take an available place. The model counted encounters and courses without linking individual tests to treatment starts or identifying unique attendees.

We assessed progress towards elimination by comparing reductions in annual HCV acquisitions, including reinfections, and deaths from DC and HCC between 2015 and 2030 with illustrative benchmarks of 80% and 65%, respectively [@who2021interim; @who2023validation]. We counted acquisitions before spontaneous clearance, whereas the WHO indicator measures incident chronic infection [@whoindicator]. The benchmarks apply to the modelled population and cannot establish national elimination. We estimated programme spending on tests, pretreatment consultations and antiviral courses in Singapore dollars (S$), discounted at 3% annually to 2026 [@wong2019; @nhg_dsc; @parkway_rna]. We excluded earlier spending, outreach, navigation, downstream treatment costs and savings. We did not discount health outcomes.

We used 4,000 posterior draws to describe the 2015 population and propagated 2,000 draws through the alternative intervention scenarios. For each draw within each treatment history, we subtracted outcomes with 75% of appointments allocated to F from those with 25% allocated to F. We summarised these paired differences using posterior medians and central 95% UIs reflecting uncertainty in the 13 fitted parameters. Both histories provided annual outcomes in 2030 and cumulative spending over 2026–2030. Given the slow progression of HCV-related liver disease, we also examined cumulative acquisitions and liver deaths through 2030 and 2050 for the simultaneous start, the only history with these outcomes available.

# Results

We estimated that 59,599 people (95% UI 53,968–69,269) in Singapore had a history of injecting drug use in 2015. This total included 7,332 (6,513–8,610) currently injecting in the community, 8,768 (8,000–10,110) in prison and 43,510 (39,167–50,744) who had stopped after release. No direct observation constrained the last group. The prison cohort included 8,725 people in custody at year end. Its eligibility criteria differed from those of the model.

The stored prison proportions imply 1,170 positives when applied to year-end screening denominators. The audit counted 1,165 using a composite indicator and 1,156 using screening results alone. Below age 20, the stored proportion was 12.75% compared with 5.88% using either audited definition. The fitted first-imprisonment counts exceeded the administrative proxies in every age band, with all four proxies from age 30 onwards below the fitted 95% intervals (Fig 2).

![Observed targets compared with model means and replicated observations.](docs/result/calibration-check.png){width=99%}

**Fig 2. Calibration discrepancies in the archived model.** Diamonds show targets, pale bars show 95% intervals for replicated observations and dark points and lines show fitted medians and 95% intervals. The survey credible interval was 6,500–17,000. The lognormal observation model centred at 11,000 would instead give 6,801–17,791. Panel C uses observations replicated around the fitted population.

When prison treatment and community screening both began in 2026, reallocating 4,000 of 8,000 annual appointments from individuals who resumed injecting after release (F) to those who stopped (X) resulted in 43 fewer projected liver deaths, 804 more HCV acquisitions and S$77.3 million in additional programme spending over five years (Table 1). Both programmes could offer up to 40,000 screening encounters over the five years.

**Table 1. Paired cumulative effects of shifting the allocation for people still injecting from 75% to 25%, with both services starting in 2026.**

<!-- paired -->

| Annual slots | Through | More acquisitions | Fewer liver deaths | Extra cost (S$ million) |
| :--------------- | -------------- | ----------------------- | ----------------------- | ------------------------- |
| 8,000 | 2030 | 804 (637–1,030) | 43 (35–53) | 77.3 (64.4–91.5) |
| 8,000 | 2050 | 945 (724–1,328) | 401 (327–494) | 98.3 (80.4–120.9) |
| 600 | 2030 | 129 (113–145) | 2 (2–3) | 5.0 (3.9–6.1) |
| 600 | 2050 | 459 (341–732) | 68 (55–83) | 24.6 (20.1–29.9) |

<!-- /paired -->

Figures are medians (95% UIs) across 2,000 matched draws. The change transfers 4,000 appointments annually at the larger ceiling and 300 at the smaller ceiling. All cumulative periods start in 2026. The cost difference includes prison and community care.

Starting prison treatment in 2019 instead of 2026 increased the projected reduction in annual acquisitions with prison treatment alone from 51.5% to 85.0% by 2030. The corresponding reductions in liver deaths were 22.1% and 40.8%. Five of 15 capped allocations reached the acquisition benchmark at the median with the simultaneous start, compared with all 15 with the earlier start. No capped allocation reached the mortality benchmark at the median under either history.

**Table 2. Paired changes in 2030 reductions and five-year spending by prison treatment history.**

<!-- histories -->

| Prison start | Annual slots | Loss in acquisition reduction | Gain in mortality reduction | Extra cost (S$ million) |
| :-------------- | -------------- | ----------------------- | ----------------------- | -------------------------- |
| 2026 | 8,000 | 14.2 (10.8–20.9) | 10.8 (9.4–11.9) | 77.3 (64.4–91.5) |
| 2026 | 600 | 6.4 (5.5–7.2) | 0.7 (0.6–0.8) | 5.0 (3.9–6.1) |
| 2019 | 8,000 | 3.8 (2.5–8.3) | 8.9 (7.9–9.6) | 51.1 (42.2–61.0) |
| 2019 | 600 | 2.2 (1.6–3.6) | 0.8 (0.7–0.9) | 4.7 (3.9–5.7) |

<!-- /histories -->

The comparison follows Table 1. The first two outcomes describe how much smaller the acquisition reduction and how much larger the mortality reduction became, in percentage points. Both directions held in all 2,000 pairs for each row. Spending covers 2026–2030 only.

With both programmes starting in 2026 and 75% of 8,000 appointments allocated to F, we projected 2 acquisitions and 104 liver deaths in 2030, compared with 78 acquisitions and 87 deaths when 25% went to F (Fig 3). At the latter allocation, 1,895 of 2,000 draws reached the acquisition benchmark. Earlier prison treatment narrowed the difference in acquisition reductions from 14.2 to 3.8 percentage points. The gain in mortality reduction remained substantial at 8.9 points (Table 2).

The two groups differed in size and prevalence of chronic HCV infection. In the absence of prior treatment, an estimated 2,134 of 6,318 people eligible in F and 5,894 of 43,683 in X had chronic infection at the start of 2026. With earlier prison treatment, these counts were 409 of 6,413 and 4,230 of 43,802, respectively. Six thousand appointments could cover about 95% of F or 14% of X in the first experiment, using the median group sizes. Disease stage by eligibility group was unavailable in the saved summaries.

At 75% for F, the simultaneous start yielded 2,010 community treatment starts in F and 270 in X in 2026. At 25% for F the counts were 673 and 811. The latter allocation generated fewer starts in the first year but more over five years (4,367 versus 3,414). Tables F2 and H in S1 Supplementary Information report activity by setting.

At 600 appointments the shift towards X resulted in two fewer projected deaths and 129 more acquisitions through 2030 under the simultaneous start. At 8,000 appointments with 25% for F, scaling available starts to 60% lowered the median mortality reduction from 44.0% to 36.6%. With treatment restricted to early liver disease, even screening everyone eligible reduced deaths by only 59.4% (95% UI 59.0–59.7). The direction of the allocation trade-off persisted across all 13 specifications examined, which shared the same assumptions about cessation and resumption (Table K1 in S1 Supplementary Information).

![Reductions in annual acquisitions and liver deaths for the three allocations at each capacity.](output/scenarios_2026/paper_fig3_allocation.png){width=99%}

**Fig 3. Allocation and projected outcomes in 2030 with treatment from 2026.** Each line joins three tested allocations at one capacity. F denotes people still injecting after release. Incidence denotes acquisitions. Points show medians and error bars show central 95% UIs. Small horizontal offsets separate overlapping points. Reference lines indicate prison treatment alone, unrestricted screening and the study benchmarks.

The effect of treatment on liver mortality became more pronounced with longer follow-up (Fig 4). From a 2015 baseline of 529 annual acquisitions (454–628) and 157 liver deaths (130–191), prison treatment alone beginning in 2026 averted 120 liver deaths (103–144) by 2030 and 1,651 (1,397–1,983) by 2050 relative to no treatment. Reallocating 4,000 annual appointments towards X averted 43 additional deaths by 2030 and 401 by 2050 (Table 1).

![Annual events as a percentage of the 2015 counts with prison treatment from 2026.](output/scenarios_2026/long_horizon_trajectories.png){width=99%}

**Fig 4. Annual acquisitions and liver deaths through 2050.** Curves and bands show medians and 95% UIs for the simultaneous start. Horizontal lines mark 20% and 35% of baseline events. The earlier-start archive ends in 2030.

The five-year budgets for 8,000 appointments with 75% and 25% for F were S$255.8 million and S$332.7 million with the simultaneous start and S$59.9 million and S$111.2 million with the earlier start. The difference between histories excludes all spending before 2026. S1 Supplementary Information reports first-year resource use and the risk of exceeding illustrative budget limits.

# Discussion

Under both prison treatment histories, prioritising individuals who resumed injecting after release prevented more HCV infections, whereas extending screening to those who had stopped prevented more liver deaths at greater cost. When both services began in 2026, the programme that prevented more deaths over five years started fewer community treatment courses in its first year. Using first-year treatment uptake alone to evaluate these programmes would therefore favour the opposite allocation.

The model assigned different risks to the groups at release. Once a person entered X they could no longer acquire or transmit HCV, but their existing infection could progress. Holding appointments for F fixed therefore leaves transmission unchanged when more appointments go to X. The size of the mortality gain depends on disease stage, survival after cure and how many people remain reachable. A person who reports no recent injecting may later resume. This would give their treatment an additional prevention benefit that our model excludes.

In a larger online survey of 2,802 respondents, Quaye, Teo and colleagues estimated 3,470 PWID in Singapore in 2019 (95% credible interval 1,540–7,830), compared with 11,000 in the 2017 pilot [@quaye2023; @teo2019]. Our estimate of 7,332 lies within both credible intervals, near the upper end of the later one, although recruitment differences and possible undercounting in custody limit the comparison.

Chaillon and colleagues projected 148 incident infections (87–284) in 2019 [@chaillon2021]. Their model applied the survey estimate to people with an injecting history and assumed declining injecting. We assigned it to people currently injecting in the community and held entry constant, yielding about 529 annual acquisitions without treatment. Both are model estimates. An exploratory fit including people who had stopped in the community total and adding prison count targets predicted 43,720 community members against 11,000. This poor fit makes the size of the group eligible after cessation an important uncertainty for service planning.

Treatment was available in Singapore before either hypothetical start [@prison2021]. The simultaneous start generated 3,189 prison courses in 2026 under prison treatment alone. The 681 patients treated at one hospital in 2019 represent a different year, catchment and counting unit. Reconstructing annual starts, repeat courses and prior cures across providers would narrow uncertainty about the population still requiring treatment in 2026. Neither experiment estimates current national progress towards elimination.

Several features could change the size or direction of the comparison. We used return to custody as a proxy for resuming injection, omitted transmission in custody and offered no community treatment before first imprisonment. We could not resolve the original prison HCV numerator or verify whether recorded late release dates reflected actual release. Mortality after cessation determines how long people accumulate in X. Using 0.43 per year as the liver cancer death hazard implies an isolated one-year probability of 35%, below the source value of 43% [@lim2018]. These uncertainties lie outside the reported intervals. The projections need reassessment with verified inputs before choosing a quota.

Referral also affects who reaches care. In a Singapore trial among halfway house residents, direct referral increased specialist review from 40.6% to 63.2% [@hsiang2022]. In the Australian C-LINK trial, 16 of 22 participants assigned to care navigation started treatment within six months of release, compared with 8 of 24 receiving usual care [@clink2022]. These studies measured different steps in care. The model allows repeated screening and replacement of missed treatment starts. It could overstate benefit if the same people repeatedly face barriers.

A community service could invite everyone with an injecting history and offer a confidential, voluntary question about recent use. People who decline to answer should retain access and be counted separately. Recording attendance, RNA positivity, liver stage, time since release, prior courses, treatment starts and costs by recent, past and undisclosed injecting history would allow services to compare the proposed allocations with outreach based on advanced disease.

# Supporting information

**S1 Supplementary Information.** Data sources, model equations, calibration, screening and treatment, programme costs, complete strategy comparisons and sensitivity analyses.

# Study declarations

**Ethics and data access.** The study used Singapore Prison Service records. Individual records are excluded from the accompanying materials. The authors will supply the ethics determination, consent arrangements and approved route for data requests.

**Code and aggregate results.** The study repository contains the model, model inputs, calibration summaries and aggregate scenario results. A permanent repository identifier is pending.

**Authorship and disclosures.** The author list, contributions, funding, competing interests and acknowledgements await confirmation.

**Use of artificial intelligence.** OpenAI Codex assisted with literature searches, drafting, mathematical exposition, paired comparisons, predictive checks and document preparation. The project records also describe use of Claude in earlier preparation. The authors have yet to complete their review of the text, citations and analysis.

# References
