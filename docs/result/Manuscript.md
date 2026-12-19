---
title: "How allocating hepatitis C screening after prison release affects infections and liver deaths in Singapore"
subtitle: "An age-structured modelling study"
---

**Research article · Draft for author review**

# Abstract

## Background

A service with a fixed number of hepatitis C screening appointments can reach people who still inject drugs after prison release or those who stopped years ago. We examined how shifting appointments between these groups affects infections, liver deaths and programme spending.

## Methods and findings

We modelled hepatitis C virus (HCV) transmission, imprisonment and liver disease in Singapore. We calibrated the model to prison HCV indicators, drug-arrest counts used as a proxy for first imprisonment and a community survey. We compared programmes within 100 probabilistic samples, each drawing the fitted parameters and every fixed input, under two hypothetical histories. Both assumed near-universal annual treatment initiation in prison in the absence of competing events, beginning in either 2026 or 2019. Community screening began in 2026.

With no treatment before 2026, reallocating 4,000 of 8,000 annual appointments from people still injecting to people assumed to have stopped permanently resulted in a projected 43 fewer liver deaths (95% uncertainty interval [UI] 24–61), 828 more HCV acquisitions including reinfections (621–1,090) and S$74.5 million more in discounted programme spending (44.5–144.9 million) through 2030. The reallocation reduced the projected decline in annual acquisitions by 14.9 percentage points and increased the decline in annual liver deaths by 10.6 points. With prison treatment from 2019, these differences were 4.4 and 8.8 points. Prison treatment alone reduced annual acquisitions by 50.2% and 83.8%, respectively, relative to 2015.

The model inferred injecting after release from return to custody. Unresolved prison data definitions, the conversion of disease probabilities to rates and the size of the population who stopped injecting limit interpretation of the magnitudes.

## Conclusions

Under both histories, directing appointments to people who had stopped injecting reduced projected deaths while allowing more infections. To choose an allocation, services need to measure who attends, the severity of liver disease and the cost of reaching each group.

**Keywords**  Hepatitis C, elimination, people who inject drugs, prison health, screening, Singapore

# Author summary

## Why was this study done?

- People can live with hepatitis C for years after they stop injecting drugs. Screening services often have limited appointments and must decide whom to invite.
- We asked whether the same number of appointments could have different effects on the spread of infection and deaths from liver disease.

## What did the researchers do and find?

- We modelled two programmes in Singapore. One allocated 6,000 of 8,000 annual appointments to people still injecting after release. The other allocated 6,000 to people who had stopped.
- When prison and community treatment both began in 2026, the second programme led to 43 fewer projected liver deaths and 828 more infections over five years. It also cost about S$75 million more.
- When prison treatment began seven years earlier, the difference in infections in 2030 was smaller. The second programme still prevented more liver deaths.

## What do these findings mean?

- Counting new infections alone can miss the benefit of treating longstanding infection. Counting treatment starts alone can miss it too.
- We assumed that people who had stopped injecting would never resume. A clinic cannot know this at booking. A practical comparison would record recent injecting, past injecting and liver disease at attendance and follow patients through treatment.

# Introduction

A person who acquired hepatitis C while injecting drugs may first seek care for cirrhosis years after stopping. Cure can still reduce the risk of liver complications, although some risk persists [@vandermeer2012; @morgan2013; @pageaux2022]. By then the person may have lost contact with services for people who inject drugs (PWID).

Globally, people aged 15–64 years who had injected in the preceding year accounted for an estimated 8.5% (95% uncertainty interval [UI] 4.6–13.1) of people living with viraemic hepatitis C virus (HCV) infection in 2015 [@grebely2019]. In Singapore, Chaillon and colleagues reported that most people living with HCV had a history of injecting drugs [@chaillon2021]. This broader population includes people who have stopped. In a Singapore pilot study, 107 of 351 halfway house residents screened positive for HCV antibodies [@hsiang2022].

Singapore expanded access to direct-acting antivirals in prison in 2019. One hospital reported 320 patients treated during 2013–2018 and 681 in 2019. Sustained virological response increased from 83.8% to 98.2% by intention to treat and from 92.1% to 99.1% per protocol [@prison2021]. A correctional health review estimated that around 2,000 people had been treated and achieved sustained response since 2019 [@kumar2025]. Neither report provides annual national coverage. Community programmes such as Educate, Test, Treat! connect halfway house residents with hospital care [@moh2025ett].

Earlier Singapore modelling examined how prioritising treatment by injecting status or cirrhosis affects the number of courses needed for elimination [@chaillon2021]. A subsequent preprint by Park and colleagues used prison records, re-arrest and treatment in prison and the community. It described 5,086 people screened during 2014–2016 and modelled nine age groups and eight infection states [@park2025]. Our analysis builds on that approach. We used a year-end subset of 3,367 screened people, six age groups and five infection states crossed with four stages of liver disease. The studies draw on overlapping periods of prison surveillance. Individual overlap remains unknown.

A programme allocates appointments before it knows who has chronic infection. We compared the health and budget consequences of moving appointments between people still injecting and people who had stopped, holding the annual ceiling fixed. We also examined how much the comparison depended on treatment before release.

# Materials and methods

We used a deterministic, age-structured model to compare ways of allocating a fixed number of hepatitis C screening appointments after prison release in Singapore. We followed the population from 2015 and estimated how the allocation affected HCV acquisitions, liver deaths and programme spending under two histories of prison treatment.

## Data sources

Singapore Prison Service records covered 33,557 stays among 20,720 people admitted during 2000–2017. For anyone ever held for drug consumption, we included all stays regardless of the reason for admission. We used the full cohort to estimate age-specific rates of release and re-arrest. We counted every recorded end date as a release, including dates after 2017, and censored stays with missing end dates on 31 December 2017. Of 8,725 cohort members in custody at the end of 2015, 3,367 had a known HCV screening result. We used this subset to audit the age-specific antibody proportions used for calibration (S1 Supplementary Information, Tables A and B).

## Incarceration, HCV transmission and liver disease

Building on the Singapore model of Park and colleagues [@park2025], we distinguished people who resumed injecting after release from those who had never been imprisoned. This distinction allowed us to offer screening after release to one group while modelling transmission between both groups (Fig 1). Within each of six age groups, we tracked four combinations of custody and injecting behaviour, five HCV states and four liver stages, giving 480 compartments.

People entered the model when they began injecting, without HCV infection or cirrhosis (D in Fig 1A). They could acquire HCV by sharing injecting equipment with others in D or with people who had resumed injecting after release (F). We assumed that injecting ceased on admission to prison (J). An acute infection acquired before admission could still clear spontaneously or become chronic in prison (Fig 1B). We assigned a mean acute duration of 180 days and a 26% probability of spontaneous clearance [@micallef2006; @fasano2024]. With untreated chronic infection, a person could develop compensated cirrhosis during a prison stay or between stays (Fig 1C).

At each release, we assumed that 72.4% resumed injecting and could return to prison (F). The remainder stopped injecting permanently (X). We based this split on the estimated proportion susceptible to re-arrest because the records did not measure injecting after release. We fitted a common ratio of first imprisonment to re-arrest rates across age groups. A person who left prison with cirrhosis retained that diagnosis on either path. A course of antiviral treatment could continue through release or readmission.

![People move through prison and the community while retaining their HCV state and liver stage. Only D and F contribute to transmission.](docs/result/model.png){width=100%}

**Fig 1. Incarceration, transmission and liver disease in the model.** Each person occupies one state in each panel. For example, a person with compensated cirrhosis who starts treatment in prison can finish the course after release (A, J to F or X). Cure moves that person from treatment to recovery (B) at the same liver stage (C). Reinfection is then possible in F. Liver complications remain possible in both F and X. The release fractions apply at each release. Ageing and deaths from other causes are omitted.

The annual hazard of first infection or reinfection for someone injecting in age group $i$ was

$$
\gamma_i(t)=q e^{\theta_i}\sum_{j=1}^6 C_{ij}\frac{A_j(t)+B_j(t)}{N_j(t)}.
$$

Of the $N_j$ people in D and F in partner age group $j$, $A_j$ had acute infection and $B_j$ had untreated chronic infection. The matrix entry $C_{ij}$ describes sharing by people in age group $i$ with partners in group $j$. We scaled these contacts by an infection estimate per sharing event $q$ and fitted a multiplier $e^{\theta_i}$ for each exposed age group [@smith2018; @boelen2014]. We assumed no transmission in J or X. We assumed people ceased to be infectious when they started treatment and became infectious again if treatment failed.

In all four groups, compensated cirrhosis could progress to decompensation or hepatocellular carcinoma. Cancer could also develop after decompensation (Fig 1C). We held liver stage fixed during acute infection and treatment. After cure, people with compensated cirrhosis had lower rates of decompensation and cancer, and those with decompensation or cancer had lower liver mortality [@pageaux2022; @dang2020]. Screening after release could therefore prevent liver deaths in both F and X. A course started in F could also prevent transmission to injecting partners in D or F. The model used published annual progression probabilities directly as hazards [@lim2018]. Section S2 quantifies the effect of this approximation on transition probabilities and gives the full equations.

## Calibration

We fitted 13 parameters at an untreated equilibrium in 2015. At each age we compared predicted antibody prevalence in J with the stored prison proportion and first admissions from D to J with a proxy derived from drug arrest counts [@singstat_drug; @singstat_m891521]. We used the 2017 Singapore survey estimate of 11,000 PWID (95% credible interval 6,500–17,000) to constrain the combined population in D and F [@teo2019]. We compared observations replicated from the fitted model with each target. Section S3 describes posterior sampling, checks of fit and an alternative calibration that counts D, F and X in the community total.

## Programme comparisons

We simulated community screening from 1 January 2026 for people in F and X, regardless of time since release. We assumed prison treatment began either on the same date or in 2019. Within each hypothetical history, all strategies shared the same population at the start of 2026. Annual initiation probabilities before competing events were 99.995% in prison and 99% in F and X when capacity remained. D received no treatment. We assumed a mean treatment duration of 84 days. People could start another course after failure or reinfection.

We considered prison treatment alone, 63 capped programmes and annual screening of every eligible person after release. Each capped programme allocated 25%, 50% or 75% of an annual capacity to F and the balance to X. Capacities ran from 500 to 10,000 appointments in steps of 500, plus 600, which reflects a one-year screening goal announced for Educate, Test, Treat! [@moh2025ett]. The other sizes and all allocations are illustrative.

For $N$ people off treatment in a group at the beginning of a year, $B$ with eligible chronic infection and $Q$ appointments, we counted $\min(Q,N)$ screening encounters. These generated capacity for $\eta\min(Q,N)B/N$ treatment starts, zero for an empty group. We set $\eta=1$ and examined 0.8 and 0.6. People entering later or needing retreatment could take a place. A screening encounter included an antibody test and, for those expected to test positive, an RNA test. The model counts encounters and courses. It cannot link a test to a subsequent start or count unique attendees.

## Outcomes and uncertainty

We counted HCV acquisitions, including reinfections, and deaths attributed to decompensated cirrhosis or liver cancer. We compared percentage reductions in annual counts from 2015 with illustrative benchmarks of 80% and 65%, respectively [@who2021interim; @who2023validation]. WHO's new-infection indicator concerns incident chronic infection [@whoindicator]. Our acquisition measure precedes spontaneous clearance and chronic infection. The benchmarks describe this modelled population and do not establish national elimination.

We used 4,000 posterior draws to describe the 2015 population. Programme comparisons used 100 probabilistic samples (seeds). Each seed drew one joint row of the posterior for the 13 fitted parameters without refitting, every fixed natural history, treatment response and mortality input from the distributions in S1 Supplementary Information, one joint posterior draw of the release and re-arrest rates and a multiplier for each unit price. We did not draw the infection estimate per sharing event $q$, because only its product with the fitted contact multipliers is identified. Seven of the first 107 seeds had no untreated equilibrium in 2015 and were replaced by the next seeds. Every strategy and sensitivity analysis used the same 100 seeds. For each seed we subtracted outcomes at 75% for F from those at 25% for F within the same treatment history. We report medians and central 95% UIs of these paired differences. We compared annual reductions in 2030 and cumulative spending from 2026 under both histories. Cumulative health outcomes through 2030 and 2050 were available only for the simultaneous start. UIs describe joint uncertainty in the fitted parameters, fixed inputs and prices.

Programme spending covers tests, pretreatment consultations and antiviral courses at illustrative prices in Singapore dollars (S$), discounted at 3% annually to 2026 [@wong2019; @nhg_dsc; @parkway_rna]. We excluded earlier spending, outreach, navigation, downstream treatment costs and savings. Health events were undiscounted.

# Results

## Moving 4,000 appointments each year

With both services starting in 2026, moving 4,000 of 8,000 annual appointments from people still injecting to people who had stopped led to **43 fewer projected liver deaths, 828 more acquisitions and S$74.5 million more spending** over five years (Table 1). Both programmes could offer up to 40,000 screening encounters over the five years.

**Table 1. Paired cumulative effects of shifting the allocation for people still injecting from 75% to 25%, with both services starting in 2026.**

<!-- paired -->

| Annual slots | Through | More acquisitions | Fewer liver deaths | Extra cost (S$ million) |
| :--------------- | -------------- | ----------------------- | ----------------------- | ------------------------- |
| 8,000 | 2030 | 828 (621–1,090) | 43 (24–61) | 74.5 (44.5–144.9) |
| 8,000 | 2050 | 989 (683–1,540) | 399 (296–556) | 98.5 (56.0–181.9) |
| 600 | 2030 | 130 (116–150) | 2 (1–3) | 4.8 (2.9–9.9) |
| 600 | 2050 | 489 (346–789) | 67 (47–93) | 24.2 (14.6–44.4) |

<!-- /paired -->

Figures are medians (95% UIs) across 100 matched seeds. The change transfers 4,000 appointments annually at the larger ceiling and 300 at the smaller ceiling. All cumulative periods start in 2026. The cost difference includes prison and community care.

## Why the prison treatment history matters

Starting prison treatment in 2019 increased the projected reduction in annual acquisitions with prison treatment alone from 50.2% to 83.8% by 2030. The corresponding reductions in liver deaths were 21.4% and 40.2%. With the simultaneous start, 37 of 63 capped programmes reached the acquisition benchmark at the median: from 2,500 appointments with 75% for F, 3,500 with 50% and 7,000 with 25%. With the earlier start all 63 did. No capped programme reached the mortality benchmark at the median under either history; the largest reduction in liver deaths, at 10,000 appointments with 25% for F, was 47.7% and 58.7%, respectively.

**Table 2. Paired changes in 2030 reductions and five-year spending by prison treatment history.**

<!-- histories -->

| Prison start | Annual slots | Loss in acquisition reduction | Gain in mortality reduction | Extra cost (S$ million) |
| :-------------- | -------------- | ----------------------- | ----------------------- | -------------------------- |
| 2026 | 8,000 | 14.9 (9.3–22.4) | 10.6 (7.2–13.7) | 74.5 (44.5–144.9) |
| 2026 | 600 | 6.4 (5.4–7.1) | 0.7 (0.4–1.0) | 4.8 (2.9–9.9) |
| 2019 | 8,000 | 4.4 (2.0–9.0) | 8.8 (6.2–11.2) | 50.2 (29.5–94.7) |
| 2019 | 600 | 2.4 (1.7–3.5) | 0.8 (0.5–1.0) | 4.6 (2.8–9.0) |

<!-- /histories -->

The comparison follows Table 1. The first two outcomes describe how much smaller the acquisition reduction and how much larger the mortality reduction became, in percentage points. Both directions held in all 100 pairs for each row. Spending covers 2026–2030 only.

With 8,000 appointments, the simultaneous start projected 3 acquisitions and 105 liver deaths in 2030 when 75% went to F, compared with 89 and 88 when 25% went to F. At the latter allocation, 85 of 100 seeds reached the acquisition benchmark. Earlier prison treatment narrowed the difference in acquisition reductions from 14.9 to 4.4 percentage points. The gain in mortality reduction remained substantial at 8.8 points (Table 2).

## Who could be reached after release?

With the simultaneous start, an estimated 2,183 of 6,244 people eligible in F and 6,012 of 43,237 in X had chronic infection at the start of 2026. With earlier prison treatment, these counts were 420 of 6,349 and 4,358 of 43,338, respectively. Six thousand appointments could cover about 96% of F or 14% of X in the first experiment, using the median group sizes. Disease stage by eligibility group was unavailable in the saved summaries.

At 75% for F, the simultaneous start yielded 2,040 community treatment starts in F and 282 in X in 2026. At 25% for F the counts were 681 and 845. The latter allocation generated fewer starts in the first year but more over five years (4,476 versus 3,522). Tables F2 and H in S1 Supplementary Information report activity by setting.

At 600 appointments the shift towards X resulted in two fewer projected deaths and 130 more acquisitions through 2030 under the simultaneous start. At 8,000 appointments with 25% for F, scaling available starts to 60% lowered the median mortality reduction from 43.6% to 36.2%. With treatment restricted to early liver disease, even screening everyone eligible reduced deaths by only 58.7% (95% UI 50.0–65.5). The direction of the allocation trade-off persisted across all 13 specifications examined, which shared the same assumptions about cessation and resumption (Table K1 in S1 Supplementary Information).

![Reductions in annual acquisitions and liver deaths for the three allocations at each capacity.](output/scenarios_2026/paper_fig3_allocation.png){width=99%}

**Fig 2. Allocation and projected outcomes in 2030 with treatment from 2026.** Each line joins three tested allocations at one of five capacities; S1 Supplementary Information Fig B shows every capacity. F denotes people still injecting after release. Incidence denotes acquisitions. Points show medians and error bars show central 95% UIs. Small horizontal offsets separate overlapping points. Reference lines indicate prison treatment alone, unrestricted screening and the study benchmarks.

## Population size and fit

The model estimated that 59,599 people (95% UI 53,968–69,269) had ever injected drugs in 2015. This total included 7,332 (6,513–8,610) currently injecting in the community, 8,768 (8,000–10,110) in prison and 43,510 (39,167–50,744) who had stopped after release. No direct observation constrained the last group. The prison cohort included 8,725 people in custody at year end. Its eligibility criteria differed from those of the model.

The stored prison proportions imply 1,170 positives when applied to year-end screening denominators. The audit counted 1,165 using a composite indicator and 1,156 using screening results alone. Below age 20, the stored proportion was 12.75% compared with 5.88% using either audited definition. The fitted first-imprisonment counts exceeded the administrative proxies in every age band, with all four proxies from age 30 onwards below the fitted 95% intervals (Fig 3).

![Observed targets compared with model means and replicated observations.](docs/result/calibration-check.png){width=99%}

**Fig 3. Calibration discrepancies in the archived model.** Diamonds show targets, pale bars show 95% intervals for replicated observations and dark points and lines show fitted medians and 95% intervals. The survey credible interval was 6,500–17,000. The lognormal observation model centred at 11,000 would instead give 6,801–17,791. Panel C uses observations replicated around the fitted population.

## Longer follow-up and programme budgets

In the simultaneous-start experiment, the model projected 538 acquisitions (464–656) and 156 liver deaths (107–212) per year at the 2015 baseline. Through 2050, prison treatment alone averted 1,607 liver deaths (1,081–2,341) relative to no treatment, including 109 (70–182) by 2030. The additional benefit of shifting appointments towards X also grew over time (Table 1).

![Annual events as a percentage of the 2015 counts with prison treatment from 2026.](output/scenarios_2026/long_horizon_trajectories.png){width=99%}

**Fig 4. Annual acquisitions and liver deaths through 2050.** Curves and bands show medians and 95% UIs for the simultaneous start. Horizontal lines mark 20% and 35% of baseline events. The earlier-start archive ends in 2030.

The five-year budgets for 8,000 appointments with 75% and 25% for F were S$249.6 million and S$322.9 million with the simultaneous start and S$58.9 million and S$109.9 million with the earlier start. The difference between histories excludes all spending before 2026. S1 Supplementary Information reports first-year resource use and the risk of exceeding illustrative budget limits.

# Discussion

When people who had stopped injecting were allocated more appointments, the programme started fewer community courses in its first year but averted more liver deaths over five years in the simultaneous-start experiment. A service evaluated only on first-year starts would have favoured the opposite allocation. The choice also carries a cost. In both experiments, annual acquisitions in 2030 were higher and the five-year programme cost more.

The model assigned different risks to the groups at release. Once a person entered X they could no longer acquire or transmit HCV, but their existing infection could progress. Holding appointments for F fixed therefore leaves transmission unchanged when more appointments go to X. The size of the mortality gain depends on disease stage, survival after cure and how many people remain reachable. A person who reports no recent injecting may later resume. This would give their treatment an additional prevention benefit that our model excludes.

In a larger online survey of 2,802 respondents, Quaye, Teo and colleagues estimated 3,470 PWID in Singapore in 2019 (95% credible interval 1,540–7,830), compared with 11,000 in the 2017 pilot [@quaye2023; @teo2019]. Our estimate of 7,332 lies within both credible intervals, near the upper end of the later one, although recruitment differences and possible undercounting in custody limit the comparison.

Chaillon and colleagues projected 148 incident infections (87–284) in 2019 [@chaillon2021]. Their model applied the survey estimate to people with an injecting history and assumed declining injecting. We assigned it to people currently injecting in the community and held entry constant, yielding about 538 annual acquisitions without treatment. Both are model estimates. An exploratory fit including people who had stopped in the community total and adding prison count targets predicted 43,720 community members against 11,000. This poor fit makes the size of the group eligible after cessation an important uncertainty for service planning.

Treatment was available in Singapore before either hypothetical start [@prison2021]. The simultaneous start generated 3,256 prison courses in 2026 under prison treatment alone. The 681 patients treated at one hospital in 2019 represent a different year, catchment and counting unit. Reconstructing annual starts, repeat courses and prior cures across providers would narrow uncertainty about the population still requiring treatment in 2026. Neither experiment estimates current national progress towards elimination.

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
