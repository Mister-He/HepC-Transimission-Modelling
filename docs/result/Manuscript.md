---
title: "Prison treatment and community screening for hepatitis C elimination among people who have injected drugs in Singapore"
subtitle: "An age-structured transmission modelling study"
---

**Research article · Draft for author review**

# Abstract

## Background

People who stop injecting drugs can live with undiagnosed hepatitis C virus (HCV) infection for years. We examined how the allocation of community screening after release from prison affects progress towards two HCV elimination targets in Singapore.

## Methods and findings

We developed a dynamic model of incarceration, HCV transmission and liver disease among people who have injected drugs. We fitted release and re-arrest rates using Singapore Prison Service records and calibrated the model to prison HCV antibody prevalence, estimates of first arrests and the size of the community injecting population. We compared prison treatment alone with 15 strategies offering 600 to 8,000 community screens annually and a reference strategy screening everyone eligible after release. We projected annual new infections and liver deaths in 2030 relative to 2015 and cumulative outcomes through 2050. We report medians and 95% uncertainty intervals (UIs) from 2,000 posterior draws.

With treatment starting in 2026, prison treatment alone reduced new infections by 51.5% (95% UI 40.6–57.3) and liver deaths by 22.1% (21.2–23.0). At 8,000 screens per year, allocating 75% to people still injecting reduced infections by 99.7% (98.5–99.9) and deaths by 33.2% (31.7–34.5). Allocating 25% to this group reduced infections by 85.4% (78.3–88.9) and deaths by 44.0% (41.4–45.9). Five capped strategies reached the 80% infection reduction target at the median. Only screening everyone eligible reached the 65% mortality reduction target, with a reduction of 71.4% (71.3–71.6). When prison treatment began in 2019, the largest mortality reduction under a capped strategy was 56.1%. We inferred injecting behaviour from arrest histories and assumed full linkage from diagnosis to treatment within capacity.

## Conclusions

Community screening focused on people still injecting could bring new infections close to zero while leaving substantial liver mortality. Extending screening to people who have stopped injecting could prevent more deaths, with most of the benefit of prison treatment accruing after 2030.

**Keywords**  Hepatitis C, elimination, people who inject drugs, prison health, screening, Singapore

# Author summary

## Why was this study done?

- Prison provides an opportunity to treat hepatitis C. After release, people who still inject can acquire or pass on the virus. People who have stopped may still need treatment for an infection acquired years earlier.
- We asked how a community programme with a fixed number of tests could reduce both new infections and deaths from liver disease.

## What did the researchers do and find?

- We used prison records and community estimates from Singapore to model 17 ways to deliver hepatitis C care.
- When people still injecting received 6,000 of 8,000 tests each year, the model projected a fall of almost 100% in new infections and a third in liver deaths by 2030. Reversing the allocation reduced infections by 85% and deaths by 44%.
- The one strategy that met both targets screened everyone eligible each year. In its first year this meant about 50,000 community tests.

## What do these findings mean?

- A programme that judges success by the number of new infections alone could overlook people at risk of dying from longstanding hepatitis C.
- Asking about past injecting can help identify people who may benefit from a test even if they stopped years ago. How many people a programme can reach and link to care will determine how much of the projected benefit it achieves.

# Introduction

Stopping injection drug use removes one route of exposure to hepatitis C virus (HCV). It leaves a different problem for people who already have chronic infection. By the time cirrhosis develops, they may have had little contact with services for people who inject drugs (PWID) for many years. Antiviral treatment can reduce the risk of liver complications, although some risk persists after cure [@vandermeer2012; @morgan2013; @pageaux2022].

Globally, people aged 15–64 years who had injected in the preceding year accounted for an estimated 8.5% (95% uncertainty interval [UI] 4.6–13.1) of people living with viraemic HCV in 2015 [@grebely2019]. In Singapore, Chaillon and colleagues reported that most people living with HCV had a history of injecting drugs [@chaillon2021]. This broader group includes people who have stopped injecting. In a Singapore pilot study, 107 of 351 halfway house residents screened positive for HCV antibodies [@hsiang2022].

Singapore has expanded access to direct-acting antiviral (DAA) therapy in prison. Among people treated through one hospital, sustained virological response rose from 92.1% during restricted access in 2013–2018 to 99.1% during unrestricted access in 2019 [@prison2021]. Community programmes such as Educate, Test, Treat! link halfway house residents to hospital care [@moh2025ett]. These services face a practical question. When tests are limited, how many should go to people who still inject and how many to those who have stopped?

Earlier Singapore modelling examined how prioritising treatment by injecting status or cirrhosis could change the number of courses needed for elimination [@chaillon2021]. A subsequent preprint examined treatment across prison and community settings [@park2025]. Programme planners often have to allocate screening appointments before they know how many people will need treatment. Because the yield of screening varies between groups and falls as infections are treated, a fixed number of appointments can support very different numbers of treatment starts over time.

We estimated how annual screening capacity and its allocation after release affect the prospects of reducing new infections by 80% and HCV-related liver deaths by 65% by 2030 relative to 2015 [@who2021interim; @chaillon2021]. We then examined how those choices affect cumulative infections, liver deaths and programme spending through 2050.

# Materials and methods

## Study design and population

We developed a deterministic, age-structured compartmental model of people who have injected drugs in Singapore. We used 2015 as the reference year and compared strategies from January 2026. We followed the population through 2050 to capture deaths occurring many years after infection. All strategies shared the same history up to the point of comparison.

We distinguished people injecting who had never been imprisoned (D), people in prison (J), and two groups living in the community after release. People in F continued injecting and could return to prison. People in X had stopped injecting permanently. New entrants joined D. First arrest moved them to J, and each release divided those leaving J between F and X (Fig 1). We used six age groups from under 20 to 60 years or older.

![First arrest connects D to J. Release leads to F or X. Re-arrest returns people in F to J.](output/scenarios_2026/paper_fig1_schematic.png){width=96%}

**Fig 1. Opportunities for HCV treatment during imprisonment and after release.** People in D and F share an age-specific risk of infection. Prison treatment reaches J. Community screening reaches F and X, including people released before the programme began. The dates show the main analysis.

## Transmission and liver disease

Within each age and population group, we tracked five infection states and four stages of liver disease, giving 480 compartments. The annual hazard of infection for a person of age group $i$ in D or F was

$$
\gamma_i(t)=q\sum_{j=1}^{6} C_{ij}\exp(\theta_i)\,
\frac{A_j(t)+B_j(t)}{N_j(t)} .
$$

Here $N_j$ counts people currently injecting, of whom $A_j$ have acute and $B_j$ chronic untreated infection. The matrix $C$ gives annual sharing contacts, $\exp(\theta_i)$ scales contacts for the exposed age group and $q$ is the transmission probability per sharing event [@boelen2014]. We assumed no transmission in prison or after cessation. People who cleared infection spontaneously or after treatment remained antibody positive and could acquire HCV again while injecting.

Chronic infection could progress from no cirrhosis to compensated cirrhosis, then to decompensated cirrhosis or hepatocellular carcinoma. People with decompensated cirrhosis could also develop carcinoma. Cure reduced subsequent progression from compensated cirrhosis. In advanced disease, liver mortality fell after cure but continued throughout follow-up [@pageaux2022; @dang2020]. S1 Supplementary Information gives the transition equations, sources and numerical implementation.

## Prison records and calibration

We estimated age-specific release and re-arrest rates from 33,557 stays among 20,720 people ever held for drug consumption, with admissions from 2000 to 2017. We split each stay and each interval after release at age boundaries. A survival model allowed a proportion of released people never to return to prison. We used the estimated probability of eventual re-arrest to assign the fraction resuming injection at release. The records did not directly measure this behaviour.

We ran the transmission model for 150 years with constant entry and no treatment to approximate equilibrium in 2015. We estimated six contact multipliers, six entry multipliers and the ratio of first-arrest to re-arrest hazards. The calibration used HCV antibody prevalence by age in prison, a proxy for first arrests by age from Central Narcotics Bureau statistics and a survey estimate of 11,000 people injecting in the community (95% confidence interval 6,500–17,000) [@singstat_drug; @singstat_m891521; @teo2019]. We compared the predicted prison population with the number held at the end of 2015 as a separate check.

We used independent truncated normal priors on the log scale and sampled the posterior with eight adaptive random-walk Metropolis chains. We applied every strategy to the same 2,000 randomly selected posterior draws. Within each draw, we calculated changes from baseline and differences between strategies before taking medians and the 2.5th and 97.5th percentiles. These intervals describe uncertainty in the 13 calibrated parameters.

## Treatment and screening strategies

The main analysis introduced prison treatment and community screening together in 2026 to compare their effects from a common untreated baseline. Given the documented availability of DAAs in prison [@prison2021], we also modelled prison treatment from 2019, keeping the start of community screening in 2026.

We assumed that a person with chronic infection remaining in prison for a year would have a 99.995% probability of starting treatment in the absence of competing events. Release and death could occur first. We offered a mean 12-week course of sofosbuvir–velpatasvir across all ages and liver stages. Treatment continued across release and re-arrest. People in D had no direct treatment offer.

We compared prison treatment alone with 15 strategies combining 600, 1,000, 2,000, 5,000 or 8,000 annual community screens with allocations of 25%, 50% or 75% to F. The balance went to X. The smallest capacity reflects the scale of a one-year screening goal announced for Educate, Test, Treat! [@moh2025ett]. We chose the other capacities and allocations to explore programme expansion. A final strategy screened every eligible person in F and X once each year. A separate projection without treatment provided the counterfactual for estimating the effect of prison treatment.

At the beginning of each year, we excluded people already receiving treatment. For a group with $N$ eligible people, $B$ of whom had chronic infection, and $Q$ screening appointments, the annual treatment capacity was $\min(Q,N)B/N$, set to zero if the group was empty. Treatment starts accrued throughout the year, with a 99% annual probability before competing events and capacity limits. Unused places stayed within each group. People could be screened again in later years.

## Health outcomes, programme costs and strategy selection

We counted new infections, including reinfections, and deaths due to decompensated cirrhosis or hepatocellular carcinoma over each calendar year. We applied the relative reductions used in the World Health Organization (WHO) elimination framework to annual event counts in the modelled population [@who2023validation]. For each endpoint we compared the median reduction with the target. We also estimated the proportion of draws meeting both targets simultaneously. Country validation requires additional population and service indicators.

We calculated cumulative events averted relative to no treatment and the additional events averted by community screening relative to prison treatment alone. Programme costs included antibody and RNA testing, consultations and antiviral courses at illustrative prices in Singapore dollars (S$), discounted at 3% annually to 2026 [@wong2019; @nhg_dsc; @parkway_rna]. We excluded downstream liver care costs and savings. We counted treatment courses, including repeat courses.

For the decision analysis we compared infections averted, liver deaths averted, the probability of meeting both 2030 targets, programme spending and courses started. We identified strategies for which no alternative improved one criterion without worsening another. Among these Pareto-efficient strategies, we applied the technique for order preference by similarity to ideal solution (TOPSIS) with equal weights [@hwang1981; @thokala2016]. We varied the weights, time horizon and set of eligible strategies. We also examined the greatest benefit achievable within fixed budgets.

## Sensitivity analyses

We varied prison treatment initiation, entry into injecting, the proportion of infections with genotype 3, linkage from screening to treatment, eligibility by liver stage and antiviral regimen. We also varied 27 fixed inputs or groups of related inputs one at a time at the best numerical fit. S1 Supplementary Information describes the effects of these assumptions on both endpoints.

# Results

## Hepatitis C among people who have injected drugs in Singapore

We estimated that 59,599 people (95% UI 53,968–69,269) in Singapore had ever injected drugs in 2015. Of these, 10,676 (8,953–12,867) had viraemic HCV. The model placed 8,768 people (8,000–10,110) in prison, close to the 8,725 held for drug consumption at year end. A further 7,332 (6,513–8,610) were injecting in the community, near the lower end of the survey interval. The model tended to overestimate first arrests from age 30 onwards. The uncertainty intervals for model predictions and observations overlapped for all 13 targets (Fig 2).

Across the eight chains, the largest split $\widehat R$ was 1.0053 and the smallest bulk effective sample size was 1,641. Acceptance was 11.6%–13.2%. The smallest tail effective sample size was 1,490. Monte Carlo error in each mean was below 2.7% of its posterior standard deviation. Relative changes in proposal covariance at the last update were 0.003–0.012.

![Age-specific prison seroprevalence and first arrests, and estimated size of the community injecting population.](figures/calibration_agepop.png){width=99%}

**Fig 2. Calibration of the 2015 population.** The first two panels compare age groups. The last compares the number of people injecting in the community with the survey estimate. Intervals for the targets reflect the assumed observation distributions. The model intervals describe variation in the fitted quantities across posterior draws.

We estimated 529 new infections (454–628) and 157 liver deaths (130–191) in 2015. Without treatment, annual counts remained close to these levels. The largest group living with infection had already stopped injecting. At the beginning of 2026, an estimated 5,894 people in X and 2,134 in F had chronic infection. Thus X accounted for approximately 73% of chronic infections among people eligible for community screening, calculated from the two medians.

## How allocating the same number of screens affected the two targets

Prison treatment alone reduced annual new infections to 258 and liver deaths to 122 in 2030. Adding 8,000 community screens a year reduced the number of new infections to 2 when people still injecting received 6,000 of the screens. With the allocation reversed, 78 new infections occurred in 2030. Liver deaths followed the opposite pattern, falling to 104 with the first allocation and 87 with the second (Table 1).

**Table 1. Projected annual infections and liver deaths in 2030 under selected screening strategies.**

<!-- main -->

| Screens / F share | Infections | Deaths | Infection fall (%) | Death fall (%) |
| :-------------------- | --------------- | ----------- | --------------------------- | --------------------------- |
| Prison only | 258 | 122 | 51.5 (40.6–57.3) | 22.1 (21.2–23.0) |
| 600 / 50% | 223 | 119 | 58.2 (47.4–63.6) | 23.8 (22.9–24.8) |
| 2,000 / 75% | 110 | 115 | 79.3 (71.0–83.4) | 26.1 (25.0–27.3) |
| 5,000 / 75% | 17 | 109 | 96.7 (93.7–98.2) | 30.2 (28.8–31.5) |
| 8,000 / 25% | 78 | 87 | 85.4 (78.3–88.9) | 44.0 (41.4–45.9) |
| 8,000 / 50% | 14 | 95 | 97.4 (94.8–98.6) | 39.4 (37.3–41.0) |
| 8,000 / 75% | 2 | 104 | 99.7 (98.5–99.9) | 33.2 (31.7–34.5) |
| Everyone | 1 | 45 | 99.8 (98.7–99.9) | 71.4 (71.3–71.6) |

<!-- /main -->

Reductions compare annual counts with 2015. Parentheses give 95% UIs. F denotes people injecting after release. Everyone refers to all eligible people in F and X each year. Prison treatment starts in 2026 in every row. Counts and reductions are separate posterior medians.

The two groups differed in both their size and the proportion living with chronic infection. In 2026, about one in three people eligible for screening in F had chronic infection, compared with one in seven in X. Allocating 75% of 8,000 screens to F led to 2,010 community treatment starts in F and 270 in X in the first year. Reversing the allocation led to 673 starts in F and 811 in X. The second allocation led to fewer community treatment starts overall but three times as many among people who had stopped injecting.

![With rising allocation to F the fall in infections increases and the fall in liver deaths decreases.](output/scenarios_2026/paper_fig3_allocation.png){width=99%}

**Fig 3. Changes in new infections and liver deaths with screening allocation.** Each line connects three allocations at one annual capacity. Moving right shifts tests from people who have stopped injecting to those who still inject. Higher values indicate larger reductions. The horizontal benchmarks mark the 80% and 65% targets.

At every capacity, increasing the share for F increased the reduction in new infections and decreased the reduction in liver deaths (Fig 3). Five strategies reached the incidence benchmark at the median. These allocated at least half of 5,000 screens to F or offered 8,000 screens at any of the three allocations. With 2,000 screens and 75% for F, the median reduction was 79.3% and 38.2% of draws reached 80%. With 8,000 screens and 25% for F, 94.75% of draws reached 80%.

None of the 15 capped strategies reached both targets in any of the 2,000 draws. Screening everyone eligible each year reached both in all draws. This required 250,744 community screens over five years, more than six times the 40,000 appointments available under the largest capped programme. Annual infections fell to 1 and deaths to 45 in 2030.

## When would liver deaths fall by 65%?

With prison treatment alone, annual new infections first fell to a fifth of their 2015 level in 2036. Annual liver deaths reached 35% of their 2015 level in 2048 (Fig 4). Of the 1,651 liver deaths (1,397–1,983) that prison treatment averted through 2050 relative to no treatment, only 120 (103–144) were averted by 2030.

![New infections and deaths relative to 2015 under five treatment strategies through 2050.](output/scenarios_2026/long_horizon_trajectories.png){width=99%}

**Fig 4. Time to reach the incidence and mortality benchmarks.** Curves show annual events as a percentage of the 2015 count, with 95% UIs. Lower curves indicate fewer events. The horizontal lines show the levels corresponding to the 2030 targets. Crossing years refer to median trajectories.

With 8,000 screens per year, allocating 25% to F brought the mortality crossing forward to 2035, compared with 2041 for 75% to F. Through 2050 these allocations averted an additional 947 (782–1,138) and 546 (454–648) liver deaths, respectively, relative to prison treatment alone. The corresponding numbers of additional infections averted were 2,015 and 2,975. Screening everyone eligible brought the crossing forward to 2028 and averted an additional 1,433 deaths (1,176–1,788).

## Programme spending and the choice of strategy

Prison treatment alone cost an estimated S$211.6 million (180.3–252.4 million) over 2026–2030. The least expensive strategy reaching the incidence benchmark at the median offered 5,000 screens annually, with 75% for F. This added S$32.5 million (27.7–37.8 million). Screening everyone eligible added S$272.5 million (227.2–334.1 million).

![Programme budget and cumulative infections and deaths averted, with efficient strategies connected.](output/decision_analysis/decision_frontier.png){width=99%}

**Fig 5. Programme spending and health gains through 2050.** Points show median cumulative outcomes relative to no treatment and discounted programme spending. Lines connect strategies on the lower cost frontier for each outcome. A programme restricted to a single allocation may still choose a point above a line to stay within budget.

The choice changed with the outcome and time horizon (Fig 5). At a cumulative budget of S$400 million through 2050, the strategy averting the most liver deaths divided 8,000 screens equally. At S$450 million, it allocated 25% to F. Giving equal weight to all five criteria favoured allocating 75% of 8,000 screens to F through 2050. Screening everyone ranked first when we shortened the horizon to 2030 or doubled the weight given to liver deaths. S1 Supplementary Information reports how often each choice ranked first when we varied the weights.

## Earlier prison treatment and access to care

Starting prison treatment in 2019 reduced new infections by 85.0% and liver deaths by 40.8% by 2030 without community screening. The largest mortality reduction with capped screening was then 56.1%. Without any prison treatment, only one capped strategy reached the incidence benchmark, allocating 75% of 8,000 screens to F.

When only 60% of people identified with chronic infection linked to care, three capped strategies reached the incidence benchmark. At 8,000 screens and 25% for F, the reduction in liver deaths fell from 44.0% to 36.6%. Restricting treatment to people without cirrhosis or with compensated cirrhosis reduced the mortality benefit even with screening for everyone. Deaths fell by 59.4% (59.0–59.7), short of the 65% benchmark.

# Discussion

In our projections, a screening programme could bring new HCV infections among people who have injected drugs in Singapore close to zero by 2030 and still leave more than 100 liver deaths in that year. With the same number of appointments, screening more people who had stopped injecting reduced deaths further while still meeting the incidence target at the median. The difference persisted for two decades. It arose because people most likely to transmit HCV and people most likely to die from past infection overlapped only partly.

Two features of the model help interpret this finding. First, treatment during ongoing injecting can protect a person's future contacts as well as the person treated. Once someone stops injecting permanently, treatment benefits that individual directly. In our model, every additional screen offered to this latter group leaves transmission unchanged if screening among people still injecting stays fixed. This feature follows from the assumption of permanent cessation. Second, the magnitude of the mortality benefit depends on how many people have lived with untreated infection long enough to develop advanced disease and how much treatment changes their prognosis. The mortality results were particularly sensitive to survival after cure in people with decompensated cirrhosis.

Chaillon and colleagues also found that prioritising people currently injecting reduced the treatment volume needed to control transmission [@chaillon2021]. Their estimate of 148 incident infections (87–284) in 2019 was substantially lower than our untreated estimate of 529 per year. The studies assign different meanings to the estimated population of 11,000. Their model described this population as people with an injecting history and assumed declining injecting. We used the survey estimate for people currently injecting in the community and held entry constant in the main analysis. The size of the population that has stopped injecting is therefore a particularly important quantity to measure before planning a national screening programme.

Our analysis adds a constraint faced by community services. The number of people who can be screened may be fixed before their infection status is known. In our first programme year, shifting tests towards people who had stopped injecting reduced the total number starting treatment while increasing the number of deaths averted over follow-up. A service measured only by treatment starts could therefore appear less successful when it reaches people at greater risk of dying.

The history of prison treatment matters for interpreting the 2030 projections. Singapore expanded prison access before 2026 [@prison2021]. Starting in 2026 isolates the effect of five years of treatment in both settings. Starting in 2019 gives prison treatment a seven-year head start and changes the conclusion about whether it could reach the incidence benchmark alone. Both comparisons leave a gap in mortality under every capped strategy. Reconstructing annual starts, retreatment and treatment completion in prison would help determine how large that gap is today.

For community services, the practical question is how to maintain contact after release. In a Singapore trial among halfway house residents, direct referral increased specialist review from 40.6% to 63.2% [@hsiang2022]. In the Australian C-LINK trial, 16 of 22 participants assigned to care navigation started treatment within six months of release, compared with 8 of 24 receiving usual care [@clink2022]. These trials measured different steps in care. Tracking screening, RNA confirmation and treatment initiation separately by current and past injecting history would show where people lose access. A programme relying on repeat offers may repeatedly miss the same people.

Several uncertainties affect the size of the projected benefits. People held for drug consumption include people who have never injected. Re-arrest is an imperfect measure of injecting after release, and the model places cessation at release. People can resume injecting, stop between arrests or acquire HCV in prison. These pathways would weaken the separation between groups. The model also omits direct community treatment for people never imprisoned. Reaching them could prevent additional infections. The estimates apply to the modelled population and cannot establish national elimination.

The calibration favoured fewer people injecting in the community than the survey midpoint. Arrest statistics inform both entry and first arrests, and the age distribution of sharing contacts remains uncertain. We lack independent longitudinal measurements of incidence and disease stage after release. The narrow mortality intervals reflect variation in the calibrated parameters with fixed natural history. Applying a less favourable estimate of survival after cure removed the apparent certainty of reaching both targets even when everyone received screening. Costs also depend on drug prices and the resources required to find people years after release. We excluded outreach, navigation and savings from prevented liver disease. The spending estimates therefore describe a limited programme budget.

The model compared three allocations at each capacity. It cannot identify the minimum number of tests required for elimination. It does identify two outcomes worth following together. Services can monitor new infections among people still injecting and deaths from longstanding infection among everyone with an injecting history. The need for hepatitis C care continues after injecting stops.

# Supporting information

**S1 Supplementary Information.** Data sources, model equations, calibration, screening and treatment, programme costs, complete strategy comparisons and sensitivity analyses.

# Study declarations

**Ethics and data access.** The study used Singapore Prison Service records. Individual records are excluded from the accompanying materials. The authors will supply the ethics determination, consent arrangements and approved route for data requests.

**Code and aggregate results.** The study repository contains the model, model inputs, calibration summaries and aggregate scenario results. A permanent repository identifier is pending.

**Authorship and disclosures.** The author list, contributions, funding, competing interests and acknowledgements await confirmation.

**Use of artificial intelligence.** OpenAI Codex assisted with source searches, manuscript drafting, mathematical exposition and document preparation. The project records also describe use of Claude in earlier preparation. The authors have yet to complete their review of the text, citations and analysis.

# References
