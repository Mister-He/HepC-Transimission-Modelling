---
title: "S1 Text. Technical appendix"
subtitle: "Whom to test, where and how intensively: prison treatment and post-release screening to eliminate hepatitis C among people who inject drugs in Singapore. A modelling study with multi-criteria decision analysis"
---

Tables and figures in this appendix are numbered Table A, Table B and so on, and Fig A, Fig B and so on.

# 1. Model

## 1.1 Compartments

The state $y_{s,k,h,i}$ counts people in group $s$ (D, J, F or X), liver stage $k$ (1 non-cirrhotic, 2 compensated cirrhosis, 3 decompensated cirrhosis, 4 hepatocellular carcinoma), HCV state $h$ (u susceptible, a acute, c chronic, t on treatment, r recovered) and age group $i$ (1–6). There are 480 compartments. [claim:C172] [evidence:E039]

Recovered people (r), after spontaneous clearance or treatment, remain antibody positive and can be reinfected. Susceptible people are in stage 1 only. Recovered people keep the liver stage they had when they cleared. [claim:C173] [evidence:E039]

## 1.2 Transmission

The force of infection in age group $i$ is $\gamma_i = q \sum_j \tilde C_{ij} \, \dfrac{a_j + c_j}{N_j}$, where $a_j$ and $c_j$ are the acute and chronic people and $N_j$ is everyone in D and F in age group $j$, and $\tilde C_{ij} = C_{ij} e^{\theta_i}$ is the base contact matrix with row $i$ multiplied by the calibrated factor $e^{\theta_i}$. Susceptible and recovered people in D and F become acute at rate $\gamma_i$. People in J and X are not infected. [claim:C174] [evidence:E039,E050]

## 1.3 Movement between groups

New injectors enter D (state u, stage 1) at rate $s_i \beta_i$ per year, where $\beta_i$ is the 2015 Central Narcotics Bureau count of new drug abusers in age group $i$ and $s_i \ge 1$ is a calibrated entry scale. Entry is the same in every year. [claim:C175] [evidence:E039,E004,E050]

People leave D for J at the first-arrest rate $\lambda^{(1)}_i = c\,\lambda^{(3)}_i$ and leave F for J at the re-arrest rate $\lambda^{(3)}_i$. People leave J at the release rate $\lambda^{(2)}_i$; a share $\pi$ goes to F and $1-\pi$ to X. People in X do not return to J. Every group ages from age group $i$ to $i+1$ at rate 1/10 per year. [claim:C176] [evidence:E039,E004]

## 1.4 Natural history and treatment

Acute infection lasts on average $\iota_1$; a share $\kappa$ clears to r and the rest become chronic. Chronic people progress from stage 1 to 2 and from stage 2 to 3 or 4, and from 3 to 4, at rates $p^{*} = (\rho\, r_3 + 1 - \rho)\,p$ that weight the genotype 3 relative risk $r_3$ by the genotype 3 share $\rho$. Recovered people in stages 2 and 3 progress at $\phi\, p^{*}$. [claim:C177] [evidence:E039,E004]

Chronic people start treatment at rate $\tau_{s,k}$ (zero in D, and zero before prison treatment starts: 2026 in the main analysis, 2019 in the sensitivity analysis). Treatment lasts on average $\iota_2$; a share $\alpha_k$ (sustained virological response) moves to r and the rest return to c. [claim:C178] [evidence:E039]

## 1.5 Mortality

Each cause of death has one route. Everyone dies of causes other than liver disease at $\mu_i\,\sigma_h$, where $\mu_i$ is the 2015 Singapore death rate in age group $i$ and $\sigma_n$ is the standardised mortality ratio of people who use drugs without HCV or HIV infection, which contains almost no liver deaths; viraemic people (a, c, t) have $\sigma_v = \sigma_n$ times the hazard ratio of extrahepatic death for viraemic infection. Liver deaths occur only in stages 3 and 4, at $\mu_{DC}$ or $\mu_{HCC}$, multiplied by $\psi_{DC}$ or $\psi_{HCC}$ after cure (state r only; people on treatment keep the untreated rate). $\psi$ are adjusted hazard ratios of liver-related death for sustained virological response against none. [claim:C179] [evidence:E039,E004]

## 1.6 Numerical solution and equilibrium

The equations were integrated with a fourth-order Runge–Kutta method and a step of one day. Negative values were set to zero after each step, and ageing was applied after each step. Each run started from a seed population in D and ran for 150 model years; model year 150 is 2015. [claim:C180] [evidence:E039,E004,E007]

A run was accepted as being at equilibrium in 2015 if, between model years 140 and 150, the prison population of every age group changed by at most 1% on the log scale, prison seroprevalence by at most 0.5 percentage points, total HCV, decompensated cirrhosis and carcinoma counts by at most 1%, and every compartment by at most 2%. Runs that failed had zero posterior density. [claim:C181] [evidence:E046,E050]

# 2. Fixed parameters

Table A lists the fixed parameters. They are the values used by the model code. [claim:C182] [evidence:E004]

**Table A. Fixed parameters.**

| Parameter | Value | Source |
|---|---|---|
| Transmission probability per sharing event, $q$ | 0.0057 | [@boelen2014] | [claim:C183] [evidence:E004,E084]
| Spontaneous clearance, $\kappa$ | 0.26 | [@micallef2006] | [claim:C184] [evidence:E004,E085]
| Mean acute duration, $\iota_1$ | 180 days | [@fasano2024] | [claim:C185] [evidence:E004,E086]
| Mean treatment duration, $\iota_2$ | 84 days (12 weeks) | Regimen length | [claim:C186] [evidence:E004]
| Genotype 3 share, $\rho$ | 0.78 | [@zhao2019] | [claim:C187] [evidence:E004,E087]
| Sustained response, stages 1–2 | 0.9787 | [@pawlotsky2020] | [claim:C188] [evidence:E004,E026]
| Sustained response, stage 3, without ribavirin (scenarios) | 0.549 | [@xiao2025] | [claim:C189] [evidence:E004,E088]
| Sustained response, stage 4 | 0.8818 | Assumed equal to stage 3 with ribavirin | [claim:C190] [evidence:E004]
| Progression, stage 1 to 2 (per year) | 0.027 | [@thein2008] | [claim:C191] [evidence:E004,E024]
| Progression, stage 2 to 3; 2 to 4; 3 to 4 (per year) | 0.039; 0.014; 0.014 | [@lim2018] | [claim:C192] [evidence:E004,E089]
| Genotype 3 relative risk, to cirrhosis; to carcinoma | 1.36; 1.93 | [@kanwal2014]; Derived from the genotype-specific hazard ratios: genotype 3 against a prevalence-weighted geometric mean of genotypes 1, 2 and 4 | [claim:C193] [evidence:E004,E090]
| Relative progression after cure, 2 to 3; 2 to 4; 3 to 4 | 0.07; 0.23; 1.0 | [@vandermeer2012; @morgan2013]; last value assumed | [claim:C194] [evidence:E004,E091,E092]
| Liver mortality, stage 3; stage 4 (per year) | 0.13; 0.43 | [@lim2018] | [claim:C195] [evidence:E004,E089]
| Relative liver mortality after cure, stage 3; stage 4 | 0.4; 0.34 | [@pageaux2022; @dang2020]; liver-related death | [claim:C196] [evidence:E004,E093,E094]
| Mortality ratio of people who use drugs, $\sigma_n$ (HCV and HIV uninfected) | 4.73 | [@vansanten2014]; All-cause; applied to everyone | [claim:C197] [evidence:E004,E044]
| Extrahepatic mortality hazard ratio, viraemic | 1.47 | [@lee2012]; HCV RNA positive against antibody negative, adjusted; $\sigma_v = \sigma_n \times$ this ratio | [claim:C198] [evidence:E004,E045]
| Background death rate by age (per 1,000 per year) | 0.20; 0.25; 0.45; 1.20; 3.35; 10.14 | [@singstat_m810141; @singstat_m810011]; Singapore residents, 2015; 60+ is the population-weighted rate for ages 60–74 | [claim:C199] [evidence:E004,E043,E095]
| Release rate by age (per year) | 0.462; 0.636; 0.454; 0.337; 0.325; 0.394 | Prison records (Section 3) | [claim:C200] [evidence:E004]
| Re-arrest rate by age (per year) | 0.548; 0.478; 0.469; 0.471; 0.384; 0.265 | Prison records (Section 3) | [claim:C201] [evidence:E004]
| Probability of eventual re-arrest, $\pi$ | 0.724 | Prison records (Section 3) | [claim:C202] [evidence:E004]
| Entry into D by age, $\beta_i$ (per year) | 221.3; 554.5; 251.4; 80.9; 18.1; 0.9 | [@singstat_drug; @singstat_m891521]; 2015 new drug abusers × 0.8610, the share mainly using heroin or methamphetamine | [claim:C203] [evidence:E004,E048,E049]

The base contact matrix $C$ is given in the model code; its source is to be documented by the authors.

# 3. Prison rate estimation

Singapore Prison Service records were restricted to people ever held for drug consumption. Consecutive stays with no gap were merged. This gave 20,720 people and 33,557 stays with admissions from 2000 to 2017; follow-up ended on 31 December 2017. [claim:C204] [evidence:E011,E096]

Release: each stay was split at the boundaries of the 10-year age groups, and a constant release hazard per age group was estimated, with a random-walk prior on the log hazards across ages. [claim:C205] [evidence:E097,E096]

Re-arrest: each interval from release to the next admission, or to the end of follow-up, was split by age in the same way. A cure-type survival model estimated the probability $\pi$ of ever being re-arrested and, for people who would be re-arrested, an age-specific hazard. [claim:C206] [evidence:E098,E096]

Both models were fitted in Stan with four chains of 4,000 sampling iterations; the largest R-hat was 1.001. Table B gives the posterior means used in the model and their 95% credible intervals. [claim:C207] [evidence:E010,E047,E096]

**Table B. Prison rates by age (per year; posterior mean and 95% credible interval).** [claim:C208] [evidence:E010]

| Age group | Release, $\lambda^{(2)}$ | Re-arrest, $\lambda^{(3)}$ | [claim:C209] [evidence:E010]
|---|---|---|
| <20 | 0.462 (0.422–0.503) | 0.548 (0.459–0.647) | [claim:C210] [evidence:E010,E047]
| 20–29 | 0.636 (0.622–0.651) | 0.478 (0.455–0.501) | [claim:C211] [evidence:E010,E047]
| 30–39 | 0.454 (0.444–0.465) | 0.469 (0.449–0.490) | [claim:C212] [evidence:E010,E047]
| 40–49 | 0.337 (0.329–0.345) | 0.471 (0.451–0.491) | [claim:C213] [evidence:E010,E047]
| 50–59 | 0.325 (0.316–0.334) | 0.384 (0.363–0.405) | [claim:C214] [evidence:E010,E047]
| 60+ | 0.394 (0.372–0.416) | 0.265 (0.235–0.298) | [claim:C215] [evidence:E010,E047]

The probability of eventual re-arrest was 0.724 (95% credible interval 0.714–0.734). In the model, people who will be re-arrested are assumed to return to injecting (F). [claim:C216] [evidence:E010,E004]

These rates come from everyone held for drug consumption, not only people who inject. [claim:C217] [evidence:E096]

# 4. Calibration

## 4.1 Targets

**Table C. Calibration targets, 2015.** [claim:C218] [evidence:E007]

| Target | <20 | 20–29 | 30–39 | 40–49 | 50–59 | 60+ | [claim:C219] [evidence:E007]
|---|---|---|---|---|---|---|
| HCV antibody prevalence in prison | 12.7% | 19.2% | 30.0% | 48.3% | 53.1% | 42.9% | [claim:C220] [evidence:E007]
| People screened in prison, end of 2015 (seroprevalence denominator) | 122 | 995 | 803 | 747 | 557 | 143 | [claim:C221] [evidence:E051]
| New drug abusers (Central Narcotics Bureau) | 257 | 644 | 292 | 94 | 21 | 1 | [claim:C222] [evidence:E005]
| First arrests (new drug abusers × 0.8610, rounded) | 221 | 554 | 251 | 81 | 18 | 1 | [claim:C223] [evidence:E005,E006,E007]

Community injectors (D + F, all ages): 11,000 (95% confidence interval 6,500–17,000) [@teo2019]. [claim:C224] [evidence:E007,E030]

The share 0.8610 = (113 + 1,014) / 1,309 is the share of the 2015 new drug abusers whose main drug was heroin or methamphetamine [@singstat_m891521]. The drug table has no age breakdown, so the same share was used at every age. It scales both the entry into D (unrounded) and the first-arrest target (rounded). [claim:C225] [evidence:E006,E004,E007,E049]

The seroprevalence targets are stored in the targets file. Recomputing them from the current processing of the prison records (positive divided by screened, Table C) gives values that differ by up to 0.5 percentage points; the reason is not recorded and should be resolved by the authors. [claim:C226] [evidence:E007,E051]

The community estimate refers to 2017; because entry is constant and nobody is treated before 2019 in any analysis, the modelled 2015 value is used for that year. [claim:C227] [evidence:E007,E039]

## 4.2 Parameters and prior

**Table D. Calibrated parameters and prior.**

| Parameter | Meaning | Prior on $\theta$ | Bounds of the scale | [claim:C228] [evidence:E050]
|---|---|---|---|
| $\theta_1$–$\theta_6$ | Log contact multiplier, one per age group | Normal(0, 1.5) | 0.01–1,000 | [claim:C229] [evidence:E050]
| $\theta_7$–$\theta_{12}$ | Log entry scale $s_i$, one per age group | Half-normal(0, 1) | 1–100 | [claim:C230] [evidence:E050]
| $\theta_{13}$ | Log first-arrest factor $c$ | Normal(0, 0.5) | 0.5–100 | [claim:C231] [evidence:E050]

The prior was fixed before fitting and did not use the data. The same prior was used for the mode search and the MCMC. [claim:C232] [evidence:E050]

## 4.3 Likelihood

Seroprevalence: each observed value $y_i$ follows Beta($p_i\phi$, $(1-p_i)\phi$) around the modelled value $p_i$, with $\phi$ = 100. First arrests: each count follows a negative binomial distribution with mean equal to the modelled flow $c\,\lambda^{(3)}_i D_i$ and size 50. Community injectors: the log estimate follows Normal(log($D + F$), 0.2453). [claim:C233] [evidence:E050,E007,E039]

## 4.4 Posterior mode

A Nelder–Mead search started from $\theta$ = 0 and 7 random perturbations of it (standard deviation 0.9 on the log scale), each with up to 5,000 iterations and up to 5 restarts. All 8 starts reached negative log posteriors within 1 of each other (19.25 to 20.13). [claim:C234] [evidence:E099,E052]

At the mode, the largest absolute seroprevalence error was 4.0 percentage points, the first-arrest factor was 2.20 and the community population was 7,096. [claim:C235] [evidence:E099]

## 4.5 MCMC

We used adaptive random-walk Metropolis [@haario2001] with 8 chains started from independent prior draws. The initial proposal covariance was 0.01 times the prior variance. Adaptation began after 5,000 proposals, used the recent half of the warm-up, was refreshed every 50 proposals and was frozen after 20,000 warm-up proposals; 5% of proposals always used the initial covariance. [claim:C236] [evidence:E008,E053]

Each chain ran 60,000 model evaluations, and every 10th retained iteration was stored. The run took 2.0 hours. Acceptance rates were 0.12 to 0.13, below the 0.15 lower limit used to flag chains, so the chains mixed slowly but converged. [claim:C237] [evidence:E008,E100]

All diagnostics used every retained iteration: rank-normalised split R-hat was at most 1.005, bulk effective sample size at least 1,641, tail effective sample size at least 1,490, and the Monte Carlo standard error of each mean at most 0.026 posterior standard deviations [@vehtari2021] (Table E; Fig A). [claim:C238] [evidence:E074,E054]

**Table E. Posterior summaries and convergence diagnostics.**

| Parameter | Median (95% credible interval), natural scale | Posterior SD / prior SD | R-hat | Bulk ESS | Tail ESS | [claim:C239] [evidence:E016]
|---|---|---|---|---|---|
| Contact, <20 | 5.62 (3.05–8.76) | 0.18 | 1.002 | 3,177 | 4,258 | [claim:C240] [evidence:E016,E074,E008]
| Contact, 20–29 | 0.062 (0.0353–0.0956) | 0.17 | 1.005 | 1,945 | 2,719 | [claim:C241] [evidence:E016,E074,E008]
| Contact, 30–39 | 0.0407 (0.0188–0.0672) | 0.21 | 1.005 | 1,641 | 1,490 | [claim:C242] [evidence:E016,E074,E008]
| Contact, 40–49 | 0.37 (0.16–0.65) | 0.24 | 1.005 | 2,106 | 2,232 | [claim:C243] [evidence:E016,E074,E008]
| Contact, 50–59 | 0.57 (0.0433–3.12) | 0.74 | 1.003 | 2,818 | 3,807 | [claim:C244] [evidence:E016,E074,E008]
| Contact, 60+ | 0.28 (0.0288–1.29) | 0.66 | 1.002 | 2,984 | 4,476 | [claim:C245] [evidence:E016,E074,E008]
| Entry scale, <20 | 1.15 (1.01–1.53) | 0.19 | 1.002 | 2,968 | 4,020 | [claim:C246] [evidence:E016,E074,E008]
| Entry scale, 20–29 | 1.15 (1.01–1.49) | 0.18 | 1.002 | 2,890 | 4,224 | [claim:C247] [evidence:E016,E074,E008]
| Entry scale, 30–39 | 1.09 (1.00–1.40) | 0.15 | 1.002 | 2,689 | 3,176 | [claim:C248] [evidence:E016,E074,E008]
| Entry scale, 40–49 | 1.08 (1.00–1.39) | 0.15 | 1.004 | 2,898 | 3,426 | [claim:C249] [evidence:E016,E074,E008]
| Entry scale, 50–59 | 1.13 (1.00–1.61) | 0.21 | 1.004 | 3,051 | 3,543 | [claim:C250] [evidence:E016,E074,E008]
| Entry scale, 60+ | 1.49 (1.02–4.05) | 0.63 | 1.004 | 2,314 | 3,074 | [claim:C251] [evidence:E016,E074,E008]
| First-arrest factor $c$ | 2.71 (1.54–5.23) | 0.72 | 1.003 | 2,822 | 4,344 | [claim:C252] [evidence:E016,E074,E008]

SD, standard deviation; ESS, effective sample size. The prior SD is that of the truncated prior. [claim:C253] [evidence:E008]

For $\theta_{5}$, $\theta_{13}$ the posterior standard deviation was more than 0.7 times the prior's, so these parameters were mainly informed by the prior (contact, 50–59; first-arrest factor $c$). The posterior median of c (2.71) was nevertheless well above the prior median of 1. [claim:C254] [evidence:E016,E008]

The entry scales were close to their lower bound of 1 for ages under 60 (medians 1.08 to 1.15); for ages 60 and over the median was 1.49 (95% credible interval 1.02–4.05). [claim:C255] [evidence:E016]

## 4.6 Fit to the targets

For each of 4,000 posterior draws we computed the modelled 2015 targets. The 95% posterior intervals of the model values (without observation noise) overlapped the target ranges for all 13 targets (main text Fig 2). [claim:C256] [evidence:E057,E056]

**Table F. Targets against the 95% posterior interval of each modelled value.** [claim:C257] [evidence:E056]

| Target | Age group | Target (95% range) | Model, 95% posterior interval | [claim:C258] [evidence:E056]
|---|---|---|---|
| Seroprevalence | <20 | 12.7% (7.0–19.9) | 6.0–18.7 | [claim:C259] [evidence:E056]
| Seroprevalence | 20–29 | 19.2% (12.1–27.4) | 13.0–27.6 | [claim:C260] [evidence:E056]
| Seroprevalence | 30–39 | 30.0% (21.5–39.3) | 22.8–39.9 | [claim:C261] [evidence:E056]
| Seroprevalence | 40–49 | 48.3% (38.6–58.0) | 42.0–54.8 | [claim:C262] [evidence:E056]
| Seroprevalence | 50–59 | 53.1% (43.4–62.8) | 43.4–55.4 | [claim:C263] [evidence:E056]
| Seroprevalence | 60+ | 42.9% (33.4–52.6) | 40.3–54.7 | [claim:C264] [evidence:E056]
| First arrests | <20 | 221 (158–293) | 206–316 | [claim:C265] [evidence:E056]
| First arrests | 20–29 | 554 (405–725) | 531–785 | [claim:C266] [evidence:E056]
| First arrests | 30–39 | 251 (180–332) | 272–373 | [claim:C267] [evidence:E056]
| First arrests | 40–49 | 81 (55–111) | 92–127 | [claim:C268] [evidence:E056]
| First arrests | 50–59 | 18 (9–28) | 22–35 | [claim:C269] [evidence:E056]
| First arrests | 60+ | 1 (0–3) | 2–7 | [claim:C270] [evidence:E056]
| Community injectors | All ages (D + F) | 11,000 (6,801–17,791) | 6,467–8,634 | [claim:C271] [evidence:E056]

## 4.7 Checks of the posterior

Direct simulation-based calibration [@talts2018]: we reran the MCMC (one chain of 45,000 evaluations, 15,000 warm-up) on 8 data sets simulated from prior draws. Pooled over 104 ranks, 95% interval coverage was 0.95, 90% coverage 0.89 and the mean rank 0.51. With 8 data sets this guards only against gross miscalibration. [claim:C272] [evidence:E101,E055]

# 5. Model population in 2015

**Table G. Modelled population in 2015 (median and 95% credible interval across posterior draws).** [claim:C273] [evidence:E057]

| Group | All people | Viraemic (a, c, t) |
|---|---|---|
| D, never imprisoned | 1,000 (511–1,767) | 67 (22–170) | [claim:C274] [evidence:E057]
| J, in prison | 8,768 (8,000–10,110) | 2,414 (2,067–2,860) | [claim:C275] [evidence:E057]
| F, released, injecting | 6,303 (5,736–7,296) | 2,300 (1,959–2,755) | [claim:C276] [evidence:E057]
| X, released, stopped | 43,510 (39,167–50,744) | 5,892 (4,856–7,216) | [claim:C277] [evidence:E057]
| D + F (active injectors outside prison) | 7,332 (6,513–8,610) | 2,373 (2,026–2,832) | [claim:C278] [evidence:E057]
| All groups | 59,599 (53,968–69,269) | 10,676 (8,953–12,867) | [claim:C279] [evidence:E057]

The modelled prison population was not a calibration target. In the prison records, 8,725 people held for drug consumption were in prison at the end of 2015, the population whose release and re-arrest rates the model uses (Section 3); 3,367 of them had a screening result and gave the seroprevalence targets. [claim:C280] [evidence:E057,E051]

# 6. Scenario implementation

Treatment in J started on 1 January 2026 in the main analysis (2019 in the sensitivity analysis) at the rate $\tau_J = -\ln(1 - 0.99995) = 9.90$ per year for people with chronic infection in every stage and age. In the coverage analysis the annual probability $p$ was 0.0, 0.5, 0.9, 0.99995, with $\tau_J = -\ln(1 - p)$. From 2026, people in F and X started at $\tau_{FX} = -\ln(1 - 0.99) = 4.61$ per year, but only until that year's capacity was used. [claim:C281] [evidence:E001,E002,E014,E015]

At the start of each year, for each of F and X, $N = u + a + c + r$ people were eligible. The number screened was the smaller of the quota and $N$. Antibody tests equalled the number screened; RNA tests equalled screened times $(a + c + r)/N$; chronic infections found, and so the year's treatment capacity, equalled screened times $c/N$. [claim:C282] [evidence:E002]

The solver located the moment in each year at which a group used its capacity and then stopped new starts in that group for the rest of the year. Unused capacity was not moved between F and X or carried over. The same person can be counted as screened in more than one year, and the model counts treatment courses, not people. [claim:C283] [evidence:E039,E002]

In J, every entrant not on treatment (u, a, c, r) was counted as having an antibody test and every antibody-positive entrant (a, c, r) an RNA test; each treatment start was costed as one course and one consultation. [claim:C284] [evidence:E002]

New infections in a year were the infections (u and r to a, in D and F) during that calendar year, and HCV deaths the liver deaths in stages 3 and 4 (deaths from HCV-related decompensated cirrhosis and liver cancer, the deaths counted by the WHO target), summed over the year (trapezoid rule over the daily solver output). The 2015 values were one year at the calibrated equilibrium; in the main analysis the 2016–2025 values, still without treatment, differed from them by at most 0.09%. Both were compared with their 2015 values. [claim:C285] [evidence:E002,E039,E076]

For each of 2,000 posterior draws (sampling seed fixed), we ran the 2015 equilibrium, the shared 2016–2025 history and all 17 scenarios to 2050, and no treatment to 2050; 2,000 of 2,000 draws were valid. The WHO targets were assessed in 2030 and the 2030 results do not depend on the end year. [claim:C286] [evidence:E009,E068,E002,E023]

In the linkage sensitivity analysis (Section 17), the year's treatment capacity in F or X was the number of chronic infections found times the linkage share $\ell$ (1 in the main analysis, 0.8 or 0.6); people not linked stay in state c and can be found again in a later year. [claim:C287] [evidence:E002,E058]

# 7. Costs

**Table H. Unit costs (2026 Singapore dollars).** [claim:C288] [evidence:E061]

| Item | Base | Range in sensitivity analysis | Basis |
|---|---|---|---|
| SOF/VEL 400/100 mg | S$40,405.30 | S$20,202.65–S$60,607.95 | Published price of US$2,577 per week for 12 weeks [@wong2019], converted at S$1.3066 per US$ [@sgd_rate]; not a procurement price | [claim:C289] [evidence:E061,E063,E066]
| Anti-HCV antibody | S$25.31 | S$12.65–S$37.97 | Published clinic charge [@nhg_dsc] | [claim:C290] [evidence:E061,E064]
| HCV RNA PCR | S$307.00 | S$153.50–S$460.50 | Published laboratory charge [@parkway_rna] | [claim:C291] [evidence:E061,E065]
| Doctor consultation | S$25.00 | S$12.50–S$37.50 | Published clinic charge [@nhg_dsc] | [claim:C292] [evidence:E061,E064]
| Ribavirin 200 mg (RBV-containing regimen sensitivity only) | S$2,209.20 | S$1,104.60–S$3,313.80 | Online retail price of S$5.26 per 200 mg tablet [@sgmeds_ribavirin], 1,000 mg a day for 12 weeks with SOF/VEL in DC [@pawlotsky2020]; used only in the regimen sensitivity analysis (Section 18); no public-sector price was found | [claim:C293] [evidence:E061,E062,E026]

The source abstract for the drug price gives US$32,325 per 12 weeks, which differs from US$2,577 times 12 (US$30,924); we used the weekly figure. Prices were not inflated to 2026. Follow-up visits, tests of cure, care navigation and genotyping were not costed. [claim:C294] [evidence:E061]

Costs were counted in the year they occurred and discounted at 3% a year to 2026; numbers of tests and courses were not discounted. Costs before 2026 were not included. All costs are the programme budget (testing, consultations and drugs): they exclude the care of people with decompensated cirrhosis or liver cancer and any savings from disease averted. [claim:C295] [evidence:E001,E002]

# 8. Additional results

Table I gives every scenario. Fig C shows which policies met each target at the median, Fig D the costs and treatment starts by group, and Fig E the yearly screening cascade in F and X. [claim:C296] [evidence:E009]

**Table I. All scenarios, 2030 and 2026–2030 totals (median and 95% uncertainty interval).** [claim:C297] [evidence:E009]

| Policy | Draws meeting incidence target | Draws meeting mortality target | Treatment starts in F and X, 2026–2030 | Extra cost over J only, S$ million | [claim:C298] [evidence:E009]
|---|---|---|---|---|
| J only | 0.0% | 0.0% | 0 (0–0) | 0.0 (0.0–0.0) | [claim:C299] [evidence:E009]
| J + 600/year, 25% to F | 0.0% | 0.0% | 429 (363–498) | 11.9 (10.0–14.0) | [claim:C300] [evidence:E009]
| J + 600/year, 50% to F | 0.0% | 0.0% | 485 (416–556) | 9.5 (8.0–11.1) | [claim:C301] [evidence:E009]
| J + 600/year, 75% to F | 0.0% | 0.0% | 533 (460–606) | 6.9 (5.9–8.0) | [claim:C302] [evidence:E009]
| J + 1,000/year, 25% to F | 0.0% | 0.0% | 705 (596–818) | 19.6 (16.4–23.0) | [claim:C303] [evidence:E009]
| J + 1,000/year, 50% to F | 0.0% | 0.0% | 788 (674–903) | 15.4 (13.0–17.9) | [claim:C304] [evidence:E009]
| J + 1,000/year, 75% to F | 0.0% | 0.0% | 847 (732–962) | 10.8 (9.2–12.4) | [claim:C305] [evidence:E009]
| J + 2,000/year, 25% to F | 0.0% | 0.0% | 1,359 (1,149–1,575) | 37.7 (31.6–44.3) | [claim:C306] [evidence:E009]
| J + 2,000/year, 50% to F | 0.0% | 0.0% | 1,474 (1,264–1,692) | 28.9 (24.4–33.7) | [claim:C307] [evidence:E009]
| J + 2,000/year, 75% to F | 38.2% | 0.0% | 1,506 (1,302–1,713) | 18.6 (15.8–21.5) | [claim:C308] [evidence:E009]
| J + 5,000/year, 25% to F | 2.6% | 0.0% | 3,043 (2,580–3,529) | 84.5 (70.8–99.1) | [claim:C309] [evidence:E009]
| J + 5,000/year, 50% to F | 99.5% | 0.0% | 3,064 (2,620–3,545) | 61.1 (51.5–71.4) | [claim:C310] [evidence:E009]
| J + 5,000/year, 75% to F | 100.0% | 0.0% | 2,743 (2,361–3,164) | 32.5 (27.7–37.8) | [claim:C311] [evidence:E009]
| J + 8,000/year, 25% to F | 94.8% | 0.0% | 4,367 (3,708–5,085) | 121.4 (102.3–142.8) | [claim:C312] [evidence:E009]
| J + 8,000/year, 50% to F | 100.0% | 0.0% | 4,157 (3,557–4,826) | 85.5 (72.3–100.4) | [claim:C313] [evidence:E009]
| J + 8,000/year, 75% to F | 100.0% | 0.0% | 3,414 (2,938–3,967) | 43.9 (37.2–51.2) | [claim:C314] [evidence:E009]
| J + uncapped screening | 100.0% | 100.0% | 8,637 (7,214–10,498) | 272.5 (227.2–334.1) | [claim:C315] [evidence:E009]

Cost sensitivity: with all unit prices halved or increased by half, the discounted cost of 5,000 tests a year with 25% to F was S$148.0 million or S$444.0 million; epidemiological results do not change. [claim:C316] [evidence:E009,E001]

# 9. Sensitivity analysis: prison treatment from 2019

This analysis repeats the main analysis with treatment in J from 1 January 2019 at the same coverage; community screening of F and X still starts in 2026. It uses the same 2,000 posterior draws (Table J; Fig F). [claim:C317] [evidence:E015,E002]

**Table J. Sensitivity analysis with prison treatment from 2019: reductions in 2030 compared with 2015 and probability of meeting both targets.** [claim:C318] [evidence:E015]

| Policy | Fall in new infections, % (95% UI) | Fall in HCV deaths, % (95% UI) | Draws meeting both targets | [claim:C319] [evidence:E015]
|---|---|---|---|
| J only | 85.0% (72.7%–89.7%) | 40.8% (39.5%–42.1%) | 0.0% | [claim:C320] [evidence:E015]
| J + 600/year, 25% to F | 86.3% (74.6%–90.5%) | 42.2% (40.9%–43.6%) | 0.0% | [claim:C321] [evidence:E015]
| J + 600/year, 50% to F | 87.5% (76.5%–91.3%) | 41.8% (40.5%–43.2%) | 0.0% | [claim:C322] [evidence:E015]
| J + 600/year, 75% to F | 88.6% (78.2%–92.1%) | 41.4% (40.1%–42.8%) | 0.0% | [claim:C323] [evidence:E015]
| J + 1,000/year, 25% to F | 87.1% (75.9%–91.0%) | 43.1% (41.8%–44.5%) | 0.0% | [claim:C324] [evidence:E015]
| J + 1,000/year, 50% to F | 88.9% (78.7%–92.4%) | 42.5% (41.2%–43.8%) | 0.0% | [claim:C325] [evidence:E015]
| J + 1,000/year, 75% to F | 90.5% (81.4%–93.5%) | 41.8% (40.5%–43.2%) | 0.0% | [claim:C326] [evidence:E015]
| J + 2,000/year, 25% to F | 88.9% (78.7%–92.4%) | 45.3% (43.9%–46.6%) | 0.0% | [claim:C327] [evidence:E015]
| J + 2,000/year, 50% to F | 91.9% (83.9%–94.6%) | 44.0% (42.7%–45.4%) | 0.0% | [claim:C328] [evidence:E015]
| J + 2,000/year, 75% to F | 94.3% (88.2%–96.2%) | 42.7% (41.4%–44.1%) | 0.0% | [claim:C329] [evidence:E015]
| J + 5,000/year, 25% to F | 93.2% (86.2%–95.5%) | 51.2% (49.4%–52.6%) | 0.0% | [claim:C330] [evidence:E015]
| J + 5,000/year, 50% to F | 97.3% (94.0%–98.4%) | 48.3% (46.7%–49.7%) | 0.0% | [claim:C331] [evidence:E015]
| J + 5,000/year, 75% to F | 99.1% (97.7%–99.5%) | 45.1% (43.7%–46.5%) | 0.0% | [claim:C332] [evidence:E015]
| J + 8,000/year, 25% to F | 96.0% (91.5%–97.4%) | 56.1% (54.0%–57.7%) | 0.0% | [claim:C333] [evidence:E015]
| J + 8,000/year, 50% to F | 99.3% (98.1%–99.7%) | 52.0% (50.2%–53.5%) | 0.0% | [claim:C334] [evidence:E015]
| J + 8,000/year, 75% to F | 99.9% (99.5%–100.0%) | 47.2% (45.7%–48.6%) | 0.0% | [claim:C335] [evidence:E015]
| J + uncapped screening | 99.9% (99.6%–100.0%) | 76.4% (76.1%–76.7%) | 100.0% | [claim:C336] [evidence:E015]

With prison treatment from 2019, new infections under J only were 34% of the 2015 level by 2025, against 100% in the main analysis. [claim:C337] [evidence:E102,E076]

# 10. Secondary outcome: liver and extrahepatic HCV deaths

The WHO mortality target counts deaths from HCV-related cirrhosis and liver cancer, so the primary outcome counts liver deaths only. As a secondary outcome we added the extrahepatic excess deaths of viraemic people, $(\sigma_v - \sigma_n)\mu_i$ times the number of viraemic people, summed over each year (Table K). [claim:C338] [evidence:E002,E039,E004]

With extrahepatic deaths included, zero of the 15 finite policies reduced HCV deaths by 65% or more at the median; prison treatment only reduced them by 25.8% (95% UI 24.4%–27.3%). [claim:C339] [evidence:E009]

**Table K. Fall in HCV deaths in 2030 compared with 2015 by death definition (main analysis).** [claim:C340] [evidence:E009]

| Policy | Liver deaths (primary), % (95% UI) | Liver and extrahepatic deaths, % (95% UI) | [claim:C341] [evidence:E009]
|---|---|---|
| J only | 22.1% (21.2%–23.0%) | 25.8% (24.4%–27.3%) | [claim:C342] [evidence:E009]
| J + 600/year, 25% to F | 24.2% (23.2%–25.1%) | 28.3% (26.8%–29.8%) | [claim:C343] [evidence:E009]
| J + 600/year, 50% to F | 23.8% (22.9%–24.8%) | 27.9% (26.5%–29.6%) | [claim:C344] [evidence:E009]
| J + 600/year, 75% to F | 23.5% (22.5%–24.5%) | 27.6% (26.1%–29.2%) | [claim:C345] [evidence:E009]
| J + 1,000/year, 25% to F | 25.5% (24.4%–26.5%) | 29.9% (28.3%–31.5%) | [claim:C346] [evidence:E009]
| J + 1,000/year, 50% to F | 24.9% (23.9%–25.9%) | 29.3% (27.7%–31.0%) | [claim:C347] [evidence:E009]
| J + 1,000/year, 75% to F | 24.3% (23.3%–25.4%) | 28.6% (27.0%–30.4%) | [claim:C348] [evidence:E009]
| J + 2,000/year, 25% to F | 28.7% (27.4%–29.8%) | 33.7% (31.8%–35.4%) | [claim:C349] [evidence:E009]
| J + 2,000/year, 50% to F | 27.5% (26.3%–28.6%) | 32.4% (30.6%–34.2%) | [claim:C350] [evidence:E009]
| J + 2,000/year, 75% to F | 26.1% (25.0%–27.3%) | 30.9% (29.2%–32.8%) | [claim:C351] [evidence:E009]
| J + 5,000/year, 25% to F | 37.1% (35.0%–38.7%) | 43.6% (40.9%–45.8%) | [claim:C352] [evidence:E009]
| J + 5,000/year, 50% to F | 34.1% (32.3%–35.5%) | 40.2% (37.8%–42.5%) | [claim:C353] [evidence:E009]
| J + 5,000/year, 75% to F | 30.2% (28.8%–31.5%) | 35.8% (33.7%–37.8%) | [claim:C354] [evidence:E009]
| J + 8,000/year, 25% to F | 44.0% (41.4%–45.9%) | 51.6% (48.4%–54.0%) | [claim:C355] [evidence:E009]
| J + 8,000/year, 50% to F | 39.4% (37.3%–41.0%) | 46.3% (43.6%–48.7%) | [claim:C356] [evidence:E009]
| J + 8,000/year, 75% to F | 33.2% (31.7%–34.5%) | 39.2% (37.0%–41.2%) | [claim:C357] [evidence:E009]
| J + uncapped screening | 71.4% (71.3%–71.6%) | 80.6% (80.0%–81.3%) | [claim:C358] [evidence:E009]

# 11. Sensitivity analysis: observed entry of new drug abusers, 2016–2025

The main analysis holds entry into D at its 2015 level in every year. Here entry in each age group from 2016 to 2025 followed the Central Narcotics Bureau count of new drug abusers in that year relative to 2015 [@singstat_drug], and the 2025 level was held to 2030; the 2015 equilibrium, the calibration and the posterior draws are unchanged (Table L; Fig H). [claim:C359] [evidence:E005,E071,E002,E048]

Prison treatment only reduced new infections by 56.0% (95% UI 45.1%–61.9%) and liver deaths by 22.2% (95% UI 21.4%–23.1%) (main analysis 51.5% and 22.1%). Six finite policies met the incidence target (main analysis 5) and zero met the mortality target (main analysis 0). [claim:C360] [evidence:E071,E009]

**Table L. Sensitivity analysis with observed entry, 2016–2025: reductions in 2030 compared with 2015 and probability of meeting both targets.** [claim:C361] [evidence:E071]

| Policy | Fall in new infections, % (95% UI) | Fall in liver deaths, % (95% UI) | Draws meeting both targets | [claim:C362] [evidence:E071]
|---|---|---|---|
| J only | 56.0% (45.1%–61.9%) | 22.2% (21.4%–23.1%) | 0.0% | [claim:C363] [evidence:E071]
| J + 600/year, 25% to F | 59.4% (48.5%–65.0%) | 24.3% (23.4%–25.2%) | 0.0% | [claim:C364] [evidence:E071]
| J + 600/year, 50% to F | 62.7% (51.8%–67.9%) | 24.0% (23.1%–24.9%) | 0.0% | [claim:C365] [evidence:E071]
| J + 600/year, 75% to F | 65.7% (55.0%–70.8%) | 23.6% (22.8%–24.6%) | 0.0% | [claim:C366] [evidence:E071]
| J + 1,000/year, 25% to F | 61.6% (50.7%–66.9%) | 25.7% (24.7%–26.6%) | 0.0% | [claim:C367] [evidence:E071]
| J + 1,000/year, 50% to F | 66.8% (56.1%–71.7%) | 25.1% (24.2%–26.1%) | 0.0% | [claim:C368] [evidence:E071]
| J + 1,000/year, 75% to F | 71.5% (61.3%–76.2%) | 24.5% (23.6%–25.5%) | 0.0% | [claim:C369] [evidence:E071]
| J + 2,000/year, 25% to F | 66.8% (56.1%–71.7%) | 28.9% (27.7%–30.0%) | 0.0% | [claim:C370] [evidence:E071]
| J + 2,000/year, 50% to F | 75.7% (66.2%–80.0%) | 27.8% (26.6%–28.8%) | 0.0% | [claim:C371] [evidence:E071]
| J + 2,000/year, 75% to F | 82.9% (74.9%–86.6%) | 26.4% (25.3%–27.5%) | 0.0% | [claim:C372] [evidence:E071]
| J + 5,000/year, 25% to F | 79.6% (70.7%–83.6%) | 37.4% (35.5%–39.0%) | 0.0% | [claim:C373] [evidence:E071]
| J + 5,000/year, 50% to F | 92.6% (87.8%–94.9%) | 34.4% (32.7%–35.8%) | 0.0% | [claim:C374] [evidence:E071]
| J + 5,000/year, 75% to F | 97.9% (95.6%–98.9%) | 30.5% (29.1%–31.6%) | 0.0% | [claim:C375] [evidence:E071]
| J + 8,000/year, 25% to F | 88.5% (82.1%–91.5%) | 44.4% (41.9%–46.3%) | 0.0% | [claim:C376] [evidence:E071]
| J + 8,000/year, 50% to F | 98.4% (96.4%–99.2%) | 39.7% (37.7%–41.3%) | 0.0% | [claim:C377] [evidence:E071]
| J + 8,000/year, 75% to F | 99.8% (98.8%–99.9%) | 33.4% (31.9%–34.6%) | 0.0% | [claim:C378] [evidence:E071]
| J + uncapped screening | 99.8% (98.8%–99.9%) | 71.5% (71.3%–71.6%) | 100.0% | [claim:C379] [evidence:E071]

# 12. Sensitivity analysis: share of genotype 3

The main analysis assumes that 78% of infections are genotype 3 [@zhao2019]. Here the share was 10% or 50%. The share moves the genotype-weighted progression rates and the cure rates (Section 1.4): with RBV-free treatment, cure in decompensated cirrhosis was 85.5% at 10% and 67.5% at 50%, against 54.9% in the main analysis. The calibrated parameters and the posterior draws were not refitted (Table M). [claim:C380] [evidence:E072,E004,E087]

Prison treatment only reduced liver deaths by 19.7% (95% UI 18.8%–20.7%) at 10% and 21.2% (95% UI 20.3%–22.1%) at 50% (main analysis 22.1%); uncapped screening reduced them by 71.1% and 71.3%. The same policies met each target as in the main analysis. [claim:C381] [evidence:E072,E009]

**Table M. Sensitivity analysis with a genotype 3 share of 10% and 50%: falls in 2030 compared with 2015 (median, 95% UI).** [claim:C382] [evidence:E072]

| Policy | New infections, 10% | Liver deaths, 10% | New infections, 50% | Liver deaths, 50% | [claim:C383] [evidence:E072]
|---|---|---|---|---|
| J only | 51.2% (40.2%–56.9%) | 19.7% (18.8%–20.7%) | 51.4% (40.4%–57.1%) | 21.2% (20.3%–22.1%) | [claim:C384] [evidence:E072]
| J + 600/year, 25% to F | 54.6% (43.6%–60.1%) | 22.0% (21.1%–23.0%) | 54.8% (43.9%–60.3%) | 23.3% (22.4%–24.3%) | [claim:C385] [evidence:E072]
| J + 600/year, 50% to F | 57.9% (47.1%–63.3%) | 21.6% (20.6%–22.6%) | 58.1% (47.3%–63.5%) | 22.9% (22.0%–24.0%) | [claim:C386] [evidence:E072]
| J + 600/year, 75% to F | 61.1% (50.4%–66.4%) | 21.1% (20.2%–22.1%) | 61.3% (50.6%–66.5%) | 22.5% (21.6%–23.6%) | [claim:C387] [evidence:E072]
| J + 1,000/year, 25% to F | 56.8% (46.0%–62.2%) | 23.5% (22.5%–24.6%) | 57.0% (46.2%–62.4%) | 24.7% (23.7%–25.7%) | [claim:C388] [evidence:E072]
| J + 1,000/year, 50% to F | 62.2% (51.6%–67.4%) | 22.8% (21.8%–23.8%) | 62.3% (51.8%–67.5%) | 24.1% (23.1%–25.1%) | [claim:C389] [evidence:E072]
| J + 1,000/year, 75% to F | 67.0% (56.8%–71.9%) | 22.0% (21.0%–23.0%) | 67.2% (56.9%–72.1%) | 23.4% (22.4%–24.4%) | [claim:C390] [evidence:E072]
| J + 2,000/year, 25% to F | 62.2% (51.6%–67.4%) | 27.1% (25.8%–28.3%) | 62.3% (51.8%–67.5%) | 28.1% (26.8%–29.2%) | [claim:C391] [evidence:E072]
| J + 2,000/year, 50% to F | 71.5% (61.8%–76.1%) | 25.6% (24.3%–26.8%) | 71.6% (61.9%–76.2%) | 26.8% (25.5%–27.9%) | [claim:C392] [evidence:E072]
| J + 2,000/year, 75% to F | 79.3% (70.9%–83.4%) | 23.9% (22.7%–25.0%) | 79.3% (71.0%–83.4%) | 25.3% (24.1%–26.4%) | [claim:C393] [evidence:E072]
| J + 5,000/year, 25% to F | 75.6% (66.5%–80.0%) | 36.6% (34.4%–38.3%) | 75.7% (66.6%–80.0%) | 36.9% (34.8%–38.5%) | [claim:C394] [evidence:E072]
| J + 5,000/year, 50% to F | 90.1% (84.3%–93.0%) | 32.9% (31.0%–34.3%) | 90.1% (84.3%–93.0%) | 33.6% (31.8%–35.0%) | [claim:C395] [evidence:E072]
| J + 5,000/year, 75% to F | 96.8% (93.8%–98.2%) | 28.2% (26.8%–29.5%) | 96.8% (93.7%–98.2%) | 29.4% (28.0%–30.7%) | [claim:C396] [evidence:E072]
| J + 8,000/year, 25% to F | 85.4% (78.3%–88.9%) | 44.2% (41.4%–46.3%) | 85.4% (78.3%–88.9%) | 44.1% (41.5%–46.1%) | [claim:C397] [evidence:E072]
| J + 8,000/year, 50% to F | 97.5% (94.9%–98.7%) | 38.7% (36.5%–40.5%) | 97.5% (94.9%–98.7%) | 39.2% (37.0%–40.8%) | [claim:C398] [evidence:E072]
| J + 8,000/year, 75% to F | 99.7% (98.6%–99.9%) | 31.5% (29.9%–32.9%) | 99.7% (98.6%–99.9%) | 32.5% (31.0%–33.8%) | [claim:C399] [evidence:E072]
| J + uncapped screening | 99.8% (98.8%–99.9%) | 71.1% (70.9%–71.2%) | 99.8% (98.7%–99.9%) | 71.3% (71.2%–71.5%) | [claim:C400] [evidence:E072]

# 13. One-way sensitivity analysis of the fixed inputs

The uncertainty intervals cover the 13 calibrated parameters only. To show how much the fixed inputs matter, we held the calibrated parameters at the posterior mode (Section 4.4) and set each fixed input in turn to the low and the high end of its range, without refitting, running all 17 policies each time (Table N; Fig G). Ranges are the intervals of the technical parameter table where given, and otherwise from the literature; prison rates use the 95% credible intervals of the rate models (Table B). Inputs from one estimate were moved together (the two genotype 3 relative risks for cirrhosis, the two for carcinoma, and progression to carcinoma from stages 2 and 3). Treatment duration and background death rates were not varied. [claim:C401] [evidence:E069,E070,E103,E093]

**Table N. Fixed inputs varied in the one-way sensitivity analysis.** [claim:C402] [evidence:E070]

| Input | Base | Low | High | Source of range | [claim:C403] [evidence:E070]
|---|---|---|---|---|
| Transmission probability q | 0.0057 | 0.0032 | 0.0105 | PDF Table 1 (Boelen 2014) | [claim:C404] [evidence:E070]
| Spontaneous clearance | 0.26 | 0.22 | 0.29 | PDF Table 1 (Micallef 2006) | [claim:C405] [evidence:E070]
| Acute duration (years) | 0.4932 | 0.25 | 1 | Grebely 2014 (3-12 months) | [claim:C406] [evidence:E070]
| GT3 share | 0.78; 0.9787; 0.549; 0.8818; 0.8818 | 0.74; 0.9792; 0.567; 0.8838; 0.8838 | 0.82; 0.9782; 0.531; 0.8798; 0.8798 | PDF Table 1 (Zhao 2019) | [claim:C407] [evidence:E070]
| NC to CC | 0.027 | 0.02543 | 0.02857 | PDF Table 2 (Thein 2008) | [claim:C408] [evidence:E070]
| CC to DC | 0.039 | 0.02183 | 0.06072 | PDF Table 2 (Lim 2018) | [claim:C409] [evidence:E070]
| CC/DC to HCC | 0.014; 0.014 | 0.00155; 0.00155 | 0.03875; 0.03875 | PDF Table 2 (Lim 2018, one parameter) | [claim:C410] [evidence:E070]
| GT3 RR, cirrhosis | 1.36; 1.36 | 1.27; 1.27 | 1.46; 1.46 | PDF Table 2 (derived from Kanwal 2014) | [claim:C411] [evidence:E070]
| GT3 RR, HCC | 1.93; 1.93 | 1.71; 1.71 | 2.17; 2.17 | PDF Table 2 (derived from Kanwal 2014) | [claim:C412] [evidence:E070]
| Post-SVR RR, CC to DC | 0.07 | 0.03 | 0.2 | PDF Table 2 (van der Meer 2012) | [claim:C413] [evidence:E070]
| Post-SVR RR, CC to HCC | 0.23 | 0.16 | 0.35 | PDF Table 2 (Morgan 2013) | [claim:C414] [evidence:E070]
| Post-SVR RR, DC to HCC | 1 | 0.52 | 1 | Pageaux 2022 (HR 0.52); base 1 assumed | [claim:C415] [evidence:E070]
| Liver mortality, DC | 0.13 | 0.111 | 0.1502 | PDF Table 2 (Lim 2018) | [claim:C416] [evidence:E070]
| Liver mortality, HCC | 0.43 | 0.3719 | 0.4892 | PDF Table 2 (Lim 2018) | [claim:C417] [evidence:E070]
| Post-SVR mortality RR, DC | 0.4 | 0.17 | 0.96 | Pageaux 2022 (liver death HR 0.40, 0.17-0.96) | [claim:C418] [evidence:E070]
| Post-SVR mortality RR, HCC | 0.34 | 0.13 | 0.88 | Dang 2020 (liver death HR 0.34, 0.13-0.88) | [claim:C419] [evidence:E070]
| PWID SMR | 4.73; 6.953 | 3.47; 5.101 | 6.45; 9.482 | van Santen 2014 Table 3 | [claim:C420] [evidence:E070]
| Extrahepatic HR, viraemic | 6.953 | 5.818 | 8.372 | Lee 2012 Table 3 | [claim:C421] [evidence:E070]
| SVR GT3, NC/CC | 0.9787 | 0.9725 | 0.9834 | PDF Table 1 (EASL 2020) | [claim:C422] [evidence:E070]
| SVR other GT, NC/CC | 0.9787 | 0.9778 | 0.9794 | PDF Table 1 (EASL 2020) | [claim:C423] [evidence:E070]
| SVR GT3, DC (RBV-free) | 0.549 | 0.2994 | 0.8142 | PDF Table 1 (EASL 2020; Xiao 2025) | [claim:C424] [evidence:E070]
| SVR other GT, DC (RBV-free) | 0.549 | 0.5314 | 0.5622 | PDF Table 1 (EASL 2020; Xiao 2025) | [claim:C425] [evidence:E070]
| SVR GT3, HCC (RBV+) | 0.8818; 0.8818 | 0.757; 0.757 | 0.9676; 0.9676 | PDF Table 1 (EASL 2020; Xiao 2025) | [claim:C426] [evidence:E070]
| SVR other GT, HCC (RBV+) | 0.8818; 0.8818 | 0.8708; 0.8708 | 0.8884; 0.8884 | PDF Table 1 (EASL 2020; Xiao 2025) | [claim:C427] [evidence:E070]
| Release rates | 0.462; 0.636; 0.454; 0.337; 0.325; 0.394 | 0.4224; 0.6215; 0.4441; 0.329; 0.3161; 0.3722 | 0.5033; 0.6513; 0.4648; 0.3449; 0.3343; 0.4158 | Stan fit 95% interval | [claim:C428] [evidence:E070]
| Re-arrest rates | 0.548; 0.478; 0.469; 0.471; 0.384; 0.265 | 0.4594; 0.4555; 0.4489; 0.451; 0.3632; 0.2349 | 0.6473; 0.5006; 0.4897; 0.4908; 0.405; 0.298 | Stan fit 95% interval | [claim:C429] [evidence:E070]
| Return to injecting after release | 0.724 | 0.7136 | 0.7344 | Stan fit 95% interval | [claim:C430] [evidence:E070]

For j only, the fall in new infections at the mode was 53.9% and ranged from 8.5% (transmission probability q, high) to 57.5% (re-arrest rates, high); the fall in liver deaths was 22.1% and ranged from 18.8% (CC/DC to HCC, low) to 26.1% (CC/DC to HCC, high). [claim:C431] [evidence:E017]

For J + 8,000/year, 25% to F, the fall in new infections at the mode was 87.8% and ranged from 57.6% (transmission probability q, high) to 89.9% (acute duration, low); the fall in liver deaths was 45.0% and ranged from 37.7% (post-SVR mortality RR, DC, high) to 49.3% (post-SVR mortality RR, HCC, low). [claim:C432] [evidence:E017]

Pass or fail at the mode changed for at least one policy when one of these inputs was moved: acute duration (both ends); re-arrest rates (both ends); post-SVR mortality RR, DC (high end); transmission probability q (high end) (output/tornado/pass_flips.csv). With transmission probability q at its low end or PWID SMR at its low end, the 2015 snapshot was not at equilibrium after 150 years and the run was excluded. [claim:C433] [evidence:E079,E017]

# 14. Assumptions and limitations

Table O lists the main assumptions of the model and analysis, the basis for each and its likely effect on the results. Where the direction of an effect is not clear, the table says so.

**Table O. Main assumptions, their basis and likely effect on the results.**

| Area | Assumption | Basis | Likely effect |
|---|---|---|---|
| Who injects | New drug abusers whose main drug was heroin or methamphetamine (86.1%) are the people who start injecting | 113 heroin and 1,014 methamphetamine of 1,309 new abusers in 2015 [@singstat_m891521]; the table records the main drug, not the route of use | Non-injecting users of these drugs raise entry; injectors of other drugs are missed. Net direction unknown | [claim:C434] [evidence:E006,E049]
| Who injects | The same share at every age | The drug table has no age breakdown | Direction unknown; the entry scales can raise entry in any age group | [claim:C435] [evidence:E006,E050]
| Entry | Entry into D is at least the scaled 2015 count and is the same in every year, before and after 2015 | Only 2015 counts were used; entry scales are bounded below by 1 | A fall in new injectors after 2015 would make the reductions larger than modelled; a rise would make them smaller | [claim:C436] [evidence:E004,E039,E050]
| Steady state | The epidemic was at equilibrium in 2015 after 150 model years with constant parameters | Needed to start the model without historical data (Section 1.6) | Past trends are ignored; the 2016–2025 history without treatment stays at the 2015 level | [claim:C437] [evidence:E039,E046]
| First arrest | The first-arrest rate is $c$ times the re-arrest rate, with the same age pattern | The records contain only people who were arrested; $c$ is calibrated | $c$ is mainly informed by its prior (posterior SD 72% of the prior's) | [claim:C438] [evidence:E004,E016]
| Release | Released people who will be re-arrested (72.4%) return to injecting (F); the others stop permanently (X) and are never re-arrested | Cure-type survival model of re-arrest (Section 3) | Relapse after a long gap would put more infections into F; people in X can be reached only by community screening | [claim:C439] [evidence:E010,E004]
| Prison rates | Release and re-arrest rates are constant over time and the same in every HCV state | Estimated from records of people held for drug consumption, admissions 2000–2017 | Direction unknown | [claim:C440] [evidence:E010,E011,E004]
| Prison population | J represents everyone held for drug consumption, and its seroprevalence is that of the screened subset | Modelled 8,768 against 8,725 people held for drug consumption at the end of 2015, of whom 3,367 were screened | If people screened differ from the other people held, the prison seroprevalence targets, and so transmission, are biased; direction unknown | [claim:C441] [evidence:E057,E051]
| Transmission | Only people in D and F transmit and are infected; there is no transmission in prison or after people stop injecting | Model structure (Section 1.2) | Any transmission in prison would add infections that prison treatment could prevent | [claim:C442] [evidence:E039]
| Mixing | Contact depends only on age, through a base matrix with a calibrated multiplier per age group, and is the same for D and F; reinfection occurs at the same rate as first infection | Model structure (Section 1.2) | High-risk networks are not represented; direction unknown | [claim:C443] [evidence:E039,E004]
| Natural history | Progression, clearance and treatment efficacy come from the literature, with a fixed genotype mix | Table A | Not included in the uncertainty intervals; Section 13 varies each value one at a time, and Section 12 the genotype mix | [claim:C444] [evidence:E004,E017]
| Mortality | All PWID, including those who stopped injecting, die of causes other than liver disease at the 2015 Singapore rate (ages 60–74 for the oldest group) times 4.73, and viraemic people times 1.47 more; liver deaths occur only in decompensated cirrhosis and liver cancer | Mortality ratio of people who use drugs without HCV [@vansanten2014]; extrahepatic hazard ratio of viraemic infection from a general-population cohort [@lee2012] | The extrahepatic excess is not found in every cohort [@piselli2021]; it does not enter the WHO outcome (Section 10) | [claim:C445] [evidence:E004,E039,E044,E045,E082]
| Seroprevalence targets | Antibody prevalence among people in prison with a screening result represents people in J by age | Prison records, December 2014 to February 2016 (Section 4.1) | Targets differ from the current processing of the records by up to 0.5 percentage points | [claim:C446] [evidence:E007,E051]
| Community target | The 2017 network scale-up estimate applies to 2015 | Entry is constant and there is no treatment before 2019 in any analysis | Small if the injecting population changed little between 2015 and 2017 | [claim:C447] [evidence:E007]
| Treatment history | Nobody was treated before 2026 in the main analysis | Start and coverage of treatment in prison are not recorded in the project data [@prison2021; @tan2023] | Understates past treatment; the sensitivity analysis (Section 9) gives the other bound | [claim:C448] [evidence:E001,E015,E022,E031]
| Prison treatment | People with chronic infection in J start treatment with annual probability 0.99995 in the main analysis | Policy assumption; varied from 0 in the coverage analysis | Close to the most that prison treatment can achieve in the model | [claim:C449] [evidence:E001,E014]
| Screening | Tests are spread over each group in proportion to its HCV states, with perfect linkage within capacity, no loss to follow-up and repeat screening allowed; D is never screened or treated | Aggregate model (Section 6) | Real programmes will find and treat fewer people for the same number of tests; Section 17 lowers linkage to 80% and 60% | [claim:C450] [evidence:E002,E058]
| Treatment completion | Everyone who starts treatment completes it, and cure follows at trial efficacy | Not varied | Overstates cures, more so in the community than in prison | [claim:C451] [evidence:E002,E004]
| Stages and regimen | Every liver stage is treated with a 12-week sofosbuvir–velpatasvir course; cure in decompensated cirrhosis uses the rate without ribavirin and in liver cancer the rate with ribavirin, and only the drug without ribavirin is costed | Policy assumption; EASL recommendations [@pawlotsky2020] | Section 18: treating only early stages lowers every fall in liver deaths; one consistent regimen in both advanced stages changes little | [claim:C452] [evidence:E002,E004,E059,E060,E026]
| Time horizon | Entry of new injectors, prison rates, prices and treatment efficacy stay at their current values to 2050 | Needed for a long horizon; liver deaths lag infection by decades [@thein2008] | Long-horizon results are scenarios, not forecasts; a fall in new injectors would lower the infections averted by every strategy | [claim:C453] [evidence:E001,E023,E024]
| Comparators | J only (prison treatment at the main coverage from 2026, no community screening) is the status quo; no treatment is the counterfactual for outcomes averted | Policy design | Incremental results depend on the status quo; past prison treatment is not modelled (Section 9) | [claim:C454] [evidence:E001,E012]
| Programme budget | Costs include testing, consultations and drugs only; care for advanced liver disease and savings from disease averted are excluded | Section 7 | Understates the value of strategies that avert liver disease | [claim:C455] [evidence:E002,E001]
| Decision analysis | Five criteria with equal weights in the main analysis; benefits undiscounted; min–max normalisation within each strategy set; TOPSIS among Pareto-efficient strategies | Section 16 | Ranks depend on the weights, on the criteria (infections averted and treatment courses are correlated) and on the set of strategies compared | [claim:C456] [evidence:E013,E019]
| Targets | Reductions are measured against the modelled 2015 yearly numbers, and a target is met if the median reduction reaches it | WHO 2030 targets for incidence and mortality | Results depend on the modelled 2015 level, not on observed counts | [claim:C457] [evidence:E002,E001]
| Costs | Published charges and a published drug price, not inflated and not payer costs; follow-up visits, tests of cure and care navigation are excluded | Section 7 | Totals scale almost directly with the drug price | [claim:C458] [evidence:E061,E001]
| Uncertainty | Intervals reflect posterior uncertainty in the 13 calibrated parameters only, given the fixed inputs; the model is deterministic | Section 4 | Fixed inputs, structural, price, uptake, linkage and completion uncertainty are not included, so intervals are likely too narrow; Section 13 shows the effect of each fixed input and Section 17 of linkage | [claim:C459] [evidence:E009,E008,E017,E058]

# 15. Cumulative outcomes and cost per outcome averted, 2026–2030 and 2026–2050

For each posterior draw, new infections and liver deaths were summed over 2026–2030 and 2026–2050 and subtracted from the totals without treatment or with J only. Outcomes averted are not discounted. The cost per outcome averted against J only is the incremental programme budget (discounted at 3% to 2026) divided by the outcomes averted discounted at the same rate; it is not computed in a draw with fewer than one outcome averted. Entry of new injectors is held at its 2015 level to 2050 (Table P, Table Q). [claim:C460] [evidence:E002,E012,E001]

**Table P. New infections and liver deaths averted against no treatment (median, 95% UI).** [claim:C461] [evidence:E012]

| Policy | Infections averted, 2026–2030 | Liver deaths averted, 2026–2030 | Infections averted, 2026–2050 | Liver deaths averted, 2026–2050 | [claim:C462] [evidence:E012]
|---|---|---|---|---|
| J only | 786 (584–960) | 120 (103–144) | 9,892 (8,279–11,843) | 1,651 (1,397–1,983) | [claim:C463] [evidence:E012]
| J + 600/year, 25% to F | 851 (647–1,031) | 130 (111–154) | 10,182 (8,572–12,120) | 1,785 (1,511–2,133) | [claim:C464] [evidence:E012]
| J + 600/year, 50% to F | 916 (712–1,097) | 129 (110–153) | 10,423 (8,869–12,411) | 1,752 (1,485–2,098) | [claim:C465] [evidence:E012]
| J + 600/year, 75% to F | 979 (772–1,164) | 128 (109–152) | 10,652 (9,076–12,639) | 1,716 (1,454–2,059) | [claim:C466] [evidence:E012]
| J + 1,000/year, 25% to F | 894 (690–1,075) | 137 (117–162) | 10,344 (8,771–12,338) | 1,865 (1,577–2,225) | [claim:C467] [evidence:E012]
| J + 1,000/year, 50% to F | 1,000 (792–1,184) | 135 (115–160) | 10,717 (9,147–12,722) | 1,813 (1,535–2,165) | [claim:C468] [evidence:E012]
| J + 1,000/year, 75% to F | 1,103 (894–1,296) | 133 (113–157) | 11,019 (9,482–13,048) | 1,755 (1,488–2,101) | [claim:C469] [evidence:E012]
| J + 2,000/year, 25% to F | 1,000 (792–1,184) | 152 (130–179) | 10,717 (9,147–12,722) | 2,038 (1,720–2,427) | [claim:C470] [evidence:E012]
| J + 2,000/year, 50% to F | 1,204 (996–1,404) | 148 (127–175) | 11,270 (9,728–13,333) | 1,950 (1,649–2,323) | [claim:C471] [evidence:E012]
| J + 2,000/year, 75% to F | 1,393 (1,183–1,612) | 144 (123–169) | 11,678 (10,095–13,749) | 1,842 (1,561–2,196) | [claim:C472] [evidence:E012]
| J + 5,000/year, 25% to F | 1,301 (1,089–1,511) | 195 (167–228) | 11,488 (9,931–13,555) | 2,392 (2,016–2,849) | [claim:C473] [evidence:E012]
| J + 5,000/year, 50% to F | 1,722 (1,494–1,972) | 185 (158–216) | 12,198 (10,524–14,366) | 2,253 (1,900–2,676) | [claim:C474] [evidence:E012]
| J + 5,000/year, 75% to F | 2,036 (1,781–2,327) | 170 (146–199) | 12,593 (10,856–14,825) | 2,045 (1,730–2,433) | [claim:C475] [evidence:E012]
| J + 8,000/year, 25% to F | 1,567 (1,348–1,798) | 233 (198–272) | 11,969 (10,327–14,100) | 2,597 (2,183–3,103) | [claim:C476] [evidence:E012]
| J + 8,000/year, 50% to F | 2,087 (1,824–2,387) | 215 (184–251) | 12,651 (10,897–14,892) | 2,453 (2,066–2,922) | [claim:C477] [evidence:E012]
| J + 8,000/year, 75% to F | 2,375 (2,055–2,748) | 190 (162–222) | 12,950 (11,111–15,284) | 2,197 (1,853–2,613) | [claim:C478] [evidence:E012]
| J + uncapped screening | 2,402 (2,065–2,862) | 473 (394–577) | 12,981 (11,132–15,425) | 3,085 (2,574–3,766) | [claim:C479] [evidence:E012]

**Table Q. Outcomes averted, incremental programme budget and cost per outcome averted against prison treatment only, 2026–2050 (median, 95% UI).** [claim:C480] [evidence:E012]

| Policy | Infections averted | Liver deaths averted | Incremental budget, S$ million | S$ per infection averted | S$ per liver death averted | [claim:C481] [evidence:E012]
|---|---|---|---|---|---|
| J + 600/year, 25% to F | 276 (205–430) | 134 (110–160) | 21.6 (17.3–26.1) | 103,159 (63,371–136,003) | 243,501 (219,979–254,525) | [claim:C482] [evidence:E012]
| J + 600/year, 50% to F | 519 (386–819) | 101 (83–120) | 9.4 (5.0–12.6) | 23,983 (9,108–36,144) | 141,235 (78,774–171,049) | [claim:C483] [evidence:E012]
| J + 600/year, 75% to F | 736 (546–1,166) | 65 (54–77) | −2.6 (−8.6 to 0.1) | −4,613 (−10,375 to 234) | −58,670 (−188,085 to 2,432) | [claim:C484] [evidence:E012]
| J + 1,000/year, 25% to F | 442 (328–694) | 214 (176–255) | 34.2 (27.3–41.3) | 101,661 (61,863–133,790) | 240,590 (216,266–251,694) | [claim:C485] [evidence:E012]
| J + 1,000/year, 50% to F | 802 (595–1,271) | 163 (134–193) | 15.6 (8.4–20.6) | 25,505 (9,708–37,931) | 145,032 (81,300–173,647) | [claim:C486] [evidence:E012]
| J + 1,000/year, 75% to F | 1,098 (816–1,740) | 104 (87–123) | −2.9 (−12.3 to 1.3) | −3,339 (−9,870 to 1,810) | −40,297 (−169,338 to 17,948) | [claim:C487] [evidence:E012]
| J + 2,000/year, 25% to F | 802 (595–1,271) | 388 (319–461) | 60.6 (48.3–73.1) | 98,255 (58,487–129,206) | 234,177 (208,254–245,415) | [claim:C488] [evidence:E012]
| J + 2,000/year, 50% to F | 1,345 (1,004–2,124) | 299 (247–355) | 30.6 (17.1–39.6) | 29,021 (11,531–42,186) | 152,876 (90,311–179,053) | [claim:C489] [evidence:E012]
| J + 2,000/year, 75% to F | 1,732 (1,300–2,719) | 192 (159–226) | 0.0 (−16.0 to 6.7) | −31 (−8,006 to 5,793) | −331 (−121,385 to 50,486) | [claim:C490] [evidence:E012]
| J + 5,000/year, 25% to F | 1,554 (1,163–2,453) | 740 (612–884) | 111.8 (89.1–135.4) | 90,656 (52,927–118,184) | 221,214 (193,066–232,363) | [claim:C491] [evidence:E012]
| J + 5,000/year, 50% to F | 2,233 (1,697–3,462) | 603 (500–716) | 68.8 (44.4–86.3) | 37,792 (17,822–51,877) | 168,687 (116,538–188,864) | [claim:C492] [evidence:E012]
| J + 5,000/year, 75% to F | 2,617 (1,996–3,964) | 395 (327–467) | 20.1 (−4.5 to 31.8) | 9,300 (−1,566 to 16,801) | 75,064 (−18,427 to 112,127) | [claim:C493] [evidence:E012]
| J + 8,000/year, 25% to F | 2,015 (1,523–3,142) | 947 (782–1,138) | 140.7 (111.9–170.8) | 86,204 (50,639–111,508) | 214,271 (186,161–225,368) | [claim:C494] [evidence:E012]
| J + 8,000/year, 50% to F | 2,671 (2,040–4,035) | 802 (664–957) | 97.7 (67.8–120.4) | 44,116 (22,710–58,676) | 177,400 (132,172–194,618) | [claim:C495] [evidence:E012]
| J + 8,000/year, 75% to F | 2,975 (2,261–4,452) | 546 (454–648) | 43.7 (14.3–59.0) | 17,491 (4,327–26,673) | 116,568 (41,437–148,044) | [claim:C496] [evidence:E012]
| J + uncapped screening | 3,010 (2,270–4,545) | 1,433 (1,176–1,788) | 274.1 (224.9–338.8) | 108,262 (68,991–134,687) | 256,236 (231,967–268,537) | [claim:C497] [evidence:E012]

Negative costs per outcome averted mean that the policy needed a smaller programme budget than J only while averting more outcomes, because the infections it prevented did not need treatment later. A ratio of medians differs from the median ratio shown. Yearly trajectories to 2050 are in output/scenarios_2026/scenario_trajectories_long.csv. [claim:C498] [evidence:E012,E023]

# 16. Strategy selection

Criteria (per strategy and horizon): infections averted and liver deaths averted against no treatment (benefits), the probability of meeting both WHO targets in 2030 (benefit; in each draw 0 or 1), and the discounted programme budget and the number of treatment courses (costs). Each criterion was rescaled by min–max normalisation across the strategy set, with costs reverse-coded ($1 - $ normalised value). A strategy was Pareto-efficient if no other was at least as good on every criterion and better on one. TOPSIS [@hwang1981] was applied to the Pareto-efficient strategies of the normalised matrix: with weights $w_j$ summing to 1, $D^+ = \sqrt{\sum_j w_j^2 (1 - n_j)^2}$, $D^- = \sqrt{\sum_j w_j^2 n_j^2}$ and closeness $D^-/(D^+ + D^-)$. [claim:C499] [evidence:E013,E041]

The efficiency frontier [@cantor1994] used the programme budget and one benefit at a time: strategies that cost no less and gained no more than another (one strictly) were dominated; among the rest, ordered by cost, a strategy whose ratio of incremental cost to incremental benefit against the previous one exceeded that of the next was extendedly dominated, repeatedly until the ratios rose along the frontier. [claim:C500] [evidence:E013,E067]

Uncertainty: Pareto efficiency, TOPSIS and the budget rule were repeated in each of the 2,000 posterior draws. Weight sensitivity: equal weights; each criterion's weight doubled or set to zero in turn; benefits only; costs only; and 1,000 weight vectors drawn uniformly from the simplex (normalised exponential variates, seed fixed). Budget caps were round numbers spanning the range of programme budgets in the set. [claim:C501] [evidence:E013,E019]

Over 2026–2030, 13 of the 17 policies were Pareto-efficient, TOPSIS with equal weights ranked J + uncapped screening first (in 100% of draws), and the lowest cost per outcome averted against no treatment was with J + 8,000/year, 75% to F for infections and J + uncapped screening for liver deaths. Tables R–T give the results over 2026–2050. [claim:C502] [evidence:E018]

**Table R. Cost-effectiveness frontier, 2026–2050 (posterior medians).** [claim:C503] [evidence:E020]

| Benefit | Policy | Programme budget, S$ million | Benefit averted | Status | S$ per extra outcome averted against the previous frontier strategy | [claim:C504] [evidence:E020]
|---|---|---|---|---|---|
| Infections | J + 1,000/year, 75% to F | 265.6 | 11,019 | frontier | – | [claim:C505] [evidence:E020]
| Infections | J + 600/year, 75% to F | 265.9 | 10,652 | dominated | – | [claim:C506] [evidence:E020]
| Infections | J + 2,000/year, 75% to F | 268.1 | 11,678 | frontier | 3,831 | [claim:C507] [evidence:E020]
| Infections | J only | 268.7 | 9,892 | dominated | – | [claim:C508] [evidence:E020]
| Infections | J + 600/year, 50% to F | 278.2 | 10,423 | dominated | – | [claim:C509] [evidence:E020]
| Infections | J + 1,000/year, 50% to F | 284.4 | 10,717 | dominated | – | [claim:C510] [evidence:E020]
| Infections | J + 5,000/year, 75% to F | 287.9 | 12,593 | frontier | 21,629 | [claim:C511] [evidence:E020]
| Infections | J + 600/year, 25% to F | 290.5 | 10,182 | dominated | – | [claim:C512] [evidence:E020]
| Infections | J + 2,000/year, 50% to F | 299.3 | 11,270 | dominated | – | [claim:C513] [evidence:E020]
| Infections | J + 1,000/year, 25% to F | 303.0 | 10,344 | dominated | – | [claim:C514] [evidence:E020]
| Infections | J + 8,000/year, 75% to F | 311.1 | 12,950 | frontier | 65,028 | [claim:C515] [evidence:E020]
| Infections | J + 2,000/year, 25% to F | 329.6 | 10,717 | dominated | – | [claim:C516] [evidence:E020]
| Infections | J + 5,000/year, 50% to F | 337.3 | 12,198 | dominated | – | [claim:C517] [evidence:E020]
| Infections | J + 8,000/year, 50% to F | 365.8 | 12,651 | dominated | – | [claim:C518] [evidence:E020]
| Infections | J + 5,000/year, 25% to F | 380.6 | 11,488 | dominated | – | [claim:C519] [evidence:E020]
| Infections | J + 8,000/year, 25% to F | 409.6 | 11,969 | dominated | – | [claim:C520] [evidence:E020]
| Infections | J + uncapped screening | 543.0 | 12,981 | frontier | 7,422,210 | [claim:C521] [evidence:E020]
| Liver deaths | J + 1,000/year, 75% to F | 265.6 | 1,755 | frontier | – | [claim:C522] [evidence:E020]
| Liver deaths | J + 600/year, 75% to F | 265.9 | 1,716 | dominated | – | [claim:C523] [evidence:E020]
| Liver deaths | J + 2,000/year, 75% to F | 268.1 | 1,842 | frontier | 29,235 | [claim:C524] [evidence:E020]
| Liver deaths | J only | 268.7 | 1,651 | dominated | – | [claim:C525] [evidence:E020]
| Liver deaths | J + 600/year, 50% to F | 278.2 | 1,752 | dominated | – | [claim:C526] [evidence:E020]
| Liver deaths | J + 1,000/year, 50% to F | 284.4 | 1,813 | dominated | – | [claim:C527] [evidence:E020]
| Liver deaths | J + 5,000/year, 75% to F | 287.9 | 2,045 | frontier | 97,246 | [claim:C528] [evidence:E020]
| Liver deaths | J + 600/year, 25% to F | 290.5 | 1,785 | dominated | – | [claim:C529] [evidence:E020]
| Liver deaths | J + 2,000/year, 50% to F | 299.3 | 1,950 | dominated | – | [claim:C530] [evidence:E020]
| Liver deaths | J + 1,000/year, 25% to F | 303.0 | 1,865 | dominated | – | [claim:C531] [evidence:E020]
| Liver deaths | J + 8,000/year, 75% to F | 311.1 | 2,197 | frontier | 153,166 | [claim:C532] [evidence:E020]
| Liver deaths | J + 2,000/year, 25% to F | 329.6 | 2,038 | dominated | – | [claim:C533] [evidence:E020]
| Liver deaths | J + 5,000/year, 50% to F | 337.3 | 2,253 | extendedly dominated | – | [claim:C534] [evidence:E020]
| Liver deaths | J + 8,000/year, 50% to F | 365.8 | 2,453 | frontier | 213,271 | [claim:C535] [evidence:E020]
| Liver deaths | J + 5,000/year, 25% to F | 380.6 | 2,392 | dominated | – | [claim:C536] [evidence:E020]
| Liver deaths | J + 8,000/year, 25% to F | 409.6 | 2,597 | extendedly dominated | – | [claim:C537] [evidence:E020]
| Liver deaths | J + uncapped screening | 543.0 | 3,085 | frontier | 280,407 | [claim:C538] [evidence:E020]

**Table S. Budget rule (a): the policy with the most benefit whose programme budget over 2026–2050 is within the cap.** [claim:C539] [evidence:E080]

| Benefit | Budget cap, S$ million | Best policy (medians) | Draws in which it is best | [claim:C540] [evidence:E080]
|---|---|---|---|
| Infections | 300 | J + 5,000/year, 75% to F | 41.9% | [claim:C541] [evidence:E080]
| Infections | 350 | J + 8,000/year, 75% to F | 92.5% | [claim:C542] [evidence:E080]
| Infections | 400 | J + 8,000/year, 75% to F | 100.0% | [claim:C543] [evidence:E080]
| Infections | 450 | J + 8,000/year, 75% to F | 99.0% | [claim:C544] [evidence:E080]
| Infections | 500 | J + 8,000/year, 75% to F | 84.5% | [claim:C545] [evidence:E080]
| Infections | 550 | J + uncapped screening | 53.5% | [claim:C546] [evidence:E080]
| Liver deaths | 300 | J + 5,000/year, 75% to F | 41.9% | [claim:C547] [evidence:E080]
| Liver deaths | 350 | J + 5,000/year, 50% to F | 38.6% | [claim:C548] [evidence:E080]
| Liver deaths | 400 | J + 8,000/year, 50% to F | 45.9% | [claim:C549] [evidence:E080]
| Liver deaths | 450 | J + 8,000/year, 25% to F | 84.2% | [claim:C550] [evidence:E080]
| Liver deaths | 500 | J + 8,000/year, 25% to F | 81.5% | [claim:C551] [evidence:E080]
| Liver deaths | 550 | J + uncapped screening | 56.0% | [claim:C552] [evidence:E080]

**Table T. TOPSIS weight sensitivity, 2026–2050: the first-ranked strategy for each weight set.** [claim:C553] [evidence:E019]

| Weight set | Weights (infections, liver deaths, both targets, budget, courses) | 17 policies | 68 combinations with prison coverage | [claim:C554] [evidence:E019]
|---|---|---|---|
| Equal weights | 1, 1, 1, 1, 1 | J + 8,000/year, 75% to F | J + uncapped screening, prison coverage 99.995% | [claim:C555] [evidence:E019]
| Double weight: infections averted | 2, 1, 1, 1, 1 | J + 8,000/year, 75% to F | J + uncapped screening, prison coverage 99.995% | [claim:C556] [evidence:E019]
| Double weight: liver deaths averted | 1, 2, 1, 1, 1 | J + uncapped screening | J + uncapped screening, prison coverage 99.995% | [claim:C557] [evidence:E019]
| Double weight: both 2030 targets | 1, 1, 2, 1, 1 | J + uncapped screening | J + uncapped screening, prison coverage 99.995% | [claim:C558] [evidence:E019]
| Double weight: programme budget | 1, 1, 1, 2, 1 | J + 5,000/year, 75% to F | J only with prison coverage 0% (prison testing, no treatment) | [claim:C559] [evidence:E019]
| Double weight: treatment courses | 1, 1, 1, 1, 2 | J + 5,000/year, 75% to F | J only with prison coverage 0% (prison testing, no treatment) | [claim:C560] [evidence:E019]
| No weight: infections averted | 0, 1, 1, 1, 1 | J + 2,000/year, 75% to F | J + uncapped screening, prison coverage 99.995% | [claim:C561] [evidence:E019]
| No weight: liver deaths averted | 1, 0, 1, 1, 1 | J + 5,000/year, 75% to F | J + uncapped screening, prison coverage 99.995% | [claim:C562] [evidence:E019]
| No weight: both 2030 targets | 1, 1, 0, 1, 1 | J + 8,000/year, 75% to F | J + 5,000/year, 75% to F, prison coverage 99.995% | [claim:C563] [evidence:E019]
| No weight: programme budget | 1, 1, 1, 0, 1 | J + uncapped screening | J + uncapped screening, prison coverage 99.995% | [claim:C564] [evidence:E019]
| No weight: treatment courses | 1, 1, 1, 1, 0 | J + uncapped screening | J + uncapped screening, prison coverage 99.995% | [claim:C565] [evidence:E019]
| Benefits only | 1, 1, 1, 0, 0 | J + uncapped screening | J + uncapped screening, prison coverage 99.995% | [claim:C566] [evidence:E019]
| Costs only | 0, 0, 0, 1, 1 | J + 1,000/year, 75% to F | J only with prison coverage 0% (prison testing, no treatment) | [claim:C567] [evidence:E019]

Among the 68 combinations, J only with prison coverage 0% has the smallest programme budget (testing of prison entrants, no treatment courses), so it ranks first whenever the costs carry more weight than the benefits. [claim:C568] [evidence:E019,E018]

# 17. Sensitivity analysis: linkage to treatment after community screening

The main analysis assumes that every chronic infection found by community screening is linked to treatment within the year's capacity. Here only 80% or 60% were linked (Section 6). Prison treatment, the posterior draws and all other inputs are unchanged, so J only is the same as in the main analysis (Table U). [claim:C569] [evidence:E058,E002]

Five finite policies met the incidence target with 80% linkage and three with 60% (five in the main analysis); none met the mortality target, and uncapped screening met both at either level. [claim:C570] [evidence:E058,E009]

**Table U. Linkage sensitivity: falls in 2030 compared with 2015 and liver deaths averted against J only over 2026–2050 (median, 95% UI).** [claim:C571] [evidence:E058]

| Policy | Infections, 80% | Liver deaths, 80% | Liver deaths averted, 80% | Infections, 60% | Liver deaths, 60% | Liver deaths averted, 60% | [claim:C572] [evidence:E058]
|---|---|---|---|---|---|---|
| J + 600/year, 25% to F | 54.2% (43.3%–59.7%) | 23.7% (22.8%–24.7%) | 109 (89–130) | 53.6% (42.7%–59.1%) | 23.3% (22.4%–24.3%) | 82 (68–98) | [claim:C573] [evidence:E058]
| J + 600/year, 50% to F | 56.9% (46.1%–62.3%) | 23.5% (22.5%–24.5%) | 82 (67–97) | 55.6% (44.7%–61.0%) | 23.1% (22.2%–24.1%) | 62 (51–74) | [claim:C574] [evidence:E058]
| J + 600/year, 75% to F | 59.5% (48.7%–64.8%) | 23.2% (22.3%–24.2%) | 53 (44–62) | 57.5% (46.7%–62.9%) | 22.9% (22.0%–23.9%) | 40 (34–47) | [claim:C575] [evidence:E058]
| J + 1,000/year, 25% to F | 56.0% (45.2%–61.4%) | 24.8% (23.8%–25.8%) | 175 (144–209) | 54.9% (44.0%–60.4%) | 24.2% (23.2%–25.1%) | 134 (110–160) | [claim:C576] [evidence:E058]
| J + 1,000/year, 50% to F | 60.3% (49.6%–65.6%) | 24.4% (23.4%–25.4%) | 132 (109–157) | 58.2% (47.4%–63.6%) | 23.8% (22.9%–24.8%) | 101 (83–120) | [claim:C577] [evidence:E058]
| J + 1,000/year, 75% to F | 64.4% (53.9%–69.4%) | 23.9% (22.9%–24.9%) | 85 (71–101) | 61.4% (50.7%–66.6%) | 23.5% (22.5%–24.5%) | 65 (54–77) | [claim:C578] [evidence:E058]
| J + 2,000/year, 25% to F | 60.3% (49.6%–65.6%) | 27.4% (26.2%–28.5%) | 323 (266–383) | 58.2% (47.4%–63.6%) | 26.1% (25.0%–27.2%) | 252 (207–300) | [claim:C579] [evidence:E058]
| J + 2,000/year, 50% to F | 68.2% (58.1%–73.0%) | 26.5% (25.3%–27.6%) | 247 (204–293) | 64.4% (53.9%–69.4%) | 25.5% (24.4%–26.5%) | 192 (158–228) | [claim:C580] [evidence:E058]
| J + 2,000/year, 75% to F | 75.0% (65.7%–79.3%) | 25.4% (24.3%–26.5%) | 158 (132–187) | 70.0% (60.1%–74.7%) | 24.7% (23.6%–25.8%) | 123 (102–145) | [claim:C581] [evidence:E058]
| J + 5,000/year, 25% to F | 71.7% (62.0%–76.3%) | 34.5% (32.6%–35.9%) | 645 (535–768) | 67.2% (57.0%–72.1%) | 31.6% (30.1%–32.9%) | 529 (437–630) | [claim:C582] [evidence:E058]
| J + 5,000/year, 50% to F | 85.4% (78.3%–88.9%) | 32.1% (30.5%–33.4%) | 516 (428–613) | 79.3% (71.0%–83.4%) | 29.9% (28.5%–31.1%) | 416 (344–494) | [claim:C583] [evidence:E058]
| J + 5,000/year, 75% to F | 93.5% (89.0%–95.7%) | 29.1% (27.7%–30.3%) | 334 (277–395) | 87.9% (81.4%–91.1%) | 27.7% (26.4%–28.9%) | 267 (222–315) | [claim:C584] [evidence:E058]
| J + 8,000/year, 25% to F | 80.7% (72.6%–84.6%) | 40.5% (38.2%–42.2%) | 850 (701–1,018) | 75.0% (65.7%–79.3%) | 36.6% (34.6%–38.1%) | 723 (598–862) | [claim:C585] [evidence:E058]
| J + 8,000/year, 50% to F | 94.5% (90.5%–96.5%) | 36.7% (34.8%–38.2%) | 705 (583–839) | 89.2% (83.2%–92.2%) | 33.7% (32.0%–35.1%) | 586 (486–696) | [claim:C586] [evidence:E058]
| J + 8,000/year, 75% to F | 98.9% (97.1%–99.5%) | 31.7% (30.3%–33.0%) | 470 (390–557) | 96.2% (92.9%–97.6%) | 30.0% (28.6%–31.2%) | 383 (317–453) | [claim:C587] [evidence:E058]
| J + uncapped screening | 99.2% (97.7%–99.5%) | 71.0% (70.8%–71.1%) | 1,411 (1,158–1,761) | 97.0% (94.3%–97.8%) | 68.9% (68.7%–69.1%) | 1,368 (1,122–1,708) | [claim:C588] [evidence:E058]

# 18. Sensitivity analyses: liver stages treated and treatment regimen

**Stages treated.** The main analysis treats every liver stage. Here only people without cirrhosis or with compensated cirrhosis (stages 1–2) started treatment, in J, F and X (`--stages early`). Screening and prison testing were unchanged, so people with decompensated cirrhosis or liver cancer were still found, but the year's treatment capacity in F or X was the number of stage 1–2 chronic infections found. [claim:C589] [evidence:E059,E002]

**Regimen.** The main analysis gives decompensated cirrhosis the cure rate of sofosbuvir–velpatasvir without ribavirin (0.549) and liver cancer the rate with ribavirin (0.8818), and costs the drug without ribavirin. Here both advanced stages had the rate without ribavirin (0.549; `--regimen norbv`) or with ribavirin (0.8818; `--regimen rbv`), 12 weeks in both [@pawlotsky2020]. The ribavirin arm added S$2,209 per treatment start in these stages (Table H). Stages 1–2 were unchanged (0.9787). [claim:C590] [evidence:E060,E004,E001,E026]

Treating only early stages lowered the 2030 fall in liver deaths under every strategy, and uncapped screening no longer met the mortality target (59.4% (95% UI 59.0%–59.7%)). New infections changed little and the same five finite policies met the incidence target, because people with advanced disease are a small share of those who transmit. The regimen changed the 2030 fall in liver deaths by at most a few percentage points, and the policies meeting each target were the same in both arms. With uncapped screening the fall was slightly smaller with ribavirin (71.0% (95% UI 70.9%–71.2%)) than without (72.0% (95% UI 71.8%–72.1%)): ribavirin averted more deaths in 2026 and 2027, and some of the people it kept alive died later, so the 2030 count was higher, although more liver deaths were averted over 2026–2050 (3,091 (95% UI 2,579–3,773) against 3,084 (95% UI 2,573–3,764), against no treatment). The ribavirin arm had a smaller programme budget, because fewer people needed a second course. [claim:C591] [evidence:E059,E060,E009]

**Table V. Liver stages treated and regimen: fall in liver deaths in 2030 compared with 2015, liver deaths averted against no treatment over 2026–2050, and programme budget over 2026–2050 (median, 95% UI).** [claim:C592] [evidence:E059,E060]

| Policy | Main: deaths 2030 | Early stages only: deaths 2030 | Early stages only: averted | No ribavirin: deaths 2030 | Ribavirin: deaths 2030 | Ribavirin: averted | Ribavirin: budget (S$M) | [claim:C593] [evidence:E059,E060]
|---|---|---|---|---|---|---|---|
| J only | 22.1% (21.2%–23.0%) | 18.3% (17.5%–19.2%) | 1,616 (1,368–1,943) | 22.1% (21.2%–23.1%) | 22.2% (21.3%–23.2%) | 1,652 (1,399–1,986) | 265.1 (222.9–322.7) | [claim:C594] [evidence:E059,E060]
| J + 600/year, 25% to F | 24.2% (23.2%–25.1%) | 19.8% (18.9%–20.6%) | 1,740 (1,473–2,082) | 24.1% (23.1%–25.1%) | 24.5% (23.6%–25.5%) | 1,792 (1,517–2,141) | 287.1 (241.6–346.0) | [claim:C595] [evidence:E059,E060]
| J + 600/year, 50% to F | 23.8% (22.9%–24.8%) | 19.6% (18.8%–20.5%) | 1,711 (1,450–2,051) | 23.8% (22.8%–24.8%) | 24.1% (23.2%–25.1%) | 1,758 (1,489–2,104) | 274.8 (231.2–331.3) | [claim:C596] [evidence:E059,E060]
| J + 600/year, 75% to F | 23.5% (22.5%–24.5%) | 19.5% (18.6%–20.4%) | 1,680 (1,423–2,015) | 23.4% (22.5%–24.5%) | 23.7% (22.7%–24.7%) | 1,720 (1,457–2,064) | 262.5 (220.9–316.8) | [claim:C597] [evidence:E059,E060]
| J + 1,000/year, 25% to F | 25.5% (24.4%–26.5%) | 20.7% (19.8%–21.6%) | 1,814 (1,534–2,164) | 25.4% (24.3%–26.4%) | 26.0% (24.9%–27.0%) | 1,875 (1,585–2,237) | 299.7 (252.6–360.6) | [claim:C598] [evidence:E059,E060]
| J + 1,000/year, 50% to F | 24.9% (23.9%–25.9%) | 20.5% (19.6%–21.4%) | 1,768 (1,497–2,111) | 24.9% (23.8%–25.9%) | 25.3% (24.3%–26.4%) | 1,820 (1,541–2,173) | 281.0 (236.6–338.1) | [claim:C599] [evidence:E059,E060]
| J + 1,000/year, 75% to F | 24.3% (23.3%–25.4%) | 20.2% (19.3%–21.1%) | 1,717 (1,455–2,057) | 24.3% (23.3%–25.3%) | 24.6% (23.6%–25.7%) | 1,760 (1,492–2,107) | 262.2 (221.1–316.0) | [claim:C600] [evidence:E059,E060]
| J + 2,000/year, 25% to F | 28.7% (27.4%–29.8%) | 23.0% (22.0%–24.0%) | 1,975 (1,667–2,352) | 28.5% (27.2%–29.6%) | 29.5% (28.2%–30.6%) | 2,053 (1,733–2,444) | 326.3 (275.9–389.4) | [claim:C601] [evidence:E059,E060]
| J + 2,000/year, 50% to F | 27.5% (26.3%–28.6%) | 22.5% (21.4%–23.5%) | 1,896 (1,603–2,259) | 27.4% (26.1%–28.5%) | 28.1% (26.9%–29.3%) | 1,962 (1,659–2,338) | 296.1 (250.6–353.5) | [claim:C602] [evidence:E059,E060]
| J + 2,000/year, 75% to F | 26.1% (25.0%–27.3%) | 21.8% (20.8%–22.8%) | 1,799 (1,525–2,146) | 26.1% (24.9%–27.2%) | 26.5% (25.4%–27.7%) | 1,849 (1,567–2,205) | 264.8 (224.4–317.3) | [claim:C603] [evidence:E059,E060]
| J + 5,000/year, 25% to F | 37.1% (35.0%–38.7%) | 29.2% (27.6%–30.5%) | 2,309 (1,946–2,748) | 36.7% (34.7%–38.2%) | 38.7% (36.5%–40.3%) | 2,413 (2,033–2,875) | 376.8 (318.6–447.8) | [claim:C604] [evidence:E059,E060]
| J + 5,000/year, 50% to F | 34.1% (32.3%–35.5%) | 27.6% (26.2%–28.9%) | 2,181 (1,839–2,592) | 33.9% (32.1%–35.2%) | 35.3% (33.4%–36.7%) | 2,272 (1,916–2,699) | 333.9 (283.7–394.8) | [claim:C605] [evidence:E059,E060]
| J + 5,000/year, 75% to F | 30.2% (28.8%–31.5%) | 25.4% (24.1%–26.5%) | 1,989 (1,682–2,368) | 30.2% (28.8%–31.4%) | 30.8% (29.4%–32.1%) | 2,059 (1,740–2,449) | 284.7 (242.9–335.6) | [claim:C606] [evidence:E059,E060]
| J + 8,000/year, 25% to F | 44.0% (41.4%–45.9%) | 34.5% (32.4%–36.0%) | 2,505 (2,106–2,992) | 43.5% (40.9%–45.4%) | 46.1% (43.4%–48.1%) | 2,618 (2,200–3,129) | 404.9 (343.3–481.0) | [claim:C607] [evidence:E059,E060]
| J + 8,000/year, 50% to F | 39.4% (37.3%–41.0%) | 31.8% (30.0%–33.2%) | 2,370 (1,996–2,822) | 39.1% (37.0%–40.7%) | 40.9% (38.7%–42.6%) | 2,474 (2,083–2,948) | 361.9 (308.6–428.0) | [claim:C608] [evidence:E059,E060]
| J + 8,000/year, 75% to F | 33.2% (31.7%–34.5%) | 27.8% (26.5%–29.0%) | 2,131 (1,798–2,536) | 33.1% (31.6%–34.4%) | 34.1% (32.5%–35.4%) | 2,213 (1,867–2,633) | 307.7 (263.3–361.9) | [claim:C609] [evidence:E059,E060]
| J + uncapped screening | 71.4% (71.3%–71.6%) | 59.4% (59.0%–59.7%) | 2,975 (2,483–3,631) | 72.0% (71.8%–72.1%) | 71.0% (70.9%–71.2%) | 3,091 (2,579–3,773) | 530.2 (449.3–637.0) | [claim:C610] [evidence:E059,E060]

# 19. Software and reproducibility

The model is in C++ (scripts/model/sim.cpp), called from R through Rcpp [@rcpp2011]. Rate models used Stan and convergence diagnostics the R package posterior. Figures were drawn with matplotlib from the saved outputs. [claim:C611] [evidence:E039,E104,E073]

Analysis commands, run times and expected outputs are listed in docs/training.md in the repository. This appendix and the main text were generated from the saved outputs by scripts/build_paper.py; drafting followed the procedures of Scientific Agent Skills [@kassis2026]. [claim:C612] [evidence:E104,E083]

# Figures

**Fig A. MCMC trace plots.** Stored draws of the 13 parameters for each of the 8 chains after warm-up. [claim:C613] [evidence:E008]

![](output/calibration/mcmc_reference/mcmc_traceplots.png){width=95%}

**Fig B. Marginal posterior densities of the 13 parameters from the MCMC.** [claim:C614] [evidence:E008]

![](output/calibration/mcmc_reference/figures/marginals.png){width=95%}

**Fig C. Target attainment in 2030 by policy.** Median reductions in new infections and HCV deaths, and whether both targets were met. [claim:C615] [evidence:E009]

![](output/scenarios_2026/scenario_target_heatmap.png){width=95%}

**Fig D. Costs and treatment starts, 2026–2030.** (A) Discounted costs by group. (B) Undiscounted treatment courses by group. Bars are medians of each group; whiskers are 95% uncertainty intervals of the total. [claim:C616] [evidence:E105,E009]

![](output/scenarios_2026/scenario_cumulative_costs.png){width=95%}

**Fig E. Screening cascade in F and X by year.** Number screened, RNA tests, RNA-positive people, chronic infections found and treatment starts, by capacity (columns) and share of tests given to F (rows).

![](output/scenarios_2026/scenario_care_cascade.png){width=95%}

**Fig F. Sensitivity analysis with prison treatment from 2019.** (A) New infections and HCV deaths relative to 2015 (medians), 2015–2030; the dotted line marks the start of prison treatment (2019) and the dashed line the start of community screening (2026). (B) Reductions in 2030 by policy, with 95% uncertainty intervals. [claim:C617] [evidence:E015,E102]

![](output/scenarios_2026_j2019/scenario_target_trajectories.png){width=95%}

**Fig G. One-way sensitivity of the 2030 reductions to the fixed inputs.** Prison treatment only (A, B) and the finite policy with the largest fall in liver deaths (C, D). Bars show the result with each input at the low (blue) or high (orange) end of its range; the solid line is the result at the posterior mode and the dashed line the WHO target. [claim:C618] [evidence:E017]

![](output/tornado/tornado.png){width=95%}

**Fig H. Sensitivity analysis with observed entry of new drug abusers, 2016–2025.** (A) New infections and HCV deaths relative to 2015 (medians), 2015–2030; the dashed line marks the start of prison treatment and community screening (2026). (B) Reductions in 2030 by policy, with 95% uncertainty intervals. [claim:C619] [evidence:E071,E106]

![](output/scenarios_2026_inflow/scenario_target_trajectories.png){width=95%}

# References

::: {#refs}
:::
