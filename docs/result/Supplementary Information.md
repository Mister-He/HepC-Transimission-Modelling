---
title: "Supplementary Information"
subtitle: "Allocation of hepatitis C screening after prison release in Singapore"
---

The intervention experiment asks whether earlier access to hepatitis C virus (HCV) treatment in prison changes the effects of allocating community screening appointments. The population analysis asks how many people those services might need to reach. Both analyses use the same transmission and disease structure. The main calibration supplies the intervention projections. S3 specifies its likelihood and the alternative fits, and shows why a fixed appointment ceiling cannot be transferred directly from one population size to another.

# S1. Estimating movement through prison and the population at risk

## S1.1. Prison stays and intervals after release

Singapore Prison Service records included 33,557 stays among 20,720 people admitted in 2000–2017. Eligibility required a recorded stay for drug consumption. All their stays were then eligible. We merged overlapping and same-day episodes by individual, retaining observations through the first missing end date. Restricting movement estimation to people screened in December 2014–February 2016 would selectively retain earlier releases followed by re-arrest. We used the full cohort to estimate both hazards.

**Release risk set.** Each stay contributed one plus the number of days between admission and recorded release. For a missing end date, follow-up ran through 31 December 2017 with no event. The release analysis counted every nonmissing release as an event. The aggregate audit reported 28,402 events, including 2,236 dates beyond that cutoff and about 779 person-years after it. Applying a strict cutoff to the same stays would leave 26,166 events. Whether late dates represent observed or scheduled release requires confirmation by the data custodian.

**Post-release risk set.** Consecutive stays contributed a gap equal to the next admission date minus the preceding end date, divided by 365.25. A final censored interval required a known final release strictly before 31 December 2017. The release fit includes the release day while the gap calculation uses date differences. A common boundary convention and a verified observation window are needed to harmonise these risk sets. Repeated stays share individual characteristics. Conditional independence of interval contributions can understate uncertainty.

Let $i=1,\ldots,6$ refer to ages below 20, 20–29, 30–39, 40–49, 50–59 and 60 years or older. Split stay $n$ at age boundaries, with exposure $T_{ni}$ years and release indicator $d_{ni}$ in each age band. Only the band containing an observed release contributes an event. Under a piecewise constant release hazard $\lambda_{2i}$, the log likelihood is

$$
\ell_2=\sum_{n,i}\{d_{ni}\log\lambda_{2i}-T_{ni}\lambda_{2i}\}.
$$

For each interval $m$ following release let $U_{mi}$ be exposure by age, $j_m$ the final age band and $e_m$ the re-arrest indicator. With probability $\pi$ the person belongs to the group subject to re-arrest. Conditional on membership the integrated hazard is $H_m=\sum_i U_{mi}\lambda_{3i}$. Marginalising over membership gives

$$
L_{3m}=\left[\pi\lambda_{3j_m}e^{-H_m}\right]^{e_m}
\left[1-\pi+\pi e^{-H_m}\right]^{1-e_m}.
$$

In particular, after a censored interval the conditional probability of membership is $\pi e^{-H_m}/(1-\pi+\pi e^{-H_m})$. A long interval without a return carries information about membership even without an event. We multiplied interval contributions without individual frailty terms.

For each process $b=2,3$, adjacent log hazards follow a Gaussian random walk with increment standard deviation $\sigma_b\sim\mathrm{Exponential}(1)$. The first log hazards have zero-mean normal priors with standard deviations 10 and 2, respectively. We used $\mathrm{logit}(\pi)\sim N(0,1)$. Each Stan fit used four chains, 1,000 warm-up iterations and 4,000 sampling iterations per chain. The largest reported $\widehat R$ was 1.001.

**Table S1. Annual hazards from the two survival models.**

| Age (years) | Release | Re-arrest conditional on membership |
|:---|:---|:---|
| Under 20 | 0.462 (0.422–0.503) | 0.548 (0.459–0.647) |
| 20–29 | 0.636 (0.622–0.651) | 0.478 (0.455–0.501) |
| 30–39 | 0.454 (0.444–0.465) | 0.469 (0.449–0.490) |
| 40–49 | 0.337 (0.329–0.345) | 0.471 (0.451–0.491) |
| 50–59 | 0.325 (0.316–0.334) | 0.384 (0.363–0.405) |
| 60+ | 0.394 (0.372–0.416) | 0.265 (0.235–0.298) |

Entries are posterior means and 95% credible intervals. We assumed that the fraction resuming injection equalled the fitted mixture proportion $\pi=0.724$ (0.714–0.734). Membership describes latent susceptibility to re-arrest. It does not measure behaviour or account for dying before re-arrest. The transmission analysis conditioned on the fitted means.

## S1.2. Calibration observations

**Table S2. Prison snapshot and calibration inputs by age in 2015.**

| Measure | Under 20 | 20–29 | 30–39 | 40–49 | 50–59 | 60+ |
|:---|---:|---:|---:|---:|---:|---:|
| Held on 31 December | 112 | 1,359 | 1,822 | 2,631 | 2,242 | 559 |
| Screened, age at year end | 102 | 1,001 | 806 | 754 | 557 | 147 |
| Screened, age at admission | 122 | 995 | 803 | 747 | 557 | 143 |
| Implied positive, year end | 13 | 192 | 242 | 364 | 296 | 63 |
| Composite positive, year end | 6 | 195 | 237 | 366 | 296 | 65 |
| Screen positive, year end | 6 | 189 | 236 | 366 | 294 | 65 |
| Positive, age at admission | 15 | 191 | 241 | 361 | 296 | 61 |
| Antibody target (%) | 12.75 | 19.18 | 30.02 | 48.28 | 53.14 | 42.86 |
| Newly recorded drug use | 257 | 644 | 292 | 94 | 21 | 1 |
| Injecting share (%) | 8.22 | 8.22 | 8.22 | 8.22 | 8.22 | 8.22 |
| First arrest proxy | 21 | 53 | 24 | 8 | 2 | 0 |

The snapshot comprises people admitted by 31 December 2015 with recorded release on or after that date or no recorded release. Year-end age equals 2015 minus birth year. Admission age uses the admission year instead. Both definitions yield 3,367 people with known screening status. Coverage varied from 102/112 (91.1%) below 20 to 557/2,242 (24.8%) at 50–59. The 8,725 people in custody belong to the broader cohort defined in S1.1.

The screen-only definition treats reactive and borderline-reactive results as positive. The composite indicator also counts pre-existing diagnoses, a positive database flag when the date is unavailable and diagnoses within 90 days either side of admission. This can incorporate information acquired after admission. Neither the recording window nor the assay necessarily measures antibody status on the snapshot date.

The six stored antibody proportions imply 1,170 positives when applied to year-end denominators. The corresponding totals were 1,165 under the composite definition and 1,156 from screening alone. Below age 20, the implied proportion was 13/102 compared with 6/102 under either reconstructed definition. Regrouping by age cannot explain a change in the total. Every calibration retained the original proportions. [VERIFY: Confirm the source extract, assay, denominator and diagnosis window. Check whether release dates after the administrative cutoff were observed or scheduled.]

## S1.3. Entry and population surveys

Let $b_i$ denote newly recorded drug use by age in Singapore in 2015 [@singstat_drug; @singstat_m891521]. The main drug recorded does not establish the route of administration. We therefore multiplied $b_i$ by the share $w_i$ of reported drug users who injected, taken from the Hong Kong Central Registry of Drug Abuse for 2015 [@crda2015]. For each drug the registry gives the number of reported users who injected it. The shares were 1,880/4,393 (42.8%) for heroin, 101/2,116 (4.8%) for methamphetamine, 10/331 (3.0%) for cannabis, 17/1,951 for ketamine, 13/576 for cocaine and 452/968 (46.7%) for triazolam, midazolam or zopiclone, which we applied to nimetazepam. We weighted these shares by Singapore's 1,309 new drug abusers in 2015 by main drug [@singstat_m891521]. Of these, 113 used heroin, 1,014 methamphetamine, 156 cannabis, 13 nimetazepam, 3 ketamine and 2 cocaine. We assumed that the remaining 8, who used ecstasy or new psychoactive substances, did not inject. The weighted count was 107.6 of 1,309, so $w_i=8.22\%$ at every age.

We chose this source because the Hong Kong registry, like Singapore's records, counts reported drug users in a high-income Asian city, and it refers to the same year. Weighting by main drug standardises it to Singapore's methamphetamine-dominated mix. Users of a given drug in Hong Kong may still inject more or less often than users in Singapore.

The first-arrest proxy is $y_i=\mathrm{round}(w_ib_i)$, giving 21, 53, 24, 8, 2 and 0 (total 108), and entry into injecting is $\beta_i=w_ib_i\exp(\theta_{6+i})$ per year. Two sensitivity analyses replaced $w_i$ in both entry and the proxy. The first used the share reporting injection among respondents who had used illicit drugs in the preceding year in a 2012–2013 Cambodian survey [@cambodia_pwud2018]. The shares were 13/410 at ages 15–20, 56/788 at ages 21–29 and 46/369 at ages 30 and above. We assigned the first two to ages below 20 and 20–29, respectively, and the last to all older bands, giving a proxy of 8, 46, 36, 12, 3 and 0 (total 105). Peer recruitment, the boundary at age 20 and differences between survey respondents and people entering prison limit comparability. The second used 187/2,549 (7.34%) at every age, the proportion reporting injection in the 30 days before entry among people who had used drugs in that period at Kajang Prison, Malaysia [@aldarraji_kajang]. This gave a proxy of 19, 47, 21, 7, 2 and 0 (total 96).

The 2017 pilot asked respondents how many contacts belonged to each named population, including people who inject drugs. A contact had to be mutually known by name and sight, live in Singapore and have communicated with the respondent in the preceding year [@teo2019]. The later survey counted in-person or mobile contact within one year and used online recruitment and reweighting [@quaye2023]. This recall period refers to communication. We could not establish an equivalent twelve-month criterion for injecting. Neither design explicitly enumerated people in prison, whose contacts may be less visible.

In the main fit, the pilot estimate of 11,000 (95% interval 6,500–17,000) represents all people with a history of injecting outside prison (D, F and X). A contact reported as someone who injects drugs may have stopped injecting. In a sensitivity fit, the later estimate of 3,470 (1,540–7,830) represents the same group. An earlier version of this analysis applied the pilot estimate to people currently injecting in the community (D and F). We treat each estimate as a noisy observation of a 2015 equilibrium. Changes in recruitment and weighting, calendar time and the visibility of past injecting preclude estimating a trend by subtracting the two values.

## S1.4. Justification of inputs

The repository file `docs/assumption_justification.md` lists each fixed input with its source, the alternatives considered and the reason for the choice. The pilot survey estimate became the main community target for everyone with an injecting history, and the later estimate became a sensitivity analysis (S1.3). The Hong Kong injecting share replaced the Cambodian age-specific shares for entry and the first-arrest proxy, because it comes from a registry of reported drug users like Singapore's, in a high-income Asian city in the same year, and can be standardised to Singapore's mix of drugs [@crda2015]. Progression from cirrhosis to cancer rose from 0.014 to 0.069 a year for genotypes other than 3 (S2.3). The earlier value traces to an Italian cohort [@lim2018; @fattovich1997] and is low against untreated cohorts elsewhere [@sangiovanni2006; @alazawi2010]. We kept the contact matrix from northern Viet Nam because the fitted multipliers rescale each row, so only its relative pattern matters, and age-assortative sharing has been reported wherever it was measured [@smith2018; @smith2018baltimore; @page2019]. We kept the non-liver mortality multiplier of 4.73 because it is the only estimate for people who use drugs without HCV or HIV [@vansanten2014]. Asian all-cause ratios, such as 7.8 in Taiwan [@chang2017], and pooled estimates [@larney2020] include liver and HIV deaths.

# S2. Incarceration, HCV transmission and liver disease

## S2.1. State variables and contact process

Write $x_{skhi}(t)$ for the expected count in stratum $s$, stage $k$, infection state $h$ and age $i$, with time in years. In Fig 1 of the article, panel A indexes $s$, panel B indexes $h$ and panel C indexes $k$. We repeat this structure at each age, giving $4\times4\times5\times6=480$ compartments.

| Index | Categories in model order |
|:---|:---|
| Stratum $s$ | D, injecting before first imprisonment. J, in prison. F, injecting after release. X, stopped injecting after release. |
| Liver stage $k$ | 1, no cirrhosis (NC). 2, compensated cirrhosis (CC). 3, decompensated cirrhosis (DC). 4, hepatocellular carcinoma (HCC). |
| HCV state $h$ | $u$, antibody negative. $a$, acute. $c$, untreated chronic. $t$, on treatment. $r$, recovered after clearance or successful treatment. |
| Age $i$ | Six ordered bands as in Table S1, with an open final band. |

For any subset of age, stage and stratum cells let $U,A,B,T,R$ be the sums over those cells in infection-state order and $N=U+A+B+T+R$. Seroprevalence is $(A+B+T+R)/N$. Viraemic prevalence is $(A+B+T)/N$. The infectious proportion is $(A+B)/N$. Treatment therefore removes infectiousness at initiation and removes viraemia only at successful completion. Recovery preserves antibodies. We set the infectious fraction to zero in an empty partner group.

Use the subscript $i$ on these totals for the union of D and F at age $i$. Define the infection hazard by

$$
g_{si}=\mathbf{1}_{\{s\in\{D,F\}\}}\gamma_i,\qquad
\gamma_i=q e^{\theta_i}\sum_{j=1}^{6} C_{ij}\frac{A_j+B_j}{N_j}.
$$

The model uses $q=0.0057$ to scale exposure. Boelen et al. estimated infection per sharing event and separately considered transmission conditional on contamination [@boelen2014]. Multiplying the former by infectious prevalence does not reproduce either estimand directly. We therefore interpret $q e^{\theta_i}C_{ij}$ as a fitted effective coefficient per year. Rows refer to exposed people and columns to partners.

$$
C=4\begin{pmatrix}
1.23&1.01&0.20&0.15&0&0\\
23.53&101.22&95.84&21&0.82&0.82\\
3.36&62.69&240.59&83.91&3.465&3.465\\
0&7.96&34.58&35.12&1.595&1.595\\
0.09&1.70&2.24&1.30&0.105&0.105\\
0.09&1.70&2.24&1.30&0.105&0.105
\end{pmatrix}.
$$

Smith and colleagues reported contacts over three months in northern Viet Nam, with partners in rows and participants in columns [@smith2018]. The matrix used here has the opposite orientation. It is consistent with summing adjacent five-year groups, dividing the oldest group equally along both axes and multiplying by four. This reconstruction splits the oldest diagonal cell into quarters. Summing participant means differs from weighting them by numbers of respondents. We retained the directed matrix in the fitted model.

Multiplying row $i$ by $b>0$ and subtracting $\log b$ from $\theta_i$ leaves $\gamma_i$ unchanged. Preserving the prior would require shifting its centre and bounds as well. This invariance concerns the row scale. Changing the relative weights of partner ages can change the force of infection even after refitting. No data on sharing partners exist for Singapore. Age-assortative sharing has been reported wherever it was measured [@smith2018baltimore; @page2019], so we retained the pattern from Viet Nam.

## S2.2. Movement, ageing and death

For each fixed $k,h,i$, arrange the four counts as a column in D, J, F, X order. The movement generator acting on this column is

$$
M_i=\begin{pmatrix}
-\lambda_{1i}&0&0&0\\
\lambda_{1i}&-\lambda_{2i}&\lambda_{3i}&0\\
0&\pi\lambda_{2i}&-\lambda_{3i}&0\\
0&(1-\pi)\lambda_{2i}&0&0
\end{pmatrix},\qquad
\lambda_{1i}=e^{\theta_{13}}\lambda_{3i}.
$$

The ratio of first-arrest to re-arrest hazards is common to all ages. Each transition preserves HCV state and liver stage. Treatment can continue across a change of stratum. The separate ageing operator is $(\mathcal A x)_i=v_{i-1}x_{i-1}-v_ix_i$ with $v_1=\cdots=v_5=0.1$, $v_6=0$ and zero incoming flux at $i=1$. This represents exponentially distributed age-band residence, including for the youngest group.

To represent a return to injecting after cessation, we replaced $M_i$ by

$$
M_i(\omega)=M_i+\omega(e_F-e_X)e_X^\top ,
$$

where the $e_s$ are unit columns in the order above. This operation transfers people from X to F at annual hazard $\omega$, preserving age, stage and infection state. Treatment continues during the transfer. The main fit sets $\omega=0$. We refitted all 13 parameters under each positive value in Table S7.

Ignoring competing exits, each nonterminal age band has a mean residence time of ten years, regardless of age at entry. This can retain a late teenage entrant below age 20 for several years. The terminal band uses the same mortality schedule as the cohort ages beyond 74.

The annual death hazard is $d_{khi}=m_{hi}+l_{kh}$. The background component is

$$
m_{hi}=4.73\,\mu_i\left(1+0.47\,\mathbf{1}_{\{h\in\{a,c,t\}\}}\right),
$$

where $1000\mu=(0.20,0.25,0.45,1.20,3.35,10.1386)$. We used Singapore resident mortality for 2015, weighting ages 60–74 by population for the last band [@singstat_m810141; @singstat_m810011]. The multiplier 4.73 comes from people who use drugs without HCV or HIV. It is the only such estimate. All-cause ratios from Asia, such as 7.8 in Taiwan [@chang2017], and pooled estimates [@larney2020] include liver and HIV deaths, so applying them would count liver deaths twice. The additional factor 1.47 represents excess extrahepatic mortality during viraemia [@vansanten2014; @lee2012]. Extrapolating these multipliers to every stratum assumes the same relative mortality after cessation and in custody.

For liver mortality let $L=(0,0,0.130,0.430)$ per year and $\psi=(1,1,0.40,0.34)$. Then

$$
l_{kh}=L_k\left[1-(1-\psi_k)\mathbf{1}_{\{h=r\}}\right].
$$

The reductions apply only after recovery [@lim2018; @pageaux2022; @dang2020]. Reinfection moves a person out of $r$ at their existing liver stage, restoring the unmodified stage hazard. We treat these cohort associations as fixed effects of cure. Severity differences between people with and without sustained response could affect their magnitude.

**Accumulation after cessation.** At equilibrium, summing over X cancels ageing, infection and stage transitions. With $J_i$ denoting the prison stock at age $i$ and $\bar d_X$ the mortality hazard averaged over X, we obtain

$$
X^*=\frac{(1-\pi)\sum_i\lambda_{2i}J_i^*}{\bar d_X}.
$$

For positive $\omega$ the denominator becomes $\bar d_X+\omega$. The prison population and the mortality mix can also change in a refit. Thus the direct shortening of time in X is only one contribution to the change in its equilibrium size.

## S2.3. Liver progression and response to treatment

We represented genotype composition through weighted hazards with genotype 3 fraction $\rho=0.78$ [@zhao2019]. For each directed stage edge $k\to j$ define $p^c_{kj}=p_{kj}[1+\rho(r_{kj}-1)]$. After recovery use $p^r_{kj}=\phi_{kj}p^c_{kj}$. Table S3 lists every allowed edge.

**Table S3. Inputs for progression by liver stage.**

| Transition | Base rate per year $p$ | Genotype 3 ratio $r$ | Recovery factor $\phi$ |
|:---|---:|---:|---:|
| NC to CC | 0.027 | 1.36 | 0 |
| CC to DC | 0.039 | 1.36 | 0.07 |
| CC to HCC | 0.069 | 1.93 | 0.23 |
| DC to HCC | 0.069 | 1.93 | 1.00 |

**Source scale and competing exits.** Lim et al. collapsed earlier fibrosis estimates into clinical stages and described conversion of annual probabilities to instantaneous rates (supplementary Table S2) [@thein2008; @lim2018]. The model uses those annual inputs directly, except for progression to cancer. For one isolated event, $p=1-\exp(-h)$. The hazards corresponding to 0.027, 0.039, 0.069, 0.13 and 0.43 are respectively 0.02737, 0.03978, 0.07150, 0.13926 and 0.56212 per year. Entering 0.13 and 0.43 as hazards instead gives isolated annual probabilities of 0.1219 and 0.3495.

If the source gives mutually exclusive first-exit probabilities $p_j$ over one year with constant hazards $h_j$ and total $H=\sum_j h_j$, integration gives

$$
p_j=\int_0^1 h_j e^{-Ht}\,dt=\frac{h_j}{H}(1-e^{-H}),\qquad
h_j=\frac{p_j}{P}[-\log(1-P)],\quad P=\sum_jp_j<1.
$$

At $P=0$ all hazards vanish. The conversion requires mutually exclusive first exits. Annual occupancy after several possible transitions instead depends on the matrix exponential of the generator. We used the implemented hazards throughout. Lower effective mortality can alter both the 2015 reference count and the subsequent scope for preventing deaths.

**Progression to cancer.** For genotypes other than 3 we used 0.069 a year from either compensated or decompensated cirrhosis. This is the annual probability implied by a five-year incidence of 30% in untreated Japanese cohorts, $1-0.7^{1/5}$ [@fattovich2004]. Plausible values range from 0.045, from a five-year incidence of 21.5% [@ikeda1993], to 0.094, above the 7.9% a year reported in untreated cirrhosis [@yoshida1999]. The previous value of 0.014 [@lim2018] traces to an Italian cohort [@fattovich1997] and is low against untreated cohorts elsewhere [@sangiovanni2006; @alazawi2010]. Genotype 3 multiplies the rate by 1.93.

**Genotype and response.** Kanwal and colleagues estimated genotype 3 versus genotype 1 hazard ratios of 1.31 for cirrhosis and 1.80 for cancer [@kanwal2014]. The model uses ratios of 1.36 and 1.93 relative to other genotypes combined. We treated these as fixed assumptions. Applying the first ratio to decompensation and the second to cancer from either origin extrapolates beyond the original comparisons. If the underlying rates already average over genotype, further adjustment may count part of this effect twice. [VERIFY: Confirm the genotype weights and the original scales of the five annual progression and death inputs.]

The post-cure factors approximate decompensation using liver failure and cancer using the advanced-disease association [@vandermeer2012; @morgan2013]. Applying observational associations immediately at cure assumes exchangeability between those achieving and failing treatment. Selection into response could exaggerate benefit. For $h=c,r$ the net stage flow is

$$
(P^h x_h)_k=\sum_{j\ne k}p^h_{jk}x_{jh}-x_{kh}\sum_{j\ne k}p^h_{kj}.
$$

All other edges have rate zero. Liver stage stays fixed during acute infection and treatment. The mean acute duration is $\iota_1=180/365$ years and the probability of spontaneous clearance on leaving acute infection is $\kappa=0.26$ [@micallef2006; @fasano2024]. Treatment duration has mean $\iota_2=84/365$ years. The model assigns sustained virological response at completion without an additional observation delay.

**Table S4. Probabilities assigned to treatment success.**

| Stage and regimen assumption | Genotype 3 | Other | Model value |
|:---|---:|---:|---:|
| NC or CC, sofosbuvir–velpatasvir | 0.976 | 0.988 | 0.9787 |
| DC, without ribavirin | 0.45 | 0.90 | 0.5490 |
| DC, with ribavirin | 0.87 | 0.92 | 0.8818 |
| HCC, main assumption | 0.87 | 0.92 | 0.8818 |

These are scenario assumptions informed by treatment literature [@pawlotsky2020; @xiao2025]. The main analysis assigns HCC the response assumed for DC with ribavirin while costing sofosbuvir–velpatasvir alone. The final column gives the implemented constants. For example, the weighted DC value with ribavirin from the displayed rounded inputs is 0.8810, differing by 0.0008 from the stored constant. For other genotype fractions the analysis adds $(\rho-0.78)(\alpha_3-\alpha_o)$ to each stored value. Section S6 examines consistent regimen assumptions across both advanced stages.

For genotype 3 with decompensated cirrhosis, the pooled response estimates used for the two regimens were 87% and 45% [@xiao2025]. Applying these to cancer adds uncertainty. [VERIFY: Confirm the remaining stage-specific response sources, the unrounded weighting and the course duration used for costing.]

A six-month acute definition does not imply an exponential sojourn of that mean. Likewise, an exponential course with mean 84 days gives $1-e^{-1}=0.632$ completion by day 84 in isolation. With independent attempts and no other exits, response 0.549 per completed course yields $1-(1-0.549)^3=0.908$ after three. The implementation permits immediate retreatment, ignores correlated failure and holds genotype mix fixed through retreatment and progression. A single recovered state loses prior cure protection at reinfection. Neither response ascertainment twelve weeks later nor time waiting for retreatment is represented.


## S2.4. Complete equations and population balance

Suppress $s,k,i$ when they are unchanged. Write the on-treatment count as $z$ to distinguish it from time, so $(u,a,c,z,r)$ denote the five counts in a cell. For any state $h$, let

$$
\mathcal B_h=(M_i x_{\cdot khi})_s+(\mathcal A x_{skh\cdot})_i-d_{khi}x_{skhi}.
$$

Let $\tau=\tau_{sk}(t)$ denote the treatment initiation hazard and $\alpha_k$ the response probability. The following equations specify all 480 derivatives.

$$
\begin{aligned}
\dot u &= \mathcal B_u+\mathbf{1}_{\{s=D,k=1\}}\beta_i-g_{si}u,\\
\dot a &= \mathcal B_a+g_{si}(u+r)-a/\iota_1,\\
\dot c &= \mathcal B_c+(1-\kappa)a/\iota_1+(1-\alpha_k)z/\iota_2
          -\tau c+(P^c x_c)_k,\\
\dot z &= \mathcal B_t+\tau c-z/\iota_2,\\
\dot r &= \mathcal B_r+\kappa a/\iota_1+\alpha_k z/\iota_2
          -g_{si}r+(P^r x_r)_k .
\end{aligned}
$$

**Following a course across release (Fig 1).** Consider people on treatment in prison with compensated cirrhosis at age $i$. Of the flow $\lambda_{2i}x_{J2ti}$ leaving prison each year, a fraction $\pi$ enters $x_{F2ti}$ and the rest enters $x_{X2ti}$. Both groups complete treatment at the same per capita rate. For $s\in\{F,X\}$, the equation for recovery at this liver stage reduces to

$$
\begin{aligned}
\dot x_{s2ri}={}&\mathcal B_r+\kappa x_{s2ai}/\iota_1+\alpha_2 x_{s2ti}/\iota_2\\
&-\left(\mathbf{1}_{\{s=F\}}\gamma_i+p^r_{23}+p^r_{24}\right)x_{s2ri}.
\end{aligned}
$$

Here $\mathcal B_r$ is evaluated at $(s,2,i)$. No recovered person progresses from stage 1 to stage 2 because $p^r_{12}=0$. Both groups can progress to decompensation or cancer. Only F contributes a reinfection flow, which enters acute infection at stage 2. Section S4.3 gives the corresponding population-level result for screening in X.

**Population balance.** Let $W=\sum_{s,k,h,i}x_{skhi}$. Every column of $M_i$ sums to zero. Age and stage outflows appear once as inflows elsewhere. The terms in $g_{si}$, $\tau$, $1/\iota_1$ and $1/\iota_2$ cancel when summing the five equations. Hence

$$
\frac{dW}{dt}=\sum_i\beta_i-\sum_{s,k,h,i}d_{khi}x_{skhi}.
$$

At a zero component all its outflows vanish and its derivative is nonnegative. With bounded entry $B_{\max}\ge\sum_i\beta_i$ and $d_*=\min_{k,h,i}d_{khi}>0$, comparison with the scalar linear equation gives

$$
0\le W(t)\le W(0)e^{-d_*t}+\frac{B_{\max}}{d_*}(1-e^{-d_*t}).
$$

For the initial conditions used here $N_i(0)>0$ at every age. Internal infection and liver transitions conserve $N_i$. Removing the nonnegative inflows gives $\dot N_i\ge -K_iN_i$ for a finite bound $K_i$ on arrest, ageing and death hazards. Hence $N_i(t)\ge N_i(0)e^{-K_it}>0$ on every finite horizon. The vector field is locally Lipschitz there between policy changes. The bound prevents finite-time divergence. Annual resets and at most one exhaustion per community group per year concatenate unique solutions. These arguments concern the continuous model. Section S4 describes the discrete approximation.

## S2.5. Why the absolute population size matters

Write $f(x,\beta)$ for the untreated vector field. Since multiplying all states by $b>0$ preserves every infectious fraction, $f(bx,b\beta)=bf(x,\beta)$. Hence if $x^*$ is an equilibrium at $\beta$, then $bx^*$ is an equilibrium at $b\beta$. Prison antibody proportions and the age composition of first imprisonment are invariant to this change. The number of first imprisonments and the population in the community scale with $b$. Parameter bounds and priors can constrain this direction even when the proportions alone do not.

At an annual reset, the fraction reached in a group of eligible size $E>0$ is $\min(1,Q/E)$. Scaling the group and its quota by the same factor preserves coverage. Holding $Q$ fixed while multiplying $E$ by $b$ gives $\min(1,Q/(bE))$. Even with unchanged prevalence this can change which quota is exhausted first. In addition, the fitted populations differ in composition, so proportional rescaling of the event counts would not recover the missing projections.

# S3. Calibration and posterior uncertainty

## S3.1. Initial conditions and equilibrium

We seeded D at stage NC with age totals $(145,607,759,649,564,544)$ and acute infections $(26,95,164,169,183,241)$. The rest were antibody negative. All other cells began at zero. These values initialise a 150-year approach to equilibrium. The final state supplies the 2015 reference population.

For each parameter vector, we compared years 140 and 150. Write $\delta(z)=|\log(z_{150}/z_{140})|$ for positive counts. We required $\delta\le0.01$ in each age-specific prison population and separately in total antibody-positive, DC and HCC counts across all strata. Each age-specific prison antibody fraction could change by at most 0.005 in absolute value. Each of the 480 cells had to satisfy $\delta\le0.02$ after flooring both values at $10^{-6}$. The criterion checks stability over the final decade. It does not imply a unique equilibrium.

## S3.2. Observation model

For each age $i$ let $s_i$ denote the antibody target, $p_i$ the modelled antibody proportion in J, $D_i$ the population before first imprisonment and $m_i=\lambda_{1i}D_i$ the annual first-imprisonment flow. Set $m=\sum_i m_i$, $q_i=m_i/m$, $n=\sum_i y_i$ and let $Y$ denote the survey estimate. The likelihood shared by all fits is

$$
\mathcal L_0=
\left\{\prod_i f_{\mathrm{Beta}}(s_i;100p_i,100(1-p_i))\right\}
\frac{n!}{\prod_i y_i!}\prod_i q_i^{y_i}
\,\varphi_\sigma(\log Y-\log P),
$$

where $\varphi_\sigma$ denotes the centred normal density with standard deviation $\sigma$. In the main fit $(Y,P,\sigma)=(11000,D+F+X,0.2453)$ and the likelihood becomes

$$
\mathcal L_1=\mathcal L_0
\frac{\Gamma(n+r)}{\Gamma(r)n!}
\left(\frac{r}{r+m}\right)^r\left(\frac{m}{r+m}\right)^n,\qquad r=5.
$$

The fit using the later survey sets $(Y,\sigma)=(3470,0.414849)$. The fit retaining only age shares uses $\mathcal L_0$. The earlier version of this analysis used $\mathcal L_0$ with $(Y,P,\sigma)=(11000,D+F,0.2453)$. The negative binomial term gives $E(n)=m$ and $\mathrm{Var}(n)=m+m^2/r$. Size five is an assumed dispersion for an indirect count. Conditional on $n$, first imprisonments follow a multinomial distribution. This factorisation uses the total once. The beta variance $p_i(1-p_i)/101$ uses a common precision across age groups irrespective of the numbers screened. The observation model treats the inputs as conditionally independent. The first-imprisonment proxy and the scale for entry share administrative data.

**A constraint on fitting absolute counts.** For permanent cessation let $L$ and $R$ denote annual releases and returns to prison at equilibrium. Summing the J and F balances gives $L\le m+R$ and $R\le\pi L$ because deaths remove people. With $\lambda_{\min}=\min_i\lambda_{3i}$ and $c=e^{\theta_{13}}$, this implies

$$
D+F\le\frac{m}{\lambda_{\min}}\left(\frac1c+\frac{\pi}{1-\pi}\right).
$$

For $m=108$, $\lambda_{\min}\simeq0.265$, $c\ge0.5$ and $\pi\simeq0.724$, the upper bound is approximately 1,880. Thus fitting the proxy total exactly would conflict with an interpretation of 11,000 people currently injecting. The bound does not constrain X in the same way. X is fed only by releases, however. The main fit reached 10,272 (6,830–15,617) people in D, F and X by predicting 262 (177–399) first imprisonments a year, about 2.4 times the proxy total, a departure the negative binomial term allows. It placed 1,733 (1,176–2,631) people in J, whereas 8,725 people were held for drug consumption on 31 December 2015, and 12,001 (8,020–18,217) people with an injecting history in all settings. Entry is held at its 2015 level, so the earlier heroin-era cohort of people who began injecting is not represented. Liver deaths, 41.1 (27.0–64.6) a year including 34.9 (22.9–54.9) from cancer, are therefore likely underestimated. A positive return flow adds $\omega X$ to the F balance.

Let $\mathcal E$ denote the set passing the equilibrium check and $[a_j,b_j]$ the natural-scale bounds. The density with respect to the 13 log parameters is

$$
p(\theta\mid\mathrm{data})\propto
\mathbf{1}_{\mathcal E}(\theta)\mathcal L(\theta)
\prod_{j=1}^{13}\mathbf{1}_{[a_j,b_j]}(e^{\theta_j})
\exp\left(-\frac{\theta_j^2}{2\sigma_j^2}\right).
$$

The triples $(a_j,b_j,\sigma_j)$ are $(0.01,1000,1.5)$ for contact scales, $(1,100,2.5)$ for entry scales and $(0.5,100,0.5)$ for the first-arrest ratio. The priors are specified directly on log scales. Changing the density to natural scales would require the additional Jacobian $\prod_j e^{-\theta_j}$. Entry bounds impose the assumption that scaled administrative counts form a lower limit.

## S3.3. Posterior computation and checks

We drew eight initial vectors from the truncated priors. Let $D_0$ be the diagonal of prior variances estimated from 2,048 samples. Proposals used covariance $0.1^2D_0$ for the first 5,000 warm-up proposals. Thereafter the sampler retained this component with probability 0.05 and otherwise proposed a Gaussian increment with covariance

$$
\Sigma_n=\frac{2.38^2}{13}
\left(\widehat{\mathrm{Cov}}\{\theta^{(j)}:\lfloor n/2\rfloor\le j\le n\}
+10^{-6}D_0\right).
$$

Here $j$ indexes stored warm-up rows, with the initial state in row one. Before proposal $n$ we use rows through $n$, each containing all 13 coordinates. We refreshed the estimate every 50 proposals during warm-up and froze it after 20,000 proposals [@haario2001]. For a symmetric proposal the acceptance probability is $\min(1,\exp[\ell(\theta')-\ell(\theta)])$, where $\ell$ is the log posterior. Out-of-bounds or unstable proposals have zero acceptance. A budget of 60,000 evaluations per chain, including initialisation, left 39,999 retained iterations each. Diagnostics use the full retained chains. Storage at ten-iteration intervals yielded 32,000 draws.

For the main fit the largest rank-normalised $\widehat R$ was 1.004, and the minimum bulk and tail effective sample sizes were 2,121 and 1,495 [@vehtari2021]. The seven shorter refits each used eight chains with 15,000 warm-up proposals and 14,999 retained iterations per chain. The largest $\widehat R$ across these refits was 1.015, and the smallest bulk and tail effective sample sizes were 804 and 603. Both occurred in the fit omitting the first-imprisonment total, which warrants more caution.

We checked parameter recovery in eight synthetic datasets generated from stable prior draws under the main observation model [@talts2018]. Simulation resampled a zero first-imprisonment total before drawing its age composition. Each dataset used one chain with 45,000 evaluations including 15,000 warm-up proposals. Of 104 parameter–dataset pairs, 100 fell inside the 95% intervals and 95 inside the 90% intervals. The 13 parameters within each dataset are dependent. These small simulations can reveal gross failures but provide little information on repeated-sampling coverage for any one parameter.

**Table S5. Multipliers used in the transmission and population models.**

<!-- S5 -->

| Parameter | Age (years) | Main fit | Community 3,470 |
| :---------------- | :------------- | :------------------------------ | :------------------------------ |
| Contact | <20 | 5.104 (2.535–8.118) | 5.216 (2.711–8.311) |
| Contact | 20–29 | 0.056 (0.031–0.089) | 0.058 (0.033–0.091) |
| Contact | 30–39 | 0.037 (0.016–0.065) | 0.039 (0.017–0.065) |
| Contact | 40–49 | 0.383 (0.154–0.689) | 0.403 (0.170–0.725) |
| Contact | 50–59 | 0.727 (0.051–4.213) | 0.802 (0.059–4.462) |
| Contact | 60+ | 0.326 (0.033–1.625) | 0.323 (0.033–1.535) |
| Entry | <20 | 2.669 (1.508–4.730) | 1.619 (1.046–2.905) |
| Entry | 20–29 | 2.624 (1.620–4.311) | 1.582 (1.054–2.716) |
| Entry | 30–39 | 1.853 (1.059–3.601) | 1.318 (1.015–2.365) |
| Entry | 40–49 | 1.694 (1.026–4.072) | 1.378 (1.015–2.834) |
| Entry | 50–59 | 1.965 (1.032–6.397) | 1.663 (1.027–4.785) |
| Entry | 60+ | 3.884 (1.064–42.069) | 3.340 (1.055–30.727) |
| Hazard ratio | All | 1.344 (0.646–3.291) | 1.561 (0.764–3.559) |

<!-- end S5 -->

Values are medians and central 95% credible intervals after exponentiating log-parameter quantiles. The second column is the refit using the later survey estimate. Contact multiplies the corresponding sharing row, entry multiplies the unrounded product $w_i b_i$ and the hazard ratio multiplies the re-imprisonment rate. The data sources are given in S1–S2. Movement estimates in Table S1 enter as fixed means. Clinical inputs in Tables S3–S4 and background mortality are fixed within each run. Their scenario ranges are distinct from posterior intervals.

**Table S6. Age-specific calibration of the main model in 2015, in per cent.**

<!-- S6 -->

| Age | Antibody input | Fitted antibody | Arrest share input | Fitted arrest share |
| :---------- | :-------------- | :-------------------------- | :--------------- | :-------------------------- |
| <20 | 12.7 | 11.7 (5.7–18.6) | 19.4 | 18.9 (12.3–26.9) |
| 20–29 | 19.2 | 19.7 (13.0–27.3) | 49.1 | 47.9 (39.4–57.5) |
| 30–39 | 30.0 | 31.0 (22.5–40.6) | 22.2 | 21.5 (16.1–29.2) |
| 40–49 | 48.3 | 49.2 (40.7–56.3) | 7.4 | 7.6 (5.1–12.2) |
| 50–59 | 53.1 | 49.7 (43.0–56.4) | 1.9 | 2.2 (1.2–4.3) |
| 60+ | 42.9 | 46.1 (39.2–53.8) | 0.0 | 0.6 (0.2–1.6) |

<!-- end S6 -->

Model columns show medians and 95% intervals for fitted quantities across 2,000 draws. These intervals exclude replicate observation noise. The first-imprisonment shares divide each age-specific flow by the total. A zero proxy count at age 60 years or older arose from rounding and coexisted with a positive fitted share. The largest absolute antibody discrepancy occurred at ages 50–59, where the fitted median was below the input. Comparisons with calibration targets assess internal agreement.

## S3.4. Alternative estimates of the population needing care

**Table S7. Community population and distribution of viraemia after release at untreated equilibrium in 2015.**

<!-- S7 -->

| Fit | Community total | Injecting after release | Stopped after release | Share (%) |
| :---------------- | :---------------------- | :-------------------- | :---------------------- | :---------------- |
| Main fit | 10,272 (6,830–15,617) | 1,246 (842–1,894) | 8,569 (5,741–13,108) | 69.9 (68.2–71.4) |
| Community 3,470 | 6,373 (4,674–9,813) | 790 (586–1,207) | 5,348 (3,945–8,297) | 69.5 (67.8–71.1) |
| Cambodian shares | 9,765 (6,596–15,211) | 1,287 (874–1,997) | 8,058 (5,496–12,470) | 69.1 (67.3–70.7) |
| Malaysian share | 9,871 (6,378–15,031) | 1,195 (776–1,802) | 8,261 (5,363–12,535) | 69.9 (68.1–71.4) |
| Age shares only | 11,771 (7,624–18,196) | 1,420 (930–2,195) | 9,815 (6,409–15,220) | 70.0 (68.2–71.6) |
| Chronic burden | 11,377 (7,684–16,896) | 1,380 (937–2,037) | 9,464 (6,413–14,125) | 70.0 (68.3–71.6) |
| Return 0.032 | 9,918 (6,687–15,421) | 2,768 (1,874–4,286) | 6,614 (4,457–10,198) | 55.3 (53.4–57.0) |
| Return 0.10 | 9,509 (6,257–14,440) | 4,437 (2,952–6,757) | 4,459 (2,958–6,823) | 40.1 (38.6–41.4) |

<!-- end S7 -->

Community total includes people injecting before their first imprisonment. We calculated the share in the final column as $100V_X/(V_X+V_F)$, where $V_s=A_s+B_s+T_s$. We formed ratios within draws. Estimates are medians and central 95% intervals from 4,000 draws in the main fit and 2,000 per alternative. The age-specific summaries in Table S6 use a separate subsample. Marginal medians need not add.

Each alternative changed one component of the main fit. The later survey applied 3,470 to D, F and X with log standard deviation 0.4148. The Cambodian and Malaysian injecting shares replaced the Hong Kong share in both entry and the first-imprisonment proxy (S1.3). The fit retaining only age shares omitted the first-imprisonment total. The later survey estimate reduced the median community population from 10,272 to 6,373. Retaining only age shares for first imprisonments increased it to 11,771, with 298 (196–460) first imprisonments a year. The Cambodian and Malaysian shares gave 9,765 and 9,871. None of these changes moved the median share of viraemia in X outside 69–70%.

To examine the discrepancy with an earlier model [@chaillon2021], we added a normal density for the log of 3,855 centred at the log of untreated chronic infections plus people on treatment in all settings, with assumed standard deviation 0.5. Fitted chronic infection increased from 1,858 (1,218–2,910) to 2,109 (1,405–3,189). The reference estimate is for 2019 and is itself model-derived. This comparison measures sensitivity to a further constraint. A separate proposed national range for liver cancer deaths lacked a comparable injecting-history denominator and was excluded from inference. The main fit gave 34.9 (22.9–54.9) liver cancer deaths a year.

To examine how lasting cessation shapes the population, we allowed return to injecting at annual hazards of 0.032 and 0.10. The corresponding median shares in X were 55.3% and 40.1%. These are scenarios for the duration of cessation. [VERIFY: Document the source and estimand of the pilot return rate.] The higher rate changed which group accounted for most viraemia. Table S12 gives matched screening comparisons for both.

# S4. Screening, treatment and numerical integration

## S4.1. Converting appointments to treatment capacity

At the start of year $y$ let $E_s=U_s+A_s+B_s+R_s$ in stratum $s\in\{F,X\}$. Excluding people already on treatment prevents a current course from generating another appointment. For annual capacity $Q$ and fraction $f$ allocated to F, the quotas are $Q_F=fQ$ and $Q_X=(1-f)Q$. Screening everyone sets both quotas to infinity. Define $S_s=\min(E_s,Q_s)$ and let $B_s^*$ count chronic infections eligible by stage. The expected numbers of RNA tests, RNA-positive results, chronic infections identified and available starts are

$$
\left(RNA_s,\,RNA_s^+,\,H_s,\,K_s\right)=
\frac{S_s}{E_s}\left(A_s+B_s+R_s,\, A_s+B_s,\, B_s,\,\eta B_s^*\right).
$$

All four quantities equal zero for $E_s=0$. Capacity multiplier $\eta$ is 1 in the main analysis. These expectations assume uniform sampling within a stratum and perfect test classification. People who recovered may test antibody positive again. The model does not carry a queue of named individuals. New chronic infections and people released during the year can compete for the same pool of treatment starts.

An unused appointment cannot be reassigned. With perfect test classification and uniform selection within each group, expected yield depends on the prevalence of untreated chronic infection in that group. In particular, while $Q_s<E_s$, $\partial K_s/\partial Q_s=\eta B_s^*/E_s$ for fixed stocks. Above saturation the derivative is zero. This derivative describes treatment capacity at the annual reset. The effect of the same additional appointment on future infections also depends on contact patterns and movement through prison.

**Table S8. Screening populations and projected community treatment starts in 2026 with 8,000 annual appointments.**

<!-- S8 -->

| Prison start | Group | Eligible | Chronic | Starts at 75% | Starts at 25% |
| :----------- | :-------- | :-------------------- | :-------------------- | :------------------ | :------------------ |
| 2026 | F | 1,233 (839–1,900) | 388 (265–616) | 388 (265–616) | 388 (265–609) |
| 2026 | X | 8,494 (5,699–13,215) | 970 (649–1,569) | 230 (191–275) | 687 (567–822) |
| 2019 | F | 1,258 (858–1,940) | 73 (49–119) | 73 (49–119) | 73 (49–115) |
| 2019 | X | 8,525 (5,721–13,262) | 665 (443–1,076) | 157 (130–189) | 469 (386–566) |

<!-- end S8 -->

The eligible and untreated chronic populations refer to 1 January before screening. Starts accumulate over the year. Both percentages refer to the share of appointments for F. The remaining appointments go to X. Medians and central 95% intervals are marginal summaries across 2,000 draws. The 75% allocation provided 6,000 slots for F, of which 1,233 (839–1,900) were used with simultaneous starts. Even the 25% allocation provided 2,000, above the upper 95% limit of the number eligible in F. Repeated attendance in later years is possible.

The number of starts in a single year does not determine five-year spending. With simultaneous starts at 8,000 appointments, changing the F share from 75% to 25% left cumulative starts in F at 424 (287–672) during 2026–2030. Starts in X increased from 677 (530–856) to 987 (676–1,483), and prison starts stayed at 549 (364–886). At 1,000 appointments the same change decreased starts in F from 371 (281–489) to 194 (165–229), increased starts in X from 123 (102–148) to 332 (276–400) and increased prison starts from 633 (378–1,148) to 834 (527–1,414). These marginal medians cannot be added to obtain the median of the total.

## S4.2. Treatment clocks

For a constant annual start hazard $h$, the probability of starting within a year in the absence of competing events is $1-e^{-h}$. The annual hazards once treatment opens are $h_J=-\log(0.00005)$ and $h_F=h_X=-\log(0.01)$. D has no initiation. Conditional on other constant first-exit hazards summing to $b$, the probability of starting before exit and time $t$ is $h(1-e^{-(h+b)t})/(h+b)$. This distinction matters for short stays in prison.

Let $Z_s(t)$ accumulate treatment starts from the beginning of each year. In a treated stage set $\mathcal K$,

$$
\dot Z_s(t)=\sum_{k,i}\tau_{sk}(t)x_{skci}(t),\qquad
\tau_{sk}(t)=h_s\mathbf{1}_{\{k\in\mathcal K\}}\mathbf{1}_{\{Z_s(t)<K_s\}}.
$$

Prison treatment has $K_J=\infty$. Before a programme opens its hazard is zero. Annual resets set $Z_s=0$ and recompute capacities without interrupting treatment. The completion flux is $\sum_{k,i}x_{skti}/\iota_2$ and the cure flux replaces each summand by $\alpha_k x_{skti}/\iota_2$. A person may start in J and complete treatment in F. Treatment failure returns a person to chronic infection and permits another course.

## S4.3. Why allocating more tests to X can leave infections unchanged

**Proposition.** Consider two programmes beginning from the same state with identical external inputs, prison treatment, F quotas, capacity multipliers and treatment eligibility. Allow their X quotas to differ arbitrarily by year. Their continuous-model infection counts are equal over every common time interval.

**Proof.** Partition the state into $v=(x_D,x_J,x_F,Z_F)$ and $w=(x_X,Z_X)$. The fourth column of $M_i$ vanishes. The infectious fractions and susceptible counts entering incidence depend only on D and F. The F capacity depends on $v$ at the annual reset, with no transfer of unused X capacity. Between resets the equations therefore have the triangular form

$$
\dot v=G_y(v;K_F),\qquad \dot w=H_y(v,w;K_X).
$$

Uniqueness gives the same $v$ until F capacity is exhausted. The two F counters reach the same limit at the same time, after which the same zero initiation rule applies. An X exhaustion leaves $G_y$ unchanged. Induction over annual resets gives identical $v$ at every later time. The incidence functional in S5 depends only on $v$, which proves the claim.

The proposition assumes permanent cessation. With $\omega>0$, $\dot x_F$ contains $\omega x_X$ and the triangular decomposition fails. A shared expenditure ceiling could also couple the two groups. The result establishes equality when the F quota is fixed. It does not establish monotonicity when appointments move between groups.

## S4.4. Time stepping and capacity events

We integrated the non-ageing equations by classical fourth-order Runge–Kutta with day length $\Delta=1/365$ years. For state derivative $f$ and event flux $b$ the same four intermediate states $x_j$ update both state and cumulative events. With weights $\omega=(1,2,2,1)/6$, a substep of length $h$ gives

$$
x^+=x+h\sum_{j=1}^4\omega_j f(x_j),\qquad
Z^+=Z+h\sum_{j=1}^4\omega_j b(x_j).
$$

The event vector includes starts, completions, cures and advanced-stage starts by stratum. If the tentative step exceeds a finite capacity by more than $10^{-9}$, the solver bisects the step 42 times for each crossing and takes the earliest event. It then disables initiation in each exhausted group and integrates the remainder. It clips negative counts to zero at the daily boundary and applies the separate update $x\leftarrow(I+\Delta\mathcal A)x$ using the same pre-ageing vector for every age. The ageing matrix has nonnegative entries and column sums one. This first-order split update limits the accuracy of the full scheme despite fourth-order integration within steps. Small numerical differences can arise when X events subdivide a day.

# S5. Outcome and cost definitions

## S5.1. Annual and cumulative outcomes

Let $I_y$ count all acquisitions and $D_y^{L}$ all liver deaths during calendar interval $\mathcal T_y$. The integrals are

$$
I_y=\int_{\mathcal T_y}\sum_i\gamma_i(t)(U_i(t)+R_i(t))\,dt,\qquad
D_y^L=\int_{\mathcal T_y}\sum_{s,k,h,i}l_{kh}x_{skhi}(t)\,dt.
$$

The $R_i$ term counts reinfections. For a secondary HCV mortality endpoint, we add the excess non-liver deaths during viraemia, integrating $4.73(0.47)\sum_i\mu_i\sum_{s,k}\sum_{h\in\{a,c,t\}}x_{skhi}$ over the same year. We used the daily trapezoidal rule for annual outcomes and prison entry flows. The 2015 denominator equals one year at the equilibrium snapshot rate.

**Incident chronic infections.** WHO describes progression towards reducing new chronic infections [@whoindicator]. Table 2.1, footnote e of the validation guidance gives the relative benchmarks [@who2023validation]. Writing $A(t)=\sum_{s,k,i}x_{skai}(t)$ for acute infections across all four strata, the incident chronic count is

$$
C_y^{new}=\frac{1-\kappa}{\iota_1}\int_{\mathcal T_y} A(t)\,dt
=(1-\kappa)\left[I_y-\Delta A_y-
\int_{\mathcal T_y}\sum_{s,k,i}d_{kai}x_{skai}(t)\,dt\right].
$$

The identity follows by summing acute derivatives. Movement cancels even when release occurs during acute infection. It excludes treatment failures. During a decline, depletion of the acute stock can sustain chronic onset after acquisitions fall. An acquisition rate per 100 susceptible person-years would be $100I_y/\int_{\mathcal T_y}\sum_i(U_i+R_i)\,dt$ in D and F. The saved annual summaries lack both acute person-time and susceptible person-time. Counts of viraemia combine acute infection, chronic infection and treatment. They cannot recover either missing denominator. All reported threshold comparisons therefore use acquisitions.

## S5.2. Annual reductions and the effect of prior treatment

For endpoint $Y\in\{I,D^L\}$, posterior draw $m$, prison start year $h$, ceiling $Q$ and fraction $f$ allocated to F, define

$$
r^Y_m(h,Q,f)=100\left(1-\frac{Y_{2030,m}(h,Q,f)}{Y_{2015,m}}\right).
$$

We calculated the joint percentage as $100M^{-1}\sum_m \mathbf{1}\{r^I_m\ge80,\ r^{D^L}_m\ge65\}$, preserving the dependence between outcomes within a draw [@who2021interim; @who2023validation]. The annual reductions in Tables S9–S10 and the joint percentage answer different questions. The former describe marginal distributions. The latter counts projections reaching both thresholds.

For each ceiling the allocation contrast and its modification by prison treatment history are

$$
\begin{aligned}
\Delta_m^Y(h,Q)&=r_m^Y(h,Q,0.25)-r_m^Y(h,Q,0.75),\\
\Gamma_m^Y(Q)&=\Delta_m^Y(2019,Q)-\Delta_m^Y(2026,Q).
\end{aligned}
$$

A negative acquisition contrast means that transferring appointments from F to X prevented fewer acquisitions. A positive acquisition interaction means this loss was smaller with earlier prison treatment. We summarised the distribution of each contrast directly. Subtracting marginal medians generally gives a different result.

## S5.3. Programme spending

Community antibody tests equal actual screens. For prison entries in infection states $\mathcal H$, define

$$
J_y(\mathcal H)=\int_{\mathcal T_y}\sum_{i,k}\sum_{h\in\mathcal H}
(\lambda_{1i}x_{Dkhi}+\lambda_{3i}x_{Fkhi})\,dt.
$$

We costed $J_y(\{u,a,c,r\})$ antibody tests and $J_y(\{a,c,r\})$ confirmatory RNA tests. Repeat admissions can generate new tests. People already in prison at programme launch can start treatment. The entry-based testing rule omits an extra round of testing for that initial stock.

Testing on admission estimates expenditure. It does not restrict treatment starts in J to those with a recorded test. Prison starts may include people in custody at launch and further courses after unsuccessful treatment. We therefore did not interpret the recorded prison starts as newly diagnosed cases.

Let $A_y^*$ and $R_y^*$ denote total antibody and RNA tests, $T_y$ all starts and $T_y^+$ advanced-stage starts receiving ribavirin in the relevant sensitivity analysis. The discounted programme cost in Singapore dollars is

$$
C_H=\sum_{y=2026}^{H}
\frac{25.31A_y^*+307R_y^*+(25+40405.2984)T_y+2209.20T_y^+}
{1.03^{y-2026}}.
$$

The consultation price of S$25 is an assumption. The DSC schedule checked on 15 December 2026 lists S$27 and an antibody charge of S$25.31. Parkway item 783 lists S$307 for RNA testing [@nhg_dsc; @parkway_rna]. Using S$27 would add twice the discounted number of starts in Singapore dollars. We used US$2,577 per week for 12 weeks and S$1.3066 per US dollar, giving S$40,405.30 per course [@wong2019; @sgd_rate]. The published abstract reports US$32,325 per course versus US$30,924 from the weekly calculation. We retained the latter. Ribavirin assumes 420 tablets at an assumed S$5.26 each (retail listing and currency unconfirmed) [@sgmeds_ribavirin]. We carried the prices forward without inflation adjustment. A uniform price multiplier scales every budget and cost difference proportionally.

We charged a course at initiation. Costs exclude outreach, follow-up, liver care and expenditure before 2026. Thus earlier prison treatment affects spending during the observation window through the population still requiring treatment at launch. Applying the formulas for $\Delta$ and $\Gamma$ to total discounted cost instead of percentage reduction gives monetary differences. [VERIFY: Confirm local procurement prices, consultation charge and ribavirin price before budget use.]

## S5.4. Outcomes across the full set of screening programmes

**Table S9. Prison and community treatment beginning in 2026.**

<!-- S9 -->

| Ceiling · F share | Acquisitions (%) | Liver deaths (%) | Cost (S$ m) | Both (%) |
| :----------------- | :---------------------- | :---------------------- | :------------------------ | :---------- |
| Prison only | 51.4 (39.8–58.1) | 29.1 (28.1–30.1) | 40.1 (27.1–63.9) | 0.00 |
| 600 · 25% | 65.9 (52.2–74.1) | 38.9 (35.4–43.1) | 49.5 (35.4–74.6) | 0.00 |
| 600 · 50% | 77.0 (61.1–86.7) | 37.4 (34.5–40.9) | 47.2 (33.3–72.2) | 0.00 |
| 600 · 75% | 84.9 (67.8–94.1) | 35.4 (33.2–37.8) | 44.5 (30.7–69.1) | 0.00 |
| 1,000 · 25% | 73.7 (58.4–83.2) | 44.3 (39.4–50.1) | 54.5 (39.4–80.8) | 0.00 |
| 1,000 · 50% | 87.0 (69.6–95.5) | 41.7 (37.6–46.2) | 50.7 (36.1–76.6) | 0.00 |
| 1,000 · 75% | 93.5 (75.4–99.1) | 38.0 (35.3–40.8) | 45.9 (31.9–71.1) | 0.00 |
| 2,000 · 25% | 87.0 (69.6–95.5) | 54.7 (47.7–61.7) | 64.0 (46.2–92.9) | 0.05 |
| 2,000 · 50% | 96.2 (79.3–99.7) | 49.7 (44.1–55.7) | 57.3 (41.5–85.1) | 0.00 |
| 2,000 · 75% | 97.6 (81.1–99.8) | 42.6 (39.2–46.6) | 49.6 (35.4–74.9) | 0.00 |
| 5,000 · 25% | 97.3 (80.9–99.8) | 69.3 (62.8–72.6) | 77.5 (54.3–115.3) | 90.20 |
| 5,000 · 50% | 97.7 (82.0–99.8) | 63.7 (56.6–69.3) | 71.4 (51.1–103.7) | 34.75 |
| 5,000 · 75% | 97.7 (82.0–99.8) | 52.9 (47.0–59.2) | 60.1 (43.9–87.2) | 0.00 |
| 8,000 · 25% | 97.7 (82.0–99.8) | 72.7 (69.4–73.4) | 82.3 (56.7–125.2) | 98.20 |
| 8,000 · 50% | 97.7 (82.0–99.8) | 70.0 (64.0–72.8) | 78.3 (54.7–116.1) | 94.50 |
| 8,000 · 75% | 97.7 (82.0–99.8) | 60.1 (53.2–66.5) | 67.6 (48.9–97.9) | 6.90 |
| All eligible | 97.7 (82.0–99.8) | 73.2 (71.9–73.4) | 84.8 (56.9–135.6) | 98.30 |

<!-- end S9 -->

**Table S10. Prison treatment from 2019 and community screening from 2026.**

<!-- S10 -->

| Ceiling · F share | Acquisitions (%) | Liver deaths (%) | Cost (S$ m) | Both (%) |
| :----------------- | :---------------------- | :---------------------- | :------------------------ | :---------- |
| Prison only | 84.4 (69.8–90.0) | 50.8 (49.5–52.0) | 5.9 (3.7–10.2) | 0.00 |
| 600 · 25% | 89.5 (76.8–93.8) | 56.8 (54.4–59.7) | 11.7 (8.8–16.5) | 0.00 |
| 600 · 50% | 93.1 (81.5–96.6) | 55.2 (53.2–57.6) | 9.9 (7.3–14.6) | 0.00 |
| 600 · 75% | 95.5 (84.3–98.4) | 53.5 (51.9–55.2) | 8.0 (5.6–12.6) | 0.00 |
| 1,000 · 25% | 92.0 (79.9–95.8) | 60.2 (56.9–64.0) | 14.9 (11.5–20.4) | 0.50 |
| 1,000 · 50% | 96.0 (85.0–98.8) | 57.8 (55.1–60.9) | 12.2 (9.3–17.2) | 0.00 |
| 1,000 · 75% | 98.0 (88.1–99.7) | 54.9 (53.0–57.0) | 9.2 (6.7–14.0) | 0.00 |
| 2,000 · 25% | 96.0 (85.0–98.8) | 66.8 (62.1–71.5) | 21.3 (16.4–28.5) | 76.35 |
| 2,000 · 50% | 98.8 (89.5–99.9) | 63.0 (59.1–67.2) | 17.1 (13.3–23.3) | 15.55 |
| 2,000 · 75% | 99.2 (90.3–100.0) | 58.0 (55.4–61.0) | 12.1 (9.3–17.1) | 0.00 |
| 5,000 · 25% | 99.1 (89.9–99.9) | 76.5 (71.9–78.8) | 31.4 (22.7–43.9) | 100.00 |
| 5,000 · 50% | 99.2 (90.3–100.0) | 72.6 (67.6–76.6) | 27.1 (20.2–36.6) | 99.80 |
| 5,000 · 75% | 99.2 (90.3–100.0) | 65.1 (60.8–69.5) | 19.3 (15.0–25.7) | 52.30 |
| 8,000 · 25% | 99.2 (90.3–100.0) | 78.8 (76.6–79.4) | 35.1 (24.5–51.4) | 100.00 |
| 8,000 · 50% | 99.2 (90.3–100.0) | 77.0 (72.7–79.0) | 32.0 (22.9–45.2) | 100.00 |
| 8,000 · 75% | 99.2 (90.3–100.0) | 70.2 (65.2–74.6) | 24.5 (18.6–32.7) | 97.75 |
| All eligible | 99.2 (90.3–100.0) | 79.1 (78.1–79.4) | 37.2 (24.7–59.8) | 100.00 |

<!-- end S10 -->

Tables S9 and S10 give median percentage reductions in annual events in 2030 relative to 2015 and discounted programme costs in millions of Singapore dollars during 2026–2030. Parentheses give central 95% intervals. The last column is the percentage of 2,000 draws reaching both thresholds. The annual ceiling and percentage assigned to F identify each programme. All eligible means annual screening of everyone in F and X who is off treatment. Prison only excludes community screening. Results in both tables use the main fit.

**Table S11. Change in the allocation contrast with earlier prison treatment.**

<!-- S11 -->

| Ceiling | Acquisitions (pp) | Liver deaths (pp) | Cost (S$ m) |
| :------------ | :------------------------ | :-------------------------- | :--------------------------- |
| 600 | 12.98 (8.35–15.37) | −0.21 (−0.83 to 0.10) | −1.36 (−1.86 to −0.82) |
| 1,000 | 13.30 (9.26–15.48) | −1.10 (−2.26 to −0.30) | −2.87 (−3.56 to −2.03) |
| 2,000 | 6.65 (2.49–12.00) | −3.34 (−4.56 to −1.81) | −5.15 (−6.80 to −3.78) |
| 5,000 | 0.00 (−0.01 to 1.76) | −4.98 (−5.12 to −4.12) | −5.21 (−9.02 to −2.94) |
| 8,000 | 0.00 (0.00–0.00) | −3.87 (−4.99 to −2.13) | −4.06 (−8.22 to −1.72) |

<!-- end S11 -->

Entries are medians and central 95% intervals for $\Gamma$, in percentage points (pp) or millions of Singapore dollars. Earlier treatment narrowed the acquisition difference at 600, 1,000 and 2,000 appointments. At 5,000 and 8,000 appointments F was screened in full under both allocations in nearly every draw, so there was little acquisition difference to narrow. The mortality advantage of allocating more appointments to X changed little at 600 appointments and narrowed by 1 to 5 points at larger ceilings.

We also summed events within draws before calculating the difference between the 25% and 75% allocations to F. Under simultaneous starts at 1,000 appointments, the additional acquisitions increased from 135 (95–183) through 2030 to 211 (128–362) through 2050. Liver deaths averted increased from 6 (4–7) to 66 (48–88). The additional discounted cost increased from S$8.5 million (6.9–10.3 million) to S$15.5 million (10.9–21.9 million). At 8,000 appointments the transfer caused no additional acquisitions in either period. Liver deaths averted increased from 32 (18–50) to 49 (22–105), and the additional discounted cost was S$14.7 million (7.2–27.5 million) through 2030 and S$13.3 million (9.1–21.4 million) through 2050. These cumulative counts give equal weight to events in each year. Extending a fixed allocation does not identify when to change it.

# S6. What determined the trade-off between transmission and mortality?

**Table S12. Effect of transferring 500 of 1,000 appointments from F to X under alternative assumptions.**

<!-- S12 -->

| Assumption | Acquisitions (pp) | Liver deaths (pp) | Cost (S$ m) | Both (%) |
| :------------------ | :------------------------- | :------------------- | :---------------------- | :---------- |
| Reference | −18.8 (−25.8 to −13.9) | 6.4 (3.8–9.4) | 8.5 (6.9–10.3) | 98.30 |
| Prison 0% | −42.1 (−47.7 to −30.8) | −1.0 (−2.5 to 1.9) | −2.7 (−7.0 to 0.9) | 85.10 |
| Prison 50% | −31.7 (−38.6 to −24.4) | 3.6 (1.3–6.8) | 4.8 (2.5–6.7) | 96.90 |
| Prison 90% | −23.3 (−30.4 to −17.5) | 5.6 (3.1–8.8) | 7.5 (5.9–9.2) | 97.80 |
| Capacity 60% | −18.6 (−25.2 to −13.1) | 3.5 (2.0–5.5) | 4.9 (3.9–6.0) | 96.00 |
| Capacity 80% | −19.5 (−26.1 to −14.5) | 4.9 (2.9–7.6) | 6.7 (5.4–8.2) | 97.55 |
| NC and CC only | −18.6 (−25.3 to −13.9) | 3.7 (1.9–6.1) | 7.7 (6.2–9.3) | 97.50 |
| Neither with RBV | −18.8 (−25.8 to −13.9) | 5.7 (3.3–8.8) | 8.5 (6.9–10.3) | 98.25 |
| Both with RBV | −18.8 (−25.8 to −13.9) | 6.7 (4.0–9.8) | 8.5 (6.9–10.3) | 98.35 |
| Varying entry | −16.6 (−23.4 to −11.7) | 6.5 (3.9–9.7) | 8.5 (6.9–10.4) | 99.15 |
| Genotype 3 at 10% | −19.2 (−26.3 to −14.2) | 7.6 (4.8–10.9) | 10.2 (8.4–12.2) | 98.00 |
| Genotype 3 at 50% | −18.9 (−26.0 to −14.0) | 6.9 (4.2–10.0) | 9.1 (7.4–11.0) | 98.15 |
| Community 3,470 | −14.5 (−22.9 to −8.3) | 10.2 (6.4–12.7) | 8.1 (6.6–10.1) | 99.60 |
| Cambodian shares | −20.2 (−28.8 to −14.7) | 6.3 (4.0–9.6) | 9.6 (7.6–11.8) | 97.40 |
| Malaysian share | −18.4 (−25.8 to −13.6) | 6.4 (4.2–9.6) | 8.4 (6.7–10.1) | 97.80 |
| Age shares only | −18.9 (−26.3 to −14.4) | 5.3 (3.2–8.3) | 8.5 (6.9–10.0) | 98.20 |
| Chronic burden | −19.1 (−26.1 to −14.7) | 5.5 (3.5–8.3) | 8.6 (6.9–10.4) | 98.80 |
| Return 0.032 | −15.4 (−20.7 to −10.1) | 3.9 (2.7–5.6) | 7.6 (6.3–9.1) | 99.80 |
| Return 0.10 | −9.2 (−13.0 to −6.5) | 2.2 (1.7–2.8) | 5.4 (4.3–6.7) | 100.00 |

<!-- end S12 -->

The first three numerical columns give paired differences between the 25% and 75% F allocations for 2030 reductions and discounted spending over 2026–2030. Values are medians and central 95% intervals. The final column concerns a separate programme offering annual screening to all eligible people. It gives the percentage reaching both thresholds. All comparisons use simultaneous starts. Rows from Community 3,470 to Return 0.10 use refitted posteriors with 500 draws each. The other rows use the main calibration with 2,000 draws. Differences were calculated within each run. At 8,000 appointments F was screened in full under both allocations in nearly every draw of every row except the two with a return to injecting, so the acquisition contrast there was close to zero.

**Access in prison and after release.** The reference assumes rapid initiation in prison. To represent lower uptake we replaced the annual initiation probability by 0%, 50% or 90%, leaving coverage in the community unchanged. The loss in acquisition prevention from reallocating 500 of 1,000 appointments rose from 18.8 points to 42.1 points without prison treatment. Without prison treatment, annual screening of everyone eligible reached both thresholds in 85.10% of draws. The separate capacity analyses reduced $\eta$ from one to 0.8 or 0.6 in both community groups to represent losses between diagnosis and treatment. At 60% capacity the mortality advantage fell from 6.4 to 3.5 points. Reducing prison access increased the importance of reaching people still injecting. Reducing treatment after community screening limited the benefit of detecting disease in X.

**Eligibility and response in advanced disease.** To assess the contribution of treatment after decompensation or cancer, we limited initiation in all settings to NC and CC and counted only these stages towards community capacity. Under this restriction the mortality advantage at 1,000 appointments fell to 3.7 points, but annual screening of everyone eligible still reached both benchmarks in 97.50% of draws. Given uncertainty in response to treatment in advanced disease, we also assigned DC and HCC the same response, either without ribavirin (RBV) or with RBV and its additional cost. The median mortality advantage ranged from 5.8 to 6.7 points across the two regimens, with little change in the acquisition difference.

**Population entry and genotype.** The reference holds age-specific entry at its 2015 level. To allow for changes in recorded drug use, we multiplied each entry rate by the corresponding annual count relative to 2015 through 2025 and held the 2025 ratio constant thereafter [@singstat_m891521]. This reduced the median loss in acquisition prevention to 16.6 points. To assess the injecting share, we refitted with the Cambodian age-specific shares and with the constant Malaysian share in S1.3, each applied to entry and the first-imprisonment proxy. The loss was 20.2 points with the Cambodian shares and 18.4 points with the Malaysian share. To reflect uncertainty in genotype composition, we substituted genotype 3 shares of 10% and 50% in the progression and response equations. The mortality advantage increased to 7.6 and 6.9 points, respectively.

**Refitted populations.** The seven rows from Community 3,470 onwards refitted all 13 parameters and repeated the projections. With the later survey estimate the loss in prevention was 14.5 points (8.3–22.9) and the mortality advantage 10.2 points (6.4–12.7). In this smaller population, 5,000 appointments with 25% for F reached both thresholds in 99.60% of draws. A return to injecting lets treatment in X prevent transmission after injecting resumes. The loss in prevention fell to 15.4 points at 0.032 and 9.2 points at 0.10, and the mortality advantage to 3.9 and 2.2 points. At 0.10 F was larger than 2,000, and transferring 4,000 of 8,000 appointments reduced the decline in acquisitions by 5.3 points (1.0–12.3) while adding 0.3 points (0.0–1.1) to the decline in liver deaths. The proposition in S4.3 does not hold in these two fits.

# S7. Computational record and scope of inference

We used R and a C++ solver [@rcpp2011]. The calibrations recorded R 4.5.1 and model revision `07c66bd`. An earlier version of this analysis used model revision `001ec08` and results snapshot `b56b76f`; none of its results are reported here. Calibration inputs are stored in `data/calibration_targets.json` at the corresponding revision. Movement and liver parameters are defined in the model setup and the likelihood, equilibrium test and sampler in the calibration scripts.

For both histories the scenario driver sampled 2,000 rows without replacement from the same main posterior with seed 20261005. Each refit used 500 rows from its own posterior with the same seed. We matched the seed and draw indices, then confirmed agreement of untreated cumulative events reconstructed separately as projected events plus events averted. The complete programme grid contains 17 strategies per history. The two folders are `scenarios_2026` and `scenarios_2026_j2019` in the output directory, and the refits are in `scenarios_2026_<variant>`. The driver also ran further programme families that this report does not use. The 2015 distribution uses `model_prediction_2015_draws.csv` in each calibration folder. Tables S9–S12 use the 2030 draw files, with first-year eligibility and service use from the annual services summaries. Percentiles use linear interpolation at fractional index $(M-1)p$ from zero. Intervals condition on the fitted parameter vector distribution and fixed inputs. They omit random variation in individual attendance, disease histories and prices.

Each refit has matched outcomes for the 17 programmes with 500 draws (Table S12). Dynamic changes in eligibility, comparisons at a fixed expenditure and the timing of any switch in allocation remain unresolved. [VERIFY: Supply the archived aggregate draw files and approved data access statement with the final submission.]

# References
