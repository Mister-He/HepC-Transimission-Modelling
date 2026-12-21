---
title: "S1 Supplementary Information"
subtitle: "How allocating hepatitis C screening after prison release affects infections and liver deaths in Singapore"
---

**Draft for author review**

# S1. Data sources and population at risk

The analysis follows people from the time they start injecting drugs through imprisonment and release. We use PWID for people who currently inject drugs. The full population also includes people in prison and those who stopped injecting after release. We distinguish the number of people who may transmit hepatitis C virus (HCV) from the number living with consequences of earlier infection.

## S1.1. Prison stays and intervals after release

Singapore Prison Service records included 33,557 stays among 20,720 people admitted in 2000–2017. A person qualified through any recorded stay for drug consumption. All their stays were then eligible. We merged overlapping and same-day episodes by individual, retaining observations through the first missing end date. Restricting movement estimation to people screened in December 2014–February 2016 would selectively retain earlier releases followed by re-arrest. We used the full cohort for movement.

**Release risk set.** Each stay contributed one plus the number of days between admission and recorded release. For a missing end date, follow-up ran through 31 December 2017 with no event. The archived code counted every nonmissing release as an event. The aggregate audit reported 28,402 events, including 2,236 dates beyond that cutoff and about 779 person-years after it. Applying a strict cutoff to the same stays would leave 26,166 events. Whether late dates represent observed or scheduled release requires confirmation by the data custodian.

**Post-release risk set.** Consecutive stays contributed a gap equal to the next admission date minus the preceding end date, divided by 365.25. A final censored interval required a known final release strictly before 31 December 2017. The release fit includes the release day while the gap calculation uses date differences. A common boundary convention and a verified observation window are needed to harmonise these risk sets. The archived estimates below retain the original definitions. Repeated stays share individual characteristics. Conditional independence of interval contributions can understate uncertainty.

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

**Table A. Annual hazards from the two survival models.**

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

**Table B. Prison snapshot and calibration inputs by age in 2015.**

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
| Injecting share (%) | 3.17 | 7.11 | 12.47 | 12.47 | 12.47 | 12.47 |
| First-arrest proxy | 8 | 46 | 36 | 12 | 3 | 0 |

The snapshot comprises people admitted by 31 December 2015 with recorded release on or after that date or no recorded release. Year-end age equals 2015 minus birth year. Admission age uses the admission year instead. Both definitions yield 3,367 people with known screening status. Coverage varied from 102/112 (91.1%) below 20 to 557/2,242 (24.8%) at 50–59. The 8,725 people in custody belong to the broader cohort defined in S1.1.

The screen-only definition treats reactive and borderline-reactive results as positive. The composite indicator also counts pre-existing diagnoses, a positive database flag when the date is unavailable and diagnoses within 90 days either side of admission. This can incorporate information acquired after admission. Neither the recording window nor the assay necessarily measures antibody status on the snapshot date.

**Aggregate audit.** Multiplying the stored targets by year-end denominators implies 1,170 positives. These are implied counts. The review's same-age composite and screen-only totals are 1,165 and 1,156. Regrouping ages cannot change the total. In the youngest group, $13/102-6/102=0.06863$. The historical target is traceable to an earlier calibration export, but the extraction date, assay, handling of later diagnoses and original denominators remain unconfirmed. We kept the stored targets for the archived comparisons. The alternative definitions in Table B have no corresponding refitted posterior.

Let $b_i$ be the newly recorded counts in Table B. Singapore records the main drug of people newly recorded for drug use but not how they took it. The share whose main drug was heroin or methamphetamine [@singstat_drug; @singstat_m891521] measures drug type, not route of administration, so it cannot stand in for the share who inject.

We instead used $w_i$, the proportion who injected among people who had used illicit drugs in the past year in a 2012–13 survey in nine Cambodian provinces (Table 1 of the source): 13/410 (3.17%) at ages 15–20, 56/788 (7.11%) at 21–29 and 46/369 (12.47%) at 30 or older [@cambodia_pwud2018]. We applied the first to ages under 20, the second to 20–29 and the third to each of the four older groups. These are unweighted proportions from a peer-referral sample; 59 respondents had no age band, the youngest band includes age 20, and the survey did not distinguish first arrests. We searched for a regional systematic review of the share of people who use drugs who inject, by age. The global reviews of injecting drug use report the age profile of people who inject [@degenhardt2023], not the share who inject among people who use drugs, and national reports from Hong Kong, Taiwan, Japan and South Korea do not tabulate route by age for a comparable population. The Cambodian survey was the only peer-reviewed regional source with age-specific counts.

The first-arrest proxy is $y_i=\mathrm{round}(w_ib_i)$, giving 8, 46, 36, 12, 3 and 0 (total 105), and entry into injecting is $\beta_i=w_ib_i\exp(\theta_{6+i})$ per year. As a sensitivity analysis we used 187/2,549 (7.34%) at every age, the proportion reporting injection in the 30 days before entry among people who had used drugs in that period at Kajang Prison, Malaysia [@aldarraji_kajang].

The 2017 pilot asked respondents how many contacts belonged to each named population, including people who inject drugs. A contact had to be mutually known by name and sight, live in Singapore and have communicated with the respondent in the preceding year [@teo2019]. The later survey counted in-person or mobile contact within one year and used online recruitment and reweighting [@quaye2023]. This recall period refers to communication. We could not establish an equivalent twelve-month criterion for injecting. Neither design explicitly enumerated people in prison, whose contacts may be less visible.

We assigned the pilot estimate of 11,000 (95% credible interval 6,500–17,000) to D plus F as a proxy for current community injecting. The untreated equilibrium stands for both 2015 and 2017. The 2019 estimate of 3,470 (1,540–7,830) provides an external comparison with a related instrument. It did not enter the archived likelihood.

# S2. Incarceration, HCV transmission and liver disease

## S2.1. State variables and contact process

Write $x_{skhi}(t)$ for the expected count in stratum $s$, stage $k$, infection state $h$ and age $i$, with time in years. In Fig 1 of the article, panel A indexes $s$, panel B indexes $h$ and panel C indexes $k$. We repeat this structure at each age, giving $4\times4\times5\times6=480$ compartments.

| Index | Categories in model order |
|:---|:---|
| Stratum $s$ | D, injecting before first imprisonment. J, in prison. F, injecting after release. X, stopped injecting after release. |
| Liver stage $k$ | 1, no cirrhosis (NC). 2, compensated cirrhosis (CC). 3, decompensated cirrhosis (DC). 4, hepatocellular carcinoma (HCC). |
| HCV state $h$ | $u$, antibody negative. $a$, acute. $c$, untreated chronic. $t$, on treatment. $r$, recovered after clearance or successful treatment. |
| Age $i$ | Six ordered bands as in Table A, with an open final band. |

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

**Reconstruction of the contact matrix.** Smith et al. reported three months of equipment sharing by male participants in northern Vietnam, with partners in rows and participants in columns (Fig 2) [@smith2018]. A reconstruction consistent with the displayed matrix transposes that array $M$, sums adjacent five-year bands into decades, then partitions 50+ equally along both axes. If $G$ sums the nine age bands into five and $S$ retains the first four and gives each of the last two rows half of the fifth band, this gives $4SGM^\top G^\top S^\top$. The factor four annualises a quarter. The split quarters the oldest diagonal cell. Examples before annualisation are $0.94+0.07=1.01$, $15.26+8.27=23.53$ in the opposite direction and $90.58+45.29+31.34+73.38=240.59$ on the 30–39 diagonal. These numerical matches support a reconstruction, without establishing the original transformation history.

Summing contacts over partner ages preserves totals. Combining participant means instead requires a matrix $W$ of within-band participant proportions in place of the left $G$. Replicating the oldest participant mean would also use a weight of one in both oldest rows. The archived matrix describes directed exposure and imposes no reciprocity constraint. The effective annual row intensities at the median parameters, $q e^{\theta_i}\sum_j C_{ij}$, are reported in Table E. Rescaling row $i$ by $b>0$ and shifting $\theta_i$ by $-\log b$ preserves the hazard. Preserving the prior additionally requires translating its centre and both log bounds. Relative partner weights can change the force of infection even after such a shift. The archived fits do not test alternative mixing patterns.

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

Ignoring competing exits, each nonterminal age band has a mean residence time of ten years, regardless of age at entry. This can retain a late teenage entrant below age 20 for several years. The terminal band uses the same mortality schedule as the cohort ages beyond 74.

The annual death hazard is $d_{khi}=m_{hi}+l_{kh}$. The background component is

$$
m_{hi}=4.73\,\mu_i\left(1+0.47\,\mathbf{1}_{\{h\in\{a,c,t\}\}}\right),
$$

where $1000\mu=(0.20,0.25,0.45,1.20,3.35,10.1386)$. We used Singapore resident mortality for 2015, weighting ages 60–74 by population for the last band [@singstat_m810141; @singstat_m810011]. The multiplier 4.73 comes from people who use drugs without HCV or HIV. The additional factor 1.47 represents excess extrahepatic mortality during viraemia [@vansanten2014; @lee2012]. Extrapolating these multipliers to every stratum assumes the same relative mortality after cessation and in custody.

The final value uses 2015 all-resident death rates per 1,000 for ages 60–64, 65–69 and 70–74, weighted by respective June populations, $(6.5\times240493+10.4\times182425+18.2\times102631)/525549$. The Amsterdam cohort all-cause standardised mortality ratio in people using drugs without HIV or HCV is a proxy for non-liver mortality [@vansanten2014]. The Taiwan extrahepatic mortality comparison concerns RNA-positive seropositive versus antibody-negative participants [@lee2012]. Combining the two Table 3 measures yields 6.9531 during viraemia. The all-cause proxy may already include some liver mortality. Neither study establishes the same excess after cessation in Singapore.

For liver mortality let $L=(0,0,0.130,0.430)$ per year and $\psi=(1,1,0.40,0.34)$. Then

$$
l_{kh}=L_k\left[1-(1-\psi_k)\mathbf{1}_{\{h=r\}}\right].
$$

The reductions apply only after recovery [@lim2018; @pageaux2022; @dang2020]. Reinfection moves a person out of $r$ at their existing liver stage, restoring the unmodified stage hazard. We treat these cohort associations as fixed effects of cure. Severity differences between people with and without sustained response could affect their magnitude.

**Accumulation after cessation.** At equilibrium, summing over X cancels ageing, infection and stage transitions. With $J_i$ denoting the prison stock at age $i$ and $\bar d_X$ the mortality hazard averaged over X, we obtain

$$
X^*=\frac{(1-\pi)\sum_i\lambda_{2i}J_i^*}{\bar d_X}.
$$

Holding inflow and composition fixed, doubling the average hazard would halve the stock. In a refit, age and stage composition would also change. A comparison of prison totals cannot establish either survival or the distribution of advanced disease in X.

## S2.3. Liver progression and response to treatment

We represented genotype composition through weighted hazards with genotype 3 fraction $\rho=0.78$ [@zhao2019]. For each directed stage edge $k\to j$ define $p^c_{kj}=p_{kj}[1+\rho(r_{kj}-1)]$. After recovery use $p^r_{kj}=\phi_{kj}p^c_{kj}$. Table C lists every allowed edge.

**Table C. Inputs for progression by liver stage.**

| Transition | Base rate per year $p$ | Genotype 3 ratio $r$ | Recovery factor $\phi$ |
|:---|---:|---:|---:|
| NC to CC | 0.027 | 1.36 | 0 |
| CC to DC | 0.039 | 1.36 | 0.07 |
| CC to HCC | 0.014 | 1.93 | 0.23 |
| DC to HCC | 0.014 | 1.93 | 1.00 |

**Source scale and competing exits.** Lim et al. collapsed earlier fibrosis estimates into clinical stages and described conversion of annual probabilities to instantaneous rates (supplementary Table S2) [@thein2008; @lim2018]. The archived model uses those annual inputs directly. For one isolated event, $p=1-\exp(-h)$. The hazards corresponding to 0.027, 0.039, 0.014, 0.13 and 0.43 are respectively 0.02737, 0.03978, 0.01410, 0.13926 and 0.56212 per year. Entering 0.13 and 0.43 as hazards instead gives isolated annual probabilities of 0.1219 and 0.3495.

If the source gives mutually exclusive first-exit probabilities $p_j$ over one year with constant hazards $h_j$ and total $H=\sum_j h_j$, integration gives

$$
p_j=\int_0^1 h_j e^{-Ht}\,dt=\frac{h_j}{H}(1-e^{-H}),\qquad
h_j=\frac{p_j}{P}[-\log(1-P)],\quad P=\sum_jp_j<1.
$$

All hazards are zero at $P=0$. For example, if the DC exits to HCC and death alone had cumulative incidences 0.014 and 0.13, $P=0.144$ and the death hazard would be approximately 0.1404. This calculation requires the complete set of competing exits and a consistent background mortality definition. End-of-year state occupancy after multiple transitions needs the full transition matrix. A corrected analysis must distinguish these estimands before applying hazard ratios, refitting and recalculating both the 2015 denominator and later outcomes. The comparisons in this paper retain the archived hazards.

**Genotype adjustment.** Kanwal et al. reported genotype 3 versus genotype 1 hazard ratios of 1.31 for cirrhosis and 1.80 for cancer [@kanwal2014]. The technical appendix defines $b_g=\log HR_g$ with $b_1=0$ and weights $w_g$ proportional to prevalence conditional on genotype other than 3, for $g\in\{1,2,4\}$. Its geometric comparator gives

$$
\log r_3=b_3-\sum_{g\in\{1,2,4\}}w_g b_g,\qquad
\mathrm{Var}(\log r_3)=a^\top\Sigma a,\quad a=(-w_2,1,-w_4)^\top,
$$

where $\Sigma$ is the covariance of $(b_2,b_3,b_4)$ conditional on fixed weights. Marginal standard errors can be approximated as $\log(U_g/L_g)/3.92$ from 95% limits. Setting off-diagonal terms to zero assumes independent log estimates despite a shared comparator. Numerical weights and covariances were unavailable. We treat 1.36 and 1.93 as adopted assumptions. A geometric mean of hazards need not equal a marginal hazard as genotype composition changes. Applying the same cirrhosis multiplier to decompensation and the same cancer multiplier to both origins extrapolates the reported endpoints. Lim et al. already account for genotype composition, raising the possibility of repeated adjustment.

The post-cure factors approximate decompensation using liver failure and cancer using the advanced-disease association [@vandermeer2012; @morgan2013]. Applying observational associations immediately at cure assumes exchangeability between those achieving and failing treatment. Selection into response could exaggerate benefit. For $h=c,r$ the net stage flow is

$$
(P^h x_h)_k=\sum_{j\ne k}p^h_{jk}x_{jh}-x_{kh}\sum_{j\ne k}p^h_{kj}.
$$

All other edges have rate zero. Liver stage stays fixed during acute infection and treatment. The mean acute duration is $\iota_1=180/365$ years and the probability of spontaneous clearance on leaving acute infection is $\kappa=0.26$ [@micallef2006; @fasano2024]. Treatment duration has mean $\iota_2=84/365$ years. The model assigns sustained virological response at completion without an additional observation delay.

**Table D. Probabilities assigned to treatment success.**

| Stage and regimen assumption | Genotype 3 | Other | Model value |
|:---|---:|---:|---:|
| NC or CC, sofosbuvir–velpatasvir | 0.976 | 0.988 | 0.9787 |
| DC, without ribavirin | 0.45 | 0.90 | 0.5490 |
| DC, with ribavirin | 0.87 | 0.92 | 0.8818 |
| HCC, main assumption | 0.87 | 0.92 | 0.8818 |

These are scenario assumptions informed by treatment literature [@pawlotsky2020; @xiao2025]. The main analysis assigns HCC the response assumed for DC with ribavirin while costing sofosbuvir–velpatasvir alone. The entries in the last column are the implemented constants. For example, the weighted DC value with ribavirin from the displayed rounded inputs is 0.8810, differing by 0.0008 from the stored constant. For other genotype fractions the analysis adds $(\rho-0.78)(\alpha_3-\alpha_o)$ to each stored value. Section S8 examines consistent regimen assumptions across both advanced stages.

Xiao et al. reported genotype 3 DC responses of 26/30 and 7/15 with and without ribavirin, with pooled estimates of 87% and 45% [@xiao2025]. These data do not identify an HCC-specific response. The weighted value $0.78(0.87)+0.22(0.92)=0.8810$ should replace 0.8818 in a corrected run unless higher-precision inputs establish otherwise. For DC, current guidance specifies 12 weeks with ribavirin for eligible patients and 24 weeks of sofosbuvir–velpatasvir alone for those ineligible [@guidancedc]. The 84-day mean and 12-week cost in both archived arms therefore describe stylised comparisons. Exact locators for the other response assumptions remain outstanding.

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

**Scale of the population.** With no treatment let $f(x,\beta)$ be the vector field. For $b>0$, the proportion infectious is unchanged under $x\mapsto bx$, giving $f(bx,b\beta)=bf(x,\beta)$. Thus if $x^*$ is an equilibrium at $\beta$, $bx^*$ is an equilibrium at $b\beta$ with identical seroprevalence. Both first arrests and the community injecting population scale by $b$. The age composition of first arrests is unchanged, so the community count is the only calibration target that fixes the scale. A fixed annual screening quota breaks this symmetry because $\min(Q,bN)$ need not equal $b\min(Q,N)$.

# S3. Calibration and posterior uncertainty

## S3.1. Initial conditions and equilibrium

We seeded D at stage NC with age totals $(145,607,759,649,564,544)$ and acute infections $(26,95,164,169,183,241)$. The rest were antibody negative. All other cells began at zero. These values initialise a 150-year approach to equilibrium. The final state supplies the 2015 reference population.

For each parameter vector, we compared years 140 and 150. Write $\delta(z)=|\log(z_{150}/z_{140})|$ for positive counts. We required $\delta\le0.01$ in each age-specific prison population and separately in total antibody-positive, DC and HCC counts across all strata. Each age-specific prison antibody fraction could change by at most 0.005 in absolute value. Each of the 480 cells had to satisfy $\delta\le0.02$ after flooring both values at $10^{-6}$. The criterion checks stability over the final decade. It does not imply a unique equilibrium.

## S3.2. Observation model

Let $s_i$ denote the stored antibody target, $p_i$ the modelled prison antibody proportion, $D_i$ the number in D and $F_i$ the number in F. Define $m_i=e^{\theta_{13}}\lambda_{3i}D_i$ and $V=\sum_i(D_i+F_i)$. For observed survey estimate $v=11000$ the likelihood is

$$
\mathcal L(\theta)=f_{\mathrm{LN}}(v\mid\log V,\sigma^2)
f_{\mathrm{M}}(y\mid n,q)
\prod_{i=1}^6 f_{\mathrm{B}}(s_i\mid\phi p_i,\phi(1-p_i)).
$$

Here $\phi=100$ and $\sigma=0.2453$. The first-arrest term uses only the age composition: $n=\sum_i y_i=105$ and $q_i=m_i/\sum_j m_j$, where $m_i$ is the modelled flow from D to J. The lognormal term has $\log v\sim N(\log V,\sigma^2)$. To specify both the precision and dispersion conventions, the other densities are

$$
f_{\mathrm{B}}(s\mid a,b)=\frac{\Gamma(a+b)}{\Gamma(a)\Gamma(b)}
s^{a-1}(1-s)^{b-1},
$$

$$
f_{\mathrm{M}}(y\mid n,q)=\frac{n!}{\prod_i y_i!}\prod_i q_i^{y_i}.
$$

The conditional variances are $p_i(1-p_i)/101$ and $nq_i(1-q_i)$. We did not fit the absolute number of first arrests. At an untreated equilibrium, annual first arrests $A$, re-arrests $R$ and releases $L$ satisfy $L\le A+R$ and $R\le\pi L$, so $R\le\pi A/(1-\pi)$. With the smallest re-arrest rate (0.265 per year) and the lower bound on the first-arrest ratio (0.5), $D+F\le A\{1/0.5+\pi/(1-\pi)\}/0.265$. Matching $A=105$ would cap D plus F near 1,830, well below the survey interval of 6,500–17,000, so the two absolute counts cannot both be matched. We kept the survey for scale and the arrests for age pattern, and report the absolute discrepancy separately. Fixed precision gives each age band the same precision parameter regardless of its screening denominator. The product assumes conditional independence despite the shared administrative basis for entry and first arrests.

Let $\mathcal E$ denote the set passing the equilibrium check and $[a_j,b_j]$ the natural-scale bounds. The density with respect to the 13 log parameters is

$$
p(\theta\mid\mathrm{data})\propto
\mathbf{1}_{\mathcal E}(\theta)\mathcal L(\theta)
\prod_{j=1}^{13}\mathbf{1}_{[a_j,b_j]}(e^{\theta_j})
\exp\left(-\frac{\theta_j^2}{2\sigma_j^2}\right).
$$

The triples $(a_j,b_j,\sigma_j)$ are $(0.01,1000,1.5)$ for contact scales, $(1,100,2.5)$ for entry scales and $(0.5,100,0.5)$ for the first-arrest ratio. The priors are specified directly on log scales. Changing the density to natural scales would require the additional Jacobian $\prod_j e^{-\theta_j}$. Entry bounds impose the assumption that scaled administrative counts form a lower limit.

## S3.3. Numerical fitting and sampling

Eight Nelder–Mead searches from the origin and perturbed starts all converged, with negative log posterior objectives from 2.981 to 2.984. We used the lowest for one-way sensitivity analyses. The priors and Markov chain starts were independent of this fit.

We drew eight initial vectors from the truncated priors. Let $D_0$ be the diagonal of prior variances estimated from 2,048 samples. Proposals used covariance $0.1^2D_0$ for the first 5,000 warm-up proposals. Thereafter the sampler retained this component with probability 0.05 and otherwise proposed a Gaussian increment with covariance

$$
\Sigma_n=\frac{2.38^2}{13}
\left(\widehat{\mathrm{Cov}}\{\theta^{(j)}:\lfloor n/2\rfloor\le j\le n\}
+10^{-6}D_0\right).
$$

Here $j$ indexes stored warm-up rows, with the initial state in row one. Before proposal $n$ we use rows through $n$, each containing all 13 coordinates. We refreshed the estimate every 50 proposals during warm-up and froze it after 20,000 proposals [@haario2001]. For a symmetric proposal the acceptance probability is $\min(1,\exp[\ell(\theta')-\ell(\theta)])$, where $\ell$ is the log posterior. Out-of-bounds or unstable proposals have zero acceptance. A budget of 60,000 evaluations per chain, including initialisation, left 39,999 retained iterations each. Diagnostics use the full retained chains. Storage at ten-iteration intervals yielded 32,000 draws.

**Table E. Posterior multipliers on the natural scale and sampling diagnostics.**

<!-- parameters -->

| Multiplier | Median (95% UI) | R-hat | Bulk ESS | Tail ESS | Intensity |
| :--------------------- | ---------------------------- | ------------- | ------------ | ------------ | -------------- |
| Contact, under 20 | 4.754 (2.449–7.556) | 1.0022 | 4,058 | 3,150 | 0.281 |
| Contact, 20–29 | 0.055 (0.033–0.084) | 1.0034 | 3,534 | 5,280 | 0.305 |
| Contact, 30–39 | 0.040 (0.021–0.063) | 1.0027 | 2,700 | 3,029 | 0.361 |
| Contact, 40–49 | 0.331 (0.128–0.577) | 1.0030 | 2,806 | 2,147 | 0.609 |
| Contact, 50–59 | 0.572 (0.048–3.265) | 1.0013 | 3,723 | 6,355 | 0.072 |
| Contact, 60+ | 0.291 (0.031–1.439) | 1.0020 | 4,306 | 6,558 | 0.037 |
| Entry, under 20 | 14.732 (6.003–31.671) | 1.0024 | 4,006 | 7,032 | — |
| Entry, 20–29 | 16.344 (9.810–27.226) | 1.0013 | 4,016 | 7,141 | — |
| Entry, 30–39 | 12.940 (6.221–24.388) | 1.0033 | 3,449 | 5,252 | — |
| Entry, 40–49 | 5.650 (1.137–21.364) | 1.0033 | 3,546 | 8,571 | — |
| Entry, 50–59 | 4.041 (1.081–24.942) | 1.0031 | 3,849 | 8,902 | — |
| Entry, 60+ | 4.403 (1.069–62.652) | 1.0024 | 3,408 | 8,163 | — |
| First arrest ratio | 1.004 (0.552–2.387) | 1.0031 | 3,747 | 5,626 | — |

<!-- /parameters -->

Intensity is the annual row coefficient at unit infectious prevalence. Intervals transform the log-scale quantiles by exponentiation. ESS denotes effective sample size. The maximum rank-normalised split $\widehat R$ was 1.0034. Minimum bulk and tail ESS were 2,700 and 2,147, respectively [@vehtari2021]. The Monte Carlo standard error of the mean was at most 0.024 posterior standard deviations. Acceptance ranged from 13.8% to 16.6%; two chains fell below the prespecified diagnostic flag of 15%. Relative Frobenius changes in the proposal covariance at the final updates ranged from 0.004 to 0.018.

![Trace plots of the retained samples for 13 log parameters in eight chains.](output/calibration/mcmc_reference/mcmc_traceplots.png){width=77%}

**Fig A. Sampling histories for the calibrated parameters.** Parameters 1–6 multiply contact rows, 7–12 multiply entry by age and 13 relates first arrest to re-arrest. The traces use log scales.

For a simulation-based check, we generated eight synthetic datasets from prior draws that passed the stability check and sampled the corresponding observation distributions [@talts2018]. Each refit used one chain with 45,000 evaluations and 15,000 warm-up proposals. The 95% intervals covered 102 of 104 parameter values and the 90% intervals covered 97. The largest split $\widehat R$ across the eight refits was 1.016. Parameters within a dataset are dependent. Eight datasets give limited information on the calibration of any single parameter.

## S3.4. Baseline estimates

**Table F. People in each stratum and viraemic infections in 2015.**

<!-- population -->

| Population | People | Viraemic HCV |
| :------------------------------- | ------------------------------------ | --------------------------------- |
| D | 3,017 (1,393–5,834) | 403 (127–969) |
| J | 9,824 (6,101–16,294) | 2,868 (1,739–4,886) |
| F | 6,979 (4,323–11,477) | 2,513 (1,501–4,395) |
| X | 44,337 (27,282–72,290) | 6,602 (3,978–11,326) |
| Current PWID (D+F) | 10,034 (6,485–15,811) | 2,955 (1,845–4,862) |
| Ever-PWID (D+J+F+X) | 64,139 (40,067–104,715) | 12,431 (7,594–20,986) |

<!-- /population -->

Medians and 95% uncertainty intervals (UIs) use 4,000 stored draws. Marginal medians need not sum to the median of a total. The survey point estimate of 11,000 lies inside the interval for D plus F. The modelled flow from D to J was 1,443 (904–2,336) first imprisonments a year, about 14 times the proxy total of 105. The likelihood uses only the age composition of the proxy (S3.2), so this gap is not penalised; it shows that the proxy counts cannot be complete first imprisonments of people who inject if the community survey is right.

## S3.5. Predictive checks and alternative targets

For each of 2,000 saved age-specific fitted vectors, we drew one replicate independently from each observation distribution in S3.2 (seed 20261215). Write $x$ for the six proportions, the six counts out of $n=105$ and log community size, with conditional means $m_j$ and variances $v_j$ on these scales. For the counts $m_j=nq_j$ and we used the Pearson variance $v_j=m_j$. We used $T(x,\theta)=\sum_j(x_j-m_j)^2/v_j$. The share with $T(x^{rep},\theta)\ge T(x^{obs},\theta)$ was 0.5355. The check reuses the calibration observations.

**Table F1. Signed discrepancies for the six age bands in the predictive cache.**

| Age | Antibody difference (points) | First imprisonment proxy | Fitted minus proxy | Replicate at or below proxy (%) |
|:----------------|--------------|--------------|--------------|----------------|
| Under 20 | −1.11 | 8 | −0.70 | 62.30 |
| 20–29 | +0.79 | 46 | +0.28 | 51.35 |
| 30–39 | +1.25 | 36 | +0.38 | 52.25 |
| 40–49 | +0.12 | 12 | −1.23 | 66.15 |
| 50–59 | −3.32 | 3 | −0.41 | 70.15 |
| 60+ | +4.05 | 0 | +0.63 | 54.55 |

Differences use medians minus observations; fitted first imprisonments are the expected counts $nq_i$ out of 105. The fitted community median was 843 below the survey estimate. Precision 100 is an analyst choice governing the weight of the antibody targets; the half-normal scale of the entry prior is another, and S8.3 reports the fit under a tighter prior.



# S4. Screening, treatment and numerical integration

## S4.1. Converting appointments to treatment capacity

At the start of year $y$ let $E_s=U_s+A_s+B_s+R_s$ in stratum $s\in\{F,X\}$. Excluding people already on treatment prevents a current course from generating another appointment. For annual capacity $Q$ and fraction $f$ allocated to F, the quotas are $Q_F=fQ$ and $Q_X=(1-f)Q$. Screening everyone sets both quotas to infinity. Define $S_s=\min(E_s,Q_s)$ and let $B_s^*$ count chronic infections eligible by stage. The expected numbers of RNA tests, RNA-positive results, chronic infections identified and available starts are

$$
\left(RNA_s,\,RNA_s^+,\,H_s,\,K_s\right)=
\frac{S_s}{E_s}\left(A_s+B_s+R_s,\, A_s+B_s,\, B_s,\,\eta B_s^*\right).
$$

All four quantities equal zero for $E_s=0$. Capacity multiplier $\eta$ is 1 in the main analysis. These expectations assume uniform sampling within a stratum and perfect test classification. People who recovered may test antibody positive again. The model does not carry a queue of named individuals. New chronic infections and people released during the year can compete for the same pool of treatment starts.

For example, F had a median 7,051 eligible people, including 2,379 with chronic infection in 2026. Using these medians, 2,000 screens would identify approximately $2000(2379/7051)=675$ chronic infections. In X the corresponding calculation gives $2000(6688/44654)=300$. The reported median starts of 679 and 300 come from applying capacity and treatment dynamics within each draw.

For the 8,000 programme allocating 75% to F, the first-year median reached 6,000 encounters in F but the 2.5th percentile was 4,329. Across both groups the five-year median was 40,000 and the lower limit 31,712. Unused appointments stay in their assigned group. The eligible stock is recalculated each year. Neither persistent non-attendance nor refusal to disclose injecting is a separate state.

**What booking error would change.** Let $p$ and $q_b$ denote the proportions of booked appointments actually filled by F in the two lists labelled current and former. For full use and a fixed mix, moving $d$ appointments from the first list to the second changes the number reaching F by $-d(p-q_b)$. The intended contrast vanishes when the lists have the same composition and reverses if $p<q_b$. This accounting identity describes contact with the service, not changes in events. Similarly, a stock $L$ of diagnosed patients with identified arrivals $b$, eligible exits $e$ and starts $u$ would impose $\int u\le L(0)+\int b-\int e$ by conservation. The annual cap constrains only total starts and cannot impose this individual eligibility restriction.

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

In the saved results, 1,000 screens split equally and 2,000 screens with 25% for F both assign 500 screens to F. Both reduce new infections by 58.5% in 2030. The extra 1,000 tests in X increase the median mortality reduction from 25.8% to 29.4%. The proposition makes no claim about the sign of the change in annual deaths. Return from X to injecting, contact with X in the force of infection or a shared treatment budget would invalidate the argument.

The equality is a structural check. It establishes neither monotonicity in the F quota nor a survival benefit from screening X. A return flow from X to F, cessation away from release, transmission in custody or treatment before first imprisonment would require a different model to quantify the effect of allocation. Only changes that feed X back into the transmitting subsystem necessarily challenge the separation argument.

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

For endpoint $Y$, strategy $a$ and posterior draw $m$, let $r^Y_{am}=1-Y_{2030,am}/Y_{2015,m}$. Using the acquisition proxy for the relative benchmarks [@who2021interim; @who2023validation], the estimated joint probability is

$$
\widehat P_a=\frac{1}{2000}\sum_{m=1}^{2000}
\mathbf{1}_{\{r^I_{am}\ge0.80\}}\mathbf{1}_{\{r^{D^L}_{am}\ge0.65\}}.
$$

Pairing the endpoints preserves their dependence. For comparator $b$ and horizon $H$, we calculated $\sum_{y=2026}^{H}(Y_{y,bm}-Y_{y,am})$ before taking posterior quantiles. We used no treatment to measure total benefit and prison treatment alone to isolate additional community benefit. A crossing year refers to the first year the median annual ratio reaches or falls below the threshold. It need not coincide with the median of draw-specific crossing years.

## S5.2. Programme costs

Community antibody tests equal actual screens. For prison entries in infection states $\mathcal H$, define

$$
J_y(\mathcal H)=\int_{\mathcal T_y}\sum_{i,k}\sum_{h\in\mathcal H}
(\lambda_{1i}x_{Dkhi}+\lambda_{3i}x_{Fkhi})\,dt.
$$

We costed $J_y(\{u,a,c,r\})$ antibody tests and $J_y(\{a,c,r\})$ confirmatory RNA tests. Repeat admissions can generate new tests. People already in prison at programme launch can start treatment. The entry-based testing rule omits an extra round of testing for that initial stock.

In 2026 the simultaneous-start prison-only scenario generated median counts of 1,146 RNA-positive entries and 3,820 starts. Prevalent cases and repeat treatment contribute to starts. The prison output field for chronic detections is assigned directly from starts. We excluded it as a diagnostic measure. If $n$ people in the prison stock needed new tests and $b$ were antibody positive, adding launch testing would increase the budget by $(25.31n+307b)$ Singapore dollars at 2026 prices. The number who already held usable results is unknown.

Let $A_y^*$ and $R_y^*$ denote total antibody and RNA tests, $T_y$ all starts and $T_y^+$ advanced-stage starts receiving ribavirin in the relevant sensitivity analysis. The discounted programme cost in Singapore dollars is

$$
C_H=\sum_{y=2026}^{H}
\frac{25.31A_y^*+307R_y^*+(25+40405.2984)T_y+2209.20T_y^+}
{1.03^{y-2026}}.
$$

The archived consultation price of S$25 is an assumption. The DSC schedule checked on 15 December 2026 lists S$27 and an antibody charge of S$25.31. Parkway item 783 lists S$307 for RNA testing [@nhg_dsc; @parkway_rna]. Using S$27 would add twice the discounted number of starts in Singapore dollars. We used US$2,577 per week for 12 weeks and S$1.3066 per US dollar, giving S$40,405.30 per course [@wong2019; @sgd_rate]. The published abstract reports US$32,325 per course versus US$30,924 from the weekly calculation. We retained the latter. Ribavirin assumes 420 tablets at an assumed S$5.26 each (retail listing and currency unconfirmed) [@sgmeds_ribavirin]. We carried the prices forward without inflation adjustment. A uniform price multiplier scales every budget and cost difference proportionally.

Costs accrue at initiation even when treatment ends in a different setting. We excluded costs before 2026, follow-up, outreach, navigation and downstream liver care. Health totals in the tables are undiscounted. For cost per event averted only, we divided the discounted cost difference by the corresponding event difference discounted at 3%, suppressing ratios below one discounted event averted.

# S6. Paired comparisons and service use

The same 2,000 valid posterior draws were used for all strategies. The reference history holds entry at the 2015 level and starts both services in 2026. F denotes people injecting after release. The remaining appointments go to X. The row labelled Everyone covers all eligible people in F and X each year.

We matched rows by seed and draw within each history. Let $Y_f$ denote the event count, $K_f$ spending and $r_f$ a 2030 percentage reduction at share $f$ for F. Table 1 of the article summarises $I_{25}-I_{75}$, $D^L_{75}-D^L_{25}$ and $K_{25}-K_{75}$ for the simultaneous start, using totals from 2026. Table 2 uses $r^I_{75}-r^I_{25}$ and $r^L_{25}-r^L_{75}$ in percentage points for each history. We used linear interpolation at empirical quantile index $1+(n-1)p$. For example, subtracting marginal medians in Table I gives 1,152 more acquisitions through 2050 at 8,000 appointments, while the median of paired differences is 1,132. The earlier-start archive lacks draw-level cumulative health outcomes.

**Table F2. Resource use in the first year of community screening at 8,000 appointments.**

<!-- services -->

| Prison start | F share | Setting | Screens | RNA tests | Starts | Cost (S$ million) |
| :--------------- | ------------ | ------------- | -------------- | -------------- | ------------ | -------------------- |
| 2019 | 25% | F | 2,000 | 717 | 119 | 5.1 |
| 2019 | 25% | J | 4,520 | 1,102 | 213 | 9.1 |
| 2019 | 25% | X | 6,000 | 1,310 | 637 | 26.3 |
| 2019 | 75% | F | 6,000 | 2,118 | 350 | 15.0 |
| 2019 | 75% | J | 4,499 | 1,073 | 154 | 6.7 |
| 2019 | 75% | X | 2,000 | 437 | 212 | 8.8 |
| 2026 | 25% | F | 2,000 | 888 | 679 | 27.8 |
| 2026 | 25% | J | 4,411 | 1,445 | 3,620 | 146.9 |
| 2026 | 25% | X | 6,000 | 1,321 | 900 | 36.9 |
| 2026 | 75% | F | 6,000 | 2,623 | 2,001 | 81.9 |
| 2026 | 75% | J | 4,298 | 1,297 | 3,289 | 133.5 |
| 2026 | 75% | X | 2,000 | 440 | 300 | 12.3 |

<!-- /services -->

J denotes care in prison. F and X denote community settings at the time of the event. Each entry is a marginal median. Figures in the final column are discounted programme spending during 2026 only. The first-year sums of setting medians for the simultaneous start are about S$228 million with 75% to F and S$212 million with 25% to F. The more expensive option over five years therefore required less spending in the first year.

**Table G. Annual reductions in 2030 and cumulative programme cost through 2030.**

<!-- endpoints -->

| Screens / F share | Reduction in new infections (%) | Reduction in liver deaths (%) | Draws meeting infection benchmark (%) | Cost (S$ million) |
| :------------------ | ------------------------ | ----------------------- | --------------------- | -------------- |
| Prison only | 50.5 (39.8–56.6) | 23.2 (22.1–24.3) | 0.00 | 254.7 |
| 600 / 25% | 53.1 (42.0–59.6) | 25.1 (23.8–26.8) | 0.00 | 267.7 |
| 600 / 50% | 55.5 (44.1–62.5) | 24.8 (23.5–26.4) | 0.00 | 265.1 |
| 600 / 75% | 57.8 (46.0–65.4) | 24.4 (23.2–25.9) | 0.00 | 262.3 |
| 1,000 / 25% | 54.7 (43.5–61.5) | 26.4 (24.7–28.7) | 0.00 | 276.1 |
| 1,000 / 50% | 58.5 (46.6–66.3) | 25.8 (24.3–27.8) | 0.00 | 271.7 |
| 1,000 / 75% | 62.1 (49.5–70.9) | 25.2 (23.8–26.9) | 0.00 | 266.8 |
| 2,000 / 25% | 58.5 (46.6–66.3) | 29.4 (26.7–33.1) | 0.00 | 296.4 |
| 2,000 / 50% | 65.5 (52.0–74.8) | 28.3 (26.0–31.4) | 0.20 | 287.3 |
| 2,000 / 75% | 71.2 (56.5–81.7) | 26.9 (25.2–29.3) | 5.85 | 276.8 |
| 5,000 / 25% | 68.5 (54.4–78.5) | 37.4 (32.2–44.4) | 1.25 | 349.2 |
| 5,000 / 50% | 79.7 (63.5–91.0) | 34.5 (30.5–40.1) | 48.80 | 325.7 |
| 5,000 / 75% | 86.5 (69.0–96.5) | 30.9 (28.3–34.4) | 79.15 | 296.1 |
| 8,000 / 25% | 75.9 (60.4–87.2) | 44.0 (37.0–52.7) | 25.95 | 391.3 |
| 8,000 / 50% | 87.5 (69.8–97.1) | 39.7 (34.3–46.7) | 81.65 | 355.8 |
| 8,000 / 75% | 91.5 (73.2–99.1) | 33.9 (30.6–38.2) | 90.10 | 311.4 |
| Everyone | 93.3 (73.8–99.7) | 71.3 (70.1–71.6) | 91.85 | 571.4 |

<!-- /endpoints -->

Values are percentage reductions from 2015 with 95% UIs. The fourth column reports the percentage of draws with at least an 80% reduction in acquisitions. Only screening everyone reached the mortality benchmark, in all 2,000 draws conditional on the archived assumptions. It reached both benchmarks jointly in 1,837 draws. Cost is total discounted spending in millions of Singapore dollars.

Including excess extrahepatic deaths during viraemia changed the estimated mortality reduction to 27.1% (95% UI 25.5–28.8) for prison treatment alone. With 8,000 screens and 25% or 75% to F, the corresponding reductions were 51.7% (43.5–61.7) and 40.1% (36.2–45.2). Screening everyone reduced this broader measure by 80.7% (79.2–81.7). Table G uses liver deaths alone throughout.

**Table H. Community encounters and treatment events by location during 2026–2030.**

<!-- cascade -->

| Screens / F share | Screened | RNA tests | Chronic detections | Starts | Completions | Cures |
| :------------------ | ------------- | ------------ | ---------------- | ----------- | ------------------ | ------------ |
| 600 / 25% | 3,000 | 816 | 458 | 458 | 932 | 888 |
| 600 / 50% | 3,000 | 969 | 503 | 503 | 957 | 914 |
| 600 / 75% | 3,000 | 1,119 | 540 | 540 | 975 | 934 |
| 1,000 / 25% | 5,000 | 1,359 | 752 | 752 | 1,212 | 1,153 |
| 1,000 / 50% | 5,000 | 1,611 | 819 | 819 | 1,245 | 1,188 |
| 1,000 / 75% | 5,000 | 1,858 | 863 | 863 | 1,261 | 1,207 |
| 2,000 / 25% | 10,000 | 2,715 | 1,452 | 1,452 | 1,871 | 1,776 |
| 2,000 / 50% | 10,000 | 3,203 | 1,547 | 1,547 | 1,910 | 1,820 |
| 2,000 / 75% | 10,000 | 3,680 | 1,559 | 1,559 | 1,876 | 1,793 |
| 5,000 / 25% | 25,000 | 6,760 | 3,269 | 3,269 | 3,589 | 3,397 |
| 5,000 / 50% | 25,000 | 7,898 | 3,285 | 3,285 | 3,508 | 3,333 |
| 5,000 / 75% | 25,000 | 8,977 | 2,977 | 2,977 | 3,125 | 2,978 |
| 8,000 / 25% | 40,000 | 10,777 | 4,725 | 4,725 | 4,965 | 4,692 |
| 8,000 / 50% | 40,000 | 12,485 | 4,563 | 4,563 | 4,674 | 4,430 |
| 8,000 / 75% | 40,000 | 13,921 | 3,825 | 3,825 | 3,888 | 3,698 |
| Everyone | 259,884 | 63,582 | 9,842 | 9,842 | 9,817 | 9,146 |

<!-- /cascade -->

Each column is a separate count of activity in F and X over five years. For instance, at 600 appointments with 25% to F, 457 starts and 933 completions occurred in the community at the median because treatment could begin in prison. Dividing completions by starts would not estimate retention. RNA tests include people with prior clearance. Chronic infections identified can include repeat diagnoses. Starts use annual capacity. Completions and cures are assigned to the stratum at the time of the event, allowing courses begun in prison to finish in the community.

**Table I. Additional benefit and cost of community screening over prison treatment alone, 2026–2050.**

<!-- long -->

| Screens / F share | Infections averted | Deaths averted | Extra cost (S$ million) |
| :------------------- | --------------------------- | ------------------------ | ------------------------------ |
| 600 / 25% | 239 (182–394) | 144 (119–171) | 25.0 (20.3–29.9) |
| 600 / 50% | 458 (346–755) | 108 (90–127) | 12.7 (8.2–16.1) |
| 600 / 75% | 656 (492–1,082) | 69 (58–81) | 0.3 (−6.2 to 3.5) |
| 1,000 / 25% | 387 (293–637) | 230 (189–276) | 39.6 (32.1–47.8) |
| 1,000 / 50% | 718 (537–1,190) | 174 (143–206) | 20.6 (13.4–26.1) |
| 1,000 / 75% | 1,002 (737–1,674) | 111 (93–131) | 1.4 (−8.9 to 6.4) |
| 2,000 / 25% | 718 (537–1,190) | 416 (335–505) | 70.4 (56.3–86.0) |
| 2,000 / 50% | 1,245 (903–2,079) | 321 (261–385) | 39.1 (26.0–48.8) |
| 2,000 / 75% | 1,649 (1,161–2,750) | 205 (169–245) | 6.3 (−10.8 to 14.9) |
| 5,000 / 25% | 1,459 (1,043–2,444) | 804 (598–1,029) | 130.3 (96.1–167.9) |
| 5,000 / 50% | 2,214 (1,498–3,701) | 653 (502–814) | 83.5 (59.7–104.2) |
| 5,000 / 75% | 2,662 (1,714–4,487) | 428 (338–524) | 29.5 (0.6–43.8) |
| 8,000 / 25% | 1,961 (1,356–3,271) | 1,034 (726–1,396) | 164.5 (114.6–221.3) |
| 8,000 / 50% | 2,729 (1,737–4,617) | 875 (640–1,137) | 115.8 (84.3–146.6) |
| 8,000 / 75% | 3,113 (1,799–5,412) | 596 (456–746) | 54.8 (21.2–72.5) |
| Everyone | 3,239 (1,799–6,181) | 1,593 (938–2,729) | 318.7 (188.1–529.1) |

<!-- /long -->

Each difference is paired within draws. Parentheses give 95% UIs. Costs are additional discounted programme spending in millions of Singapore dollars. A negative value indicates a saving within this budget. A UI including zero allows for both higher and lower spending.

On the median trajectory, annual acquisitions first fell to or below 20% of baseline in 2036 with prison treatment alone. The corresponding year for deaths at 35% was 2047. At 8,000 screens the death threshold was reached in 2035 with 25% to F and 2040 with 75% to F. For screening everyone it was 2028.

The two 8,000-screen strategies at the extremes of allocation illustrate the importance of the comparator. Allocating 75% to F averts almost as many additional infections through 2050 as screening everyone. It averts fewer than half as many additional liver deaths. In both comparisons prison treatment already accounts for a median 11,751 infections (6,899–19,930) and 1,974 liver deaths (1,188–3,292) averted relative to no treatment.

# S7. Illustrative budgets and exploratory strategy rankings

We considered two illustrative risk limits, allowing at most 10% of draws to miss the 2030 acquisition benchmark and at most 20% to exceed a cumulative 2026–2050 budget. These are post hoc examples of preferences. For each cap we retained the strategies meeting both constraints from the 17 considered, then minimised median cumulative liver deaths among them. We evaluated violations within the same 2,000 draws.

<!-- budgets -->

| Cap (S$ million) | Slots / F share | Above cap (%) | Below 80% (%) | Either (%) |
| :-------------------- | ---------------------- | ------------------- | -------------------- | ------------------- |
| 500 | 8,000 / 75% | 10.80 | 9.90 | 19.50 |
| 550 | 8,000 / 75% | 4.80 | 9.90 | 14.05 |

<!-- /budgets -->

Either means at least one violation. The risk of exceeding each budget is distinct from the probability of selecting a strategy if the outcomes of every draw were known. No strategy met both limits with caps of S$400 or 450 million, so the illustrative caps are S$500 and 550 million. The separate budget-only analysis, which ignores the acquisition limit, chose 8,000 screens with 25% to F to maximise deaths averted within either cap; it was best in 37.5% and 43.5% of draws. A programme that cannot combine strategies may prefer a feasible point above a convex efficiency frontier. The spending limits omit the cost of locating people, which may differ by group. They measure service expenditure and cannot establish economic value.

## S7.1. Exploratory rankings

We compared 17 strategies over 2026–2030, 2026–2040 and 2026–2050. A separate comparison treated four prison initiation probabilities as choices, giving 68 combinations. For a fixed budget we maximised median benefit among strategies within that budget. For the efficiency frontier, after excluding more costly strategies with no greater benefit, we compared slopes $\Delta C/\Delta Y$ in order of increasing benefit. Removing intermediate points until slopes increase gives the lower convex envelope [@cantor1994]. Intermediate combinations on a line need not be attainable by one programme in a transmission model.

The multicriteria analysis used three benefits (infections averted, deaths averted and joint target attainment) and two costs (programme budget and courses initiated). For criterion $j$ and strategy $a$, define $z_{aj}=(x_{aj}-\min_b x_{bj})/(\max_b x_{bj}-\min_b x_{bj})$ over the entire choice set. Replace $z$ by $1-z$ for costs. A constant column starts at one, so it ends at one for a benefit and zero for a cost after reversal. A strategy remains eligible if no other strategy is at least as good in all five criteria and strictly better in one.

For nonnegative weights with $\sum_j w_j=1$, the TOPSIS distances and score are [@hwang1981; @thokala2016]

$$
d_a^+=\sqrt{\sum_j w_j^2(1-z_{aj})^2},\qquad
d_a^-=\sqrt{\sum_j w_j^2z_{aj}^2},\qquad
S_a=\frac{d_a^-}{d_a^++d_a^-}.
$$

Higher scores rank first. We used marginal medians and the joint pass proportion for the summary ranking. Repeating the calculation within draws uses the binary joint indicator. We also drew 1,000 weight vectors uniformly on the simplex using independent unit exponential variates divided by their sum.

**Table J. Strategies on the five-criterion Pareto set through 2050.**

<!-- ranking -->

| Screens / F share | Rank | Score | Courses | Draws (%) | Weights (%) |
| :----------------------- | ---------- | ------------- | ---------------- | ------------------ | -------------------- |
| 8,000 / 75% | 1 | 0.560 | 9,644 | 78.35 | 18.5 |
| 5,000 / 75% | 2 | 0.552 | 9,058 | 17.60 | 16.4 |
| Everyone | 3 | 0.551 | 13,837 | 4.05 | 48.2 |
| 2,000 / 75% | 4 | 0.514 | 8,570 | 0.00 | 13.2 |
| 8,000 / 50% | 5 | 0.499 | 11,351 | 0.00 | 0.4 |
| 5,000 / 50% | 6 | 0.488 | 10,684 | 0.00 | 0.0 |
| 1,000 / 75% | 7 | 0.486 | 8,540 | 0.00 | 2.8 |
| 600 / 75% | 8 | 0.472 | 8,561 | 0.00 | 0.3 |
| Prison only | 9 | 0.447 | 8,663 | 0.00 | 0.2 |
| 8,000 / 25% | 10 | 0.412 | 12,654 | 0.00 | 0.0 |

<!-- /ranking -->

Ranks and scores use equal weights. Draws and weights report percentages ranked first when varying posterior parameters and criterion weights, respectively. Weight changes use the summary outcomes. The percentages for weights therefore describe sensitivity to priorities, independently of posterior uncertainty.

Allocating 75% of 8,000 screens to F ranked first in 1,567 of 2,000 posterior draws under equal weights. With varying weights it ranked first in about 19% of weight vectors. Screening everyone ranked first in about 48%. Doubling the weight on cost or treatment courses favoured 5,000 screens with 75% to F. In the 68-strategy set the highest prison initiation probability combined with screening everyone ranked first through 2050. Rankings depend on which alternatives define the ranges as well as the values assigned to the outcomes.

The top three scores are 0.560, 0.552 and 0.551. Including both drug-dominated spending and courses gives treatment volume influence twice. The joint benchmark also reuses both health outcomes. Dropping courses ranked screening everyone first. The fractions ranking first quantify parameter or weight sensitivity under chosen rules. Neither measures stakeholder agreement.

# S8. Sensitivity analyses

**Table K. Changes in the 2030 projections under alternative assumptions.**

<!-- sensitivity -->

| Assumption | Prison only | F 25% | F 75% | Everyone | Capped strategies meeting infection benchmark |
| :-------------------- | ---------------- | ---------------- | ---------------- | ---------------- | ---------------- |
| Main | 50.5 / 23.2 | 75.9 / 44.0 | 91.5 / 33.9 | 93.3 / 71.3 | 3 |
| Prison from 2019 | 83.8 / 42.3 | 92.1 / 56.7 | 96.9 / 48.3 | 97.5 / 76.5 | 15 |
| Prison 0% | 0.0 / −0.2 | 34.9 / 28.0 | 74.7 / 23.6 | 81.6 / 64.5 | 0 |
| Prison 50% | 24.5 / 14.7 | 59.1 / 39.0 | 86.8 / 30.9 | 90.6 / 69.9 | 1 |
| Prison 90% | 41.4 / 20.7 | 70.8 / 42.7 | 90.4 / 33.1 | 92.7 / 71.0 | 3 |
| Capacity 60% | 50.5 / 23.2 | 67.9 / 36.9 | 85.5 / 30.7 | 89.4 / 68.7 | 1 |
| Capacity 80% | 50.5 / 23.2 | 72.2 / 40.6 | 89.4 / 32.4 | 92.1 / 70.8 | 3 |
| NC and CC only | 49.3 / 19.1 | 74.0 / 34.4 | 89.4 / 28.3 | 91.2 / 59.3 | 3 |
| No ribavirin | 50.5 / 23.2 | 75.8 / 43.5 | 91.5 / 33.7 | 93.3 / 71.8 | 3 |
| With ribavirin | 50.6 / 23.3 | 76.0 / 46.0 | 91.7 / 34.7 | 93.4 / 70.9 | 3 |
| Varying entry | 54.5 / 23.3 | 79.1 / 44.4 | 92.9 / 34.1 | 94.1 / 71.3 | 4 |
| Genotype 3 at 10% | 50.2 / 20.8 | 75.8 / 44.2 | 91.6 / 32.2 | 93.3 / 71.0 | 3 |
| Genotype 3 at 50% | 50.4 / 22.2 | 75.9 / 44.1 | 91.6 / 33.2 | 93.3 / 71.2 | 3 |

<!-- /sensitivity -->

Each pair gives the median percentage reduction in infections followed by the median percentage reduction in liver deaths. The two F columns use 8,000 screens per year. A negative reduction indicates a small increase relative to the approximate equilibrium. The last column counts capped strategies reaching the 80% acquisition benchmark at the median. No capped strategy reached the mortality benchmark at the median in these comparisons.

**Table K1. Paired allocation contrasts under each saved assumption.**

<!-- contrast_check -->

| Assumption | Acquisition loss (points) | Mortality gain (points) | Extra spending (S$ million) | Both signs |
| :---------------------- | ---------------------- | ---------------------- | ----------------------- | ----------- |
| Main | 14.7 (7.3–22.9) | 10.2 (6.3–14.7) | 79.7 (60.6–99.3) | 2,000 |
| Prison from 2019 | 4.3 (2.2–8.5) | 8.4 (5.6–11.4) | 54.2 (41.2–68.5) | 2,000 |
| Prison 0% | 39.7 (25.0–47.3) | 4.4 (1.0–11.1) | 14.3 (-24.1–43.1) | 1,999 |
| Prison 50% | 26.9 (14.4–36.5) | 8.0 (4.1–13.5) | 59.4 (44.6–73.7) | 2,000 |
| Prison 90% | 18.5 (9.4–27.9) | 9.6 (5.6–14.4) | 74.7 (58.7–92.0) | 2,000 |
| Capacity 60% | 17.3 (10.9–23.7) | 6.2 (3.6–10.1) | 49.9 (40.7–60.8) | 2,000 |
| Capacity 80% | 16.6 (9.3–24.0) | 8.2 (5.0–12.6) | 65.9 (51.9–81.0) | 2,000 |
| NC and CC only | 14.5 (7.3–22.4) | 6.2 (3.5–10.0) | 70.7 (53.1–88.1) | 2,000 |
| No ribavirin | 14.7 (7.3–22.9) | 9.8 (6.0–14.4) | 79.7 (60.7–99.3) | 2,000 |
| With ribavirin | 14.6 (7.2–22.8) | 11.3 (7.3–15.8) | 79.9 (60.4–99.8) | 2,000 |
| Varying entry | 12.8 (5.9–21.2) | 10.3 (6.4–14.8) | 80.0 (60.8–99.8) | 2,000 |
| Genotype 3 at 10% | 14.7 (7.3–23.1) | 12.0 (7.8–16.7) | 89.9 (68.5–111.2) | 1,998 |
| Genotype 3 at 50% | 14.7 (7.3–23.0) | 10.9 (6.9–15.5) | 83.8 (63.7–104.0) | 2,000 |

<!-- /contrast_check -->

Moving 4,000 of 8,000 annual appointments to X changes acquisition and mortality reductions in 2030 as defined in article Table 2. Positive values indicate a smaller reduction in acquisitions and a larger reduction in liver deaths. The last column counts pairs showing both directions out of 2,000. Spending differences cover 2026–2030. Each scenario keeps the separation between injecting and permanent cessation.

## S8.1. Timing and coverage in prison

![The effects of alternative prison initiation probabilities on incidence and mortality for every screening strategy.](output/scenarios_2026_jcov/jcov_heatmap.png){width=98%}

**Fig B. Projected reductions in 2030 by prison treatment probability.** Each column changes the annual initiation probability in prison before competing events. At zero, the first row represents no treatment. The two panels use the same community programmes.

Moving the start of prison treatment back to 2019 changes the number entering community screening with chronic infection in 2026. With the earlier start, prison treatment alone reached the acquisition benchmark and screening everyone reduced mortality by 76.5%. With prison initiation set to zero, screening everyone reduced mortality by 64.5%, just below the benchmark. These are alternative treatment histories. Neither estimates the number actually treated in Singapore.

## S8.2. Treatment capacity and clinical eligibility

We multiplied available community starts by 0.8 or 0.6. With 8,000 screens and 25% to F, additional liver deaths averted through 2050 fell from 1,034 to 925 and 784, respectively. Everyone remains eligible for subsequent screening while off treatment. Persistent barriers affecting the same people each year would reduce the scope for repeat offers to recover missed diagnoses.

Restricting initiation to NC and CC in J, F and X removed the mortality benchmark from reach even under annual screening for everyone. The acquisition benchmark still selected the same three capped strategies. Assigning a common response to DC and HCC, first without and then with ribavirin, changed the reduction in annual deaths at 8,000 screens and 25% to F from 43.5% to 46.0%. With screening for everyone the annual reductions were 71.8% and 70.9%. Over 2026–2050 the corresponding cumulative deaths averted relative to no treatment were 3,571 and 3,580. An intervention that extends survival can shift deaths into a later year, so a single year's ranking can differ from the cumulative ranking.

## S8.3. Entry and genotype composition

The varying-entry analysis multiplied each fitted $\beta_i$ by the ratio of the annual administrative count to its 2015 value from 2016 through 2025, then held the 2025 level constant. Four capped strategies reached the acquisition benchmark, adding 5,000 screens with 50% to F to the three in the main analysis. We separately replaced $\rho=0.78$ with 0.10 or 0.50 and updated progression and response as in Table D. The three capped strategies reaching the acquisition benchmark remained the same. At 10%, 2 of the 2,000 draws failed the equilibrium check and Table K1 uses the remaining 1,998. These scenarios keep the calibrated parameter draws fixed.

**Injecting share and entry prior.** These analyses refit the model. Using the Kajang Prison share of 7.34% at every age (first-arrest proxy 19, 47, 21, 7, 2 and 0; total 96) [@aldarraji_kajang], the reference MCMC gave a maximum $\widehat R$ of 1.006 and minimum bulk ESS of 1,242. The posterior placed 9,554 (6,033–14,949) people in D plus F and 1,295 (1,181–1,488) first imprisonments a year in 2015. With 8,000 screens, reductions in acquisitions and liver deaths were 78.2% and 43.4% with 25% to F and 92.0% and 32.9% with 75%, against 75.9% and 44.0% and 91.5% and 33.9% in the main analysis. Moving 4,000 appointments to X reduced the 2030 acquisition decline by 13.0 points (5.8–21.0), increased the mortality decline by 10.5 points (6.6–14.9) and added S$69.7 million (52.1–88.5); both directions held in all 2,000 pairs. Four capped strategies reached the acquisition benchmark. Separately, refitting the main share with a half-normal entry prior of SD 1 instead of 2.5 moved the posterior mode from 9,937 to 7,252 people in D plus F, lowered the first-arrest ratio from 0.98 to 0.64 and lowered the entry multipliers from 15.0, 16.1, 13.0, 7.7, 1.5 and 1.0 to 8.4, 11.3, 8.1, 1.3, 1.0 and 1.0. The tighter prior therefore pulls the community population below the survey estimate; we did not run scenarios with it.

## S8.4. Uncertainty in fixed inputs

We attempted 54 perturbations of 27 inputs or linked groups at one approximate posterior mode. The low sharing probability ($q=0.0032$) and low background mortality multiplier (3.47) failed the 150-year equilibrium check. Neither has an estimated effect. Fifty-two successful perturbations plus the reference across 17 strategies give 901 rows. The available results cannot distinguish slow convergence from a different limiting state. We omitted the previous chart, which plotted missing values at the reference. Varying transmission without recalibrating the contact scales changes the effective exposure intensity.

At the upper transmission probability of 0.0105 the incidence reduction fell from 78.2% to 34.0% with 8,000 screens and 25% for F. At this single fitted vector, increasing the residual liver mortality ratio after cure in DC from 0.40 to 0.96 reduced the mortality benefit of screening everyone from 71.2% to 59.2%. This is a separate mechanism from denying treatment in advanced disease, which gave a similar reduction of 59.3% in S8.2.

**Table L. Ranges used for one-way sensitivity analysis.**

<!-- ranges -->

| Fixed input | Base | Low | High | Basis |
| :------------------------------------ | -------------- | -------------------- | -------------- | ---------------- |
| Transmission probability q | 0.0057 | 0.0032 (failed) | 0.0105 | [@boelen2014] |
| Spontaneous clearance | 0.26 | 0.22 | 0.29 | [@micallef2006] |
| Acute duration (years) | 0.4932 | 0.25 | 1 | [@grebely2014] |
| GT3 share | 0.78 | 0.74 | 0.82 | [@zhao2019] |
| NC to CC | 0.027 | 0.02543 | 0.02857 | [@lim2018] |
| CC to DC | 0.039 | 0.02183 | 0.06072 | [@lim2018] |
| CC/DC to HCC | 0.014 | 0.00155 | 0.03875 | [@lim2018] |
| GT3 RR, cirrhosis | 1.36 | 1.27 | 1.46 | [@kanwal2014] / S2.3 |
| GT3 RR, HCC | 1.93 | 1.71 | 2.17 | [@kanwal2014] / S2.3 |
| Post-SVR RR, CC to DC | 0.07 | 0.03 | 0.2 | [@vandermeer2012] |
| Post-SVR RR, CC to HCC | 0.23 | 0.16 | 0.35 | [@morgan2013] |
| Post-SVR RR, DC to HCC | 1 | 0.52 | 1 | [@pageaux2022] |
| Liver mortality, DC | 0.13 | 0.111 | 0.1502 | [@lim2018] |
| Liver mortality, HCC | 0.43 | 0.3719 | 0.4892 | [@lim2018] |
| Post-SVR mortality RR, DC | 0.4 | 0.17 | 0.96 | [@pageaux2022] |
| Post-SVR mortality RR, HCC | 0.34 | 0.13 | 0.88 | [@dang2020] |
| PWID SMR | 4.73 | 3.47 (failed) | 6.45 | [@vansanten2014] |
| Combined multiplier, viraemia | 6.953 | 5.818 | 8.372 | [@lee2012] |
| SVR GT3, NC/CC | 0.9787 | 0.9725 | 0.9834 | [@pawlotsky2020] / S2.3 |
| SVR other GT, NC/CC | 0.9787 | 0.9778 | 0.9794 | [@pawlotsky2020] / S2.3 |
| SVR GT3, DC (RBV-free) | 0.549 | 0.2994 | 0.8142 | [@xiao2025] / S2.3 |
| SVR other GT, DC (RBV-free) | 0.549 | 0.5314 | 0.5622 | [@pawlotsky2020] / S2.3 |
| SVR GT3, HCC (RBV+) | 0.8818 | 0.757 | 0.9676 | [@xiao2025] / S2.3 |
| SVR other GT, HCC (RBV+) | 0.8818 | 0.8708 | 0.8884 | [@pawlotsky2020] / S2.3 |
| Release rates | Table A | Table A | Table A | S1.1 |
| Re-arrest rates | Table A | Table A | Table A | S1.1 |
| Return to injecting after release | 0.724 | 0.7136 | 0.7344 | S1.1 |

<!-- /ranges -->

For release and re-arrest, Table A gives the mean, lower and upper vectors in age order. Each vector moves together. The genotype row shows the share before recalculating efficacy. The non-viraemic multiplier is multiplied by 1.47 for viraemia. Treatment rows show resulting composite responses. Sources identify the studies motivating the ranges. The three-to-twelve-month duration range is a modelling choice informed by clearance timing, not an estimated interval for an exponential mean [@grebely2014]. Table L labels unestimated endpoints as failed. The main UIs exclude these structural and fixed-input uncertainties.

# S9. Computational record

The archived reference fit used R 4.5.1 with C++ via Rcpp [@rcpp2011]. Both survival models used CmdStanR and Stan with seed 114514 [@stan2017; @cmdstanr]. Deterministic calibration used 20261001, posterior sampling 20261101, scenario selection 20261005 and exploratory weights 20261112. The posterior configuration records Git revision 001ec08, whose setup file differs from the archived one only in a source comment. The document revision used R 4.5.1 in an environment with Rcpp 1.1.0 and CmdStanR 0.8.0. Complete historical build, Stan and package versions remain unconfirmed.

**Analysis history.** The November 2026 scenario archive compared an untreated population entering 2026 with a separate 2019 prison start. The simultaneous start isolates five years of programme exposure. The earlier start explores historical access. The December 2026 revision gives both histories equal prominence for 2030 because they change the acquisition conclusion. It adds paired summaries and predictive checks to the comparisons reviewed at 283dc6c. On 21 December 2026 every result was regenerated after the injecting share in entry and in the first-arrest proxy changed from the heroin or methamphetamine share of new drug users to the age-specific Cambodian share, the first-arrest likelihood changed to the age composition only and the entry prior was widened (S1.2, S3.2). The document guide maps archived sources, discrepancies and remaining checks. Draft preparation used the Scientific Agent Skills writing workflow [@kassis2026].

# References
