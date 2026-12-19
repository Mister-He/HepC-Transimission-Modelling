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
| First-arrest proxy | 221 | 554 | 251 | 81 | 18 | 1 |

The snapshot comprises people admitted by 31 December 2015 with recorded release on or after that date or no recorded release. Year-end age equals 2015 minus birth year. Admission age uses the admission year instead. Both definitions yield 3,367 people with known screening status. Coverage varied from 102/112 (91.1%) below 20 to 557/2,242 (24.8%) at 50–59. The 8,725 people in custody belong to the broader cohort defined in S1.1.

The screen-only definition treats reactive and borderline-reactive results as positive. The composite indicator also counts pre-existing diagnoses, a positive database flag when the date is unavailable and diagnoses within 90 days either side of admission. This can incorporate information acquired after admission. Neither the recording window nor the assay necessarily measures antibody status on the snapshot date.

**Aggregate audit.** Multiplying the stored targets by year-end denominators implies 1,170 positives. These are implied counts. The review's same-age composite and screen-only totals are 1,165 and 1,156. Regrouping ages cannot change the total. In the youngest group, $13/102-6/102=0.06863$. The historical target is traceable to an earlier calibration export, but the extraction date, assay, handling of later diagnoses and original denominators remain unconfirmed. We kept the stored targets for the archived comparisons. The alternative definitions in Table B have no corresponding refitted posterior.

Let $b_i$ be the newly recorded counts in Table B. Of 1,309 people recorded in 2015, 113 had heroin and 1,014 had methamphetamine recorded as their main drug [@singstat_drug; @singstat_m891521]. We used $w=1127/1309$ at every age as a proxy for the share who inject. The first-arrest proxy is $y_i=\mathrm{round}(wb_i)$ and entry into injecting is $\beta_i=wb_i\exp(\theta_{6+i})$ per year. Drug type does not identify route of administration. Both estimates inherit uncertainty from this choice.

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

**Scale of the population.** With no treatment let $f(x,\beta)$ be the vector field. For $b>0$, the proportion infectious is unchanged under $x\mapsto bx$, giving $f(bx,b\beta)=bf(x,\beta)$. Thus if $x^*$ is an equilibrium at $\beta$, $bx^*$ is an equilibrium at $b\beta$ with identical seroprevalence. Both first arrests and the community injecting population scale by $b$. This explains the need for absolute counts in calibration. A fixed annual screening quota breaks this symmetry because $\min(Q,bN)$ need not equal $b\min(Q,N)$.

# S3. Calibration and posterior uncertainty

## S3.1. Initial conditions and equilibrium

We seeded D at stage NC with age totals $(145,607,759,649,564,544)$ and acute infections $(26,95,164,169,183,241)$. The rest were antibody negative. All other cells began at zero. These values initialise a 150-year approach to equilibrium. The final state supplies the 2015 reference population.

For each parameter vector, we compared years 140 and 150. Write $\delta(z)=|\log(z_{150}/z_{140})|$ for positive counts. We required $\delta\le0.01$ in each age-specific prison population and separately in total antibody-positive, DC and HCC counts across all strata. Each age-specific prison antibody fraction could change by at most 0.005 in absolute value. Each of the 480 cells had to satisfy $\delta\le0.02$ after flooring both values at $10^{-6}$. The criterion checks stability over the final decade. It does not imply a unique equilibrium.

## S3.2. Observation model

Let $s_i$ denote the stored antibody target, $p_i$ the modelled prison antibody proportion, $D_i$ the number in D and $F_i$ the number in F. Define $m_i=e^{\theta_{13}}\lambda_{3i}D_i$ and $V=\sum_i(D_i+F_i)$. For observed survey estimate $v=11000$ the likelihood is

$$
\mathcal L(\theta)=f_{\mathrm{LN}}(v\mid\log V,\sigma^2)
\prod_{i=1}^6 f_{\mathrm{B}}(s_i\mid\phi p_i,\phi(1-p_i))
 f_{\mathrm{NB}}(y_i\mid m_i,k).
$$

Here $\phi=100$, $k=50$ and $\sigma=0.2453$. The lognormal term has $\log v\sim N(\log V,\sigma^2)$. To specify both the precision and dispersion conventions, the other densities are

$$
f_{\mathrm{B}}(s\mid a,b)=\frac{\Gamma(a+b)}{\Gamma(a)\Gamma(b)}
s^{a-1}(1-s)^{b-1},
$$

$$
f_{\mathrm{NB}}(y\mid m,k)=
\frac{\Gamma(y+k)}{\Gamma(k)\Gamma(y+1)}
\left(\frac{k}{k+m}\right)^k\left(\frac{m}{k+m}\right)^y .
$$

The conditional variances are $p_i(1-p_i)/101$ and $m_i+m_i^2/50$. Fixed precision gives each age band the same precision parameter regardless of its screening denominator. The product assumes conditional independence despite the shared administrative basis for entry and first arrests.

Let $\mathcal E$ denote the set passing the equilibrium check and $[a_j,b_j]$ the natural-scale bounds. The density with respect to the 13 log parameters is

$$
p(\theta\mid\mathrm{data})\propto
\mathbf{1}_{\mathcal E}(\theta)\mathcal L(\theta)
\prod_{j=1}^{13}\mathbf{1}_{[a_j,b_j]}(e^{\theta_j})
\exp\left(-\frac{\theta_j^2}{2\sigma_j^2}\right).
$$

The triples $(a_j,b_j,\sigma_j)$ are $(0.01,1000,1.5)$ for contact scales, $(1,100,1)$ for entry scales and $(0.5,100,0.5)$ for the first-arrest ratio. The priors are specified directly on log scales. Changing the density to natural scales would require the additional Jacobian $\prod_j e^{-\theta_j}$. Entry bounds impose the assumption that scaled administrative counts form a lower limit.

## S3.3. Numerical fitting and sampling

Eight Nelder–Mead searches from the origin and perturbed starts gave negative log posterior objectives from 19.25 to 20.13. The lowest value came from a search that reached its iteration limit. We used this approximate optimum for one-way sensitivity analyses. The priors and Markov chain starts were independent of this fit.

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
| Contact, under 20 | 5.621 (3.046–8.761) | 1.0019 | 3,177 | 4,258 | 0.332 |
| Contact, 20–29 | 0.062 (0.035–0.096) | 1.0045 | 1,945 | 2,719 | 0.344 |
| Contact, 30–39 | 0.041 (0.019–0.067) | 1.0053 | 1,641 | 1,490 | 0.369 |
| Contact, 40–49 | 0.375 (0.158–0.651) | 1.0050 | 2,106 | 2,232 | 0.691 |
| Contact, 50–59 | 0.573 (0.043–3.123) | 1.0030 | 2,818 | 3,807 | 0.072 |
| Contact, 60+ | 0.276 (0.029–1.285) | 1.0023 | 2,984 | 4,476 | 0.035 |
| Entry, under 20 | 1.153 (1.009–1.527) | 1.0023 | 2,968 | 4,020 | — |
| Entry, 20–29 | 1.148 (1.008–1.492) | 1.0022 | 2,890 | 4,224 | — |
| Entry, 30–39 | 1.094 (1.004–1.400) | 1.0018 | 2,689 | 3,176 | — |
| Entry, 40–49 | 1.085 (1.003–1.393) | 1.0043 | 2,898 | 3,426 | — |
| Entry, 50–59 | 1.127 (1.005–1.613) | 1.0036 | 3,051 | 3,543 | — |
| Entry, 60+ | 1.490 (1.018–4.047) | 1.0035 | 2,314 | 3,074 | — |
| First arrest ratio | 2.709 (1.536–5.230) | 1.0029 | 2,822 | 4,344 | — |

<!-- /parameters -->

Intensity is the annual row coefficient at unit infectious prevalence. Intervals transform the log-scale quantiles by exponentiation. ESS denotes effective sample size. The maximum rank-normalised split $\widehat R$ was 1.0053. Minimum bulk and tail ESS were 1,641 and 1,490, respectively [@vehtari2021]. The Monte Carlo standard error of the mean was at most 0.027 posterior standard deviations. Acceptance ranged from 11.6% to 13.2%, below the prespecified diagnostic flag of 15%. Relative Frobenius changes in the proposal covariance at the final updates ranged from 0.003 to 0.012.

![Trace plots of the retained samples for 13 log parameters in eight chains.](output/calibration/mcmc_reference/mcmc_traceplots.png){width=77%}

**Fig A. Sampling histories for the calibrated parameters.** Parameters 1–6 multiply contact rows, 7–12 multiply entry by age and 13 relates first arrest to re-arrest. The traces use log scales.

For a simulation-based check, we generated eight synthetic datasets from prior draws that passed the stability check and sampled the corresponding observation distributions [@talts2018]. Each refit used one chain with 45,000 evaluations and 15,000 warm-up proposals. The 95% intervals covered 99 of 104 parameter values and the 90% intervals covered 93. Parameters within a dataset are dependent. Eight datasets give limited information on the calibration of any single parameter.

## S3.4. Baseline estimates

**Table F. People in each stratum and viraemic infections in 2015.**

<!-- population -->

| Population | People | Viraemic HCV |
| :------------------------------- | ------------------------------------ | --------------------------------- |
| D | 1,000 (511–1,767) | 67 (22–170) |
| J | 8,768 (8,000–10,110) | 2,414 (2,067–2,860) |
| F | 6,303 (5,736–7,296) | 2,300 (1,959–2,755) |
| X | 43,510 (39,167–50,744) | 5,892 (4,856–7,216) |
| Current PWID (D+F) | 7,332 (6,513–8,610) | 2,373 (2,026–2,832) |
| Ever-PWID (D+J+F+X) | 59,599 (53,968–69,269) | 10,676 (8,953–12,867) |

<!-- /population -->

Medians and 95% uncertainty intervals (UIs) use 4,000 stored draws. Marginal medians need not sum to the median of a total. The survey point estimate exceeds the upper limit for D plus F, although the two uncertainty intervals overlap. Increasing the scale of entry would raise predicted first arrests as well as community numbers. Lowering the first-arrest multiplier increases time in D and allows more people to age into older bands before arrest.

## S3.5. Predictive checks and alternative targets

For each of 2,000 saved age-specific fitted vectors, we drew one replicate independently from each observation distribution in S3.2 (seed 20261215). Write $x$ for the six proportions, six counts and log community size, with conditional means $m_j$ and variances $v_j$ on these scales. We used $T(x,\theta)=\sum_j(x_j-m_j)^2/v_j$. The share with $T(x^{rep},\theta)\ge T(x^{obs},\theta)$ was 0.2145. The check reuses the calibration observations.

**Table F1. Signed discrepancies for the six age bands in the predictive cache.**

| Age | Antibody difference (points) | First imprisonment proxy | Fitted minus proxy | Replicate at or below proxy (%) |
|:----------------|--------------|--------------|--------------|----------------|
| Under 20 | −0.96 | 221 | +17.5 | 33.85 |
| 20–29 | +0.90 | 554 | +51.8 | 29.55 |
| 30–39 | +1.10 | 251 | +49.6 | 15.85 |
| 40–49 | +0.26 | 81 | +23.4 | 10.20 |
| 50–59 | −3.64 | 18 | +8.4 | 10.80 |
| 60+ | +4.24 | 1 | +2.7 | 14.35 |

Differences use medians minus observations. From age 30 each proxy falls below the 2.5th percentile of the fitted mean, although replicates span a wider range. The fitted community median was 3,671 below the survey estimate. At equilibrium, summing the D equations within age gives

$$
\lambda_{1i}D_i=\beta_i+v_{i-1}D_{i-1}-v_iD_i-\sum_{k,h}d_{khi}x_{Dkhi},
$$

where $v_i$ here denotes ageing. The entry floor and ageing can keep predicted first imprisonments above the same administrative counts used to set minimum entry. Precision 100 and size 50 are analyst choices governing the weight of each target. Their influence and the lower bound on entry require sensitivity analysis once denominators are established.

**Alternative population definition.** A separate deterministic fit added the six screened counts as negative-binomial prison population targets (size 50) and mapped the survey to D plus F plus X. This assumes the screened group enumerates all PWID in custody. The best of eight starts predicted 43,720 in the community and 7,619 in prison, compared with 11,000 and 3,367. By age the predicted prison counts were 737, 1,760, 1,954, 1,603, 927 and 638. The youngest contact scale was 5.54 versus 5.92 in the original deterministic fit. Both fits retained the same antibody targets. The two simultaneous changes cannot isolate the effect of the survey mapping. We did not use the alternative fit to generate policy results.


# S4. Screening, treatment and numerical integration

## S4.1. Converting appointments to treatment capacity

At the start of year $y$ let $E_s=U_s+A_s+B_s+R_s$ in stratum $s\in\{F,X\}$. Excluding people already on treatment prevents a current course from generating another appointment. For annual capacity $Q$ and fraction $f$ allocated to F, the quotas are $Q_F=fQ$ and $Q_X=(1-f)Q$. Screening everyone sets both quotas to infinity. Define $S_s=\min(E_s,Q_s)$ and let $B_s^*$ count chronic infections eligible by stage. The expected numbers of RNA tests, RNA-positive results, chronic infections identified and available starts are

$$
\left(RNA_s,\,RNA_s^+,\,H_s,\,K_s\right)=
\frac{S_s}{E_s}\left(A_s+B_s+R_s,\, A_s+B_s,\, B_s,\,\eta B_s^*\right).
$$

All four quantities equal zero for $E_s=0$. Capacity multiplier $\eta$ is 1 in the main analysis. These expectations assume uniform sampling within a stratum and perfect test classification. People who recovered may test antibody positive again. The model does not carry a queue of named individuals. New chronic infections and people released during the year can compete for the same pool of treatment starts.

For example, F had a median 6,244 eligible people, including 2,183 with chronic infection in 2026. Using these medians, 2,000 screens would identify approximately $2000(2183/6244)=699$ chronic infections. In X the corresponding calculation gives $2000(6012/43237)=278$. The reported median starts of 681 and 282 come from applying capacity and treatment dynamics within each seed.

For the 8,000 programme allocating 75% to F, the first-year median reached 6,000 encounters in F but the 2.5th percentile was 5,575. Across both groups the five-year median was 40,000 and the lower limit 37,949. Unused appointments stay in their assigned group. The eligible stock is recalculated each year. Neither persistent non-attendance nor refusal to disclose injecting is a separate state.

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

In the saved results, 1,000 screens split equally and 2,000 screens with 25% for F both assign 500 screens to F. Both reduce new infections by 60.9% in 2030. The extra 1,000 tests in X increase the median mortality reduction from 24.2% to 28.3%. The proposition makes no claim about the sign of the change in annual deaths. Return from X to injecting, contact with X in the force of infection or a shared treatment budget would invalidate the argument.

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

For endpoint $Y$, strategy $a$ and seed $m$, let $r^Y_{am}=1-Y_{2030,am}/Y_{2015,m}$. Using the acquisition proxy for the relative benchmarks [@who2021interim; @who2023validation], the estimated joint probability is

$$
\widehat P_a=\frac{1}{100}\sum_{m=1}^{100}
\mathbf{1}_{\{r^I_{am}\ge0.80\}}\mathbf{1}_{\{r^{D^L}_{am}\ge0.65\}}.
$$

Pairing the endpoints preserves their dependence. For comparator $b$ and horizon $H$, we calculated $\sum_{y=2026}^{H}(Y_{y,bm}-Y_{y,am})$ before taking quantiles across seeds. We used no treatment to measure total benefit and prison treatment alone to isolate additional community benefit. A crossing year refers to the first year the median annual ratio reaches or falls below the threshold. It need not coincide with the median of seed-specific crossing years.

## S5.2. Programme costs

Community antibody tests equal actual screens. For prison entries in infection states $\mathcal H$, define

$$
J_y(\mathcal H)=\int_{\mathcal T_y}\sum_{i,k}\sum_{h\in\mathcal H}
(\lambda_{1i}x_{Dkhi}+\lambda_{3i}x_{Fkhi})\,dt.
$$

We costed $J_y(\{u,a,c,r\})$ antibody tests and $J_y(\{a,c,r\})$ confirmatory RNA tests. Repeat admissions can generate new tests. People already in prison at programme launch can start treatment. The entry-based testing rule omits an extra round of testing for that initial stock.

In 2026 the simultaneous-start prison-only scenario generated median counts of 998 RNA-positive entries and 3,256 starts. Prevalent cases and repeat treatment contribute to starts. The prison output field for chronic detections is assigned directly from starts. We excluded it as a diagnostic measure. If $n$ people in the prison stock needed new tests and $b$ were antibody positive, adding launch testing would increase the budget by $(25.31n+307b)$ Singapore dollars at 2026 prices. The number who already held usable results is unknown.

Let $A_y^*$ and $R_y^*$ denote total antibody and RNA tests, $T_y$ all starts and $T_y^+$ advanced-stage starts receiving ribavirin in the relevant sensitivity analysis. The discounted programme cost in Singapore dollars is

$$
C_H=\sum_{y=2026}^{H}
\frac{25.31A_y^*+307R_y^*+(25+40405.2984)T_y+2209.20T_y^+}
{1.03^{y-2026}}.
$$

The archived consultation price of S$25 is an assumption. The DSC schedule checked on 15 December 2026 lists S$27 and an antibody charge of S$25.31. Parkway item 783 lists S$307 for RNA testing [@nhg_dsc; @parkway_rna]. Using S$27 would add twice the discounted number of starts in Singapore dollars. We used US$2,577 per week for 12 weeks and S$1.3066 per US dollar, giving S$40,405.30 per course [@wong2019; @sgd_rate]. The published abstract reports US$32,325 per course versus US$30,924 from the weekly calculation. We retained the latter. Ribavirin assumes 420 tablets at an assumed S$5.26 each (retail listing and currency unconfirmed) [@sgmeds_ribavirin]. We carried the prices forward without inflation adjustment. In the probabilistic analysis each seed multiplied each unit price by an independent Gamma(16, 16) factor (mean 1, coefficient of variation 0.25, 95% range 0.57–1.53), so the equation above gives the cost at base prices.

Costs accrue at initiation even when treatment ends in a different setting. We excluded costs before 2026, follow-up, outreach, navigation and downstream liver care. Health totals in the tables are undiscounted. For cost per event averted only, we divided the discounted cost difference by the corresponding event difference discounted at 3%, suppressing ratios below one discounted event averted.

# S6. Paired comparisons and service use

The same 100 probabilistic seeds (S8.5) were used for all strategies. The reference history holds entry at the 2015 level and starts both services in 2026. F denotes people injecting after release. The remaining appointments go to X. The row labelled Everyone covers all eligible people in F and X each year.

We matched rows by seed within each history. Let $Y_f$ denote the event count, $K_f$ spending and $r_f$ a 2030 percentage reduction at share $f$ for F. Table 1 of the article summarises $I_{25}-I_{75}$, $D^L_{75}-D^L_{25}$ and $K_{25}-K_{75}$ for the simultaneous start, using totals from 2026. Table 2 uses $r^I_{75}-r^I_{25}$ and $r^L_{25}-r^L_{75}$ in percentage points for each history. We used linear interpolation at empirical quantile index $1+(n-1)p$. For example, subtracting marginal medians in Table I gives 996 more acquisitions through 2050 at 8,000 appointments, while the median of paired differences is 989. The earlier-start archive lacks seed-level cumulative health outcomes.

**Table F2. Resource use in the first year of community screening at 8,000 appointments.**

<!-- services -->

| Prison start | F share | Setting | Screens | RNA tests | Starts | Cost (S$ million) |
| :--------------- | ------------ | ------------- | -------------- | -------------- | ------------ | -------------------- |
| 2019 | 25% | F | 2,000 | 690 | 130 | 5.4 |
| 2019 | 25% | J | 4,073 | 909 | 166 | 7.0 |
| 2019 | 25% | X | 6,000 | 1,187 | 603 | 23.2 |
| 2019 | 75% | F | 6,000 | 2,056 | 391 | 16.3 |
| 2019 | 75% | J | 4,053 | 877 | 103 | 4.4 |
| 2019 | 75% | X | 2,000 | 396 | 201 | 7.7 |
| 2026 | 25% | F | 2,000 | 895 | 681 | 26.8 |
| 2026 | 25% | J | 3,973 | 1,212 | 3,044 | 117.9 |
| 2026 | 25% | X | 6,000 | 1,200 | 845 | 32.5 |
| 2026 | 75% | F | 6,000 | 2,678 | 2,040 | 79.6 |
| 2026 | 75% | J | 3,861 | 1,060 | 2,720 | 105.4 |
| 2026 | 75% | X | 2,000 | 400 | 282 | 10.8 |

<!-- /services -->

J denotes care in prison. F and X denote community settings at the time of the event. Each entry is a marginal median. Figures in the final column are discounted programme spending during 2026 only. The first-year sums of setting medians for the simultaneous start are about S$196 million with 75% to F and S$177 million with 25% to F. The more expensive option over five years therefore required less spending in the first year.

**Table G. Annual reductions in 2030 and cumulative programme cost through 2030.**

<!-- endpoints -->

| Screens / F share | Reduction in new infections (%) | Reduction in liver deaths (%) | Seeds meeting infection benchmark (%) | Cost (S$ million) |
| :------------------ | ------------------------ | ----------------------- | --------------------- | -------------- |
| Prison only | 50.2 (39.2–57.8) | 21.4 (16.7–27.5) | 0 | 206.3 |
| 500 / 25% | 53.0 (42.0–60.8) | 23.2 (18.0–29.6) | 0 | 216.8 |
| 500 / 50% | 55.7 (44.6–63.7) | 22.9 (17.8–29.3) | 0 | 214.6 |
| 500 / 75% | 58.2 (47.4–66.5) | 22.5 (17.5–28.9) | 0 | 212.3 |
| 600 / 25% | 53.5 (42.5–61.4) | 23.5 (18.3–30.0) | 0 | 218.9 |
| 600 / 50% | 56.7 (45.7–64.8) | 23.2 (18.0–29.6) | 0 | 216.2 |
| 600 / 75% | 59.8 (49.0–68.0) | 22.8 (17.7–29.2) | 0 | 213.4 |
| 1,000 / 25% | 55.7 (44.6–63.7) | 24.8 (19.3–31.7) | 0 | 226.9 |
| 1,000 / 50% | 60.9 (50.0–69.1) | 24.2 (18.9–31.0) | 0 | 222.5 |
| 1,000 / 75% | 65.8 (55.0–73.9) | 23.6 (18.4–30.2) | 0 | 217.4 |
| 1,500 / 25% | 58.2 (47.4–66.5) | 26.5 (20.6–33.6) | 0 | 235.7 |
| 1,500 / 50% | 65.8 (55.0–73.9) | 25.5 (19.9–32.6) | 0 | 229.5 |
| 1,500 / 75% | 72.4 (61.8–80.3) | 24.5 (19.1–31.4) | 3 | 221.9 |
| 2,000 / 25% | 60.9 (50.0–69.1) | 28.3 (21.9–35.4) | 0 | 244.2 |
| 2,000 / 50% | 70.3 (59.6–78.3) | 26.8 (20.9–34.1) | 0 | 235.8 |
| 2,000 / 75% | 78.3 (67.7–85.4) | 25.4 (19.8–32.4) | 30 | 225.7 |
| 2,500 / 25% | 63.3 (52.5–71.6) | 29.7 (23.1–37.1) | 0 | 252.3 |
| 2,500 / 50% | 74.4 (63.9–82.1) | 28.2 (21.9–35.5) | 8 | 241.6 |
| 2,500 / 75% | 82.8 (72.8–89.4) | 26.2 (20.5–33.4) | 80 | 228.7 |
| 3,000 / 25% | 65.8 (55.0–73.9) | 31.2 (24.3–38.7) | 0 | 260.2 |
| 3,000 / 50% | 78.3 (67.7–85.4) | 29.4 (22.8–36.9) | 30 | 247.1 |
| 3,000 / 75% | 86.7 (77.7–92.6) | 26.9 (21.1–34.3) | 95 | 231.2 |
| 3,500 / 25% | 68.2 (57.3–76.2) | 32.6 (25.4–40.4) | 0 | 267.7 |
| 3,500 / 50% | 81.4 (71.2–88.2) | 30.6 (23.7–38.2) | 62 | 252.2 |
| 3,500 / 75% | 90.1 (82.0–95.0) | 27.6 (21.7–35.1) | 99 | 233.4 |
| 4,000 / 25% | 70.3 (59.6–78.3) | 34.0 (26.5–42.0) | 0 | 274.6 |
| 4,000 / 50% | 84.2 (74.5–90.6) | 31.6 (24.6–39.4) | 85 | 257.1 |
| 4,000 / 75% | 92.8 (85.6–96.7) | 28.3 (22.2–35.8) | 100 | 235.4 |
| 4,500 / 25% | 72.4 (61.8–80.3) | 35.4 (27.6–43.5) | 3 | 281.2 |
| 4,500 / 50% | 86.7 (77.7–92.6) | 32.6 (25.4–40.5) | 95 | 261.8 |
| 4,500 / 75% | 94.7 (88.6–97.9) | 28.9 (22.7–36.5) | 100 | 237.2 |
| 5,000 / 25% | 74.4 (63.9–82.1) | 36.7 (28.7–45.0) | 8 | 287.8 |
| 5,000 / 50% | 89.1 (80.6–94.2) | 33.7 (26.3–41.6) | 98 | 266.2 |
| 5,000 / 75% | 96.2 (91.1–98.7) | 29.5 (23.2–37.1) | 100 | 239.0 |
| 5,500 / 25% | 76.5 (65.9–83.8) | 38.0 (29.8–46.5) | 17 | 294.2 |
| 5,500 / 50% | 91.1 (83.2–95.6) | 34.7 (27.1–42.7) | 100 | 270.4 |
| 5,500 / 75% | 97.3 (92.9–99.2) | 30.1 (23.7–37.7) | 100 | 240.7 |
| 6,000 / 25% | 78.3 (67.7–85.4) | 39.2 (30.7–47.8) | 30 | 300.3 |
| 6,000 / 50% | 92.8 (85.6–96.7) | 35.6 (27.8–43.7) | 100 | 274.5 |
| 6,000 / 75% | 98.1 (94.2–99.5) | 30.6 (24.1–38.3) | 100 | 242.3 |
| 6,500 / 25% | 79.9 (69.5–86.8) | 40.4 (31.6–49.2) | 50 | 306.3 |
| 6,500 / 50% | 94.1 (87.7–97.5) | 36.4 (28.6–44.7) | 100 | 278.4 |
| 6,500 / 75% | 98.7 (95.3–99.7) | 31.2 (24.6–38.8) | 100 | 244.1 |
| 7,000 / 25% | 81.4 (71.2–88.2) | 41.5 (32.5–50.4) | 62 | 312.0 |
| 7,000 / 50% | 95.3 (89.5–98.2) | 37.4 (29.3–45.7) | 100 | 282.3 |
| 7,000 / 75% | 99.1 (96.1–99.9) | 31.7 (25.0–39.4) | 100 | 245.8 |
| 7,500 / 25% | 82.8 (72.8–89.4) | 42.6 (33.3–51.7) | 80 | 317.6 |
| 7,500 / 50% | 96.2 (91.1–98.7) | 38.2 (30.0–46.7) | 100 | 286.1 |
| 7,500 / 75% | 99.3 (96.6–99.9) | 32.2 (25.4–39.9) | 100 | 247.7 |
| 8,000 / 25% | 84.2 (74.5–90.6) | 43.6 (34.1–52.8) | 85 | 322.9 |
| 8,000 / 50% | 97.0 (92.4–99.0) | 39.1 (30.7–47.6) | 100 | 289.7 |
| 8,000 / 75% | 99.5 (97.0–100.0) | 32.7 (25.8–40.4) | 100 | 249.6 |
| 8,500 / 25% | 85.5 (76.1–91.6) | 44.7 (34.9–53.9) | 89 | 328.1 |
| 8,500 / 50% | 97.6 (93.4–99.3) | 39.9 (31.4–48.5) | 100 | 293.2 |
| 8,500 / 75% | 99.6 (97.2–100.0) | 33.2 (26.1–40.9) | 100 | 251.9 |
| 9,000 / 25% | 86.7 (77.7–92.6) | 45.7 (35.7–54.9) | 95 | 333.0 |
| 9,000 / 50% | 98.1 (94.2–99.5) | 40.6 (32.1–49.3) | 100 | 296.7 |
| 9,000 / 75% | 99.6 (97.2–100.0) | 33.6 (26.5–41.4) | 100 | 254.2 |
| 9,500 / 25% | 88.0 (79.2–93.5) | 46.7 (36.4–56.0) | 96 | 337.8 |
| 9,500 / 50% | 98.5 (94.9–99.7) | 41.4 (32.7–50.2) | 100 | 300.1 |
| 9,500 / 75% | 99.6 (97.2–100.0) | 34.0 (26.8–41.9) | 100 | 256.6 |
| 10,000 / 25% | 89.1 (80.6–94.2) | 47.7 (37.2–57.0) | 98 | 342.5 |
| 10,000 / 50% | 98.8 (95.5–99.8) | 42.1 (33.3–50.9) | 100 | 303.4 |
| 10,000 / 75% | 99.6 (97.2–100.0) | 34.4 (27.2–42.4) | 100 | 258.9 |
| Everyone | 99.6 (97.2–100.0) | 70.6 (58.2–80.9) | 100 | 484.0 |

<!-- /endpoints -->

Values are percentage reductions from 2015 with 95% UIs. The fourth column reports the percentage of seeds with at least an 80% reduction in acquisitions. Only screening everyone reached the mortality benchmark and the two benchmarks jointly. It did so in 83 of 100 seeds; the remaining seeds missed the mortality benchmark. Cost is total discounted spending in millions of Singapore dollars.

![Reductions in annual acquisitions and liver deaths in 2030 across the capacity grid.](output/scenarios_2026/capacity_curves.png){width=99%}

**Fig B. Projected reductions in 2030 across all 21 capacities with treatment from 2026.** Lines join capacities from 500 to 10,000 appointments a year (plus 600) for each share for F; bands show central 95% UIs across the 100 seeds. Dotted and dashed lines show prison treatment alone and screening everyone. The horizontal lines mark the study benchmarks.

Including excess extrahepatic deaths during viraemia changed the estimated mortality reduction to 25.8% (95% UI 20.5–31.1) for prison treatment alone. With 8,000 screens and 25% or 75% to F, the corresponding reductions were 51.4% (43.6–60.4) and 39.0% (32.9–46.7). Screening everyone reduced this broader measure by 81.1% (70.7–87.8). Table G uses liver deaths alone throughout.

**Table H. Community encounters and treatment events by location during 2026–2030.**

<!-- cascade -->

| Screens / F share | Screened | RNA tests | Chronic detections | Starts | Completions | Cures |
| :------------------ | ------------- | ------------ | ---------------- | ----------- | ------------------ | ------------ |
| 500 / 25% | 2,500 | 644 | 368 | 368 | 786 | 750 |
| 500 / 50% | 2,500 | 781 | 419 | 419 | 812 | 777 |
| 500 / 75% | 2,500 | 917 | 456 | 456 | 837 | 802 |
| 600 / 25% | 3,000 | 772 | 440 | 440 | 856 | 814 |
| 600 / 50% | 3,000 | 937 | 499 | 499 | 883 | 846 |
| 600 / 75% | 3,000 | 1,098 | 540 | 540 | 911 | 874 |
| 1,000 / 25% | 5,000 | 1,286 | 723 | 723 | 1,115 | 1,062 |
| 1,000 / 50% | 5,000 | 1,556 | 810 | 810 | 1,164 | 1,114 |
| 1,000 / 75% | 5,000 | 1,819 | 858 | 858 | 1,194 | 1,144 |
| 1,500 / 25% | 7,500 | 1,926 | 1,066 | 1,066 | 1,435 | 1,366 |
| 1,500 / 50% | 7,500 | 2,324 | 1,173 | 1,173 | 1,494 | 1,425 |
| 1,500 / 75% | 7,500 | 2,708 | 1,213 | 1,213 | 1,509 | 1,444 |
| 2,000 / 25% | 10,000 | 2,565 | 1,398 | 1,398 | 1,746 | 1,658 |
| 2,000 / 50% | 10,000 | 3,086 | 1,513 | 1,513 | 1,804 | 1,719 |
| 2,000 / 75% | 10,000 | 3,584 | 1,527 | 1,527 | 1,785 | 1,707 |
| 2,500 / 25% | 12,500 | 3,202 | 1,719 | 1,719 | 2,044 | 1,939 |
| 2,500 / 50% | 12,500 | 3,843 | 1,831 | 1,831 | 2,093 | 1,992 |
| 2,500 / 75% | 12,500 | 4,448 | 1,813 | 1,813 | 2,027 | 1,938 |
| 3,000 / 25% | 15,000 | 3,837 | 2,026 | 2,026 | 2,328 | 2,212 |
| 3,000 / 50% | 15,000 | 4,595 | 2,128 | 2,128 | 2,363 | 2,248 |
| 3,000 / 75% | 15,000 | 5,299 | 2,071 | 2,071 | 2,240 | 2,144 |
| 3,500 / 25% | 17,500 | 4,471 | 2,319 | 2,319 | 2,602 | 2,474 |
| 3,500 / 50% | 17,500 | 5,342 | 2,411 | 2,411 | 2,616 | 2,487 |
| 3,500 / 75% | 17,500 | 6,141 | 2,289 | 2,289 | 2,432 | 2,328 |
| 4,000 / 25% | 20,000 | 5,103 | 2,600 | 2,600 | 2,866 | 2,726 |
| 4,000 / 50% | 20,000 | 6,084 | 2,679 | 2,679 | 2,853 | 2,712 |
| 4,000 / 75% | 20,000 | 6,973 | 2,481 | 2,481 | 2,602 | 2,492 |
| 4,500 / 25% | 22,500 | 5,734 | 2,870 | 2,870 | 3,119 | 2,968 |
| 4,500 / 50% | 22,500 | 6,821 | 2,923 | 2,923 | 3,078 | 2,926 |
| 4,500 / 75% | 22,500 | 7,796 | 2,660 | 2,660 | 2,756 | 2,639 |
| 5,000 / 25% | 25,000 | 6,363 | 3,126 | 3,126 | 3,362 | 3,201 |
| 5,000 / 50% | 25,000 | 7,555 | 3,153 | 3,153 | 3,291 | 3,129 |
| 5,000 / 75% | 25,000 | 8,612 | 2,818 | 2,818 | 2,894 | 2,772 |
| 5,500 / 25% | 27,500 | 6,991 | 3,375 | 3,375 | 3,596 | 3,426 |
| 5,500 / 50% | 27,500 | 8,284 | 3,373 | 3,373 | 3,493 | 3,320 |
| 5,500 / 75% | 27,500 | 9,425 | 2,960 | 2,960 | 3,020 | 2,893 |
| 6,000 / 25% | 30,000 | 7,617 | 3,614 | 3,614 | 3,820 | 3,641 |
| 6,000 / 50% | 30,000 | 9,010 | 3,580 | 3,580 | 3,686 | 3,501 |
| 6,000 / 75% | 30,000 | 10,234 | 3,089 | 3,089 | 3,136 | 3,005 |
| 6,500 / 25% | 32,500 | 8,242 | 3,843 | 3,843 | 4,037 | 3,844 |
| 6,500 / 50% | 32,500 | 9,733 | 3,776 | 3,776 | 3,869 | 3,672 |
| 6,500 / 75% | 32,500 | 11,039 | 3,209 | 3,209 | 3,245 | 3,107 |
| 7,000 / 25% | 35,000 | 8,866 | 4,063 | 4,063 | 4,249 | 4,038 |
| 7,000 / 50% | 35,000 | 10,452 | 3,961 | 3,961 | 4,044 | 3,835 |
| 7,000 / 75% | 35,000 | 11,840 | 3,323 | 3,323 | 3,349 | 3,201 |
| 7,500 / 25% | 37,500 | 9,488 | 4,274 | 4,274 | 4,452 | 4,224 |
| 7,500 / 50% | 37,500 | 11,169 | 4,136 | 4,136 | 4,210 | 3,989 |
| 7,500 / 75% | 37,500 | 12,639 | 3,428 | 3,428 | 3,446 | 3,288 |
| 8,000 / 25% | 40,000 | 10,109 | 4,476 | 4,476 | 4,648 | 4,402 |
| 8,000 / 50% | 40,000 | 11,883 | 4,303 | 4,303 | 4,368 | 4,135 |
| 8,000 / 75% | 40,000 | 13,437 | 3,522 | 3,522 | 3,529 | 3,370 |
| 8,500 / 25% | 42,500 | 10,729 | 4,675 | 4,675 | 4,837 | 4,573 |
| 8,500 / 50% | 42,500 | 12,595 | 4,461 | 4,461 | 4,515 | 4,270 |
| 8,500 / 75% | 41,963 | 14,028 | 3,595 | 3,595 | 3,603 | 3,442 |
| 9,000 / 25% | 45,000 | 11,348 | 4,867 | 4,867 | 5,019 | 4,735 |
| 9,000 / 50% | 45,000 | 13,305 | 4,612 | 4,612 | 4,650 | 4,398 |
| 9,000 / 75% | 42,588 | 14,348 | 3,666 | 3,666 | 3,670 | 3,507 |
| 9,500 / 25% | 47,500 | 11,966 | 5,053 | 5,053 | 5,189 | 4,891 |
| 9,500 / 50% | 47,500 | 14,014 | 4,759 | 4,759 | 4,781 | 4,520 |
| 9,500 / 75% | 43,213 | 14,523 | 3,733 | 3,733 | 3,734 | 3,571 |
| 10,000 / 25% | 50,000 | 12,583 | 5,232 | 5,232 | 5,348 | 5,040 |
| 10,000 / 50% | 50,000 | 14,721 | 4,894 | 4,894 | 4,909 | 4,636 |
| 10,000 / 75% | 43,838 | 14,644 | 3,799 | 3,799 | 3,798 | 3,634 |
| Everyone | 249,977 | 56,816 | 8,984 | 8,984 | 8,930 | 8,195 |

<!-- /cascade -->

Each column is a separate count of activity in F and X over five years. For instance, at 600 appointments with 25% to F, 440 starts and 856 completions occurred in the community at the median because treatment could begin in prison. Dividing completions by starts would not estimate retention. RNA tests include people with prior clearance. Chronic infections identified can include repeat diagnoses. Starts use annual capacity. Completions and cures are assigned to the stratum at the time of the event, allowing courses begun in prison to finish in the community.

**Table I. Additional benefit and cost of community screening over prison treatment alone, 2026–2050.**

<!-- long -->

| Screens / F share | Infections averted | Deaths averted | Extra cost (S$ million) |
| :------------------- | --------------------------- | ------------------------ | ------------------------------ |
| 500 / 25% | 245 (178–382) | 113 (83–144) | 17.9 (10.6–36.0) |
| 500 / 50% | 467 (337–736) | 86 (63–108) | 7.6 (3.5–16.0) |
| 500 / 75% | 668 (479–1,062) | 55 (41–70) | −2.8 (−6.9 to 0.5) |
| 600 / 25% | 292 (211–455) | 134 (98–171) | 21.2 (12.6–42.6) |
| 600 / 50% | 550 (396–869) | 102 (74–129) | 9.1 (4.3–19.2) |
| 600 / 75% | 780 (557–1,244) | 66 (49–83) | −3.1 (−7.9 to 0.8) |
| 1,000 / 25% | 467 (337–736) | 214 (157–275) | 33.6 (19.9–67.2) |
| 1,000 / 50% | 850 (606–1,361) | 164 (120–209) | 15.0 (7.3–31.6) |
| 1,000 / 75% | 1,171 (826–1,887) | 105 (78–133) | −3.6 (−10.9 to 2.7) |
| 1,500 / 25% | 668 (479–1,062) | 307 (225–394) | 47.5 (28.1–94.4) |
| 1,500 / 50% | 1,171 (826–1,887) | 236 (173–301) | 22.3 (11.2–46.7) |
| 1,500 / 75% | 1,551 (1,087–2,514) | 151 (113–191) | −3.0 (−13.0 to 5.9) |
| 2,000 / 25% | 850 (606–1,361) | 388 (287–502) | 59.6 (35.3–118.2) |
| 2,000 / 50% | 1,435 (1,007–2,324) | 302 (223–387) | 29.3 (14.9–61.2) |
| 2,000 / 75% | 1,841 (1,289–2,991) | 192 (145–246) | −1.1 (−13.5 to 9.8) |
| 2,500 / 25% | 1,017 (722–1,636) | 463 (343–601) | 70.3 (41.7–139.1) |
| 2,500 / 50% | 1,657 (1,160–2,687) | 364 (269–467) | 36.1 (18.7–75.2) |
| 2,500 / 75% | 2,075 (1,450–3,361) | 229 (174–296) | 1.4 (−13.7 to 14.3) |
| 3,000 / 25% | 1,171 (826–1,887) | 530 (394–692) | 80.1 (47.4–157.5) |
| 3,000 / 50% | 1,841 (1,289–2,991) | 419 (312–542) | 42.7 (22.4–88.5) |
| 3,000 / 75% | 2,277 (1,581–3,653) | 266 (202–344) | 4.1 (−12.7 to 19.1) |
| 3,500 / 25% | 1,309 (921–2,115) | 590 (441–775) | 89.1 (52.5–173.9) |
| 3,500 / 50% | 2,003 (1,400–3,248) | 471 (351–611) | 49.1 (26.2–101.2) |
| 3,500 / 75% | 2,447 (1,690–3,888) | 301 (228–390) | 7.1 (−11.1 to 24.1) |
| 4,000 / 25% | 1,435 (1,007–2,324) | 645 (483–851) | 96.9 (57.1–188.4) |
| 4,000 / 50% | 2,145 (1,497–3,466) | 519 (389–676) | 55.1 (30.0–113.2) |
| 4,000 / 75% | 2,578 (1,781–4,082) | 334 (253–433) | 10.4 (−8.5 to 29.3) |
| 4,500 / 25% | 1,551 (1,087–2,514) | 694 (522–921) | 104.0 (61.1–201.4) |
| 4,500 / 50% | 2,277 (1,581–3,653) | 562 (423–737) | 60.9 (33.6–124.6) |
| 4,500 / 75% | 2,687 (1,859–4,243) | 366 (277–474) | 14.3 (−5.1 to 35.0) |
| 5,000 / 25% | 1,657 (1,160–2,687) | 740 (556–985) | 110.7 (64.8–213.1) |
| 5,000 / 50% | 2,395 (1,656–3,815) | 603 (455–795) | 66.7 (37.1–135.4) |
| 5,000 / 75% | 2,783 (1,925–4,380) | 396 (299–513) | 18.6 (−1.5 to 41.9) |
| 5,500 / 25% | 1,754 (1,227–2,845) | 782 (588–1,044) | 116.6 (68.2–223.7) |
| 5,500 / 50% | 2,493 (1,722–3,957) | 642 (485–848) | 71.9 (40.6–145.6) |
| 5,500 / 75% | 2,863 (1,982–4,498) | 424 (321–551) | 22.6 (2.1–49.8) |
| 6,000 / 25% | 1,841 (1,289–2,991) | 820 (617–1,098) | 121.8 (71.2–233.2) |
| 6,000 / 50% | 2,578 (1,781–4,082) | 677 (512–898) | 76.8 (43.9–155.3) |
| 6,000 / 75% | 2,937 (2,032–4,599) | 451 (341–587) | 26.3 (5.6–56.6) |
| 6,500 / 25% | 1,925 (1,347–3,125) | 855 (644–1,147) | 126.5 (74.1–241.9) |
| 6,500 / 50% | 2,654 (1,834–4,192) | 711 (538–944) | 81.4 (47.1–164.5) |
| 6,500 / 75% | 2,999 (2,074–4,688) | 477 (361–622) | 30.0 (9.2–63.4) |
| 7,000 / 25% | 2,003 (1,400–3,248) | 888 (668–1,192) | 130.8 (76.7–249.9) |
| 7,000 / 50% | 2,719 (1,882–4,291) | 742 (562–987) | 85.8 (50.2–173.2) |
| 7,000 / 75% | 3,052 (2,110–4,765) | 501 (380–655) | 33.7 (12.8–70.2) |
| 7,500 / 25% | 2,075 (1,450–3,361) | 917 (691–1,233) | 134.7 (79.1–257.1) |
| 7,500 / 50% | 2,783 (1,925–4,380) | 771 (585–1,028) | 90.0 (53.2–181.4) |
| 7,500 / 75% | 3,101 (2,140–4,832) | 524 (398–687) | 37.4 (16.5–77.0) |
| 8,000 / 25% | 2,145 (1,497–3,466) | 945 (712–1,271) | 138.3 (81.4–263.9) |
| 8,000 / 50% | 2,837 (1,964–4,460) | 798 (606–1,067) | 94.1 (56.0–188.8) |
| 8,000 / 75% | 3,141 (2,156–4,895) | 546 (415–718) | 41.2 (20.0–83.8) |
| 8,500 / 25% | 2,211 (1,540–3,563) | 970 (732–1,307) | 141.6 (83.5–270.1) |
| 8,500 / 50% | 2,889 (2,000–4,533) | 824 (626–1,103) | 98.0 (58.8–195.8) |
| 8,500 / 75% | 3,153 (2,156–4,953) | 568 (432–747) | 45.1 (22.8–90.9) |
| 9,000 / 25% | 2,277 (1,581–3,653) | 993 (750–1,340) | 144.8 (85.6–275.8) |
| 9,000 / 50% | 2,937 (2,032–4,599) | 848 (645–1,138) | 102.0 (61.4–202.5) |
| 9,000 / 75% | 3,169 (2,156–4,998) | 588 (448–775) | 48.7 (25.6–98.4) |
| 9,500 / 25% | 2,338 (1,620–3,737) | 1,015 (767–1,371) | 147.7 (87.5–281.2) |
| 9,500 / 50% | 2,980 (2,061–4,660) | 871 (663–1,170) | 105.7 (64.0–208.9) |
| 9,500 / 75% | 3,169 (2,156–5,011) | 607 (463–802) | 52.3 (28.0–105.6) |
| 10,000 / 25% | 2,395 (1,656–3,815) | 1,035 (782–1,400) | 150.5 (89.4–286.2) |
| 10,000 / 50% | 3,018 (2,087–4,715) | 893 (680–1,201) | 109.3 (66.4–215.1) |
| 10,000 / 75% | 3,169 (2,156–5,011) | 626 (478–828) | 55.5 (30.2–112.5) |
| Everyone | 3,169 (2,156–5,011) | 1,437 (1,066–1,984) | 269.6 (166.5–460.1) |

<!-- /long -->

Each difference is paired within seeds. Parentheses give 95% UIs. Costs are additional discounted programme spending in millions of Singapore dollars. A negative value indicates a saving within this budget. A UI including zero allows for both higher and lower spending.

On the median trajectory, annual acquisitions first fell to or below 20% of baseline in 2036 with prison treatment alone. The corresponding year for deaths at 35% was 2048. At 8,000 screens it was 2035 with 25% to F and 2041 with 75% to F. For screening everyone it was 2029.

The two 8,000-screen strategies at the extremes of allocation illustrate the importance of the comparator. Allocating 75% to F averts almost as many additional infections through 2050 as screening everyone. It averts fewer than half as many additional liver deaths. In both comparisons prison treatment already accounts for a median 9,818 infections (8,514–11,845) and 1,607 liver deaths (1,081–2,341) averted relative to no treatment.

# S7. Illustrative budgets and exploratory strategy rankings

We considered two illustrative risk limits, allowing at most 10% of seeds to miss the 2030 acquisition benchmark and at most 20% to exceed a cumulative 2026–2050 budget. These are post hoc examples of preferences. For each cap we retained the strategies meeting both constraints from the 65 considered, then minimised median cumulative liver deaths among them. We evaluated violations within the same 100 seeds.

<!-- budgets -->

| Cap (S$ million) | Slots / F share | Above cap (%) | Below 80% (%) | Either (%) |
| :-------------------- | ---------------------- | ------------------- | -------------------- | ------------------- |
| 400 | 8,000 / 75% | 19 | 0 | 19 |
| 450 | 6,500 / 50% | 20 | 0 | 20 |

<!-- /budgets -->

Either means at least one violation. The risk of exceeding each budget is distinct from the probability of selecting a strategy if the outcomes of every seed were known. With 100 seeds each percentage moves in steps of one seed. The spending limits omit the cost of locating people, which may differ by group. They measure service expenditure and cannot establish economic value.

## S7.1. Exploratory rankings

We compared 65 strategies over 2026–2030, 2026–2040 and 2026–2050. A separate comparison treated four prison initiation probabilities as choices. It excluded the combination of prison treatment alone with zero initiation, because that is no treatment, the comparator of every averted outcome, leaving 259 combinations. We followed the multi-seed procedure of the DEMOS-MISCAN-Lung screening model, in which every strategy is evaluated within the same 100 seeds and comparisons are paired by seed.

The analysis used three benefits (infections averted and deaths averted relative to no treatment, and joint target attainment) and two costs (programme budget and courses initiated). Strategy $a$ was dominated if another strategy $b$ was better on at least one criterion and worse on none, each judged by a one-sided paired $t$-test of the 100 seed differences at the 5% level. A constant non-zero difference counted as significant. Unlike the original loop, every strategy was compared with every other, including dominated strategies, so the set does not depend on the order of comparison.

Within each seed, among the remaining strategies, we rescaled each criterion to $z_{aj}\in[0,1]$ by its minimum and maximum, reversing costs. DEMOS-MISCAN-Lung first transforms each criterion to $\log(\max(x+1,1))$; we report that version as a sensitivity analysis. With $v_{aj}=w_jz_{aj}/\sqrt{\sum_b z_{bj}^2}$ and the best and worst values $v_j^+$ and $v_j^-$ among the eligible strategies, the TOPSIS score is [@hwang1981; @thokala2016]

$$
S_a=\frac{\sqrt{\sum_j(v_{aj}-v_j^-)^2}}{\sqrt{\sum_j(v_{aj}-v_j^+)^2}+\sqrt{\sum_j(v_{aj}-v_j^-)^2}}.
$$

The selected strategy had the highest mean score across seeds. We repeated the selection on 100 random subsets of 50 and of 75 seeds, and with 23 weight sets: equal weights, each criterion doubled or removed, benefits or costs only, and ten random sets. For each single criterion we also identified the strategy that was significantly better than the largest share of the others in paired tests.

**Table J. Strategies on the five-criterion Pareto set through 2050 (65 strategies).**

<!-- ranking -->

| Screens / F share | Rank | Score (SD) | Courses | Seeds ranked first (%) | Weight sets ranked first |
| :----------------------- | ---------- | --------------- | -------------- | ------------------ | -------------------- |
| Everyone | 1 | 0.736 (0.077) | 11,867 | 83 | 19 of 23 |
| 8,500 / 75% | 2 | 0.315 (0.127) | 8,138 | 0 | 0 of 23 |
| 9,000 / 75% | 3 | 0.315 (0.128) | 8,256 | 0 | 0 of 23 |
| 9,500 / 75% | 4 | 0.315 (0.129) | 8,369 | 0 | 0 of 23 |
| 8,000 / 75% | 5 | 0.315 (0.125) | 8,025 | 0 | 0 of 23 |
| 10,000 / 75% | 6 | 0.315 (0.130) | 8,476 | 7 | 0 of 23 |
| 7,500 / 75% | 7 | 0.314 (0.124) | 7,922 | 0 | 0 of 23 |
| 7,000 / 75% | 8 | 0.312 (0.122) | 7,818 | 0 | 1 of 23 |
| 6,500 / 75% | 9 | 0.310 (0.120) | 7,714 | 0 | 0 of 23 |
| 6,000 / 75% | 10 | 0.308 (0.117) | 7,614 | 0 | 0 of 23 |
| 10,000 / 50% | 11 | 0.308 (0.134) | 9,916 | 10 | 1 of 23 |
| 5,500 / 75% | 12 | 0.306 (0.115) | 7,514 | 0 | 0 of 23 |
| 9,500 / 50% | 13 | 0.305 (0.133) | 9,860 | 0 | 0 of 23 |
| 5,000 / 75% | 14 | 0.303 (0.112) | 7,415 | 0 | 0 of 23 |
| 9,000 / 50% | 15 | 0.302 (0.132) | 9,802 | 0 | 0 of 23 |
| 4,500 / 75% | 16 | 0.300 (0.109) | 7,316 | 0 | 0 of 23 |
| 8,500 / 50% | 17 | 0.299 (0.131) | 9,739 | 0 | 0 of 23 |
| 4,000 / 75% | 18 | 0.297 (0.106) | 7,223 | 0 | 0 of 23 |
| 8,000 / 50% | 19 | 0.295 (0.129) | 9,661 | 0 | 0 of 23 |
| 3,500 / 75% | 20 | 0.293 (0.103) | 7,150 | 0 | 0 of 23 |
| 7,500 / 50% | 21 | 0.291 (0.128) | 9,573 | 0 | 0 of 23 |
| 3,000 / 75% | 22 | 0.288 (0.099) | 7,100 | 0 | 0 of 23 |
| 7,000 / 50% | 23 | 0.287 (0.125) | 9,471 | 0 | 0 of 23 |
| 2,500 / 75% | 24 | 0.283 (0.094) | 7,043 | 0 | 0 of 23 |
| 6,500 / 50% | 25 | 0.282 (0.123) | 9,362 | 0 | 0 of 23 |
| 10,000 / 25% | 26 | 0.280 (0.115) | 10,968 | 0 | 0 of 23 |
| 6,000 / 50% | 27 | 0.278 (0.120) | 9,244 | 0 | 0 of 23 |
| 2,000 / 75% | 28 | 0.277 (0.089) | 6,987 | 0 | 1 of 23 |
| 9,500 / 25% | 29 | 0.276 (0.114) | 10,934 | 0 | 0 of 23 |
| 5,500 / 50% | 30 | 0.273 (0.117) | 9,114 | 0 | 0 of 23 |
| 9,000 / 25% | 31 | 0.272 (0.112) | 10,900 | 0 | 0 of 23 |
| 1,500 / 75% | 32 | 0.270 (0.083) | 6,935 | 0 | 1 of 23 |
| 8,500 / 25% | 33 | 0.267 (0.111) | 10,863 | 0 | 0 of 23 |
| 1,000 / 75% | 34 | 0.263 (0.076) | 6,966 | 0 | 0 of 23 |
| 8,000 / 25% | 35 | 0.262 (0.109) | 10,822 | 0 | 0 of 23 |
| 7,500 / 25% | 36 | 0.256 (0.107) | 10,759 | 0 | 0 of 23 |

<!-- /ranking -->

Ranks and scores use equal weights. The fifth column gives the percentage of seeds in which the strategy had the highest score. The last column counts the weight sets under which it had the highest mean score.

Thirty-six of the 65 strategies remained on the Pareto set. Screening everyone had the highest mean score over all three horizons and ranked first in 100%, 100% and 83% of seeds through 2030, 2040 and 2050. Its mean score through 2050 was 0.736; the next strategies, 8,500 to 9,500 screens with 75% to F, scored about 0.315. It was selected in every subset of 50 or 75 seeds and under 19 of 23 weight sets. Removing joint target attainment favoured 10,000 screens with 50% to F, and weighting costs only favoured 1,500 screens with 75% to F. Screening everyone was significantly better than every other strategy on infections and deaths averted. The lowest cost per event averted through 2050 came from 4,000 screens with 75% to F for infections and 6,500 screens with 75% to F for liver deaths.

Among the 259 combinations, 75 remained on the Pareto set through 2050. Screening everyone with the highest prison initiation probability was selected over every horizon, ranking first in 54%, 81% and 67% of seeds, and in every subset of seeds. Its score was nearly tied with screening everyone at 90% prison initiation. Five of 23 weight sets, those emphasising costs or removing joint target attainment, favoured 500 screens with 25% to F and no prison treatment. The logarithmic scaling of DEMOS-MISCAN-Lung selected the same strategy as the main analysis in both comparisons and over every horizon. Including both spending and courses still gives treatment volume influence twice, and the joint benchmark reuses both health outcomes. The rankings quantify sensitivity under chosen rules and do not measure stakeholder agreement.

# S8. Sensitivity analyses

**Table K. Changes in the 2030 projections under alternative assumptions.**

<!-- sensitivity -->

| Assumption | Prison only | F 25% | F 75% | Everyone | Capped strategies meeting infection benchmark |
| :-------------------- | ---------------- | ---------------- | ---------------- | ---------------- | ---------------- |
| Main | 50.2 / 21.4 | 84.2 / 43.6 | 99.5 / 32.7 | 99.6 / 70.6 | 37 |
| Prison from 2019 | 83.8 / 40.2 | 95.4 / 55.6 | 99.8 / 46.5 | 99.9 / 76.3 | 63 |
| Prison 0% | 0.0 / −0.1 | 41.3 / 29.5 | 87.2 / 24.1 | 88.9 / 64.5 | 9 |
| Prison 50% | 22.7 / 13.6 | 67.4 / 38.9 | 97.2 / 30.2 | 97.8 / 69.4 | 22 |
| Prison 90% | 40.5 / 19.1 | 79.5 / 42.5 | 99.2 / 32.1 | 99.4 / 70.4 | 31 |
| Capacity 60% | 50.2 / 21.4 | 73.6 / 36.2 | 95.6 / 29.2 | 96.5 / 68.0 | 23 |
| Capacity 80% | 50.2 / 21.4 | 79.6 / 40.2 | 98.5 / 31.1 | 99.0 / 70.1 | 31 |
| NC and CC only | 48.9 / 17.5 | 82.1 / 33.1 | 97.1 / 26.6 | 97.3 / 58.7 | 35 |
| No ribavirin | 50.2 / 21.4 | 84.2 / 43.2 | 99.5 / 32.4 | 99.6 / 71.1 | 37 |
| With ribavirin | 50.4 / 21.6 | 84.5 / 45.8 | 99.5 / 33.7 | 99.7 / 70.7 | 38 |
| Varying entry | 54.5 / 21.5 | 87.3 / 44.0 | 99.6 / 32.9 | 99.7 / 70.6 | 42 |
| Genotype 3 at 10% | 49.9 / 19.2 | 84.2 / 43.5 | 99.6 / 31.1 | 99.7 / 70.2 | 37 |
| Genotype 3 at 50% | 50.2 / 20.5 | 84.2 / 43.6 | 99.5 / 32.0 | 99.7 / 71.0 | 37 |

<!-- /sensitivity -->

Each pair gives the median percentage reduction in infections followed by the median percentage reduction in liver deaths. The two F columns use 8,000 screens per year. A negative reduction indicates a small increase relative to the approximate equilibrium. The last column counts capped strategies reaching the 80% acquisition benchmark at the median. No capped strategy reached the mortality benchmark at the median in these comparisons.

**Table K1. Paired allocation contrasts under each saved assumption.**

<!-- contrast_check -->

| Assumption | Acquisition loss (points) | Mortality gain (points) | Extra spending (S$ million) | Both signs |
| :---------------------- | ---------------------- | ---------------------- | ----------------------- | ----------- |
| Main | 14.9 (9.3–22.4) | 10.6 (7.2–13.7) | 74.5 (44.5–144.9) | 100 |
| Prison from 2019 | 4.4 (2.0–9.0) | 8.8 (6.2–11.2) | 50.2 (29.5–94.7) | 100 |
| Prison 0% | 45.7 (39.5–50.8) | 5.1 (2.1–8.2) | 19.9 (7.4–44.9) | 100 |
| Prison 50% | 29.4 (22.0–37.7) | 8.5 (5.2–11.7) | 59.0 (35.4–119.5) | 100 |
| Prison 90% | 19.2 (12.8–27.4) | 10.0 (6.7–13.2) | 71.1 (42.5–140.1) | 100 |
| Capacity 60% | 21.9 (16.7–28.5) | 6.4 (4.2–8.8) | 47.1 (28.5–94.7) | 100 |
| Capacity 80% | 18.8 (13.1–26.2) | 8.6 (5.8–11.4) | 62.2 (37.3–122.9) | 100 |
| NC and CC only | 14.9 (9.5–21.9) | 6.6 (4.9–8.1) | 67.0 (39.9–130.5) | 100 |
| No ribavirin | 14.9 (9.3–22.4) | 10.2 (7.0–13.4) | 74.4 (44.4–144.9) | 100 |
| With ribavirin | 14.7 (9.1–22.2) | 11.7 (7.6–15.5) | 74.8 (44.7–144.9) | 100 |
| Varying entry | 11.7 (7.1–18.7) | 10.9 (7.4–13.9) | 74.2 (44.4–144.1) | 100 |
| Genotype 3 at 10% | 14.9 (9.2–22.5) | 12.3 (8.0–16.1) | 84.4 (50.6–161.6) | 100 |
| Genotype 3 at 50% | 14.8 (9.2–22.4) | 11.2 (7.5–14.4) | 77.9 (46.4–151.5) | 100 |

<!-- /contrast_check -->

Moving 4,000 of 8,000 annual appointments to X changes acquisition and mortality reductions in 2030 as defined in article Table 2. Positive values indicate a smaller reduction in acquisitions and a larger reduction in liver deaths. The last column counts pairs showing both directions out of 100. Spending differences cover 2026–2030. Each scenario keeps the separation between injecting and permanent cessation.

## S8.1. Timing and coverage in prison

![The effects of alternative prison initiation probabilities on incidence and mortality for every screening strategy.](output/scenarios_2026_jcov/jcov_heatmap.png){width=98%}

**Fig C. Projected reductions in 2030 by prison treatment probability.** Each column changes the annual initiation probability in prison before competing events. At zero, the first row represents no treatment. The two panels use the same community programmes.

Moving the start of prison treatment back to 2019 changes the number entering community screening with chronic infection in 2026. With the earlier start, prison treatment alone reached the acquisition benchmark at the median and screening everyone reduced mortality by 76.3%. With prison initiation set to zero, screening everyone reduced mortality by 64.5%, just below the benchmark. These are alternative treatment histories. Neither estimates the number actually treated in Singapore.

## S8.2. Treatment capacity and clinical eligibility

We multiplied available community starts by 0.8 or 0.6. With 8,000 screens and 25% to F, additional liver deaths averted through 2050 fell from 945 to 848 and 722, respectively. Everyone remains eligible for subsequent screening while off treatment. Persistent barriers affecting the same people each year would reduce the scope for repeat offers to recover missed diagnoses.

Restricting initiation to NC and CC in J, F and X removed the mortality benchmark from reach at the median even under annual screening for everyone (3 of 100 seeds reached it). The acquisition benchmark was reached by 35 capped strategies, all within the 37 of the main analysis (3,500 screens with 50% and 7,000 with 25% to F dropped out). Assigning a common response to DC and HCC, first without and then with ribavirin, changed the reduction in annual deaths at 8,000 screens and 25% to F from 43.2% to 45.8%. With screening for everyone the annual reductions were 71.1% and 70.7%. Over 2026–2050 the corresponding cumulative deaths averted relative to no treatment were 3,036 and 3,054. An intervention that extends survival can shift deaths into a later year, so a single year's ranking can differ from the cumulative ranking.

## S8.3. Entry and genotype composition

The varying-entry analysis multiplied each fitted $\beta_i$ by the ratio of the annual administrative count to its 2015 value from 2016 through 2025, then held the 2025 level constant. Forty-two capped strategies reached the acquisition benchmark, against 37 in the main analysis. We separately replaced $\rho=0.78$ with 0.10 or 0.50 and updated progression and response as in Table D. The 37 capped strategies reaching the acquisition benchmark remained the same. These scenarios use the same 100 seeds as the main analysis.

## S8.4. Uncertainty in fixed inputs

We attempted 54 perturbations of 27 inputs or linked groups at one approximate posterior mode. The low sharing probability ($q=0.0032$) and low background mortality multiplier (3.47) failed the 150-year equilibrium check. Neither has an estimated effect. Fifty-two successful perturbations plus the reference across 17 strategies give 901 rows. The available results cannot distinguish slow convergence from a different limiting state. We omitted the previous chart, which plotted missing values at the reference. Varying transmission without recalibrating the contact scales changes the effective exposure intensity.

At the upper transmission probability of 0.0105 the incidence reduction fell to 57.6% with 8,000 screens and 25% for F. At this single fitted vector, increasing the residual liver mortality ratio after cure in DC from 0.40 to 0.96 reduced the mortality benefit of screening everyone to 59.4%. This is a separate mechanism from denying treatment in advanced disease, even though the two mortality reductions coincide after rounding.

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

For release and re-arrest, Table A gives the mean, lower and upper vectors in age order. Each vector moves together. The genotype row shows the share before recalculating efficacy. The non-viraemic multiplier is multiplied by 1.47 for viraemia. Treatment rows show resulting composite responses. Sources identify the studies motivating the ranges. The three-to-twelve-month duration range is a modelling choice informed by clearance timing, not an estimated interval for an exponential mean [@grebely2014]. Table L labels unestimated endpoints as failed. The main UIs include the fixed-input distributions of S8.5 but exclude structural uncertainty.

## S8.5. Probabilistic analysis

All programme comparisons used 100 seeds. Seed $s$ set the random number generator to $s$ and drew one joint row of the stored posterior for the 13 fitted parameters, without refitting. It then drew each fixed input in Table M independently. The genotype-specific responses were combined with the drawn genotype 3 share. The seed also took one joint posterior draw of the six release rates and one of the six re-arrest rates with the share returning to injecting (Table A), and an independent Gamma(16, 16) multiplier for each unit price (S5.2). We did not draw the infection estimate per sharing event $q$: the force of infection depends only on its product with the fitted contact multipliers, so their posterior already carries its uncertainty, and an independent draw made HCV die out or doubled prevalence in a trial run. Seven of the first 107 seeds (5, 35, 52, 71, 81, 98 and 104) had no untreated equilibrium after 150 years and were replaced by the next seeds.

**Table M. Distributions of the fixed inputs in the probabilistic analysis.**

<!-- psa -->

| Fixed input | Distribution | Base | 2.5% | 97.5% |
| :------------------------ | -------------------------- | ---------------- | ----------------- | ----------------- |
| Spontaneous clearance | Beta | 0.26 | 0.22 | 0.29 |
| Acute duration (years) | log-normal | 0.4932 | 0.25 | 1 |
| Genotype 3 share | Beta | 0.78 | 0.74 | 0.82 |
| Response GT3, NC/CC | Beta | 0.976 | 0.968 | 0.982 |
| Response other GT, NC/CC | Beta | 0.988 | 0.984 | 0.991 |
| Response GT3, DC (no RBV) | Beta | 0.45 | 0.13 | 0.79 |
| Response other GT, DC (no RBV) | Beta | 0.9 | 0.82 | 0.96 |
| Response GT3, DC/HCC (RBV) | Beta | 0.87 | 0.71 | 0.98 |
| Response other GT, DC/HCC (RBV) | Beta | 0.92 | 0.87 | 0.95 |
| NC to CC | normal | 0.027 | 0.02543 | 0.02857 |
| CC to DC | Beta(14.6, 360.2) | 0.039 | 0.02183 | 0.06072 |
| CC/DC to HCC | Beta(1.9, 136.1) | 0.014 | 0.00155 | 0.03875 |
| GT3 ratio, cirrhosis | log-normal | 1.36 | 1.27 | 1.46 |
| GT3 ratio, HCC | log-normal | 1.93 | 1.71 | 2.17 |
| Ratio after cure, CC to DC | log-normal | 0.07 | 0.03 | 0.2 |
| Ratio after cure, CC to HCC | log-normal | 0.23 | 0.16 | 0.35 |
| Ratio after cure, DC to HCC | uniform | 1 | 0.52 | 1 |
| Liver mortality, DC | Beta(147, 984) | 0.13 | 0.111 | 0.1502 |
| Liver mortality, HCC | Beta(117.1, 155.2) | 0.43 | 0.3719 | 0.4892 |
| Mortality ratio after cure, DC | log-normal, capped at 1 | 0.4 | 0.17 | 0.96 |
| Mortality ratio after cure, HCC | log-normal, capped at 1 | 0.34 | 0.13 | 0.88 |
| Non-viraemic mortality multiplier | log-normal | 4.73 | 3.47 | 6.45 |
| Extrahepatic ratio, viraemia | log-normal | 1.47 | 1.23 | 1.77 |

<!-- /psa -->

Log-normal inputs have the base value as median and $\log(\text{high}/\text{low})/3.92$ as log standard deviation. Beta inputs given as a mean and range use the base as mean and $(\text{high}-\text{low})/3.92$ as standard deviation, unless the source gives the Beta parameters. The residual mortality ratios after cure are capped at 1.

Because the fitted parameters were not refitted to each set of fixed inputs, the 2015 fit varies across seeds. The root mean squared error of the six prison antibody proportions had a median of 0.044 (95% range 0.029–0.080), against 0.023 at the posterior mode. The median prison population was 8,744 (7,948–10,123), the community population in D and F 7,234 (6,345–8,509) and first imprisonments 1,289 per year (1,182–1,502). The intervals reported for programme comparisons therefore combine parameter uncertainty with some loss of fit.

# S9. Computational record

The archived reference fit used R 4.5.1 with C++ via Rcpp [@rcpp2011]. Both survival models used CmdStanR and Stan with seed 114514 [@stan2017; @cmdstanr]. Deterministic calibration used 20261001 and posterior sampling 20261101. Probabilistic seed $s$ called set.seed($s$) for $s=1,\ldots,107$, and the strategy selection used 20261219. The posterior configuration records Git revision 5fc2b95. The current setup and solver hashes differ from those logged. The document revision used R 4.5.1 in an environment with Rcpp 1.1.0 and CmdStanR 0.8.0. Complete historical build, Stan and package versions remain unconfirmed.

**Analysis history.** The November 2026 scenario archive compared an untreated population entering 2026 with a separate 2019 prison start. The simultaneous start isolates five years of programme exposure. The earlier start explores historical access. The December 2026 revision gives both histories equal prominence for 2030 because they change the acquisition conclusion. It adds paired summaries and predictive checks to the comparisons reviewed at 283dc6c. The separate December target change (4336a3f) informs S3.5 only. No policy results here use the new likelihood. A later December revision replaced the 2,000 posterior draws with 100 probabilistic seeds that also sample the fixed inputs and prices (S8.5) and changed the strategy ranking to the multi-seed method of S7.1. The document guide maps archived sources, discrepancies and remaining checks. Draft preparation used the Scientific Agent Skills writing workflow [@kassis2026].

# References
