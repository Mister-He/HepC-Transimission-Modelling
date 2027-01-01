---
title: "Supplementary Information"
subtitle: "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"
---

The intervention experiment asks whether earlier access to hepatitis C virus (HCV) treatment in prison changes the effects of allocating community screening appointments. The population analysis asks how many people those services might need to reach. Both analyses use the same transmission and disease structure. The main calibration supplies the intervention projections. S3 specifies its likelihood and the alternative fits, and shows why a fixed appointment ceiling cannot be transferred directly from one population size to another.

# S1. Estimating movement through prison and the population at risk

## S1.1. Prison stays and intervals after release

Singapore Prison Service records included 33,557 stays among 20,720 people admitted from December 2000 to December 2017. Release dates are recorded only from January 2008, so stays that ended before 2008 are absent and the release and return hazards rest on 2008–2017; this left truncation is not modelled. Eligibility required a recorded stay for drug consumption. All their stays were then eligible. We merged overlapping and same-day episodes by individual, retaining observations through the first missing end date. Restricting movement estimation to people screened in December 2014–February 2016 would selectively retain earlier releases followed by re-arrest. We used the full cohort to estimate both hazards.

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

Entries are posterior means and 95% credible intervals. We assumed that the fraction resuming injection equalled the fitted mixture proportion $\pi=0.724$ (0.714–0.734). Membership describes latent susceptibility to re-arrest. It does not measure behaviour or account for dying before re-arrest. The transmission analysis conditioned on the fitted means. The age-specific hazards are estimated jointly with $\pi$, so an analysis that changes $\pi$ must re-estimate them. Holding $\pi$ at 0.60 or 0.85 and refitting the hazards (`scripts/model/rearrest_profile.R`, `output/rearrest_profile_pi.csv`) lowered the log likelihood by 316 and 229 units, and the implied share re-arrested within five years became 55.6% and 68.6%, against 63.3% from the Kaplan–Meier estimate and 64.0% with $\pi$ estimated. Within this cure model, the records therefore favour a value near 0.72; the refits with other values (S3.4, S6) use the hazards refitted at each fixed $\pi$ and test a proxy error that the records cannot reveal, not a better-supported alternative.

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

The six stored antibody proportions equal, to machine precision, 13/102, 192/1,001, 242/806, 364/754, 296/557 and 63/147, or 1,170 positives. These denominators are the numbers screened among people in prison on 31 December 2015 (3,367 of the 8,725 held), grouped by age on that date, the current-age definition used in the model. On the same denominators the current extract gives 6, 195, 237, 366, 296 and 65 positives (1,165 under the composite definition; 1,156 from screening alone). The stored targets are therefore year-end-age proportions whose numerators come from an earlier extract or positivity definition, and the gap is mainly below age 20 (13 against 6 of the same 102 people). Grouping the screening records by age at admission instead (for example 15 of 122 below age 20) comes within 0.5 points of the stored proportions but never reproduces them exactly. Every other calibration retained the original proportions. A refit with 6/102 below age 20 (variant `u20_6`) changed the 2015 projections and policy contrasts by less than their intervals: 1,000 appointments with 500 moved from F to X cost 18.9 points (13.6–25.9) of prevention and gained 6.3 points (4.0–9.2) in liver deaths, against 18.8 and 6.4 in the reference (Table S12).

**Prison counts as a posterior predictive check.** The model fits proportions, not counts, so it is not constrained by the number of people in prison. The main posterior placed 1,733 (1,176–2,631) people with an injecting history in J, against 8,725 held, and 577 (384–896) antibody-positive people (states $a$, $c$, $t$ and $r$) against 1,156 to 1,165 recorded positive among the 3,367 screened (3 of 4,000 draws reached 1,156; `antibody_positive_J` in `model_prediction_2015_draws.csv`). The screened people are a subset of those held, so the recorded count is a lower bound for the prison. The proportions are taken from everyone screened in drug-consumption custody, whereas J contains only people who have injected. If most detainees never injected, the targets understate prevalence among people who inject. If most did, J is several times too small. A non-injecting detainee stratum, or a target for the number of antibody-positive detainees, would resolve the conflict and requires recalibration. [VERIFY: Confirm the source extract, assay, denominator and diagnosis window. Check whether release dates after the administrative cutoff were observed or scheduled.]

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

Smith and colleagues reported contacts over three months in northern Viet Nam, with partners in rows and participants in columns [@smith2018]. The matrix used here has the opposite orientation. It is consistent with summing adjacent five-year groups, dividing the oldest group equally along both axes and multiplying by four. This reconstruction splits the oldest diagonal cell into quarters. Summing participant means differs from weighting them by numbers of respondents. We retained the directed matrix in the fitted model. The matrix is not reciprocal: the contacts of group $i$ with group $j$, weighted by group size, need not equal those of $j$ with $i$, and the row multipliers $e^{\theta_i}$ further break any symmetry. Each row is therefore read as the relative exposure of group $i$ to partners of each age, not as a count of mutual sharing events.

Multiplying row $i$ by $b>0$ and subtracting $\log b$ from $\theta_i$ leaves $\gamma_i$ unchanged. Preserving the prior would require shifting its centre and bounds as well. Because $q$ is fixed, it acts on the fit only through this prior centre. The posterior medians of the multipliers for ages 20–29 and 30–39 ($-2.9$ and $-3.3$) lie about two prior SDs (1.5) below the centre of 0, so the data pull these rows well away from it. We did not re-centre the prior. These two rows are well identified (posterior SDs 0.27 and 0.35 against a prior SD of 1.5; S8.3), so re-centring would change their posteriors little. This invariance concerns the row scale. Changing the relative weights of partner ages can change the force of infection even after refitting. No data on sharing partners exist for Singapore. Age-assortative sharing has been reported wherever it was measured [@smith2018baltimore; @page2019], so we retained the pattern from Viet Nam.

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

The ratio of first-arrest to re-arrest hazards is common to all ages. Each transition preserves HCV state and liver stage. People with decompensated cirrhosis or liver cancer keep injecting, being arrested and being released at the rates of their stratum; the model does not reduce injecting or imprisonment with advanced disease. Treatment can continue across a change of stratum. The separate ageing operator is $(\mathcal A x)_i=v_{i-1}x_{i-1}-v_ix_i$ with $v_1=\cdots=v_5=0.1$, $v_6=0$ and zero incoming flux at $i=1$. This represents exponentially distributed age-band residence, including for the youngest group.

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

The reductions apply only after recovery [@lim2018; @pageaux2022; @dang2020]. $\psi_{DC}=0.40$ (0.17–0.96) is the adjusted hazard ratio for liver-related death with versus without sustained virological response in people with previous decompensated cirrhosis [@pageaux2022]; the same study found no association of DAA exposure itself with liver-related death, so the estimate is conditional on response. Cured people with DC or HCC remain in that stage for life with liver-death hazards $\psi_3L_3$ and $\psi_4L_4$, about 0.05 and 0.15 a year; the model treats cure at these stages as deferring rather than removing liver death, a structural choice that matters when hospital treatment changes survival (S6). Reinfection moves a person out of $r$ at their existing liver stage, restoring the unmodified stage hazard. We treat these cohort associations as fixed effects of cure. Severity differences between people with and without sustained response could affect their magnitude.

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

**Source scale and competing exits.** Lim et al. collapsed earlier fibrosis estimates into clinical stages and described conversion of annual probabilities to instantaneous rates (supplementary Table S2) [@thein2008; @lim2018]. The model enters these annual probabilities directly as hazards, including progression to cancer: 0.069 is itself the annual probability $1-0.7^{1/5}$, whose hazard would be $-\log(0.7)/5=0.0713$. For one isolated event, $p=1-\exp(-h)$. The hazards corresponding to 0.027, 0.039, 0.069, 0.13 and 0.43 are respectively 0.02737, 0.03978, 0.07150, 0.13926 and 0.56212 per year. Entering 0.13 and 0.43 as hazards instead gives isolated annual probabilities of 0.1219 and 0.3495.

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

For each parameter vector, we compared years 140 and 150. Write $\delta(z)=|\log(z_{150}/z_{140})|$ for positive counts. We required $\delta\le0.01$ in each age-specific prison population and separately in total antibody-positive, DC and HCC counts across all strata. Each age-specific prison antibody fraction could change by at most 0.005 in absolute value. Each of the 480 cells had to satisfy $\delta\le0.02$ after flooring both values at $10^{-6}$. The criterion checks stability over the final decade. It does not imply a unique equilibrium. Reaching it by year 150 depends on the fixed initial infection seed: the technical audit found that a very small seed can fail the check, because the epidemic has not yet grown to its endemic level. Such vectors are rejected, not accepted at a non-endemic state, so the seed affects which draws pass rather than the state reported.

## S3.2. Observation model

For each age $i$ let $s_i$ denote the antibody target, $p_i$ the modelled antibody proportion in J, $D_i$ the population before first imprisonment and $m_i=\lambda_{1i}D_i$ the annual first-imprisonment flow. Set $m=\sum_i m_i$, $\varpi_i=m_i/m$, $n=\sum_i y_i$ and let $Y$ denote the survey estimate. The likelihood shared by all fits is

$$
\mathcal L_0=
\left\{\prod_i f_{\mathrm{Beta}}(s_i;100p_i,100(1-p_i))\right\}
\frac{n!}{\prod_i y_i!}\prod_i \varpi_i^{y_i}
\,\varphi_\sigma(\log Y-\log P),
$$

where $\varphi_\sigma$ denotes the centred normal density with standard deviation $\sigma$. In the main fit $(Y,P,\sigma)=(11000,D+F+X,0.2453)$ and the likelihood becomes

$$
\mathcal L_1=\mathcal L_0
\frac{\Gamma(n+r)}{\Gamma(r)n!}
\left(\frac{r}{r+m}\right)^r\left(\frac{m}{r+m}\right)^n,\qquad r=5.
$$

The fit using the later survey sets $(Y,\sigma)=(3470,0.414849)$. The fit retaining only age shares uses $\mathcal L_0$. The earlier version of this analysis used $\mathcal L_0$ with $(Y,P,\sigma)=(11000,D+F,0.2453)$. The negative binomial term gives $E(n)=m$ and $\mathrm{Var}(n)=m+m^2/r$. Size five is an assumed dispersion for an indirect count. Conditional on $n$, first imprisonments follow a multinomial distribution. This factorisation uses the total once. The beta variance $p_i(1-p_i)/101$ uses a common precision across age groups irrespective of the numbers screened (102 to 1,001). This is a deliberate allowance for structural error rather than a sampling model. Binomial precision would weight the groups by the number screened. Screening coverage fell from 91% below age 20 to 25% at 50–59, which suggests selective testing that neither choice represents; this explains why neither choice is right but does not justify the value 100, which is an assumption. The observation model treats the inputs as conditionally independent. The first-imprisonment proxy and the scale for entry share administrative data.

**A constraint on fitting absolute counts.** For permanent cessation let $L$ and $R$ denote annual releases and returns to prison at equilibrium. Summing the J and F balances gives $L\le m+R$ and $R\le\pi L$ because deaths remove people. With $\lambda_{\min}=\min_i\lambda_{3i}$ and $c=e^{\theta_{13}}$, this implies

$$
D+F\le\frac{m}{\lambda_{\min}}\left(\frac1c+\frac{\pi}{1-\pi}\right).
$$

For $m=108$, $\lambda_{\min}\simeq0.265$, $c\ge0.5$ and $\pi\simeq0.724$, the upper bound is approximately 1,880. Thus fitting the proxy total exactly would conflict with an interpretation of 11,000 people currently injecting. The bound does not constrain X in the same way. X is fed only by releases, however. The main fit reached 10,272 (6,830–15,617) people in D, F and X by predicting 262 (177–399) first imprisonments a year, about 2.4 times the proxy total, a departure the negative binomial term allows. It placed 1,733 (1,176–2,631) people in J, whereas 8,725 people were held for drug consumption on 31 December 2015, and 12,001 (8,020–18,217) people with an injecting history in all settings. Entry is held at its 2015 level, so the earlier heroin-era cohort of people who began injecting is not represented, which lowers liver deaths, 41.1 (27.0–64.6) a year including 34.9 (22.9–54.9) from cancer. The effective cancer rate from cirrhosis, $0.069[1+0.78(1.93-1)]=0.119$ a year, about 45% over five years in isolation, is above the 30% (Japan) and 17% (Western cohorts) five-year risks [@fattovich2004], which raises them. The net direction is uncertain; Table S13 shows projections with 0.037 a year. A positive return flow adds $\omega X$ to the F balance.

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

For the main fit the largest rank-normalised $\widehat R$ was 1.004, and the minimum bulk and tail effective sample sizes were 2,121 and 1,495 [@vehtari2021]. The two refits at a fixed proportion resuming injecting used the main fit's chain length (20,000 warm-up proposals and 39,999 retained iterations per chain, eight chains); their largest $\widehat R$ values were 1.004 (resuming 0.60) and 1.004 (resuming 0.85), with minimum bulk effective sample sizes of 3,247 and 2,633. The eight other refits each used eight chains with 15,000 warm-up proposals and 14,999 retained iterations per chain. Their largest rank-normalised $\widehat R$ values were 1.011 (later survey), 1.008 (Cambodian shares), 1.011 (Malaysian share), 1.015 (age shares only), 1.012 (chronic burden), 1.011 (return 0.032), 1.014 (return 0.10) and 1.011 (under-20 6/102), so most exceed the 1.01 criterion used for the main fit. The smallest bulk and tail effective sample sizes, 804 and 603, occurred in the fit omitting the first-imprisonment total. The refit contrasts in Table S12 should be read with this caution; longer chains would be needed to meet the criterion.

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
| Resuming 0.60 | 10,288 (6,950–15,890) | 617 (422–958) | 9,294 (6,266–14,384) | 82.7 (81.3–83.9) |
| Resuming 0.85 | 10,053 (6,691–15,454) | 2,887 (1,938–4,426) | 6,588 (4,386–10,086) | 45.0 (43.3–46.6) |
| Under-20 6/102 | 10,222 (6,690–15,835) | 1,239 (827–1,882) | 8,574 (5,637–13,110) | 69.5 (67.8–71.2) |
| Cessation 0.10/yr | 10,612 (6,978–15,655) | 612 (416–902) | 9,596 (6,323–14,106) | 84.1 (82.2–86.3) |
| Cessation 0.05/yr | 10,345 (7,003–15,984) | 835 (569–1,272) | 9,137 (6,194–13,929) | 78.7 (77.1–80.8) |
| Liver hazards | 10,124 (7,038–15,779) | 1,210 (850–1,880) | 8,503 (5,941–13,216) | 76.2 (74.6–77.6) |
| Wide c prior | 9,719 (6,456–15,026) | 1,199 (810–1,852) | 8,286 (5,553–12,792) | 68.9 (67.0–71.0) |
| Revised structure | 10,127 (6,679–15,398) | 831 (556–1,246) | 8,798 (5,778–13,347) | 83.4 (81.6–85.3) |
| Prison stock term | 13,578 (9,468–18,927) | 1,647 (1,160–2,285) | 11,325 (7,907–15,752) | 70.1 (68.3–71.7) |
| Weaker observation model | 11,092 (7,283–17,570) | 1,351 (893–2,114) | 9,264 (6,146–14,553) | 70.0 (67.9–71.7) |

<!-- end S7 -->

Community total includes people injecting before their first imprisonment. We calculated the share in the final column as $100V_X/(V_X+V_F)$, where $V_s=A_s+B_s+T_s$. We formed ratios within draws. Estimates are medians and central 95% intervals from 4,000 draws in the main fit and 2,000 per alternative. The age-specific summaries in Table S6 use a separate subsample. Marginal medians need not add.

Each alternative changed one component of the main fit. The later survey applied 3,470 to D, F and X with log standard deviation 0.4148. The Cambodian and Malaysian injecting shares replaced the Hong Kong share in both entry and the first-imprisonment proxy (S1.3). The fit retaining only age shares omitted the first-imprisonment total. The later survey estimate reduced the median community population from 10,272 to 6,373. Retaining only age shares for first imprisonments increased it to 11,771, with 298 (196–460) first imprisonments a year. The Cambodian and Malaysian shares gave 9,765 and 9,871. None of these changes moved the median share of viraemia in X outside 69–70%. The share is set mainly by the proportion resuming injecting: it rose to 82.7% when 60% resumed and fell to 45.0% when 85% resumed, while the community total stayed near 10,000. Fitting the under-20 antibody proportion at 6/102 left it at 69.5%.

To examine the discrepancy with an earlier model [@chaillon2021], we added a normal density for the log of 3,855 centred at the log of untreated chronic infections plus people on treatment in all settings, with assumed standard deviation 0.5. Fitted chronic infection increased from 1,858 (1,218–2,910) to 2,109 (1,405–3,189). The reference estimate is for 2019 and is itself model-derived. This comparison measures sensitivity to a further constraint. A separate proposed national range for liver cancer deaths lacked a comparable injecting-history denominator and was excluded from inference. The main fit gave 34.9 (22.9–54.9) liver cancer deaths a year.

To examine how lasting cessation shapes the population, we allowed return to injecting at annual hazards of 0.032 and 0.10. The corresponding median shares in X were 55.3% and 40.1%. These are scenarios for the duration of cessation. The lower value is a maximum-likelihood estimate of the annual hazard of return from X to F, from a pilot analysis of the same re-imprisonment records (S2.2); the higher value is a scenario. The higher rate changed which group accounted for most viraemia. Table S12 gives matched screening comparisons for both.

# S4. Screening, treatment and numerical integration

**Timeline.** Every projection starts from the calibrated 2015 equilibrium. The years 2016–2025 form a history shared by every strategy: prison treatment starts in 2019 or 2026, and in the reference case hospital treatment of decompensated cirrhosis and liver cancer starts in 2018. Community programmes run from 2026 to 2050. Outcomes are reported for 2030 and for 2026–2030 and 2026–2050. With constant entry, the driver checks that incidence and liver deaths in 2016 are within 0.1% of 2015 before any treatment begins; no observed 2016–2025 data were used to check the projection. Eligibility for treatment depends on stratum and liver stage, not on age.

## S4.1. Converting appointments to treatment capacity

At the start of year $y$ let $E_s=U_s+A_s+B_s+R_s$ in stratum $s\in\{F,X\}$. Excluding people already on treatment prevents a current course from generating another appointment. For annual capacity $Q$ and fraction $f$ allocated to F, the quotas are $Q_F=fQ$ and $Q_X=(1-f)Q$. Screening everyone sets both quotas to infinity. Define $S_s=\min(E_s,Q_s)$ and let $B_s^*$ count chronic infections eligible by stage. The expected numbers of RNA tests, RNA-positive results, chronic infections identified and available starts are

$$
\left(RNA_s,\,RNA_s^+,\,H_s,\,K_s\right)=
\frac{S_s}{E_s}\left(A_s+B_s+R_s,\, A_s+B_s,\, B_s,\,\eta B_s^*\right).
$$

All four quantities equal zero for $E_s=0$. Capacity multiplier $\eta$ is 1 in the main analysis. These expectations assume uniform sampling within a stratum and perfect test classification. People who recovered may test antibody positive again. The model does not carry a queue of named individuals. Sampling is therefore memoryless: people screened negative in earlier years are as likely to be offered a test as people never screened. A programme that tracked screening history would reach prevalent infections sooner, so when the quota is below the eligible stock the model understates how fast prevalent infection is found; when the quota covers the stock the two coincide. The understatement matters most in X, whose eligible stock exceeds its quota in most allocations, so if anything the model understates the liver-death benefit of appointments for X. New chronic infections and people released during the year can compete for the same pool of treatment starts.

In the main family an unused appointment cannot be reassigned. In the reassignment family (`static_spill`), the tests used at each reset are $S_F=\min\{E_F,\,fQ+\max(0,(1-f)Q-E_X)\}$ and correspondingly for X, so appointments a group cannot use pass to the other group. The two families agree whenever neither group is saturated. With perfect test classification and uniform selection within each group, expected yield depends on the prevalence of untreated chronic infection in that group. In particular, while $Q_s<E_s$, $\partial K_s/\partial Q_s=\eta B_s^*/E_s$ for fixed stocks. Above saturation the derivative is zero. This derivative describes treatment capacity at the annual reset. The effect of the same additional appointment on future infections also depends on contact patterns and movement through prison.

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

The proposition is a property of the model, not an empirical finding. Because X has no injecting under permanent cessation, any comparison of allocations with equal F quotas shows no prevention from screening X. It does not hold with spillover, where unused X capacity changes the F quota, or with a return to injecting from X.

The proposition assumes permanent cessation. With $\omega>0$, $\dot x_F$ contains $\omega x_X$ and the triangular decomposition fails. A shared expenditure ceiling could also couple the two groups. The result establishes equality when the F quota is fixed. It does not establish monotonicity when appointments move between groups.

## S4.4. Time stepping and capacity events

We integrated the non-ageing equations by classical fourth-order Runge–Kutta with step $\Delta t=1/365$ years. For state derivative $f$ and event flux $g$ the same four intermediate states $x_j$ update both state and cumulative events. With weights $\nu=(1,2,2,1)/6$, a substep of length $h\le\Delta t$ gives

$$
x^+=x+h\sum_{j=1}^4 \nu_j f(x_j),\qquad
Z^+=Z+h\sum_{j=1}^4 \nu_j g(x_j).
$$

The event vector includes starts, completions, cures and advanced-stage starts by stratum. If the tentative step exceeds a finite capacity by more than $10^{-9}$, the solver bisects the step 42 times for each crossing and takes the earliest event. It then disables initiation in each exhausted group and integrates the remainder. It clips negative counts to zero at the daily boundary and applies the separate update $x\leftarrow(I+\Delta t\,\mathcal A)x$ using the same pre-ageing vector for every age. The ageing matrix has nonnegative entries and column sums one. This first-order split update limits the accuracy of the full scheme despite fourth-order integration within steps; against a second integrator (lsoda) the error was about $10^{-5}$ relative and about 0.001 points on the allocation contrasts (technical audit, 30 December 2026). Small numerical differences can arise when X events subdivide a day. The solver stops if the fastest per-capita rate times the step exceeds 2.5 (RK4 is unstable above about 2.8) or if a state becomes non-finite, and the scenario driver stops if clipped negative mass exceeds $10^{-6}$ of the population; none occurred in any reported run. A capped run covers at most one year, so quotas are annual. Annual outcomes (S5.1) are trapezoid sums of daily state-based rates, while events are integrated with the RK4 stages; in a closed test population the trapezoid incidence matched the solver's fall in susceptibles to $10^{-4}$ relative at 47% infected in a year.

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
=(1-\kappa)\left[I_y-(A_{y+1}-A_y)-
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

We costed $J_y(\{u,a,c,r\})$ antibody tests and $J_y(\{a,c,r\})$ confirmatory RNA tests. Repeat admissions can generate new tests. People already in prison at programme launch can start treatment. The entry-based testing rule omits an extra round of testing for that initial stock. At the 2015 equilibrium such a round would cost about S$0.2 million once (1,733 antibody tests at S$25.31 and 577 RNA tests at S$307). It would be the same in every community strategy, so it changes no contrast.

Testing on admission estimates expenditure. It does not restrict treatment starts in J to those with a recorded test. Prison starts may include people in custody at launch and further courses after unsuccessful treatment. We therefore did not interpret the recorded prison starts as newly diagnosed cases.

Let $A_y^*$ and $R_y^*$ denote total antibody and RNA tests, $T_y$ all starts and $T_y^+$ advanced-stage starts receiving ribavirin in the relevant sensitivity analysis. The discounted programme cost in Singapore dollars is

$$
C_H=\sum_{y=2026}^{H}
\frac{25.31A_y^*+307R_y^*+(25+40405.2984)T_y+2209.20T_y^+}
{1.03^{y-2026}}.
$$

The consultation price of S$25 is an assumption. The DSC schedule checked on 15 December 2026 lists S$27 and an antibody charge of S$25.31. Parkway item 783 lists S$307 for RNA testing [@nhg_dsc; @parkway_rna]. Using S$27 would add twice the discounted number of starts in Singapore dollars. We used US$2,577 per week for 12 weeks and S$1.3066 per US dollar, giving S$40,405.30 per course [@wong2019; @sgd_rate]. The published abstract reports US$32,325 per course versus US$30,924 from the weekly calculation. We retained the latter. Ribavirin assumes 420 tablets at an assumed S$5.26 each (retail listing and currency unconfirmed) [@sgmeds_ribavirin]. We carried the prices forward without inflation adjustment. A uniform price multiplier scales every budget and cost difference proportionally.

We charged one consultation per treatment start and none per screen: antibody and RNA test prices are taken to include result delivery (author decision; the alternative adds S$25 per antibody test). We charged a course at initiation. Costs exclude outreach, follow-up, liver care and expenditure before 2026, so they are programme budget impact, not a cost-effectiveness measure; a sensitivity analysis adds S$50 per X test for finding and inviting people who stopped injecting (S8). Thus earlier prison treatment affects spending during the observation window through the population still requiring treatment at launch. Applying the formulas for $\Delta$ and $\Gamma$ to total discounted cost instead of percentage reduction gives monetary differences. [VERIFY: Confirm local procurement prices, consultation charge and ribavirin price before budget use.]

## S5.4. Outcomes across the full set of screening programmes

**Table S9. Prison and community treatment beginning in 2026.**

<!-- S9 -->

| Ceiling · F share | Acquisitions (%) | Liver deaths (%) | Cost (S$ m) | Both (%) |
| :----------------- | :---------------------- | :---------------------- | :------------------------ | :---------- |
| Prison only | 51.4 (39.8–58.1) | 29.1 (28.1–30.1) | 40.1 (27.1–63.9) | 0 |
| 600 · 25% | 65.9 (52.2–74.1) | 38.9 (35.4–43.1) | 49.5 (35.4–74.6) | 0 |
| 600 · 50% | 77.0 (61.1–86.7) | 37.4 (34.5–40.9) | 47.2 (33.3–72.2) | 0 |
| 600 · 75% | 84.9 (67.8–94.1) | 35.4 (33.2–37.8) | 44.5 (30.7–69.1) | 0 |
| 1,000 · 25% | 73.7 (58.4–83.2) | 44.3 (39.4–50.1) | 54.5 (39.4–80.8) | 0 |
| 1,000 · 50% | 87.0 (69.6–95.5) | 41.7 (37.6–46.2) | 50.7 (36.1–76.6) | 0 |
| 1,000 · 75% | 93.5 (75.4–99.1) | 38.0 (35.3–40.8) | 45.9 (31.9–71.1) | 0 |
| 2,000 · 25% | 87.0 (69.6–95.5) | 54.7 (47.7–61.7) | 64.0 (46.2–92.9) | <1 |
| 2,000 · 50% | 96.2 (79.3–99.7) | 49.7 (44.1–55.7) | 57.3 (41.5–85.1) | 0 |
| 2,000 · 75% | 97.6 (81.1–99.8) | 42.6 (39.2–46.6) | 49.6 (35.4–74.9) | 0 |
| 5,000 · 25% | 97.3 (80.9–99.8) | 69.3 (62.8–72.6) | 77.5 (54.3–115.3) | 90 |
| 5,000 · 50% | 97.7 (82.0–99.8) | 63.7 (56.6–69.3) | 71.4 (51.1–103.7) | 35 |
| 5,000 · 75% | 97.7 (82.0–99.8) | 52.9 (47.0–59.2) | 60.1 (43.9–87.2) | 0 |
| 8,000 · 25% | 97.7 (82.0–99.8) | 72.7 (69.4–73.4) | 82.3 (56.7–125.2) | 98 |
| 8,000 · 50% | 97.7 (82.0–99.8) | 70.0 (64.0–72.8) | 78.3 (54.7–116.1) | 94 |
| 8,000 · 75% | 97.7 (82.0–99.8) | 60.1 (53.2–66.5) | 67.6 (48.9–97.9) | 7 |
| All eligible | 97.7 (82.0–99.8) | 73.2 (71.9–73.4) | 84.8 (56.9–135.6) | 98 |
| 2,000 · 50% R | 96.2 (79.3–99.7) | 49.7 (44.1–58.0) | 57.3 (42.4–85.1) | <1 |
| 2,000 · 75% R | 97.6 (81.1–99.8) | 46.5 (39.2–58.0) | 53.7 (42.2–74.9) | <1 |
| 5,000 · 50% R | 97.7 (82.0–99.8) | 69.4 (60.1–72.9) | 77.4 (54.8–109.8) | 84 |
| 5,000 · 75% R | 97.7 (82.0–99.8) | 69.4 (60.1–72.9) | 77.4 (54.8–109.8) | 84 |
| 8,000 · 50% R | 97.7 (82.0–99.8) | 73.0 (69.6–73.4) | 83.2 (56.9–125.6) | 98 |
| 8,000 · 75% R | 97.7 (82.0–99.8) | 73.0 (69.6–73.4) | 83.2 (56.9–125.6) | 98 |

<!-- end S9 -->

**Table S10. Prison treatment from 2019 and community screening from 2026.**

<!-- S10 -->

| Ceiling · F share | Acquisitions (%) | Liver deaths (%) | Cost (S$ m) | Both (%) |
| :----------------- | :---------------------- | :---------------------- | :------------------------ | :---------- |
| Prison only | 84.4 (69.8–90.0) | 50.8 (49.5–52.0) | 5.9 (3.7–10.2) | 0 |
| 600 · 25% | 89.5 (76.8–93.8) | 56.8 (54.4–59.7) | 11.7 (8.8–16.5) | 0 |
| 600 · 50% | 93.1 (81.5–96.6) | 55.2 (53.2–57.6) | 9.9 (7.3–14.6) | 0 |
| 600 · 75% | 95.5 (84.3–98.4) | 53.5 (51.9–55.2) | 8.0 (5.6–12.6) | 0 |
| 1,000 · 25% | 92.0 (79.9–95.8) | 60.2 (56.9–64.0) | 14.9 (11.5–20.4) | 0 |
| 1,000 · 50% | 96.0 (85.0–98.8) | 57.8 (55.1–60.9) | 12.2 (9.3–17.2) | 0 |
| 1,000 · 75% | 98.0 (88.1–99.7) | 54.9 (53.0–57.0) | 9.2 (6.7–14.0) | 0 |
| 2,000 · 25% | 96.0 (85.0–98.8) | 66.8 (62.1–71.5) | 21.3 (16.4–28.5) | 76 |
| 2,000 · 50% | 98.8 (89.5–99.9) | 63.0 (59.1–67.2) | 17.1 (13.3–23.3) | 16 |
| 2,000 · 75% | 99.2 (90.3–100.0) | 58.0 (55.4–61.0) | 12.1 (9.3–17.1) | 0 |
| 5,000 · 25% | 99.1 (89.9–99.9) | 76.5 (71.9–78.8) | 31.4 (22.7–43.9) | 100 |
| 5,000 · 50% | 99.2 (90.3–100.0) | 72.6 (67.6–76.6) | 27.1 (20.2–36.6) | >99 |
| 5,000 · 75% | 99.2 (90.3–100.0) | 65.1 (60.8–69.5) | 19.3 (15.0–25.7) | 52 |
| 8,000 · 25% | 99.2 (90.3–100.0) | 78.8 (76.6–79.4) | 35.1 (24.5–51.4) | 100 |
| 8,000 · 50% | 99.2 (90.3–100.0) | 77.0 (72.7–79.0) | 32.0 (22.9–45.2) | 100 |
| 8,000 · 75% | 99.2 (90.3–100.0) | 70.2 (65.2–74.6) | 24.5 (18.6–32.7) | 98 |
| All eligible | 99.2 (90.3–100.0) | 79.1 (78.1–79.4) | 37.2 (24.7–59.8) | 100 |
| 2,000 · 50% R | 98.8 (89.5–99.9) | 63.0 (59.1–68.6) | 17.2 (13.7–23.3) | 16 |
| 2,000 · 75% R | 99.2 (90.3–100.0) | 60.4 (55.4–68.6) | 14.6 (11.9–18.3) | 14 |
| 5,000 · 50% R | 99.2 (90.3–100.0) | 76.4 (69.9–79.0) | 31.2 (23.1–40.8) | >99 |
| 5,000 · 75% R | 99.2 (90.3–100.0) | 76.4 (69.9–79.0) | 31.2 (23.1–40.8) | >99 |
| 8,000 · 50% R | 99.2 (90.3–100.0) | 79.0 (76.6–79.4) | 35.8 (24.7–52.0) | 100 |
| 8,000 · 75% R | 99.2 (90.3–100.0) | 79.0 (76.6–79.4) | 35.8 (24.7–52.0) | 100 |

<!-- end S10 -->

Tables S9 and S10 give median percentage reductions in annual events in 2030 relative to 2015 and discounted programme costs in millions of Singapore dollars during 2026–2030. Parentheses give central 95% intervals. The last column is the percentage of 2,000 draws reaching both thresholds, to whole percentages because the Monte Carlo standard error is up to 1.1 points; these are shares of draws given the fixed inputs, not probabilities of meeting the WHO targets. The annual ceiling and percentage assigned to F identify each programme. Rows marked R reassign appointments that one group cannot use to the other group (S4.1). Reassignment leaves the 25% rows unchanged at 600 appointments, leaves their medians and intervals unchanged at 1,000–2,000 appointments, and changes them by less than 0.6 points at 5,000–8,000 appointments (8,000 · 25% liver deaths: 72.7% without and 73.0% with reassignment, 2026 start). At 600 appointments it changes no projection; at 1,000 it leaves medians and intervals unchanged but changes fewer than 1% of projections, by up to 4.8 points in liver deaths. With both allocations reassigned, 25% and 75% of 8,000 appointments give identical results in more than 95% of projections. All eligible means annual screening of everyone in F and X who is off treatment. Prison only excludes community screening. Results in both tables use the main fit.

**Table S11. Change in the allocation contrast with earlier prison treatment.**

<!-- S11 -->

| Ceiling | Acquisitions (pp) | Liver deaths (pp) | Cost (S$ m) | Acquisitions, ratio of ratios |
| :---------- | :---------------------- | :------------------------ | :------------------------- | :---------------------- |
| 600 | 12.98 (8.35–15.37) | −0.21 (−0.83 to 0.10) | −1.36 (−1.86 to −0.82) | 1.01 (0.90–1.07) |
| 1,000 | 13.30 (9.26–15.48) | −1.10 (−2.26 to −0.30) | −2.87 (−3.56 to −2.03) | 0.94 (0.83–1.05) |
| 2,000 | 6.65 (2.49–12.00) | −3.34 (−4.56 to −1.81) | −5.15 (−6.80 to −3.78) | 0.91 (0.81–1.00) |
| 5,000 | 0.00 (−0.01 to 1.76) | −4.98 (−5.12 to −4.12) | −5.21 (−9.02 to −2.94) | 1.00 (0.96–1.08) |
| 8,000 | 0.00 (0.00–0.00) | −3.87 (−4.99 to −2.13) | −4.06 (−8.22 to −1.72) | 1.00 (1.00–1.00) |

<!-- end S11 -->

Entries are medians and central 95% intervals for $\Gamma$, in percentage points (pp) or millions of Singapore dollars. The last column divides the ratio of acquisitions remaining in 2030 under the 25% and 75% allocations with prison treatment from 2019 by the same ratio with simultaneous starts; values near 1 mean the relative effect of the allocation did not change, and the additive narrowing reflects fewer acquisitions left to prevent. Earlier treatment narrowed the acquisition difference at 600, 1,000 and 2,000 appointments. At 5,000 and 8,000 appointments F was screened in full under both allocations in nearly every draw, so there was little acquisition difference to narrow. The mortality advantage of allocating more appointments to X changed little at 600 appointments and narrowed by 1 to 5 points at larger ceilings.

We also summed events within draws before calculating the difference between the 25% and 75% allocations to F. Under simultaneous starts at 1,000 appointments, the additional acquisitions increased from 135 (95–183) through 2030 to 211 (128–362) through 2050. Liver deaths averted increased from 6 (4–7) to 66 (48–88). The additional discounted cost increased from S$8.5 million (6.9–10.3 million) to S$15.5 million (10.9–21.9 million). At 8,000 appointments the transfer caused no additional acquisitions in either period. Liver deaths averted increased from 32 (18–50) to 49 (22–105), and the additional discounted cost was S$14.7 million (7.2–27.5 million) through 2030 and S$13.3 million (9.1–21.4 million) through 2050. These cumulative counts give equal weight to events in each year. Extending a fixed allocation does not identify when to change it.

# S6. What determined the trade-off between transmission and mortality?

**Table S12. Effect of transferring 500 of 1,000 appointments from F to X under alternative assumptions.**

<!-- S12 -->

| Assumption | Acquisitions (pp) | Liver deaths (pp) | Cost (S$ m) | All eligible, both (%) | Ratio of ratios |
| :---------------- | :---------------------- | :----------------- | :------------------- | :--------- | :----------------- |
| Reference | −18.8 (−25.8 to −13.9) | 6.4 (3.8–9.4) | 8.5 (6.9–10.3) | 98 | 0.94 (0.83–1.05) |
| Prison 0% | −42.1 (−47.7 to −30.8) | −1.0 (−2.5 to 1.9) | −2.7 (−7.0 to 0.9) | 85 |  |
| Prison 50% | −31.7 (−38.6 to −24.4) | 3.6 (1.3–6.8) | 4.8 (2.5–6.7) | 97 | 1.09 (0.94–1.23) |
| Prison 90% | −23.3 (−30.4 to −17.5) | 5.6 (3.1–8.8) | 7.5 (5.9–9.2) | 98 | 0.99 (0.86–1.09) |
| Capacity 60% | −18.6 (−25.2 to −13.1) | 3.5 (2.0–5.5) | 4.9 (3.9–6.0) | 96 |  |
| Capacity 80% | −19.5 (−26.1 to −14.5) | 4.9 (2.9–7.6) | 6.7 (5.4–8.2) | 98 |  |
| NC and CC only | −18.6 (−25.3 to −13.9) | 3.7 (1.9–6.1) | 7.7 (6.2–9.3) | 98 |  |
| Neither with RBV | −18.8 (−25.8 to −13.9) | 5.7 (3.3–8.8) | 8.5 (6.9–10.3) | 98 |  |
| Both with RBV | −18.8 (−25.8 to −13.9) | 6.7 (4.0–9.8) | 8.5 (6.9–10.3) | 98 |  |
| Varying entry | −16.6 (−23.4 to −11.7) | 6.5 (3.9–9.7) | 8.5 (6.9–10.4) | 99 |  |
| Genotype 3 at 10% | −19.2 (−26.3 to −14.2) | 7.6 (4.8–10.9) | 10.2 (8.4–12.2) | 98 |  |
| Genotype 3 at 50% | −18.9 (−26.0 to −14.0) | 6.9 (4.2–10.0) | 9.1 (7.4–11.0) | 98 |  |
| Community 3,470 | −14.5 (−22.9 to −8.3) | 10.2 (6.4–12.7) | 8.1 (6.6–10.1) | >99 |  |
| Cambodian shares | −20.2 (−28.8 to −14.7) | 6.3 (4.0–9.6) | 9.6 (7.6–11.8) | 97 |  |
| Malaysian share | −18.4 (−25.8 to −13.6) | 6.4 (4.2–9.6) | 8.4 (6.7–10.1) | 98 |  |
| Age shares only | −18.9 (−26.3 to −14.4) | 5.3 (3.2–8.3) | 8.5 (6.9–10.0) | 98 |  |
| Chronic burden | −19.1 (−26.1 to −14.7) | 5.5 (3.5–8.3) | 8.6 (6.9–10.4) | 99 |  |
| Return 0.032 | −15.4 (−20.7 to −10.1) | 3.9 (2.7–5.6) | 7.6 (6.3–9.1) | >99 | 0.97 (0.90–1.03) |
| Return 0.10 | −9.2 (−13.0 to −6.5) | 2.2 (1.7–2.8) | 5.4 (4.3–6.7) | 100 | 1.01 (0.97–1.05) |
| Resuming 0.60 | −12.2 (−24.8 to −5.3) | 8.8 (5.6–12.3) | 9.4 (7.4–12.3) | 90 | 0.96 (0.86–1.04) |
| Resuming 0.85 | −18.6 (−23.2 to −14.0) | 2.3 (1.3–3.7) | 4.1 (3.2–5.2) | 100 | 1.02 (0.91–1.06) |
| Under-20 6/102 | −18.9 (−25.9 to −13.6) | 6.3 (4.0–9.2) | 8.2 (6.6–9.9) | 97 |  |
| Cessation 0.10/yr | −12.1 (−25.9 to −4.9) | 8.5 (5.5–12.6) | 9.3 (7.3–12.2) | 84 | 0.96 (0.87–1.04) |
| Cessation 0.05/yr | −15.8 (−25.2 to −9.5) | 7.8 (4.9–11.2) | 9.3 (7.3–11.7) | 96 | 0.92 (0.84–1.02) |
| Liver hazards | −17.5 (−23.6 to −13.4) | 8.1 (5.1–11.2) | 11.8 (9.7–13.9) | 99 | 0.91 (0.79–1.05) |
| Wide c prior | −21.3 (−33.4 to −13.7) | 6.4 (3.9–9.6) | 8.9 (7.2–10.9) | 97 | 0.98 (0.83–1.06) |
| Revised structure | −14.8 (−24.1 to −8.1) | 9.4 (6.0–13.3) | 12.7 (10.1–15.9) | 93 | 0.90 (0.82–1.02) |
| Prison stock term | −19.3 (−25.1 to −14.1) | 4.6 (3.1–6.6) | 8.7 (7.0–10.7) | 97 | 0.98 (0.86–1.07) |
| Weaker observation model | −18.9 (−27.7 to −13.7) | 5.8 (3.4–8.7) | 8.6 (6.5–11.4) | 97 | 0.95 (0.82–1.06) |
| PSA, fixed inputs | −18.9 (−26.8 to −10.0) | 6.9 (3.5–11.3) | 6.2 (2.3–13.3) | 93 | 0.94 (0.82–1.08) |
| ψ DC 1.0 | −18.8 (−25.7 to −13.8) | 6.0 (3.5–8.8) | 8.5 (6.9–10.2) | 98 |  |
| Screened-share starts | −18.7 (−25.6 to −13.8) | 6.3 (3.7–9.2) | 8.5 (6.8–10.2) | 98 | 0.94 (0.83–1.04) |
| Attendance 70% + outreach | −19.2 (−25.9 to −13.8) | 4.2 (2.5–6.5) | 5.9 (4.8–7.2) | 97 |  |
| Hospital care, counted | −18.1 (−25.0 to −13.4) | 3.5 (2.0–5.4) | 7.9 (6.4–9.6) | 0 | 0.94 (0.82–1.04) |

<!-- end S12 -->

The first three numerical columns give paired differences between the 25% and 75% F allocations for 2030 reductions and discounted spending over 2026–2030. Values are medians and central 95% intervals. The final column concerns a separate programme offering annual screening to all eligible people, not the 1,000-appointment transfer. It gives the percentage of draws reaching both thresholds. All comparisons use simultaneous starts. Every row labelled as a refit (from Community 3,470 to Return 0.10, the fixed proportions resuming injecting and the technical-audit refits of S8.1) uses its own refitted posterior with 500 draws. The main-posterior audit runs of S8.2 use 1,000 draws, and the other rows use the main calibration with 2,000 draws. The Monte Carlo SE of a share is at most 2.2 points with 500 draws, 1.6 with 1,000 and 1.1 with 2,000 (at 50%), and smaller towards 0% or 100%. Differences were calculated within each run. At 8,000 appointments F was screened in full under both allocations in nearly every draw of every row except the two with a return to injecting, so the acquisition contrast there was close to zero. The last column, for assumptions run under both prison histories, divides the ratio of acquisitions remaining in 2030 under the 25% and 75% allocations with prison treatment from 2019 by the same ratio with simultaneous starts, paired by draw (as in Table S11); values near 1 mean the relative effect of the allocation did not depend on the prison history.

**Access in prison and after release.** The reference assumes rapid initiation in prison. To represent lower uptake we replaced the annual initiation probability by 0%, 50% or 90%, leaving coverage in the community unchanged. The loss in acquisition prevention from reallocating 500 of 1,000 appointments rose from 18.8 points to 42.1 points without prison treatment. Without prison treatment, annual screening of everyone eligible reached both thresholds in 85% of draws. The separate capacity analyses reduced $\eta$ from one to 0.8 or 0.6 in both community groups to represent losses between diagnosis and treatment. At 60% capacity the mortality advantage fell from 6.4 to 3.5 points. Reducing prison access increased the importance of reaching people still injecting. Reducing treatment after community screening limited the benefit of detecting disease in X.

**Eligibility and response in advanced disease.** To assess the contribution of treatment after decompensation or cancer, we limited initiation in all settings to NC and CC and counted only these stages towards community capacity. Under this restriction the mortality advantage at 1,000 appointments fell to 3.7 points, but annual screening of everyone eligible still reached both benchmarks in 98% of draws. Given uncertainty in response to treatment in advanced disease, we also assigned DC and HCC the same response, either without ribavirin (RBV) or with RBV and its additional cost. The median mortality advantage ranged from 5.7 to 6.7 points across the two regimens, with little change in the acquisition difference.

**Population entry and genotype.** The reference holds age-specific entry at its 2015 level. To allow for changes in recorded drug use, we multiplied each entry rate by the corresponding annual count relative to 2015 through 2025 and held the 2025 ratio constant thereafter [@singstat_m891521]. This reduced the median loss in acquisition prevention to 16.6 points. To assess the injecting share, we refitted with the Cambodian age-specific shares and with the constant Malaysian share in S1.3, each applied to entry and the first-imprisonment proxy. The loss was 20.2 points with the Cambodian shares and 18.4 points with the Malaysian share. To reflect uncertainty in genotype composition, we substituted genotype 3 shares of 10% and 50% in the progression and response equations. The mortality advantage increased to 7.6 and 6.9 points, respectively.

**Refitted populations.** The rows from Community 3,470 onwards refitted all 13 parameters and repeated the projections. With the later survey estimate the loss in prevention was 14.5 points (8.3–22.9) and the mortality advantage 10.2 points (6.4–12.7). In this smaller population, 5,000 appointments with 25% for F reached both thresholds in more than 99% of draws. A return to injecting lets treatment in X prevent transmission after injecting resumes. The loss in prevention fell to 15.4 points at 0.032 and 9.2 points at 0.10, and the mortality advantage to 3.9 and 2.2 points. At 0.10 F was larger than 2,000, and transferring 4,000 of 8,000 appointments reduced the decline in acquisitions by 5.3 points (1.0–12.3) while adding 0.3 points (−0.03 to 1.14) to the decline in liver deaths. The proposition in S4.3 does not hold in these two fits. The two refits at a fixed proportion resuming injecting also refitted the re-arrest hazards at that proportion (S1.1, `output/rearrest_profile_pi.csv`). With 60% instead of 72.4% of released people resuming injecting, people who had stopped held 82.7% (81.3–83.9) of viraemia after release; the loss in prevention at 1,000 appointments was 12.2 points (5.3–24.8) and the mortality advantage 8.8 points (5.6–12.3) under a 2026 start, and 4.8 (1.8–15.2) and 6.5 (4.3–8.8) under the 2019 history, so $\Gamma$ fell to 7.2 points (3.0–11.8). At 8,000 appointments 25% for F met both thresholds in 90% of draws and 75% in 1%; reassigning unused appointments again removed the difference (−0.8 points, −2.2 to 0.0, in liver deaths). With 85% resuming, people who had stopped held 45.0% (43.3–46.6) of viraemia; the prison grew to 2,664 (1,799–4,086) people with an injecting history, of whom 948 (649–1,481) were antibody-positive, closer to but still below the 1,165 recorded; the loss in prevention was 18.6 points (14.0–23.2) and the mortality advantage 2.3 points (1.3–3.7) under a 2026 start, and 5.6 (4.0–8.9) and 3.2 (2.2–4.3) under the 2019 history ($\Gamma$ 12.9, 9.4–15.7). At 8,000 appointments 25% for F met both thresholds in all draws and 75% in 91%. With the under-20 antibody target at 6/102 the contrasts matched the reference (S1.2).

**Prison coverage under the 2019 history, the effects of cure on liver cancer and hospital care.** Table S13 repeats the 1,000-appointment comparison under both histories at lower prison coverage, with weaker effects of cure on liver cancer, with a lower cancer rate after cirrhosis (0.037 instead of 0.069 a year) and with hospital treatment of advanced disease from 2018. Coverage below the reference applies from the start of prison treatment. The $\psi$ and $\phi$ runs change one fixed input and keep the main posterior, as the tornado analysis does. Each prison history has 2,000 draws with the main sampling seed, so the rows are paired with the reference.

**Table S13. Effect of transferring 500 of 1,000 appointments from F to X by prison history, prison coverage, liver-cancer assumptions and hospital care.**

<!-- S13 -->

| Assumption | Prison start | Acquisitions (pp) | Liver deaths (pp) | Γ, acquisitions (pp) | 8,000 · 25% R, both (%) | 8,000 · 75% R, both (%) | All eligible, both (%) |
| :-------------- | :-------- | :-------------------- | :------------------ | :------------------ | :--------- | :--------- | :--------- |
| Reference | 2026 | −18.8 (−25.8 to −13.9) | 6.4 (3.8–9.4) |  | 98 | 98 | 98 |
|  | 2019 | −5.5 (−11.2 to −3.4) | 5.3 (3.5–7.2) | 13.3 (9.3–15.5) | 100 | 100 | 100 |
| Prison 90% | 2026 | −23.3 (−30.4 to −17.5) | 5.6 (3.1–8.8) |  | 98 | 98 | 98 |
|  | 2019 | −8.6 (−15.4 to −5.8) | 5.2 (3.4–7.3) | 14.6 (10.2–16.5) | >99 | >99 | >99 |
| Prison 50% | 2026 | −31.7 (−38.6 to −24.4) | 3.6 (1.3–6.8) |  | 97 | 97 | 97 |
|  | 2019 | −17.9 (−25.9 to −13.4) | 4.6 (2.7–7.0) | 13.7 (9.0–15.6) | 99 | 99 | 99 |
| ψ HCC 0.88 | 2026 | −18.8 (−25.8 to −13.9) | 3.9 (2.1–6.2) |  | 25 | 25 | 68 |
|  | 2019 | −5.5 (−11.2 to −3.4) | 3.7 (2.5–5.3) | 13.3 (9.2–15.5) | 100 | 100 | 100 |
| ψ HCC 1.0 | 2026 | −18.8 (−25.8 to −13.9) | 3.6 (1.9–5.8) |  | 27 | 27 | 76 |
|  | 2019 | −5.5 (−11.2 to −3.4) | 3.6 (2.3–5.1) | 13.3 (9.2–15.5) | 100 | 100 | 100 |
| φ CC→HCC 0.5 | 2026 | −18.8 (−25.8 to −13.9) | 5.9 (3.6–8.7) |  | 90 | 90 | 98 |
|  | 2019 | −5.5 (−11.2 to −3.4) | 4.8 (3.2–6.6) | 13.3 (9.3–15.5) | 100 | 100 | 100 |
| HCC rate 0.037 | 2026 | −19.1 (−26.2 to −14.2) | 6.8 (4.1–9.9) |  | 98 | 98 | 98 |
|  | 2019 | −5.6 (−11.4 to −3.5) | 5.7 (3.9–7.9) | 13.5 (9.4–15.7) | 100 | 100 | 100 |
| Hospital care 25% | 2026 | −18.4 (−25.4 to −13.6) | 4.5 (2.6–6.8) |  | 78 | 78 | 98 |
|  | 2019 | −5.3 (−11.0 to −3.3) | 3.9 (2.6–5.4) | 13.0 (9.1–15.2) | 100 | 100 | 100 |
| Hospital care 50% | 2026 | −18.1 (−25.1 to −13.4) | 3.5 (2.0–5.4) |  | 0 | 0 | 0 |
|  | 2019 | −5.2 (−10.8 to −3.3) | 3.2 (2.1–4.4) | 12.8 (9.0–15.0) | 100 | 100 | 100 |
| Hospital care 75% | 2026 | −17.9 (−24.8 to −13.2) | 2.8 (1.5–4.5) |  | 0 | 0 | 0 |
|  | 2019 | −5.2 (−10.7 to −3.2) | 2.7 (1.8–3.8) | 12.7 (8.9–14.9) | >99 | >99 | 100 |
| Resuming 0.60 | 2026 | −12.2 (−24.8 to −5.3) | 8.8 (5.6–12.3) |  | 90 | 90 | 90 |
|  | 2019 | −4.8 (−15.2 to −1.8) | 6.5 (4.3–8.8) | 7.2 (3.0–11.8) | 98 | 98 | 98 |
| Resuming 0.85 | 2026 | −18.6 (−23.2 to −14.0) | 2.3 (1.3–3.7) |  | 100 | 100 | 100 |
|  | 2019 | −5.6 (−8.9 to −4.0) | 3.2 (2.2–4.3) | 12.9 (9.4–15.7) | 100 | 100 | 100 |
| Cessation 0.10/yr | 2026 | −12.1 (−25.9 to −4.9) | 8.5 (5.5–12.6) |  | 84 | 84 | 84 |
|  | 2019 | −4.9 (−16.0 to −1.8) | 7.1 (5.0–10.0) | 7.1 (2.7–12.2) | 96 | 96 | 96 |
| Cessation 0.05/yr | 2026 | −15.8 (−25.2 to −9.5) | 7.8 (4.9–11.2) |  | 96 | 96 | 96 |
|  | 2019 | −5.2 (−12.8 to −2.7) | 6.5 (4.5–8.8) | 10.3 (5.8–14.0) | >99 | >99 | >99 |
| Liver hazards | 2026 | −17.5 (−23.6 to −13.4) | 8.1 (5.1–11.2) |  | 99 | 99 | 99 |
|  | 2019 | −4.4 (−8.7 to −2.9) | 7.1 (4.8–9.3) | 13.1 (10.0–15.5) | 100 | 100 | 100 |
| Revised structure | 2026 | −14.8 (−24.1 to −8.1) | 9.4 (6.0–13.3) |  | 93 | 93 | 93 |
|  | 2019 | −4.6 (−11.2 to −2.3) | 8.1 (5.5–11.0) | 10.1 (5.5–13.9) | >99 | >99 | >99 |
| Wide c prior | 2026 | −21.3 (−33.4 to −13.7) | 6.4 (3.9–9.6) |  | 97 | 97 | 97 |
|  | 2019 | −6.8 (−18.5 to −3.8) | 5.3 (3.5–7.3) | 14.5 (8.7–16.4) | >99 | >99 | >99 |
| Prison stock term | 2026 | −19.3 (−25.1 to −14.1) | 4.6 (3.1–6.6) |  | 97 | 97 | 97 |
|  | 2019 | −5.7 (−10.7 to −3.8) | 4.1 (3.0–5.4) | 13.7 (8.8–15.7) | 100 | 100 | 100 |
| Weaker observation model | 2026 | −18.9 (−27.7 to −13.7) | 5.8 (3.4–8.7) |  | 97 | 97 | 97 |
|  | 2019 | −5.6 (−14.3 to −3.2) | 4.9 (3.2–6.7) | 13.4 (9.0–15.7) | 100 | 100 | 100 |
| PSA, fixed inputs | 2026 | −18.9 (−26.8 to −10.0) | 6.9 (3.5–11.3) |  | 90 | 90 | 93 |
|  | 2019 | −5.8 (−12.0 to −2.5) | 6.0 (3.5–9.0) | 13.1 (6.9–16.8) | >99 | >99 | >99 |
| Screened-share starts | 2026 | −18.7 (−25.6 to −13.8) | 6.3 (3.7–9.2) |  | 98 | 98 | 98 |
|  | 2019 | −5.5 (−11.1 to −3.5) | 5.2 (3.5–7.1) | 13.2 (9.5–15.4) | 100 | 100 | 100 |

<!-- end S13 -->

The first two numerical columns give paired differences between the 25% and 75% F allocations at 1,000 appointments, in percentage points. $\Gamma$ is the 2019 contrast minus the 2026 contrast in acquisitions. The last three columns give the percentage of draws reaching both thresholds for 8,000 appointments with 25% and 75% for F, with unused appointments reassigned (R), and for annual screening of everyone eligible. Prison 90% and 50% are annual initiation probabilities in prison. $\psi$ HCC is the relative risk of death from liver cancer after cure (main 0.34; 0.88 is the upper limit of its 95% confidence interval [@dang2020]). $\phi$ CC→HCC is the relative risk of liver cancer from compensated cirrhosis after cure (main 0.23 [@morgan2013]). Lower prison coverage enlarged the acquisition contrast in both histories but left $\Gamma$ between 13.3 and 14.6 points. The post-SVR inputs do not change acquisitions. At $\psi$ HCC 0.88, the decline in liver deaths with screening of everyone eligible fell to about the 65% threshold under simultaneous starts, so the share of draws reaching both thresholds at 8,000 appointments fell from 98% to 25% with reassignment, whatever the allocation (10% at 25% for F without reassignment), and to 68% for all eligible. Under the 2019 history every draw still reached both. With the lower cancer rate after cirrhosis the contrasts barely changed (loss in prevention 19.1 points, mortality advantage 6.8 points under a 2026 start). The hospital-care rows add an uncapped annual treatment probability of 0.5 for DC and HCC in every stratum from 2018 (`--background-care 0.5`); this value is an assumption, not an estimate. Care before 2026 lowers liver deaths early. People cured with DC or HCC stay in that stage (S2.2), with residual liver mortality $0.40\times0.130\approx0.05$ and $0.34\times0.430\approx0.15$ a year, so deaths deferred from 2018–2025 accumulate in 2026–2030. With screening of everyone eligible, liver deaths fell by 61.7% (60.7–62.1) by 2030 under a 2026 start and 71.5% (70.7–72.0) under the 2019 history, against 73.2% and 79.1% without it, and cumulative liver deaths over 2026–2030 rose by 24.6 (16.4–39.6) and 16.8 (11.2–27.3) in paired draws. Summing annual medians, liver deaths over 2018–2030 were lower with care: about 361 against 400 under a 2026 start and 285 against 311 under the 2019 history. The 2030 relative benchmark therefore penalises survival; the cumulative measure does not. With unused appointments reassigned, every allocation of 8,000 appointments reached both thresholds in every draw under the 2019 history and in none under a 2026 start; without reassignment, 75% for F reached both in 35% under the 2019 history. The allocation contrast in liver deaths roughly halved, the acquisition contrast and $\Gamma$ (12.8, 9.0–15.0) hardly moved, and the ratio of ratios was 0.94 (0.83–1.04). The 25% and 75% rows bracket the assumed 0.5 (`--background-care 0.25` and `0.75`, 2,000 paired draws each). Under the 2019 history the mortality advantage of the transfer was 3.9 (2.6–5.4) and 2.7 (1.8–3.8) points, the acquisition contrast 5.3 and 5.2 points and $\Gamma$ 13.0 and 12.7. With reassignment at least 99% and 77% of draws reached both thresholds at 5,000 appointments, and more than 99% at 8,000. Under a 2026 start, screening of everyone eligible reached both thresholds in 98% of draws at 0.25 and in none at 0.75, where liver deaths fell by 58.4% (57.5–58.8). The tornado analysis at the posterior mode gave the same pattern (`output/tornado/tornado_results.csv`).

# S7. Computational record and scope of inference

We used R and a C++ solver [@rcpp2011]. The calibrations recorded R 4.5.1 and model revision `07c66bd`, but that revision still holds the retired design (3,470 and a cancer rate of 0.014). The runs used an uncommitted working tree that was committed unchanged as `acb4c0c`; re-running two main-posterior draws at that revision reproduced the archived 2030 outcomes exactly. Run configurations now also list uncommitted files at launch. An earlier version of this analysis used model revision `001ec08` and results snapshot `b56b76f`; none of its results are reported here. Calibration inputs are stored in `data/calibration_targets.json` at the corresponding revision. Movement and liver parameters are defined in the model setup and the likelihood, equilibrium test and sampler in the calibration scripts.

For both histories the scenario driver sampled 2,000 rows without replacement from the same main posterior with seed 20261005. Each refit used 500 rows from its own posterior with the same seed. We matched the seed and draw indices, then confirmed agreement of untreated cumulative events reconstructed separately as projected events plus events averted. The complete programme grid contains 17 strategies per history. The two folders are `scenarios_2026` and `scenarios_2026_j2019` in the output directory, and the refits are in `scenarios_2026_<variant>`. The driver also ran further programme families. This report uses the reassignment family (`static_spill`, Tables S9–S10) in the main tables. The decision analysis (`output/decision_analysis`, discounting costs and events at 3%) computes one frontier over all strategies of all families and capacities, for each history, horizon and benefit. Over 2026–2050, with liver deaths averted as the benefit, every static allocation was dominated or extendedly dominated under both histories; the frontier was formed by the sequenced rule that offers 25% to F in the first year and all appointments thereafter (600 and 1,000 appointments), by the greedy rule and by unlimited screening. With infections averted as the benefit, the frontier was the sequenced rule at 600 and 1,000 appointments and the static allocation with 75% to F at 2,000 and 5,000. We retained the static allocations as the estimand because they isolate the allocation contrast, and because the greedy rule's cell values were learned on the fixed inputs and on overlapping parameter draws. Strategies whose costs and effects coincide are marked as ties, not as dominated. The chance-constrained choice is a tie within Monte Carlo error with its neighbours (probability 0.902, Monte Carlo SE 0.0066) and is not a recommendation. The 2015 distribution uses `model_prediction_2015_draws.csv` in each calibration folder. Tables S9–S12 use the 2030 draw files, with first-year eligibility and service use from the annual services summaries. Percentiles use linear interpolation at fractional index $(M-1)p$ from zero. Intervals condition on the fitted parameter vector distribution and fixed inputs. They omit uncertainty in liver progression, the effects of cure, the proportion returning to injecting, movement through prison, mortality, initiation probabilities and prices, and random variation in individual attendance and disease histories. S8 reports a probabilistic analysis that draws these fixed inputs around the main posterior without refitting. The coverage and post-SVR runs in Table S13 are in `scenarios_2026_jcov/j2019_j0xx` and `scenarios_2026_postsvr` (`logs/adv_review_20261230.sh`). The hospital-care runs at 0.25 and 0.75 (`scenarios_2026_bgcare/p025`, `p025_j2019`, `p075` and `p075_j2019`) and the refits at a fixed proportion resuming injecting (`calibration/sens_pi060` and `sens_pi085`, with projections in `scenarios_2026_pi060`, `pi060_j2019`, `pi085` and `pi085_j2019`) ran from a frozen copy made by `logs/second_round_20261231.sh`, whose manifest is `logs/frozen_20261231_second/MANIFEST.txt`. The frozen `scripts/` and `data/` trees match commit `fc9e8cf` except for `audit_response.R`, a post-processing script whose committed version reproduces all its outputs byte for byte, and one README. The reference-case runs on the refit and probabilistic posteriors (S8.4) ran in the same way from `logs/ref_case_20270101.sh`, with the manifest `logs/frozen_20270101_ref/MANIFEST.txt` recording the differences from `fc9e8cf` (none for the solver, the scenario driver or the inputs). The reviewed snapshot `baf7bf7` differs from `fc9e8cf` in the model code only in the solver's stability check (S4.4), a comment in the model setup and the provenance label of the calibration scripts. Re-running five main-posterior draws, with defaults and with cessation, hospital care and return to injecting all switched on, gave outputs identical to `fc9e8cf` in 30 of 30 comparisons (`review/technical_audit/checks/r4_bit_identity.log`). Because the solver file's checksum changed, the scenario driver now warns that the stored posteriors were fitted with a different solver file; the warning is expected and does not indicate a change in results.

Each refit has matched outcomes for the 17 programmes with 500 draws (Table S12). The technical-audit runs of 31 December 2026 (S8) ran from a frozen copy of the scripts and data whose manifest records the revision, the uncommitted changes and their MD5 hashes (`logs/audit_refits_20261231.sh`). Their run configurations record the code hashes and command. The solver options they added are off by default, and with defaults the solver reproduces the main posterior's outcomes bit for bit. Dynamic changes in eligibility, comparisons at a fixed expenditure and the timing of any switch in allocation remain unresolved. [VERIFY: Supply the archived aggregate draw files and approved data access statement with the final submission.]

# S8. Technical audit sensitivity analyses

An internal technical audit (30 December 2026) argued that several structural choices, rather than the parameter uncertainty in S3, govern the findings. We added each correction as a refitted sensitivity analysis and kept the main fit unchanged. Every refit repeated the full pipeline: posterior mode, reference sampler, 2015 predictions and projections of the 17 programmes under both prison histories with 500 draws. The analyses on the main posterior used 1,000 draws. S8.1–S8.3 use the configuration without hospital care and with unused appointments kept in their group (the stress-test configuration of the manuscript), under a 2026 prison start and the 2019 history; "main" denotes that configuration on the main posterior, not the manuscript's reference case. S8.4 instead uses the manuscript's reference case (prison treatment from 2019, hospital care at 0.5 from 2018 and unused appointments reassigned), so its Γ and attainment figures differ from those in S8.1–S8.3 and Table S12 (for example Γ 12.8 against 13.3 in the main fit). Tables S12 and S13 list them beside the earlier sensitivity analyses.

## S8.1. Structural refits

**Cessation outside prison** (`cess10`, `cess20`). In the main structure, people in D and F stop injecting only after release from prison. An entrant to D is imprisoned before death in 99.7% of cases at the posterior mode, so prison treatment reaches nearly everyone by construction. We added a hazard $\epsilon$ from D and F directly to X, with the same liver and infection state, and refitted with $\epsilon=0.10$ and $0.05$ a year. These correspond to mean careers of 10 and 20 years without arrest. The hazard moves people from D, who were never imprisoned, directly into X, the group screened after release. At the refit modes they made up 18% (`cess10`), 10% (`cess20`) and 13% (`revised`) of the inflow to X in 2015, and 8%, 4% and 5% of its chronically viraemic inflow. The viraemic share rises once prison treatment cures most people released. A programme working from release records could not reach these people, so the cessation refits slightly overstate the X arm. A later version could route them to a separate unscreened group.

**Liver hazards** (`liver`). Progression from no cirrhosis to compensated cirrhosis used 0.027 a year, the mean of the four-stage chain of Thein et al. [@thein2008]. As a single exponential from infection this places 50% of people with the genotype mix in cirrhosis after 20 years, against 16% in that meta-analysis. The refit uses the onset-equivalent rate $-\log(1-0.16)/20=0.0087$. It converts annual probabilities to hazards: progression to cancer $-\log(0.7)/5=0.0713$, death with decompensation 0.139 and death with cancer 0.562. It also removes the genotype-3 multiplier on the cancer rate, whose base is drawn from a cohort with mostly genotype 1b.

**Wide prior on the arrest ratio** (`cprior`). The posterior SD of $\log c$ was 96% of its truncated prior SD (contraction 0.04). The refit widens its prior SD from 0.5 to 1.5.

**Weaker observation model** (`disp`). Beta precision 50 instead of 100 and negative binomial size 2 instead of 5. This tests whether the population scale is a compromise set by the assumed dispersions.

**Prison stock** (`jcount`). We added a one-sided log-normal term (log SD 0.25) requiring at least 1,165 antibody-positive people in J at the 2015 equilibrium. This is the screening-period count of positive results.

**Revised structure** (`revised`). This refit combines cessation at 1/15 a year, the liver hazards, ageing out of the youngest band at 1/5 a year, background mortality at ages 75 and over in the open band (21.88 per 1,000), and the reconstructed under-20 seroprevalence (6/102).

<!-- audit-refits -->
Every refit reached equilibrium at its mode, and its eight chains converged (largest $\hat R$ 1.013, in `cess10` and `revised`; smallest bulk effective sample size 686, in `revised`). Four refits (`cess10`, `cess20`, `cprior`, `revised`) exceed the 1.01 convention, by at most 0.003. With bulk ESS of at least 686, their medians and 95% intervals are adequately estimated, but the tail percentages should be read to the nearest few points. Figures below are posterior medians with 95% intervals. Contrasts are those of Table S12: 1,000 appointments, 25% minus 75% to F, in 2030.

**Cessation.** With careers of 20 years without arrest, the fit kept the time to first imprisonment short: 91% of entrants to D were imprisoned before stopping or dying (main 99.7%), after a mean of 1.7 years injecting. The share of the community in X rose from 84% to 88%, and 2015 liver deaths fell from 41 to 38. Prison treatment alone lowered 2030 liver deaths by 22.1% with a 2026 start and by 42.6% from 2019 (main 29.1% and 50.8%). The acquisition contrast was 15.8 points (9.5–25.2) with a 2026 start and 5.2 (2.7–12.8) from 2019, so earlier prison treatment narrowed it by 10.3 points (5.8–14.0) instead of 13.3. The liver-death contrast was 7.8 points (4.9–11.2) and 6.5 points (4.5–8.8). A quarter of 8,000 appointments for F met both thresholds in 96% of projections with a 2026 start and in more than 99% from 2019. With careers of 10 years, 83% of entrants to D were imprisoned before stopping or dying, after a mean of 1.7 years injecting. The share in X rose to 91%, antibody-positive people in J fell to 320 (217–484), and 2015 liver deaths were 35.6 (23.4–54.2). Prison treatment alone lowered 2030 liver deaths by 17.6% (2026 start) and 37.0% (from 2019). The acquisition contrast was 12.1 points (4.9–25.9) and 4.9 points (1.8–16.0), so earlier prison treatment narrowed it by 7.1 points (2.7–12.2), about half the main value but still above zero. The liver-death contrast was 8.5 points (5.5–12.6) and 7.1 points (5.0–10.0). A quarter of 8,000 appointments for F met both thresholds in 83% of projections with a 2026 start and in 96% from 2019. Acquisition reductions then levelled off at 93% for every allocation of 2,000 or more appointments, so more strategies tied at the top (Spearman correlation of the 32 strategies with the main fit 0.85 for acquisitions and 0.99 for liver deaths). No pair of strategies swapped order in acquisitions by more than 0.5 points. For liver deaths, six pairs did; each was a larger allocation without reassignment (e.g. 8,000 at 50%) falling below a smaller one with reassignment. The prison-history effect therefore shrinks as careers without arrest become common, but it does not vanish at 10 years.

**Liver hazards.** Liver deaths in 2015 fell from 41.1 (27.0–64.6) to 16.5 (11.2–26.3), while the prison and community fit was unchanged. Prison treatment alone lowered 2030 liver deaths by 22.6% (2026 start) and 40.7% (from 2019). The liver-death contrast rose to 8.1 points (5.1–11.2) and 7.1 points (4.8–9.3), and the acquisition contrast was 17.5 and 4.4 points. Earlier prison treatment narrowed the acquisition contrast by 13.1 points (10.0–15.5). A quarter of 8,000 appointments for F met both thresholds in 99% (2026) and 100% (2019) of projections. Slower progression therefore lowered the 2015 reference count, and so the threshold, and left the ranking and attainment unchanged.

**Wide prior on the arrest ratio.** With a prior SD of 1.5, the posterior median of $c$ rose from 1.34 to 3.2, with posterior SD 1.01 on the log scale, 1% below its prior SD: the data do not identify $c$. The mean time injecting in D before first imprisonment fell from 1.8 to 1.2 years. The narrowing of the acquisition contrast was 14.5 points (8.7–16.4), against 13.3, and the 2026 acquisition contrast widened to 21.3 points (13.7–33.4). Rankings and attainment were unchanged (97% and more than 99%).

**Prison stock.** The one-sided term raised antibody-positive people in J from 577 to 787 (556–1,099), still below the 1,165 recorded. It did so by enlarging the whole population: the community rose to 13,578 (9,468–18,927) and modelled first arrests to 347 against 108. The narrowing was 13.7 points, and the liver-death contrasts were 4.6 and 4.1 points. The model cannot reconcile the prison count, the first-arrest count and the community estimate. Adding the count moves the compromise towards a larger population without changing the allocation findings.

**Weaker observation model.** Halving the Beta precision and lowering the negative binomial size moved the community to 11,092 and modelled first arrests to 284. The contrasts and attainment were within 1 point and 2 percentage points of the main fit. The population scale is therefore not an artefact of the assumed dispersions.

**Revised structure.** Combining these changes gave posterior predictive p-values of 0.20–0.97, a range similar to the main fit's; under the assumed observation model this is a consistency check, not a test of fit (S8.3). Of entrants to D, 88% were imprisoned before stopping or dying, after a mean of 1.7 years injecting. The share of the community in X was 87%, and antibody-positive people in J numbered 421 (278–650). Liver deaths in 2015 were 14.7 (9.5–23.1). Like the liver-hazard refit, this falls below the unverified liver-cancer death check, which the main fit met. The contact ratio between the youngest band and ages 30–39 fell from about 140 to 87 (66 in `u20_6` alone), so part of the steep gradient compensated for the older under-20 target. Prison treatment alone lowered 2030 liver deaths by 17.1% with a 2026 start and by 34.9% from 2019. The acquisition contrast was 14.8 points (8.1–24.1) with a 2026 start and 4.6 (2.3–11.2) from 2019, so earlier prison treatment narrowed it by 10.1 points (5.5–13.9). The liver-death contrast rose to 9.4 points (6.0–13.3) and 8.1 points (5.5–11.0). A quarter of 8,000 appointments for F met both thresholds in 93% of projections with a 2026 start and in more than 99% from 2019. The order of the 32 strategies was nearly unchanged (Spearman correlation with the main fit 0.91 for 2030 acquisitions, lowered by ties among allocations that remove nearly all acquisitions, and 0.99 for liver deaths). No pair swapped order in acquisitions by more than 0.5 points; in liver deaths four pairs did, each a larger allocation without reassignment falling below a smaller one with reassignment. Under the revised structure, the 2026 start leaves less margin against the thresholds than the main fit, and moving appointments to X gains more liver deaths.

Across these refits the posterior predictive p-values lay between 0.18 and 0.97 for all targets, except the first-arrest total in the prison-stock refit (0.07; `ppc_replicated.csv`).

## S8.2. Analyses on the main posterior

**Probabilistic analysis of fixed inputs.** For each of 1,000 posterior draws we drew the fixed inputs once from the distributions below and re-ran the projections under both histories. The calibrated parameters were not refitted, so draws in which the 2015 equilibrium fails are discarded (the share is reported). This analysis shows how far the fixed inputs move the projections. It does not give a joint posterior. Two of the ranges have the main value at their upper end: progression without cirrhosis to cirrhosis (0.0087–0.027) and the genotype-3 multiplier for cancer (1–1.93). The probabilistic centre therefore includes part of the liver correction of S8.1, and some of the fall in the prison-only liver-death decline (25.9% against 29.1%) comes from that shift rather than from wider uncertainty. The genotype-3 share $\rho$ was redrawn, but the cure probabilities derived from it in the model setup were held at their main values. Over $\rho$ 0.74–0.82 these would change by at most 0.018 (decompensated, without ribavirin), 0.002 (with ribavirin) and 0.0005 (no cirrhosis). Shares of projections from 1,000 draws have a Monte Carlo SE of at most 1.6 points (1.0 at 88%, 0.4 at 98%).

| Input | Main value | Distribution |
|---|---|---|
| Spontaneous clearance $\kappa$ | 0.26 | Beta, 95% range 0.22–0.29 |
| Acute duration (years) | 0.49 | Log-normal, 0.25–1 |
| Genotype 3 share $\rho$ | 0.78 | Beta, 0.74–0.82 |
| No cirrhosis → cirrhosis | 0.027 | Uniform 0.0087–0.027 |
| Cirrhosis → decompensation | 0.039 | Beta(14.6, 360.2) |
| Cirrhosis or decompensation → cancer | 0.069 | Log-normal, 0.045–0.094 |
| Genotype-3 multiplier, cancer | 1.93 | Uniform 1–1.93 |
| Genotype-3 multiplier, cirrhosis and decompensation | 1.36 | Log-normal, 1.27–1.46 |
| Post-cure progression ratios | 0.07, 0.23, 1 | Log-normal 0.03–0.20, 0.16–0.35; uniform 0.52–1 |
| Death with decompensation, cancer | 0.13, 0.43 | Beta(147, 984), Beta(117.1, 155.2) |
| Post-cure liver death ratios $\psi_{DC}$, $\psi_{HCC}$ | 0.40, 0.34 | Log-normal 0.17–0.96, 0.13–0.88, capped at 1 |
| Non-liver mortality ratio | 4.73 | Log-normal 3.47–6.45; viraemic multiplier 1.47 (1.23–1.77) |
| Release and re-arrest rates | Posterior means | One joint draw from each Stan fit |
| Share resuming injecting $\pi$ | 0.724 | Uniform 0.60–0.85 |
| Unit prices | S5.3 | Gamma(16, 16) multiplier; DAA course uniform 25–100% of list |

**Post-cure decompensation death** (`psidc1`). The source cited for $\psi_{DC}=0.40$ reports no significant association, so this run sets it to 1.

**Starts limited by screening** (`screened`). In the main mechanism each stratum's start rate applies to everyone with chronic infection in that stratum until the annual quota is used, so the quota is not tied to the people screened. This run multiplies the F and X start rates by the share of the eligible stock screened that year.

**Attendance and outreach** (`attend070`). 70% of offered appointments are used, and each X test costs a further S$50 for finding and inviting people.

**Hospital care counted** (`bgcare_p050`). This repeats the hospital-care analysis of Table S13 (probability 0.5 a year from 2018 for people with decompensation or cancer) and records the hospital courses and their cost outside the programme budget.

<!-- audit-main -->
All 1,000 draws passed the equilibrium check in every main-posterior run, including both probabilistic runs.

**Probabilistic analysis.** Varying the fixed inputs widened the liver-death results much more than the acquisition results. With prison treatment from 2026, prison treatment alone lowered liver deaths in 2030 by 25.9% (17.7–37.1) against 29.1% (28.1–30.1) with fixed inputs. A quarter of 8,000 appointments for F met both thresholds in 88% of projections, against 98%, and unlimited screening in 93%, against 98%. Under the 2019 history both still met them in more than 99% of projections. The allocation contrasts kept their sign and centre. Transferring 500 of 1,000 appointments from F to X raised acquisitions by 18.9 points (10.0–26.8) and lowered liver deaths by 6.9 points (3.5–11.3) with a 2026 start, and by 5.8 (2.5–12.0) and 6.0 (3.5–9.0) points with prison treatment from 2019. The narrowing of the acquisition contrast with earlier prison treatment was 13.1 points (6.9–16.8), against 13.3 (9.3–15.5). The post-cure liver-death ratio for cancer drove the liver-death results (Spearman correlation −0.91 with the 2030 decline under unlimited screening; `psa_input_rank_correlation.csv`). The share resuming injecting drove the allocation contrasts (−0.62 with the acquisition contrast, −0.33 with the liver-death contrast), and apart from the post-cure cancer ratio for the liver-death contrast (−0.47) no other input exceeded 0.15 in absolute value. The share resuming injecting was drawn without re-estimating the re-arrest rate conditional on it, so this analysis understates the joint effect of $\pi$, which the conditional refits address (S6).

**Post-cure decompensation death.** With $\psi_{DC}=1$, unlimited screening lowered liver deaths by 71.0% (69.7–71.2) instead of 73.2% (71.9–73.4), and the 1,000-appointment contrast fell from 6.4 to 6.0 points. A quarter of 8,000 appointments for F met both thresholds in 98% of projections.

**Starts limited by screening.** Scaling the F and X start rates by the share screened changed starts by less than 1% (a quarter of 1,000 appointments: 192 against 193 F starts in 2026–2030) and every reported contrast by at most 0.1 points. The annual cap equals the expected number of diagnoses, and even the reduced rate exhausts it within the year. The model's start counts therefore match a test-then-treat rule; only the identity and timing of the people treated differ.

**Attendance and outreach.** With 70% attendance, transferring 500 of 1,000 appointments lowered liver deaths by 4.2 points (2.5–6.5) instead of 6.4 points, and raised acquisitions by 19.2 points. A quarter of 8,000 appointments for F met both thresholds in 95% of projections. Fewer courses (1,270 against 1,365 in 2026–2030 at a quarter of 1,000) more than offset the outreach charge: undiscounted programme spending fell from S$54.5 million to S$50.8 million.

**Hospital care counted.** With hospital care for decompensation and cancer from 2018, no projection with prison treatment from 2026 met the liver-death threshold, even with unlimited screening (61.7%, 60.7–62.1). With prison treatment from 2019, every projection met both thresholds at a quarter of 8,000 appointments. Under prison treatment alone, the hospital service delivered 345 courses in 2026–2050, at a discounted S$11.0 million outside the programme budget.

## S8.3. Further checks

**Posterior predictive checks.** Replicated targets drawn from the observation model at each posterior draw gave two-sided p-values of 0.54–0.92 for the six seroprevalence targets, 0.62 for the composition of first arrests, 0.14 for their total and 0.83 for the community estimate (`ppc_replicated.csv`). These replicates use the dispersions of the likelihood (Beta precision 100, negative binomial size 5, log SD 0.245), so they test consistency with the assumed observation model and have little power against the known misfits. The main fit's 262 modelled first arrests against 108 observed still give p = 0.14. We therefore also report the ratios of modelled to observed: first arrests 2.4 (1.6–3.7) in the main fit, and antibody-positive people in prison 0.50 (0.33–0.77; 577 against 1,165), rising to 0.68 in the prison-stock refit. The prison stock enters the likelihood only in that refit and is not part of the replicated checks.

**Identifiability.** Posterior SDs were 13–82% smaller than the truncated prior SDs for the twelve contact and entry multipliers, but only 4% smaller for $\log c$. The largest posterior correlations were between the contact multipliers of adjacent ages (−0.61 for ages 30–39 and 40–49, −0.59 for 20–29 and 30–39; `identifiability_contraction.csv`).

**Contrasts relative to what remains.** Measured against the acquisitions remaining in 2030 under prison treatment alone, transferring 500 of 1,000 appointments from F to X forwent 39% (27–45) of them with a 2026 prison start and 37% (23–43) with prison treatment from 2019 (`contrast_relative.csv`). In 2030 the 2026–2050 cumulative contrasts and the distance to each WHO threshold are reported in `contrast_cumulative.csv` and `distance_to_threshold.csv`. A single-year endpoint can be non-monotone in a parameter. With $\psi_{HCC}=1$ (no benefit of cure on cancer death), the 2030 decline in liver deaths was 0.04–0.11 points larger than with 0.88 in every paired draw, plausibly because more cured people with cancer die during 2026–2029 and fewer remain to die in 2030. Cumulative deaths do not reward this depletion.

**Numerical checks.** In a closed test population the reported trapezoid incidence matched the solver's fall in susceptibles to within $2\times10^{-4}$ relative. The stability guard, non-finite stop and clipped-mass check (S4.4) did not trigger in any reported run.

## S8.4. Reference case on the refit and probabilistic posteriors

We repeated the reference case on each refit posterior (500 draws) and on the probabilistic analysis (1,000 draws, seed 20261231): prison treatment from 2019, hospital care at 0.5 from 2018, and spare appointments reassigned. Each was also repeated with a 2026 prison start. The return-to-injecting refits ($\omega$ = 0.032 and 0.10 a year) were also run in the configuration of Table S12. All 26 runs had every draw valid (`logs/ref_case_20270101.sh`; summaries in `reference_case_summary.csv` and `reference_case_attainment.csv` in `output/scenarios_2026_audit`). We report attainment as the number of draws reaching both WHO benchmarks out of $N$, with Monte Carlo SE $\sqrt{p(1-p)/N}$. This SE treats the thinned sampler rows as independent and excludes posterior uncertainty beyond the sampled rows. The minimum over allocations is the smallest of several correlated estimates and is therefore biased low, so differences of one or two MCSE between posteriors should not be read as real.

**Allocation at 1,000 appointments.** In every posterior, transferring 500 of 1,000 appointments from F to X reduced the decline in acquisitions and increased the decline in liver deaths, with both 95% intervals excluding zero. Acquisition contrasts ranged from −3.0 points (−5.4 to −2.0; $\omega$ = 0.10) to −6.5 (−18.0 to −3.6; dispersed $c$ prior), against −5.2 (−10.8 to −3.3) in the main fit and −5.6 (−11.8 to −2.5) in the probabilistic analysis. Liver-death contrasts ranged from 0.6 (0.4–0.8; $\omega$ = 0.10) to 5.3 (3.8–6.3; revised liver chain), against 3.2 (2.1–4.4) and 3.6 (2.3–5.2). Over 2026–2030 the transfer averted 3.7 (3.0–4.5) liver deaths in the main fit, 2.3 (1.9–2.8) with the liver-chain refit and 2.3 (1.4–3.0) with the revised refit. Over 2026–2050 the corresponding figures were 38.5 (28.3–51.4), 27.7 (19.4–36.7) and 26.5 (11.1–35.3). Across all refits the ranges were 1.5–4.2 and 7.3–45.8. The two refits with fewer 2015 liver deaths therefore give absolute liver-death benefits about 30% smaller than the main fit. It cost 31–49 more acquisitions over 2026–2030 and 46–99 over 2026–2050.

**Allocation at 5,000 and 8,000 appointments.** The main-fit statement that allocation changes neither decline by more than 1.5 points in 95% of projections at 5,000 appointments did not hold in seven of the 13 posteriors. Medians moved beyond 0.5 points only where more people resumed injecting, and for liver deaths in the prison-stock refit (0.9). For acquisitions the contrast was −2.3 (−6.8 to −0.5) at $\omega$ = 0.032, −3.3 (−7.2 to −0.3) at 0.10 and −2.0 (−5.0 to −0.5) with $\pi$ fixed at 0.85. For liver deaths it was 1.6 (0.1–3.7), 0.5 (0.0–0.8) and 1.9 (0.1–4.0). The 95% bounds also exceeded 1.5 points in the prison-stock refit (acquisitions −0.4, −1.9 to 0.0; liver deaths 0.9, 0.0–2.4) and, with medians within 0.5, in the liver-hazard refit (liver deaths 0.0, 0.0–2.2), the weaker-observation-model refit (liver deaths 0.2, 0.0–1.9) and the probabilistic analysis (−0.0, −2.6 to 0.0; 0.1, 0.0–3.1). In all, the bounds exceeded 1.5 points in six of the 11 refits and in the probabilistic analysis. The bounds stayed within 1.5 points in the main fit (upper liver-death bound 1.5), the two cessation refits, the $\pi$ = 0.60 refit, the dispersed $c$ prior and the revised refit. At 8,000 appointments every median was at most 0.5 points from zero; the largest was −0.50 for acquisitions at $\omega$ = 0.032. The widest bound was −3.9 for acquisitions at $\omega$ = 0.10.

**Attainment.** Acquisitions met their benchmark in at least 96% of draws with 2,000 or more appointments in every posterior. Joint attainment was limited by the 2030 liver-death benchmark. At 5,000 appointments the lowest joint attainment over allocations was 1,899 of 2,000 draws in the main fit (95.0%, MCSE 0.5). It ranged across the refits from 181 of 500 (36.2%, MCSE 2.1) with 10-year careers to 500 of 500 with return to injecting at 0.10 or $\pi$=0.85, and was 764 of 1,000 (76.4%, MCSE 1.3) in the probabilistic analysis. In the two cessation refits, the $\pi$ = 0.60 refit and the revised refit, attainment at 5,000 was the same for every allocation. There the shortfall is in the liver-death benchmark at that number of appointments, whatever the allocation. At 8,000 appointments the minimum was 469 of 500 (93.8%, MCSE 1.1) with 10-year careers, at least 98.2% in every other refit, and 955 of 1,000 (95.5%, MCSE 0.7) in the probabilistic analysis. With return to injecting, 2,000 appointments already reached both benchmarks in 87–100% of draws for every allocation; with $\pi$ = 0.85 they did so in 98–100% of draws with 25% or 50% for F and 51.2% (MCSE 2.2) with 75%. In the other refits they did so in at most 5%, and in 25.3% (MCSE 1.4) of draws in the probabilistic analysis.

**Prison history.** The difference Γ between the 2019 and 2026 acquisition contrasts at 1,000 appointments was 12.8 points (9.0–15.0) in the main fit. It was 5.8 (3.6–8.3) at $\omega$ = 0.10, 6.9 with 10-year careers, 7.0 at $\pi$ = 0.60, 9.3 at $\omega$ = 0.032 and 10.0 with 20-year careers or the revised refit. It was 12.4–14.1 in the remaining refits and 12.8 (6.8–16.5) in the probabilistic analysis. The ratio of ratios ranged from 0.90 (0.82–1.02) to 1.02 (0.91–1.06) across the 12 refits, including 0.97 (0.90–1.03) and 1.01 (0.97–1.05) for the return-to-injecting refits, and was 0.94 (0.82–1.08) in the probabilistic analysis. Every interval includes 1.

# References
