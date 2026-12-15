---
title: "S1 Supplementary Information"
subtitle: "Prison treatment and community screening for hepatitis C elimination among people who have injected drugs in Singapore"
---

**Draft for author review**

# S1. Data sources and population at risk

The analysis follows people from the time they start injecting drugs through imprisonment and release. We use PWID for people who currently inject drugs. The full population also includes people in prison and those who stopped injecting after release. We distinguish the number of people who may transmit hepatitis C virus (HCV) from the number living with consequences of earlier infection.

## S1.1. Prison stays and intervals after release

Singapore Prison Service records included 33,557 stays among 20,720 people ever held for drug consumption. Admissions occurred in 2000–2017. We joined consecutive stays without a gap and censored follow-up on 31 December 2017. Screening during December 2014 to February 2016 selected people in custody during that window. Restricting the analysis to those screened would select earlier releases followed by re-arrest. We used the full consumption cohort to estimate movement and the screened subset to inform antibody prevalence.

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

Entries are posterior means with 95% credible intervals. We used $\pi=0.724$ (0.714–0.734) as the probability of returning to injecting on release. This identifies a behavioural transition with a latent group in a model of re-arrest. The records measure subsequent custody. They do not establish whether a person resumed injecting. We held the estimated means fixed during transmission calibration.

## S1.2. Calibration observations

**Table B. Prison snapshot and calibration inputs by age in 2015.**

| Measure | Under 20 | 20–29 | 30–39 | 40–49 | 50–59 | 60+ |
|:---|---:|---:|---:|---:|---:|---:|
| Held on 31 December | 112 | 1,359 | 1,822 | 2,631 | 2,242 | 559 |
| Screened, age at year end | 102 | 1,001 | 806 | 754 | 557 | 147 |
| Screened, age at admission | 122 | 995 | 803 | 747 | 557 | 143 |
| Positive, age at admission | 15 | 191 | 241 | 361 | 296 | 61 |
| Antibody target (%) | 12.75 | 19.18 | 30.02 | 48.28 | 53.14 | 42.86 |
| Newly recorded drug use | 257 | 644 | 292 | 94 | 21 | 1 |
| First-arrest proxy | 221 | 554 | 251 | 81 | 18 | 1 |

Both age classifications count 3,367 screened people. The stored antibody proportions multiplied by the year-end denominators imply 13, 192, 242, 364, 296 and 63 positive results. These are implied counts. The archive reports positives by age at admission. The two sets of proportions differ by up to 0.5 percentage points. We used the stored proportions directly. Neither the number screened nor the total held enters the likelihood as a population target.

Let $b_i$ be the newly recorded counts in Table B. Of 1,309 people recorded in 2015, 113 had heroin and 1,014 had methamphetamine recorded as their main drug [@singstat_drug; @singstat_m891521]. We used $w=1127/1309$ at every age as a proxy for the share who inject. The first-arrest proxy is $y_i=\mathrm{round}(wb_i)$ and entry into injecting is $\beta_i=wb_i\exp(\theta_{6+i})$ per year. Drug type does not identify route of administration. Both estimates inherit uncertainty from this choice.

The final target was the estimated 11,000 PWID in a 2017 Singapore network scale-up survey (95% confidence interval 6,500–17,000) [@teo2019]. We mapped this estimate to the community injecting population at the untreated 2015 equilibrium. Constant entry and the absence of treatment through 2017 make the modelled values in the two years effectively equal.

# S2. Transmission and liver disease

## S2.1. State variables and contact process

Write $x_{skhi}(t)$ for the expected count in stratum $s$, stage $k$, infection state $h$ and age $i$, with time in years. The $4\times4\times5\times6$ entries have the following interpretation.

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

Here $q=0.0057$ is the assumed transmission probability per sharing event [@boelen2014]. Rows index exposed people. Columns index partners. The base annual contact matrix used in the analysis is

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

The last two rows share the same base pattern. Their fitted scales may differ. A study in northern Vietnam reported sharing contacts and an earlier Singapore model used age-specific mixing [@smith2018; @park2025]. We treat the displayed matrix as a fixed model input. Its exact aggregation and annualisation require source confirmation. Multiplying a row by $a>0$ and subtracting $\log a$ from its contact parameter preserves every infection hazard. Thus the likelihood identifies effective contact intensity only relative to the specified row and $q$, subject to parameter bounds.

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

The annual death hazard is $d_{khi}=m_{hi}+l_{kh}$. The background component is

$$
m_{hi}=4.73\,\mu_i\left(1+0.47\,\mathbf{1}_{\{h\in\{a,c,t\}\}}\right),
$$

where $1000\mu=(0.20,0.25,0.45,1.20,3.35,10.1386)$. We used Singapore resident mortality for 2015, weighting ages 60–74 by population for the last band [@singstat_m810141; @singstat_m810011]. The multiplier 4.73 comes from people who use drugs without HCV or HIV. The additional factor 1.47 represents excess extrahepatic mortality during viraemia [@vansanten2014; @lee2012]. Extrapolating these multipliers to every stratum assumes the same relative mortality after cessation and in custody.

For liver mortality let $L=(0,0,0.130,0.430)$ per year and $\psi=(1,1,0.40,0.34)$. Then

$$
l_{kh}=L_k\left[1-(1-\psi_k)\mathbf{1}_{\{h=r\}}\right].
$$

The reductions apply only after recovery [@lim2018; @pageaux2022; @dang2020]. Reinfection moves a person out of $r$ at their existing liver stage, restoring the unmodified stage hazard. We treat these cohort associations as fixed effects of cure. Severity differences between people with and without sustained response could affect their magnitude.

## S2.3. Liver progression and response to treatment

We represented genotype composition through weighted hazards with genotype 3 fraction $\rho=0.78$ [@zhao2019]. For each directed stage edge $k\to j$ define $p^c_{kj}=p_{kj}[1+\rho(r_{kj}-1)]$. After recovery use $p^r_{kj}=\phi_{kj}p^c_{kj}$. Table C lists every allowed edge.

**Table C. Inputs for progression by liver stage.**

| Transition | Base rate per year $p$ | Genotype 3 ratio $r$ | Recovery factor $\phi$ |
|:---|---:|---:|---:|
| NC to CC | 0.027 | 1.36 | 0 |
| CC to DC | 0.039 | 1.36 | 0.07 |
| CC to HCC | 0.014 | 1.93 | 0.23 |
| DC to HCC | 0.014 | 1.93 | 1.00 |

The inputs adapt fibrosis, cirrhosis and cancer estimates [@thein2008; @lim2018; @kanwal2014; @vandermeer2012; @morgan2013]. The analysis uses the numerical annual inputs directly as hazards. An annual transition probability $p$ would correspond to $-\log(1-p)$ under an isolated constant hazard. We assumed no further progression from NC after recovery and no reduction in DC to HCC progression. For $h=c,r$ the net stage flow is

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
\left(\widehat{\mathrm{Cov}}\{\theta_j:\lfloor n/2\rfloor\le j\le n\}
+10^{-6}D_0\right).
$$

Here the covariance index denotes the chain iteration and each sampled vector contains all 13 coordinates. We refreshed the estimate every 50 proposals during warm-up and froze it after 20,000 proposals [@haario2001]. For a symmetric proposal the acceptance probability is $\min(1,\exp[\ell(\theta')-\ell(\theta)])$, where $\ell$ is the log posterior. Out-of-bounds or unstable proposals have zero acceptance. A budget of 60,000 evaluations per chain, including initialisation, left 39,999 retained iterations each. Diagnostics use the full retained chains. Storage at ten-iteration intervals yielded 32,000 draws.

**Table E. Posterior multipliers on the natural scale and sampling diagnostics.**

<!-- parameters -->

| Multiplier | Median (95% UI) | R-hat | Bulk ESS | Tail ESS |
| :------------------------- | -------------------------------- | ------------- | --------------- | --------------- |
| Contact, under 20 | 5.621 (3.046–8.761) | 1.0019 | 3,177 | 4,258 |
| Contact, 20–29 | 0.062 (0.035–0.096) | 1.0045 | 1,945 | 2,719 |
| Contact, 30–39 | 0.041 (0.019–0.067) | 1.0053 | 1,641 | 1,490 |
| Contact, 40–49 | 0.375 (0.158–0.651) | 1.0050 | 2,106 | 2,232 |
| Contact, 50–59 | 0.573 (0.043–3.123) | 1.0030 | 2,818 | 3,807 |
| Contact, 60+ | 0.276 (0.029–1.285) | 1.0023 | 2,984 | 4,476 |
| Entry, under 20 | 1.153 (1.009–1.527) | 1.0023 | 2,968 | 4,020 |
| Entry, 20–29 | 1.148 (1.008–1.492) | 1.0022 | 2,890 | 4,224 |
| Entry, 30–39 | 1.094 (1.004–1.400) | 1.0018 | 2,689 | 3,176 |
| Entry, 40–49 | 1.085 (1.003–1.393) | 1.0043 | 2,898 | 3,426 |
| Entry, 50–59 | 1.127 (1.005–1.613) | 1.0036 | 3,051 | 3,543 |
| Entry, 60+ | 1.490 (1.018–4.047) | 1.0035 | 2,314 | 3,074 |
| First arrest ratio | 2.709 (1.536–5.230) | 1.0029 | 2,822 | 4,344 |

<!-- /parameters -->

Intervals transform the log-scale quantiles by exponentiation. ESS denotes effective sample size. The maximum rank-normalised split $\widehat R$ was 1.0053. Minimum bulk and tail ESS were 1,641 and 1,490, respectively [@vehtari2021]. The Monte Carlo standard error of the mean was at most 0.027 posterior standard deviations. Acceptance ranged from 11.6% to 13.2%, below the prespecified diagnostic flag of 15%. Relative Frobenius changes in the proposal covariance at the final updates ranged from 0.003 to 0.012.

![Trace plots of the retained samples for 13 log parameters in eight chains.](output/calibration/mcmc_reference/mcmc_traceplots.png){width=77%}

**Fig A. Sampling histories for the calibrated parameters.** Parameters 1–6 multiply contact rows, 7–12 multiply entry by age and 13 relates first arrest to re-arrest. The traces use log scales.

For a simulation-based check, we generated eight synthetic datasets from prior draws that passed the stability check and sampled the corresponding observation distributions [@talts2018]. Each refit used one chain with 45,000 evaluations and 15,000 warm-up proposals. The 95% intervals covered 99 of 104 parameter values and the 90% intervals covered 93. Parameters within a dataset are dependent. Eight datasets give limited information on the calibration of any single parameter.

## S3.4. Baseline estimates

**Table F. People in each stratum and viraemic infections in 2015.**

<!-- population -->

| Population | People | Viraemic HCV |
| :------------------------------- | ------------------------------------ | --------------------------------- |
| D | 1000 (511–1767) | 67 (22–170) |
| J | 8768 (8000–10110) | 2414 (2067–2860) |
| F | 6303 (5736–7296) | 2300 (1959–2755) |
| X | 43510 (39167–50744) | 5892 (4856–7216) |
| Current PWID (D+F) | 7332 (6513–8610) | 2373 (2026–2832) |
| Ever-PWID (D+J+F+X) | 59599 (53968–69269) | 10676 (8953–12867) |

<!-- /population -->

Medians and 95% uncertainty intervals (UIs) use 4,000 stored draws. Marginal medians need not sum to the median of a total. The survey midpoint exceeds the upper limit for D plus F, although the two uncertainty intervals overlap. Increasing the scale of entry would raise predicted first arrests as well as community numbers. Lowering the first-arrest multiplier increases time in D and allows more people to age into older bands before arrest.


# S4. Screening, treatment and numerical integration

## S4.1. Converting appointments to treatment capacity

At the start of year $y$ let $E_s=U_s+A_s+B_s+R_s$ in stratum $s\in\{F,X\}$. Excluding people already on treatment prevents a current course from generating another appointment. For annual capacity $Q$ and fraction $f$ allocated to F, the quotas are $Q_F=fQ$ and $Q_X=(1-f)Q$. Screening everyone sets both quotas to infinity. Define $S_s=\min(E_s,Q_s)$ and let $B_s^*$ count chronic infections eligible by stage. The expected numbers of RNA tests, RNA-positive results, chronic infections identified and available starts are

$$
\left(RNA_s,\,RNA_s^+,\,H_s,\,K_s\right)=
\frac{S_s}{E_s}\left(A_s+B_s+R_s,\, A_s+B_s,\, B_s,\,\eta B_s^*\right).
$$

All four quantities equal zero for $E_s=0$. Linkage $\eta$ is 1 in the main analysis. These expectations assume uniform sampling within a stratum and perfect test classification. People who recovered may test antibody positive again. The model does not carry a queue of named individuals. New chronic infections and people released during the year can compete for the same pool of treatment starts.

For example, F had a median 6,318 eligible people, including 2,134 with chronic infection in 2026. Using these medians, 2,000 screens would identify approximately $2000(2134/6318)=676$ chronic infections. In X the corresponding calculation gives $2000(5894/43683)=270$. The reported median starts of 673 and 270 come from applying capacity and treatment dynamics within each draw.

## S4.2. Treatment clocks

For a constant annual start hazard $h$, the probability of starting within a year in the absence of competing events is $1-e^{-h}$. The annual hazards once treatment opens are $h_J=-\log(0.00005)$ and $h_F=h_X=-\log(0.01)$. D has no initiation. Conditional on other constant first-exit hazards summing to $b$, the probability of starting before exit and time $t$ is $h(1-e^{-(h+b)t})/(h+b)$. This distinction matters for short stays in prison.

Let $Z_s(t)$ accumulate treatment starts from the beginning of each year. In a treated stage set $\mathcal K$,

$$
\dot Z_s(t)=\sum_{k,i}\tau_{sk}(t)x_{skci}(t),\qquad
\tau_{sk}(t)=h_s\mathbf{1}_{\{k\in\mathcal K\}}\mathbf{1}_{\{Z_s(t)<K_s\}}.
$$

Prison treatment has $K_J=\infty$. Before a programme opens its hazard is zero. Annual resets set $Z_s=0$ and recompute capacities without interrupting treatment. The completion flux is $\sum_{k,i}x_{skti}/\iota_2$ and the cure flux replaces each summand by $\alpha_k x_{skti}/\iota_2$. A person may start in J and complete treatment in F. Treatment failure returns a person to chronic infection and permits another course.

## S4.3. Why allocating more tests to X can leave infections unchanged

**Proposition.** Consider two programmes beginning from the same state with identical external inputs, prison treatment, F quotas, linkage and treatment eligibility. Allow their X quotas to differ arbitrarily by year. Their continuous-model infection counts are equal over every common time interval.

**Proof.** Partition the state into $v=(x_D,x_J,x_F,Z_F)$ and $w=(x_X,Z_X)$. The fourth column of $M_i$ vanishes. The infectious fractions and susceptible counts entering incidence depend only on D and F. The F capacity depends on $v$ at the annual reset, with no transfer of unused X capacity. Between resets the equations therefore have the triangular form

$$
\dot v=G_y(v;K_F),\qquad \dot w=H_y(v,w;K_X).
$$

Uniqueness gives the same $v$ until F capacity is exhausted. The two F counters reach the same limit at the same time, after which the same zero initiation rule applies. An X exhaustion leaves $G_y$ unchanged. Induction over annual resets gives identical $v$ at every later time. The incidence functional in S5 depends only on $v$, which proves the claim.

In the saved results, 1,000 screens split equally and 2,000 screens with 25% for F both assign 500 screens to F. Both reduce new infections by 62.4% in 2030. The extra 1,000 tests in X increase the median mortality reduction from 24.9% to 28.7%. The proposition makes no claim about the sign of the change in annual deaths. Return from X to injecting, contact with X in the force of infection or a shared treatment budget would invalidate the argument.

## S4.4. Time stepping and capacity events

We integrated the non-ageing equations by classical fourth-order Runge–Kutta with day length $\Delta=1/365$ years. For state derivative $f$ and event flux $b$ the same four intermediate states $x_j$ update both state and cumulative events. With weights $\omega=(1,2,2,1)/6$, a substep of length $h$ gives

$$
x^+=x+h\sum_{j=1}^4\omega_j f(x_j),\qquad
Z^+=Z+h\sum_{j=1}^4\omega_j b(x_j).
$$

The event vector includes starts, completions, cures and advanced-stage starts by stratum. If the tentative step exceeds a finite capacity by more than $10^{-9}$, the solver bisects the step 42 times for each crossing and takes the earliest event. It then disables initiation in each exhausted group and integrates the remainder. It clips negative counts to zero at the daily boundary and applies the separate update $x\leftarrow(I+\Delta\mathcal A)x$ using the same pre-ageing vector for every age. The ageing matrix has nonnegative entries and column sums one. This first-order split update limits the accuracy of the full scheme despite fourth-order integration within steps. Small numerical differences can arise when X events subdivide a day.

# S5. Outcome and cost definitions

## S5.1. Annual and cumulative outcomes

Let $I_y$ count all new infections and $D_y^{L}$ all liver deaths during calendar interval $\mathcal T_y$. The integrals are

$$
I_y=\int_{\mathcal T_y}\sum_i\gamma_i(t)(U_i(t)+R_i(t))\,dt,\qquad
D_y^L=\int_{\mathcal T_y}\sum_{s,k,h,i}l_{kh}x_{skhi}(t)\,dt.
$$

The $R_i$ term counts reinfections. For a secondary HCV mortality endpoint, we add the excess non-liver deaths during viraemia, integrating $4.73(0.47)\sum_i\mu_i\sum_{s,k}\sum_{h\in\{a,c,t\}}x_{skhi}$ over the same year. We used the daily trapezoidal rule for annual outcomes and prison entry flows. The 2015 denominator equals one year at the equilibrium snapshot rate.

For endpoint $Y$, strategy $a$ and posterior draw $m$, let $r^Y_{am}=1-Y_{2030,am}/Y_{2015,m}$. Applying the WHO relative benchmarks [@who2021interim; @who2023validation], the estimated joint probability is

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

Let $A_y^*$ and $R_y^*$ denote total antibody and RNA tests, $T_y$ all starts and $T_y^+$ advanced-stage starts receiving ribavirin in the relevant sensitivity analysis. The discounted programme cost in Singapore dollars is

$$
C_H=\sum_{y=2026}^{H}
\frac{25.31A_y^*+307R_y^*+(25+40405.2984)T_y+2209.20T_y^+}
{1.03^{y-2026}}.
$$

The consultation and antibody prices are clinic charges and the RNA price is a laboratory charge [@nhg_dsc; @parkway_rna]. We used US$2,577 per week for 12 weeks and S$1.3066 per US dollar, giving S$40,405.30 per course [@wong2019; @sgd_rate]. The published abstract reports US$32,325 per course versus US$30,924 from the weekly calculation. We retained the latter. Ribavirin assumes 420 tablets at S$5.26 each [@sgmeds_ribavirin]. We carried the prices forward without inflation adjustment. A uniform price multiplier scales every budget and cost difference proportionally.

Costs accrue at initiation even when treatment ends in a different setting. We excluded costs before 2026, follow-up, outreach, navigation and downstream liver care. Health totals in the tables are undiscounted. For cost per event averted only, we divided the discounted cost difference by the corresponding event difference discounted at 3%, suppressing ratios below one discounted event averted.

# S6. Main analysis

The same 2,000 valid posterior draws were used for all strategies. The reference history holds entry at the 2015 level and starts both services in 2026. F denotes people injecting after release. The remaining appointments go to X. The row labelled Everyone covers all eligible people in F and X each year.

**Table G. Annual reductions in 2030 and cumulative programme cost through 2030.**

<!-- endpoints -->

| Screens / F share | Infection fall (%) | Death fall (%) | P80 (%) | Cost |
| :--------------------- | --------------------------- | --------------------------- | ------------- | ------------ |
| Prison only | 51.5 (40.6–57.3) | 22.1 (21.2–23.0) | 0.00 | 211.6 |
| 600 / 25% | 54.9 (44.0–60.4) | 24.2 (23.2–25.1) | 0.00 | 223.6 |
| 600 / 50% | 58.2 (47.4–63.6) | 23.8 (22.9–24.8) | 0.00 | 221.1 |
| 600 / 75% | 61.4 (50.7–66.6) | 23.5 (22.5–24.5) | 0.00 | 218.6 |
| 1,000 / 25% | 57.1 (46.3–62.5) | 25.5 (24.4–26.5) | 0.00 | 231.2 |
| 1,000 / 50% | 62.4 (51.9–67.6) | 24.9 (23.9–25.9) | 0.00 | 227.0 |
| 1,000 / 75% | 67.2 (57.0–72.1) | 24.3 (23.3–25.4) | 0.00 | 222.4 |
| 2,000 / 25% | 62.4 (51.9–67.6) | 28.7 (27.4–29.8) | 0.00 | 249.4 |
| 2,000 / 50% | 71.7 (62.0–76.3) | 27.5 (26.3–28.6) | 0.00 | 240.6 |
| 2,000 / 75% | 79.3 (71.0–83.4) | 26.1 (25.0–27.3) | 38.20 | 230.2 |
| 5,000 / 25% | 75.7 (66.6–80.0) | 37.1 (35.0–38.7) | 2.65 | 296.0 |
| 5,000 / 50% | 90.0 (84.2–92.9) | 34.1 (32.3–35.5) | 99.50 | 272.9 |
| 5,000 / 75% | 96.7 (93.7–98.2) | 30.2 (28.8–31.5) | 100.00 | 244.3 |
| 8,000 / 25% | 85.4 (78.3–88.9) | 44.0 (41.4–45.9) | 94.75 | 332.7 |
| 8,000 / 50% | 97.4 (94.8–98.6) | 39.4 (37.3–41.0) | 100.00 | 297.5 |
| 8,000 / 75% | 99.7 (98.5–99.9) | 33.2 (31.7–34.5) | 100.00 | 255.8 |
| Everyone | 99.8 (98.7–99.9) | 71.4 (71.3–71.6) | 100.00 | 484.1 |

<!-- /endpoints -->

Values are percentage reductions from 2015 with 95% UIs. P80 is the percentage of draws reaching the incidence benchmark. Only Everyone reached the mortality benchmark or both benchmarks in any draw, doing so in all draws. Cost is total discounted spending in millions of Singapore dollars.

Including excess extrahepatic deaths during viraemia changed the estimated mortality reduction to 25.8% (95% UI 24.4–27.3) for prison treatment alone. With 8,000 screens and 25% or 75% to F, the corresponding reductions were 51.6% (48.4–54.0) and 39.2% (37.0–41.2). Screening everyone reduced this broader measure by 80.6% (80.0–81.3). Table G uses liver deaths alone throughout.

**Table H. Community testing and treatment during 2026–2030.**

<!-- cascade -->

| Screens / F share | Screened | RNA tests | Chronic | Starts | Completed | Cured |
| :-------------------- | -------------- | ------------- | ------------- | ----------- | ----------------- | ------------ |
| 600 / 25% | 3,000 | 753 | 429 | 429 | 826 | 788 |
| 600 / 50% | 3,000 | 917 | 485 | 485 | 861 | 823 |
| 600 / 75% | 3,000 | 1,078 | 533 | 533 | 888 | 851 |
| 1,000 / 25% | 5,000 | 1,254 | 705 | 705 | 1,085 | 1,032 |
| 1,000 / 50% | 5,000 | 1,522 | 788 | 788 | 1,135 | 1,084 |
| 1,000 / 75% | 5,000 | 1,784 | 847 | 847 | 1,162 | 1,113 |
| 2,000 / 25% | 10,000 | 2,502 | 1,359 | 1,359 | 1,699 | 1,613 |
| 2,000 / 50% | 10,000 | 3,019 | 1,474 | 1,474 | 1,757 | 1,676 |
| 2,000 / 75% | 10,000 | 3,512 | 1,506 | 1,506 | 1,737 | 1,662 |
| 5,000 / 25% | 25,000 | 6,210 | 3,043 | 3,043 | 3,278 | 3,104 |
| 5,000 / 50% | 25,000 | 7,377 | 3,064 | 3,064 | 3,200 | 3,043 |
| 5,000 / 75% | 25,000 | 8,446 | 2,743 | 2,743 | 2,820 | 2,689 |
| 8,000 / 25% | 40,000 | 9,873 | 4,367 | 4,367 | 4,519 | 4,273 |
| 8,000 / 50% | 40,000 | 11,592 | 4,157 | 4,157 | 4,205 | 3,988 |
| 8,000 / 75% | 40,000 | 13,126 | 3,414 | 3,414 | 3,428 | 3,259 |
| Everyone | 250,744 | 55,075 | 8,637 | 8,637 | 8,585 | 7,990 |

<!-- /cascade -->

Entries are medians of five-year totals in F and X. RNA tests include people with prior clearance. Chronic infections identified can include repeat diagnoses. Starts use annual capacity. Completions and cures are assigned to the stratum at the time of the event, allowing courses begun in prison to finish in the community.

**Table I. Additional benefit and cost of community screening over prison treatment alone, 2026–2050.**

<!-- long -->

| Screens / F share | Infections averted | Deaths averted | Extra cost |
| :------------------- | --------------------------- | ------------------------ | ------------------------------ |
| 600 / 25% | 276 (205–430) | 134 (110–160) | 21.6 (17.3–26.1) |
| 600 / 50% | 519 (386–819) | 101 (83–120) | 9.4 (5.0–12.6) |
| 600 / 75% | 736 (546–1,166) | 65 (54–77) | −2.6 (−8.6 to 0.1) |
| 1,000 / 25% | 442 (328–694) | 214 (176–255) | 34.2 (27.3–41.3) |
| 1,000 / 50% | 802 (595–1,271) | 163 (134–193) | 15.6 (8.4–20.6) |
| 1,000 / 75% | 1,098 (816–1,740) | 104 (87–123) | −2.9 (−12.3 to 1.3) |
| 2,000 / 25% | 802 (595–1,271) | 388 (319–461) | 60.6 (48.3–73.1) |
| 2,000 / 50% | 1,345 (1,004–2,124) | 299 (247–355) | 30.6 (17.1–39.6) |
| 2,000 / 75% | 1,732 (1,300–2,719) | 192 (159–226) | 0.0 (−16.0 to 6.7) |
| 5,000 / 25% | 1,554 (1,163–2,453) | 740 (612–884) | 111.8 (89.1–135.4) |
| 5,000 / 50% | 2,233 (1,697–3,462) | 603 (500–716) | 68.8 (44.4–86.3) |
| 5,000 / 75% | 2,617 (1,996–3,964) | 395 (327–467) | 20.1 (−4.5 to 31.8) |
| 8,000 / 25% | 2,015 (1,523–3,142) | 947 (782–1,138) | 140.7 (111.9–170.8) |
| 8,000 / 50% | 2,671 (2,040–4,035) | 802 (664–957) | 97.7 (67.8–120.4) |
| 8,000 / 75% | 2,975 (2,261–4,452) | 546 (454–648) | 43.7 (14.3–59.0) |
| Everyone | 3,010 (2,270–4,545) | 1,433 (1,176–1,788) | 274.1 (224.9–338.8) |

<!-- /long -->

Each difference is paired within draws. Parentheses give 95% UIs. Costs are additional discounted programme spending in millions of Singapore dollars. A negative value indicates a saving within this budget. A UI including zero allows for both higher and lower spending.

The two 8,000-screen strategies at the extremes of allocation illustrate the importance of the comparator. Allocating 75% to F averts almost as many additional infections through 2050 as screening everyone. It averts fewer than half as many additional liver deaths. In both comparisons prison treatment already accounts for a median 9,892 infections (8,279–11,843) and 1,651 liver deaths (1,397–1,983) averted relative to no treatment.

# S7. Choosing a strategy under different priorities

We compared 17 strategies over 2026–2030, 2026–2040 and 2026–2050. A separate comparison treated four prison initiation probabilities as choices, giving 68 combinations. For a fixed budget we maximised median benefit among strategies within that budget. For the efficiency frontier, after excluding more costly strategies with no greater benefit, we compared slopes $\Delta C/\Delta Y$ in order of increasing benefit. Removing intermediate points until slopes increase gives the lower convex envelope [@cantor1994]. Intermediate combinations on a line need not be attainable by one programme in a transmission model.

The multicriteria analysis used three benefits (infections averted, deaths averted and joint target attainment) and two costs (programme budget and courses initiated). For criterion $j$ and strategy $a$, define $z_{aj}=(x_{aj}-\min_b x_{bj})/(\max_b x_{bj}-\min_b x_{bj})$ over the entire choice set. Replace $z$ by $1-z$ for costs. Set constant columns to one. A strategy remains eligible if no other strategy is at least as good in all five criteria and strictly better in one.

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
| 8,000 / 75% | 1 | 0.565 | 7,752 | 99.25 | 16.6 |
| 5,000 / 75% | 2 | 0.559 | 7,220 | 0.75 | 18.3 |
| Everyone | 3 | 0.551 | 11,419 | 0.00 | 47.5 |
| 2,000 / 75% | 4 | 0.524 | 6,795 | 0.00 | 15.2 |
| 8,000 / 50% | 5 | 0.509 | 9,243 | 0.00 | 0.9 |
| 5,000 / 50% | 6 | 0.501 | 8,651 | 0.00 | 0.0 |
| 1,000 / 75% | 7 | 0.493 | 6,802 | 0.00 | 1.5 |
| 8,000 / 25% | 8 | 0.428 | 10,387 | 0.00 | 0.0 |

<!-- /ranking -->

Ranks and scores use equal weights. Draws and weights report percentages ranked first when varying posterior parameters and criterion weights, respectively. Weight changes use the summary outcomes. The percentages for weights therefore describe sensitivity to priorities, independently of posterior uncertainty.

Allocating 75% of 8,000 screens to F ranked first in 1,985 of 2,000 posterior draws under equal weights. With varying weights it ranked first in about 17% of weight vectors. Screening everyone ranked first in about 48%. Doubling the weight on cost or treatment courses favoured 5,000 screens with 75% to F. In the 68-strategy set the highest prison initiation probability combined with screening everyone ranked first through 2050. Rankings depend on which alternatives define the ranges as well as the values assigned to the outcomes.

# S8. Sensitivity analyses

**Table K. Changes in the 2030 projections under alternative assumptions.**

<!-- sensitivity -->

| Assumption | Prison only | F 25% | F 75% | Everyone | No. |
| :------------------------ | ----------------- | ----------------- | ----------------- | ----------------- | -------- |
| Main | 51.5 / 22.1 | 85.4 / 44.0 | 99.7 / 33.2 | 99.8 / 71.4 | 5 |
| Prison from 2019 | 85.0 / 40.8 | 96.0 / 56.1 | 99.9 / 47.2 | 99.9 / 76.4 | 15 |
| Prison 0% | 0.0 / −0.1 | 42.7 / 29.6 | 88.0 / 24.5 | 89.5 / 65.4 | 1 |
| Prison 50% | 23.9 / 14.0 | 69.0 / 39.5 | 97.7 / 30.8 | 98.2 / 70.3 | 3 |
| Prison 90% | 41.8 / 19.7 | 80.8 / 42.9 | 99.4 / 32.6 | 99.6 / 71.3 | 5 |
| Linkage 60% | 51.5 / 22.1 | 75.0 / 36.6 | 96.2 / 30.0 | 97.0 / 68.9 | 3 |
| Linkage 80% | 51.5 / 22.1 | 80.7 / 40.5 | 98.9 / 31.7 | 99.2 / 71.0 | 5 |
| NC and CC only | 50.2 / 18.3 | 83.1 / 34.5 | 97.4 / 27.8 | 97.5 / 59.4 | 5 |
| No ribavirin | 51.5 / 22.1 | 85.3 / 43.5 | 99.7 / 33.1 | 99.8 / 72.0 | 5 |
| With ribavirin | 51.6 / 22.2 | 85.6 / 46.1 | 99.7 / 34.1 | 99.8 / 71.0 | 5 |
| Varying entry | 56.0 / 22.2 | 88.5 / 44.4 | 99.8 / 33.4 | 99.8 / 71.5 | 6 |
| Genotype 3 at 10% | 51.2 / 19.7 | 85.4 / 44.2 | 99.7 / 31.5 | 99.8 / 71.1 | 5 |
| Genotype 3 at 50% | 51.4 / 21.2 | 85.4 / 44.1 | 99.7 / 32.5 | 99.8 / 71.3 | 5 |

<!-- /sensitivity -->

Each pair gives the median percentage reduction in infections followed by the median percentage reduction in liver deaths. The two F columns use 8,000 screens per year. A negative reduction indicates a small increase relative to the approximate equilibrium. The last column counts capped strategies reaching the 80% incidence benchmark at the median. No capped strategy reached the mortality benchmark at the median in these comparisons.

## S8.1. Timing and coverage in prison

![The effects of alternative prison initiation probabilities on incidence and mortality for every screening strategy.](output/scenarios_2026_jcov/jcov_heatmap.png){width=98%}

**Fig B. Projected reductions in 2030 by prison treatment probability.** Each column changes the annual initiation probability in prison before competing events. At zero, the first row represents no treatment. The two panels use the same community programmes.

Moving the start of prison treatment back to 2019 changes the number entering community screening with chronic infection in 2026. With the earlier start, prison treatment alone reached the incidence benchmark and screening everyone reduced mortality by 76.4%. With prison initiation set to zero, screening everyone reduced mortality by 65.4%, just above the benchmark. These are alternative treatment histories. Neither estimates the number actually treated in Singapore.

## S8.2. Linkage and clinical eligibility

Reducing linkage to 80% or 60% multiplies annual start capacity by 0.8 or 0.6. With 8,000 screens and 25% to F, additional liver deaths averted through 2050 fell from 947 to 850 and 723, respectively. Everyone remains eligible for subsequent screening while off treatment. Persistent barriers affecting the same people each year would reduce the scope for repeat offers to recover missed diagnoses.

Restricting initiation to NC and CC in J, F and X removed the mortality target from reach even under annual screening for everyone. The incidence benchmark still selected the same five capped strategies. Assigning a common response to DC and HCC, first without and then with ribavirin, changed the reduction in annual deaths at 8,000 screens and 25% to F from 43.5% to 46.1%. With screening for everyone the annual reductions were 72.0% and 71.0%. Over 2026–2050 the corresponding cumulative deaths averted relative to no treatment were 3,084 and 3,091. An intervention that extends survival can shift deaths into a later year, so a single year's ranking can differ from the cumulative ranking.

## S8.3. Entry and genotype composition

The varying-entry analysis multiplied each fitted $\beta_i$ by the ratio of the annual administrative count to its 2015 value from 2016 through 2025, then held the 2025 level constant. Six capped strategies reached the incidence benchmark. We separately replaced $\rho=0.78$ with 0.10 or 0.50 and updated progression and response as in Table D. The five capped strategies reaching the incidence benchmark remained the same. These scenarios keep the calibrated parameter draws fixed.

## S8.4. Uncertainty in fixed inputs

We varied 27 inputs or linked groups of inputs one at a time at the approximate posterior mode. A change in $q$ without refitting the contact scales tests the sensitivity of the assumed transmission intensity. The same perturbation with recalibration could yield smaller changes because of the product $qe^{\theta_i}$ in S2.

![Effects of low and high parameter values on 2030 infection and mortality reductions.](output/tornado/tornado.png){width=98%}

**Fig C. One-way sensitivity analysis.** Panels compare prison treatment alone and 8,000 screens with 25% allocated to F. Bars show the effects of changing one input to its lower and upper values. The reference fit here is a single parameter vector. Table G summarises the posterior distribution.

At the upper transmission probability of 0.0105 the incidence reduction fell to 57.6% with 8,000 screens and 25% for F. Increasing the residual liver mortality ratio after cure in DC from 0.40 to 0.96 reduced the mortality benefit of screening everyone to 59.4%. This is a separate mechanism from denying treatment in advanced disease, even though the two mortality reductions coincide after rounding.

**Table L. Ranges used for one-way sensitivity analysis.**

<!-- ranges -->

| Fixed input | Base | Low | High |
| :---------------------------------------------- | ------------------ | ------------------ | ------------------ |
| Transmission probability q | 0.0057 | 0.0032 | 0.0105 |
| Spontaneous clearance | 0.26 | 0.22 | 0.29 |
| Acute duration (years) | 0.4932 | 0.25 | 1 |
| GT3 share | 0.78 | 0.74 | 0.82 |
| NC to CC | 0.027 | 0.02543 | 0.02857 |
| CC to DC | 0.039 | 0.02183 | 0.06072 |
| CC/DC to HCC | 0.014 | 0.00155 | 0.03875 |
| GT3 RR, cirrhosis | 1.36 | 1.27 | 1.46 |
| GT3 RR, HCC | 1.93 | 1.71 | 2.17 |
| Post-SVR RR, CC to DC | 0.07 | 0.03 | 0.2 |
| Post-SVR RR, CC to HCC | 0.23 | 0.16 | 0.35 |
| Post-SVR RR, DC to HCC | 1 | 0.52 | 1 |
| Liver mortality, DC | 0.13 | 0.111 | 0.1502 |
| Liver mortality, HCC | 0.43 | 0.3719 | 0.4892 |
| Post-SVR mortality RR, DC | 0.4 | 0.17 | 0.96 |
| Post-SVR mortality RR, HCC | 0.34 | 0.13 | 0.88 |
| PWID SMR | 4.73 | 3.47 | 6.45 |
| Extrahepatic HR, viraemic | 6.953 | 5.818 | 8.372 |
| SVR GT3, NC/CC | 0.9787 | 0.9725 | 0.9834 |
| SVR other GT, NC/CC | 0.9787 | 0.9778 | 0.9794 |
| SVR GT3, DC (RBV-free) | 0.549 | 0.2994 | 0.8142 |
| SVR other GT, DC (RBV-free) | 0.549 | 0.5314 | 0.5622 |
| SVR GT3, HCC (RBV+) | 0.8818 | 0.757 | 0.9676 |
| SVR other GT, HCC (RBV+) | 0.8818 | 0.8708 | 0.8884 |
| Release rates | Table A | Table A | Table A |
| Re-arrest rates | Table A | Table A | Table A |
| Return to injecting after release | 0.724 | 0.7136 | 0.7344 |

<!-- /ranges -->

Values for linked inputs move together. Treatment-response rows give the resulting composite probabilities. The viraemic mortality row reports the combined multiplier. The genotype row gives the fraction before updating response probabilities. The standardised mortality ratio row gives the non-viraemic multiplier before multiplication by 1.47. Prior uncertainty in these fixed inputs is outside the intervals reported in Tables G–I.

# S9. Computational record

The model uses R and C++ via Rcpp [@rcpp2011]. The calibration used seed 20261101 and the scenario sample used seed 20261005. The prison models use Stan. Aggregate tables accompany the model separately from the restricted records. The manuscript and supplement use the archived scenario summaries and figures. Preparation of the drafts included the Scientific Agent Skills writing workflow [@kassis2026]. Author review of the data provenance and interpretation remains pending.

# References
