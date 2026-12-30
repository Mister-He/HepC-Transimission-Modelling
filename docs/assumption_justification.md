# Justification of assumptions and parameters

Written 23 Dec 2026 in answer to the request to "justify all assumptions we made and the
parameters we used" and to replace sources from settings that do not compare with Singapore.
Values are those in `scripts/model/setup.R`, `scripts/model/genotype.R`,
`scripts/calibration/likelihood.R`, `data/calibration_targets.json` and
`data/scenario_policy_config.json` on this date. Citation keys refer to `docs/references.bib`.
Where a source or derivation is not in the repository, the row says so; nothing here should be
read as verified beyond what the row states.

## 1. How to read the tables

Each row gives the value, its source, where and when the source was measured, why it does or does
not transfer to Singapore, a verdict, and how its uncertainty reaches the results.

| Verdict | Meaning |
|---|---|
| **SG** | Measured in Singapore (official statistics or Singapore records). |
| **Comparable** | Measured elsewhere, in a setting close enough in income, health system, drug market or population that we would expect a similar value. |
| **Biological** | A property of the virus, the disease or the drug that we expect to be similar across settings; the source setting matters little. |
| **Weak** | No Singapore or comparable source, an undocumented derivation, or an assumption. Flagged in section 4. |

Uncertainty coverage: **calibrated** (one of the 13 fitted parameters, in the posterior);
**variant** (a recalibrated alternative in `calibration_targets.json`, or a scenario flag);
**tornado** (one-way range in `scripts/tornado.R`, fit held fixed); **not covered**.

## 2. Parameters and assumptions by area

### 2.1 Population and entry

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| New drug abusers by age (base of `beta`) | 257, 644, 292, 94, 21, 1 (total 1,309) | CNB via SingStat [@singstat_drug] | Singapore, 2015 | Singapore count. Records main drug, not route | SG | Entry scales calibrated; observed 2016–2025 series as variant (`--inflow observed`) |
| Main drug mix used to weight the injecting share | 1,014 methamphetamine, 113 heroin, 156 cannabis, 13 nimetazepam, 13 others | SingStat M891521 [@singstat_m891521] | Singapore, 2015 | Singapore count | SG | Not covered |
| Share of new drug abusers who inject (entry and first-arrest proxy) | 8.22% at every age (107.6/1,309) | Hong Kong CRDA 65th report, Table 3d, drug-specific share who injected the drug [@crda2015], weighted by the Singapore mix above; `data/pwid_share_hk2015.csv` | Hong Kong, 2015 | Author decision 2026-12-23. High-income Asian city; a central registry of reported drug abusers similar to CNB records; same year; standardised to Singapore's methamphetamine-heavy mix. HK all-drug 22.6% (Table 1e) would overstate because HK's mix is heroin-heavy. Not age-specific; counts injection of the named drug only; covers all reported users, not only new ones; ecstasy and NPS (8 people) assumed not injected | Comparable | Variants `share_cambodia` (3.2/7.1/12.5% by age, [@cambodia_pwud2018]) and `share_kajang` (7.34%, [@aldarraji_kajang]); entry scales calibrated (≥ 1) |
| Cambodia 2012–13 share (former main value) | 13/410, 56/788, 46/369 | [@cambodia_pwud2018] | Cambodia, 2012–13 | Rejected for the main analysis on 2026-12-23: low-income country, peer-recruited community survey, different drug market | Weak (kept as variant) | Variant `share_cambodia` |
| Entry into D = scale × share × new abusers, scale ≥ 1 | Scales `exp(theta7–12)` in [1, 100] | Author decision; `likelihood.R` | — | New arrests are a lower bound on people starting to inject (not everyone who injects is arrested in the year they start) | Weak (assumption) | Calibrated; lower bound may bind (reported by `active_bounds()`) |
| Entry constant at the 2015 level in every year | 2015 counts before 2015 and to 2050 | Model assumption | — | Needed for the 2015 equilibrium; Singapore new abuser counts have varied since 2015 | Weak | Variant `--inflow observed` (2016–2025 CNB series, 2025 held) |
| Age entry: new injectors enter D in their current age group | — | Model structure | — | Ages of first arrest used as ages of entry | Weak | Not covered |
| Initial seed `y0` (`tot`, `pos` by age) | 145…544 susceptibles; 26…241 acute | Earlier PWID totals in `setup.R` | — | Only seeds the 150-year burn-in; the 2015 state is the equilibrium the burn-in reaches, so the seed should not matter if that equilibrium is unique | Model device | Equilibrium check on the last 5 years of every run |

### 2.2 Calibration targets, likelihood and priors

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| Prison anti-HCV seroprevalence by age (target for J) | 12.7, 19.2, 30.0, 48.3, 53.1, 42.9% | Singapore Prison Service screening, Dec 2014–Feb 2016 (3,367 screened) | Singapore, 2015 | Singapore data. Covers everyone held for drug consumption, not only injectors; screening coverage ranges from 91% (<20) to 25% (50–59); stored values differ from current processing by up to 0.5 points | SG | Beta likelihood; target noise in SBC |
| Seroprevalence precision φ | 100 | Assumption (`beta_precision`) | — | Not derived from the screening counts, which would give a much larger precision; a deliberate down-weighting | Weak | Not covered |
| Community PWID | 11,000 (95% CI 6,500–17,000) vs model D + F + X | Teo et al., NSUM [@teo2019] | Singapore, 2017 | Author decision 2026-12-23. Singapore estimate. Applied to everyone in the community who has injected (D + F + X) because the source does not say current or ever injecting | SG (definition weak) | Log-normal, log SD 0.2453 from the CI; variant `quaye3470` (3,470, 95% CI 1,540–7,830, NSUM 2019, [@quaye2023], log SD 0.41485) |
| First arrests by age | 21, 53, 24, 8, 2, 0 (total 108) | CNB 2015 new abusers × 8.22%, rounded | Singapore × Hong Kong share | Proxy: new drug abusers who inject, not first imprisonments of injectors | Weak (proxy) | Multinomial composition + negative binomial total |
| Negative binomial size for the first-arrest total | 5 (CV ≥ 0.45) | Assumption, 22 Dec 2026 | — | Lets the total inform scale while tolerating the gap between the proxy and model D → J flow | Weak | Variant `total_unfitted` (composition only) |
| Burden check: chronic viraemic PWID | 3,855 | Chaillon et al. [@chaillon2021] | Singapore, 2019 (model-derived) | Model output of another study, all ever-PWID | Weak (unverified) | Predictive check only; variant `burden` (log SD 0.5) |
| Burden check: HCV-attributable HCC deaths | 35–60 a year | Derived from registry totals and attributable fractions | Singapore | Not checked against source tables | Weak (unverified) | Predictive check only |
| Contact-scale bounds and prior | scale in [0.01, 1000]; log-scale Normal(0, 1.5) | `likelihood.R` | — | Broad; 95% prior range of a scale 0.05–19 | Model device | Calibrated |
| Entry-scale bounds and prior | scale in [1, 100]; half-normal log-scale SD 2.5 | `likelihood.R`, widened 2026-12-21 | — | Wide so the community target, not the prior, sets the entry scale | Model device | Calibrated |
| First-arrest multiplier `c_first` | c in [0.5, 100]; log-scale Normal(0, 0.5) | Author decision; λ1 = c × λ3 | — | First arrest assumed at least half as fast as re-arrest, with the same age pattern; records contain only arrested people, so c is weakly identified | Weak | Calibrated (posterior close to prior) |
| Equilibrium in 2015 | 150 model years, constant parameters | Model assumption | — | Ignores past trends in injecting and harm reduction | Weak | Not covered |

### 2.3 Prison and release

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| Release rate λ2 by age | 0.462, 0.636, 0.454, 0.337, 0.325, 0.394 /yr | Stan fit to SPS records (`update_rate_params.R`) | Singapore, admissions 2000–2017 | Singapore records; all drug-consumption detainees, not only injectors | SG | Tornado (95% posterior interval) |
| Re-arrest rate λ3 by age | 0.548, 0.478, 0.469, 0.471, 0.384, 0.265 /yr | Same | Same | Same | SG | Tornado (95% interval) |
| Share of released who return to injecting `pi_recid` | 0.724 | SPS fit: share ever re-arrested | Singapore | Assumes everyone eventually re-arrested resumed injecting and nobody else did | SG (mapping weak) | Tornado (95% interval) |
| Relapse X → F `relapse_rate` | 0 (main) | Assumption: permanent cessation | — | SPS pilot MLE 0.032/yr cannot separate relapse from continued injecting with low arrest hazard | Weak | Variants `relapse032`, `relapse10`, recalibrated |
| First arrest λ1 = c × λ3 | — | See `c_first` | — | — | Weak | Calibrated |
| Prison rates constant over time and equal across HCV states | — | Model assumption | — | No evidence that HCV status changes arrest or release | Weak | Not covered |
| No transmission in J or X | — | Model assumption | — | Singapore prisons have no needle exchange; injecting in custody assumed negligible; X has stopped injecting | Weak | Not covered (relapse variants move people back to F) |

### 2.4 Transmission

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| Transmission probability per sharing event `q` | 0.0057 | Boelen et al. [@boelen2014] | Australian prisons (HITS-p cohort) | Per-event probability is mostly biological. **Only identified jointly with the calibrated contact multipliers**: the model fits q × contact rate, so q changes the scale of the fitted contact multipliers, not the fitted force of infection | Biological | Tornado 0.0032–0.0105 (fit not refitted; some runs lose equilibrium) |
| Base needle-sharing contact matrix `C_contact` | 6 × 6 matrix × 4 (rows 5–6 split) | Smith et al., northern Vietnam [@smith2018] | Thai Nguyen trial baseline, 2009; 1,139 men, 2,070 partnerships | Author decision 2026-12-23: kept. Only the within-row relative pattern matters, because each row is rescaled by a calibrated multiplier. Age-assortative sharing is found wherever it has been measured: Baltimore STEP 2005–07, 50.1% of partnerships within the same 10-year band, own-group preference about 0.28 [@smith2018baltimore]; San Francisco [@page2019]. No Singapore or Hong Kong age-of-partner data exist | Comparable (pattern only) | Row multipliers calibrated; pattern not covered |
| Matrix re-binning to <20 … 60+, factor 4, split of 50+ into 50–59 and 60+ | — | Not documented in the repository | — | Source reports 5-year bins in a figure only; men only; few partners above 50, so older cells are sparse | Weak | Not covered |
| Mixing depends only on age; same for D and F | — | Model assumption | — | No data on sharing by prison history; high-risk networks not modelled | Weak | Not covered |
| Reinfection at the same rate as first infection | r → a uses the same force as u → a | Model assumption | — | Conservative; no Singapore data | Weak | Not covered |
| Infectiousness ends at treatment start | `t` not infectious | Model assumption (`equations.tex`) | — | DAAs suppress viraemia within weeks | Biological | Not covered |

### 2.5 Natural history

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| Spontaneous clearance `kappa` | 0.26 | Micallef et al., systematic review [@micallef2006] | Mostly Western cohorts, to 2005 | Biological; similar across settings | Biological | Tornado 0.22–0.29 |
| Acute duration `iota1` | 180 days | Fasano 2024 review [@fasano2024] | Review | Biological | Biological | Tornado 0.25–1 year [@grebely2014] |
| Genotype 3 share `rho` | 0.78 | Zhao et al. [@zhao2019] | Singapore ex-substance users | Singapore data in a comparable population | SG | Tornado 0.74–0.82; scenario genotype sensitivity (10% / 50%) |
| NC → CC `p_NC_CC` | 0.027 /yr | Thein et al. meta-analysis [@thein2008] | Global, to 2007 | Fibrosis progression is broadly biological. The collapse of Thein's stage-specific rates into one NC → CC rate is not shown in the repository | Biological (derivation weak) | Tornado ±1.96 × 0.0008 |
| CC → DC `p_CC_DC` | 0.039 /yr | Cited as Lim 2018 [@lim2018]; underlying value Fattovich 1997, 5-year 18% [@fattovich1997] | Europe, 1997 | Kept (author decision 2026-12-23). Lim 2018 is a Pakistan model that reused this European cohort; the value is European. Decompensation is largely biological. Annual probability 1 − 0.82^(1/5) used as a hazard | Comparable (Western cohort) | Tornado Beta(14.6, 360.2) 95% interval |
| CC → HCC and DC → HCC `p_CC_HCC`, `p_DC_HCC` (other genotype) | 0.069 /yr = 1 − 0.7^(1/5) | Fattovich 2004 review: 5-year HCC incidence 30% in Japan vs 17% in the West [@fattovich2004] | Japanese cohorts | Changed 2026-12-23 from 0.014 (Fattovich 1997 Italy via Lim 2018, 7% at 5 years). East Asian HCC risk in HCV cirrhosis is higher than in the West; 0.014 was low even against untreated Western cohorts (3.9%/yr [@sangiovanni2006]; 3.4–4.8%/yr [@alazawi2010]). Caveat: the model multiplies by the GT3 RR 1.93 for 78%, so the effective rate is about 0.12/yr, above all the cohorts quoted | Comparable | Tornado Beta(28.3, 381.8): 0.045 (Ikeda 1993, 21.5% at 5 years [@ikeda1993]) to 0.094 (above Yoshida 1999, 7.9%/yr untreated F4 [@yoshida1999]) |
| GT3 relative risk, cirrhosis `r3_NC_CC`, `r3_CC_DC` | 1.36 (1.27–1.46) | Derived from Kanwal et al. [@kanwal2014] by prevalence-weighted geometric averaging (`Hepc_modelling_technical_details.pdf`) | US veterans | Genotype effect is biological | Biological | Tornado 1.27–1.46 |
| GT3 relative risk, HCC `r3_CC_HCC`, `r3_DC_HCC` | 1.93 (1.71–2.17) | Same | Same | Same; see the caveat on the effective HCC rate | Biological | Tornado 1.71–2.17 |
| Post-SVR RR, CC → DC `phi_CC_DC` | 0.07 | van der Meer et al. [@vandermeer2012] | Europe and Canada, interferon era | Effect of cure is biological | Biological | Tornado 0.03–0.20 |
| Post-SVR RR, CC → HCC `phi_CC_HCC` | 0.23 | Morgan et al. meta-analysis [@morgan2013] | International | Biological | Biological | Tornado 0.16–0.35 |
| Post-SVR RR, DC → HCC `phi_DC_HCC` | 1.00 (no reduction) | Assumption | — | Conservative; Pageaux 2022 reports HR 0.52 | Weak | Tornado 0.52–1.00 |
| Post-SVR progression terms retained | as in `equations.tex` | Model structure | — | — | Model device | — |

### 2.6 Treatment

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| Treatment duration `iota2` | 84 days | 12-week sofosbuvir–velpatasvir course; cited as WHO (2026) in `setup.R` (no BibTeX key) | — | Regimen property | Biological | Not covered |
| SVR, GT3, NC/CC, RBV-free (`a3NC`) | 0.976 | EASL 2020 [@pawlotsky2020] | Trial data | Drug efficacy | Biological | Tornado 0.968–0.982 |
| SVR, other GT, NC/CC (`aoNC`) | 0.988 | Same | Same | Same | Biological | Tornado 0.984–0.991 |
| SVR, GT3, DC, RBV-free (`a3DCm`) | 0.45 | EASL 2020; Xiao 2025 meta-analysis [@xiao2025] | Trials, small GT3 DC numbers | Drug efficacy; few GT3 DC patients | Biological (imprecise) | Tornado 0.13–0.79 |
| SVR, other GT, DC, RBV-free (`aoDCm`) | 0.90 | Same | Same | Same | Biological | Tornado 0.82–0.96 |
| SVR, GT3, DC with RBV (`a3DCp`) | 0.87 | Same | Same | Same | Biological | Tornado 0.71–0.98 |
| SVR, other GT, DC with RBV (`aoDCp`) | 0.92 | Same | Same | Same | Biological | Tornado 0.87–0.95 |
| Composites `alpha_NC`, `alpha_DC_pos`, `alpha_DC_neg` | 0.9787, 0.8818, 0.5490 | ρ-weighted (`genotype.R`) | — | Follow the inputs above | — | Move with ρ and each SVR in the tornado |
| SVR in HCC `alpha_HCC` | 0.8818 (= DC with RBV) | Assumption: no dedicated trial data | — | — | Weak | Tornado via `a3DCp`, `aoDCp` |
| Regimen by stage | DC without RBV (0.549), HCC with RBV (0.882); only RBV-free drug costed | Author decision 2026-11-25 | — | Internally inconsistent by design (HCC efficacy with RBV, no RBV cost) | Weak | Variant `--regimen norbv|rbv` |
| Treatment initiation `tau` | 0 at baseline | Scenario-defined | — | — | Model device | Scenarios |

### 2.7 Mortality

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| Background mortality `mu` by age | 0.20, 0.25, 0.45, 1.20, 3.35, 10.14 per 1,000 | SingStat age-specific death rates; 60+ weighted over 60–74 with SingStat M810141/M810011 populations [@singstat_m810141; @singstat_m810011] | Singapore, 2015 | Singapore data. 75+ left out (author decision 2026-11-03): PWID aged 60+ assumed mostly under 75 | SG | Not covered |
| Non-liver SMR `smr_nonviraemic` | 4.73 (3.47–6.45) | van Santen et al. [@vansanten2014], HCV-/HIV- people who use drugs | Amsterdam, 1985–2012 | Kept (author decision 2026-12-23). The only published SMR stratified by HCV/HIV status, which matches a model that adds liver deaths and the viraemic excess separately. Asian all-cause SMRs include liver and HIV deaths and would double-count: Taiwan OAT cohort 7.8 [@chang2017]; global pooled 10.0, East Asia 9.89 [@larney2020]. No Singapore SMR is published. Taiwan 7.8 is a conservative upper bound | Comparable (structure-matched) | Tornado 3.47–6.45 |
| Extrahepatic HR for viraemic people | 1.47 (1.23–1.77); `smr_viraemic` = 4.73 × 1.47 | Lee et al., REVEAL [@lee2012] | Taiwan, community cohort | Comparable East Asian setting. Not every cohort finds this excess [@piselli2021] | Comparable | Tornado 1.23–1.77 |
| Excess mortality in DC `mu_DC` | 0.13 /yr | Cited as Lim 2018 [@lim2018]; underlying Planas 2004, 5-year survival 50.8% [@planas2004] | Spain | Kept (author decision 2026-12-23). European cohort; survival after decompensation depends on care access, which is good in Singapore. Annual probability 1 − 0.508^(1/5) used as a hazard | Comparable (Western cohort) | Tornado Beta(147, 984) 95% interval |
| Excess mortality in HCC `mu_HCC` | 0.43 /yr | Cited as Lim 2018 [@lim2018]; consistent with Hong Kong Cancer Registry first-year excess death 2010–21 (relative survival 57.2% at 1 year) [@hkcr_liver] | European cohorts; checked against Hong Kong | Kept (author decision 2026-12-23). The Hong Kong check comes from a comparable Asian system. Probability used as a hazard (the hazard equivalent of 57.2% survival would be 0.56) | Comparable | Tornado Beta(117.1, 155.2) 95% interval |
| Post-SVR liver-death HR, DC `psi_DC` | 0.40 (0.17–0.96) | Pageaux et al., HEPATHER [@pageaux2022] | France | Effect of cure on liver death; largely biological | Biological | Tornado 0.17–0.96 |
| Post-SVR liver-death HR, HCC `psi_HCC` | 0.34 (0.13–0.88) | Dang et al. [@dang2020] | East Asia and the US | Includes East Asian centres | Comparable | Tornado 0.13–0.88 |
| X survival same as other PWID | — | Model assumption | — | People who stopped injecting probably die less; no data | Weak | Not covered |
| Liver deaths only in DC and HCC | — | Model structure | — | WHO outcome; extrahepatic excess reported separately | Model device | — |

### 2.8 Costs

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| Antibody test | S$25.31 | NHG DSC clinic charges [@nhg_dsc] | Singapore, checked 2026-12-15 | Singapore public charge, not payer cost | SG | Price multiplier 0.5 / 1.5 |
| RNA test | S$307 | Parkway Laboratories send-out price list [@parkway_rna] | Singapore, 2025 | Private-lab price; public cost may be lower | SG | Price multiplier |
| Consultation per treatment start | S$25 | Assumption; DSC lists S$27 | Singapore | Small effect | Weak | Price multiplier |
| Sofosbuvir–velpatasvir | US$2,577/week × 12 × 1.3066 = S$40,405 | Wong et al. Singapore economic evaluation [@wong2019]; SGD rate [@sgd_rate] | Singapore, 2019 price, 2025 exchange rate | Singapore study, but the price is old and may not match current tender prices; abstract reports US$32,325 per course | SG (dated) | Price multiplier 0.5 / 1.5 |
| Ribavirin course | S$2,209.2 (420 × S$5.26) | Online retail listing [@sgmeds_ribavirin] | Singapore, 2026 | Retail listing, currency unconfirmed; used only in the `rbv` regimen sensitivity | Weak | Regimen variant only |
| Price basis | 2026 SGD, flat nominal, not inflated | `scenario_policy_config.json` | — | Charges, not payer costs; excludes follow-up, test of cure, liver care, savings | Weak | Price multiplier |
| Discount rate | 3% a year to 2026, events and costs | Convention | — | Standard rate in economic evaluation | Model device | Not covered |
| Money-mode budgets `money_budget_sgd` | S$6.0–80.1 million a year | F + X spend of S{K}_F50 from the 22 Dec 2026 run | — | Computed before the target revision; to be recomputed after recalibration | Weak | Budget mode is itself a sensitivity |

### 2.9 Scenarios and structure

| Parameter / assumption | Value | Source | Setting, year | Why it transfers (or not) | Verdict | Uncertainty |
|---|---|---|---|---|---|---|
| Policy start, horizon | 2026; to 2050 (2100 check) | Design | — | Liver deaths lag infection | Model device | `--end-year 2100` |
| Prison treatment history | None before 2026 | No observed prison DAA history | Singapore | Unknown when and at what coverage prison treatment began | Weak | `--j-start-year 2019`; coverage 0 / 0.5 / 0.9 |
| Prison annual start probability | 0.99995 | Assumption | — | Close to the maximum the model allows | Weak | Coverage variants |
| F/X annual start probability once linked | 0.99 | Assumption | — | Near-complete start within capacity | Weak | Linkage 80% / 60% |
| Linkage and completion | 100% within capacity | Assumption | — | Ideal cascade; Singapore halfway-house pilot shows losses [@hsiang2022] | Weak | `--linkage 0.8 / 0.6`; completion not varied |
| Test capacities | 600, 1,000, 2,000, 5,000, 8,000 a year | 600 set with reference to a public programme (which programme is not recorded in the repository); others illustrative | Singapore | Not announced policy | Weak | Grid itself |
| Static F shares; two-phase grid; greedy λ | 25/50/75%; s1 0.75 or 1.0 for 1/2/3/5 years then 0.1 or 0.25; λ 1, 2, 5, 10, ∞ | Design | — | Pre-specified, not responsive to data | Model device | Grid itself |
| Greedy cell values | 100 training draws, out of sample, pulse of 100 tests | `cell_values.R` | — | Model-based; a programme would need observed yields | Model device | `--greedy-value lagged` |
| Screening yield proportional to the HCV states of the cell; repeat screening allowed; D never screened | — | Model structure | — | Aggregate approximation | Weak | Not covered |
| WHO targets | −80% infections, −65% liver deaths in 2030 vs modelled 2015; P ≥ 0.9 (0.8) | WHO [@who2022strategy; @who2021interim] | — | Measured against the model, not observed counts | Model device | Chance-constraint threshold |
| Uncertainty intervals | 13 calibrated parameters only (2,000 MCMC draws) | Design | — | Structural, price, uptake and fixed-input uncertainty excluded; intervals too narrow | Weak | Tornado, variants |
| Deterministic model | — | Model structure | — | No chance variation | Model device | — |

## 3. Changed on 2026-12-23

Changed:
1. **Community PWID target.** Main: Teo et al. 2019 (NSUM 2017) 11,000 (95% CI 6,500–17,000) on
   D + F + X [@teo2019]. Quaye 2023 (3,470, 2019) becomes variant `quaye3470` [@quaye2023].
2. **Injecting share among new drug abusers.** Cambodia 2012–13 rejected as non-comparable. Main:
   Hong Kong CRDA 2015, Table 3d, drug-specific shares weighted by Singapore's 2015 main-drug mix,
   8.22% at all ages [@crda2015; @singstat_m891521]. Variants `share_cambodia` and `share_kajang`.
3. **CC → HCC and DC → HCC.** 0.014 (Italy, via Lim 2018) replaced by 0.069 from Japanese cohorts
   [@fattovich2004], range 0.045–0.094 [@ikeda1993; @yoshida1999], Beta(28.3, 381.8).

Kept, with justification:
4. **Contact matrix** from northern Vietnam [@smith2018]: only its within-row pattern is used,
   age-assortative sharing is general [@smith2018baltimore; @page2019], and no Singapore or Hong
   Kong data exist.
5. **Non-liver SMR 4.73** [@vansanten2014]: the only HCV/HIV-stratified estimate; Asian all-cause
   SMRs (Taiwan 7.8 [@chang2017], East Asia 9.89 [@larney2020]) would double-count liver deaths.

Also kept: CC → DC 0.039 [@fattovich1997], DC excess mortality 0.13 [@planas2004] and HCC excess
mortality 0.43 [@hkcr_liver], cited through Lim 2018 but from European cohorts.

## 4. Still weak or open

- **D + F + X mapping of an NSUM estimate.** Teo 2019 and Quaye 2023 do not say whether they count
  current or ever injectors; mapping either to D + F + X is a choice.
- **Injecting share.** HK Table 3d counts injection of the named drug among all reported users,
  not injection of any drug among new users; it is flat across ages.
- **Contact matrix.** Re-binning to the model's age groups, the factor of 4 and the split of 50+ are
  not documented in the repository; the source is all-male; older cells are sparse.
- **Effective HCC rate.** With the GT3 RR, about 0.12/yr, above every untreated cohort quoted; the
  GT3 RR may double-count East Asian risk.
- **p_NC_CC derivation** from Thein 2008 is not shown in the repository.
- **Probability used as hazard** for CC → DC, CC/DC → HCC, μ_DC and μ_HCC (largest gap for μ_HCC:
  0.43 vs 0.56).
- **Burden numbers** (Chaillon 3,855; 35–60 HCC deaths a year) are unverified.
- **Ribavirin retail price** and its currency; consultation fee S$25 vs listed S$27; SOF/VEL price
  from a 2019 study.
- **Money-mode budgets** come from the pre-revision run and must be recomputed.
- **Assumptions without data:** seroprevalence precision φ = 100, negative binomial size 5, c ≥ 0.5,
  entry scale ≥ 1, `phi_DC_HCC` = 1, `alpha_HCC` = DC-with-RBV value, X survival equal to other PWID,
  no transmission in prison, prison treatment history, start probabilities 0.99995 and 0.99,
  perfect linkage.
- **iota2** is cited as WHO (2026) in `setup.R` with no bibliography entry.
- **Stale text elsewhere.** `docs/AGENTS.md`, `docs/limitations_assumptions.md` and
  `docs/summary_assumptions.md` still describe Quaye 3,470 and the Cambodia share as the main
  analysis on this date.
