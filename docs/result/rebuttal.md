# Referee report on prison treatment and community hepatitis C screening in Singapore

**Recommendation — Reject in its present form. Invite resubmission after reanalysis.**

The question matters. A service rewarded for finding infections and starting treatment might neglect people who stopped injecting years ago and still face serious liver disease. The manuscript makes this tension easy to understand. It has yet to demonstrate how large the trade-off is in Singapore, whether the proposed groups can be identified at booking, or whether a service could deliver the projected benefit.

I would retain the paper's central comparison. I would reject a recommendation to adopt a particular allocation, a claim about Singapore's current distance from elimination, or the implication that annual screening of everyone is necessary. There are defects in the construction of the calibration data and in the use of published probabilities. These require more than a new limitations paragraph.

Locations below refer to the reviewed [manuscript](Manuscript.md) (M) and [supplement](Supplementary%20Information.md) (S) at revision `283dc6c`, including the local working files available for review. Each numbered objection needs a response with either a changed analysis and its location or a reasoned defence with evidence.

## The result readers should see first

The paper gives separate medians for two programmes and makes the reader subtract them. The programmes use the same **appointment ceiling**. They do not have equal costs. Here is the comparison I would put in the paper, subject to the corrections below.

**What changes when 4,000 of 8,000 annual appointments move from people who still inject after release to people who have stopped?** The share for people still injecting falls from 75% to 25%. Both scenarios assume prison treatment first opens in 2026.

| Outcome | Change through 2030 | Change through 2050 |
|---|---:|---:|
| Cumulative new infections, including reinfections | 804 more (637–1,030) | 945 more (724–1,328) |
| Cumulative liver deaths | 43 fewer (35–53) | 401 fewer (327–494) |
| Discounted programme spending | S$77.3 million more (64.4–91.5) | S$98.3 million more (80.4–120.9) |

I matched `S8000_F25` and `S8000_F75` by seed and draw in `output/scenarios_2026/scenario_cumulative_draws.csv` and subtracted the latter from the former within each of 2,000 pairs, starting in 2026. The table shows medians and central 95% intervals. Health events are undiscounted. These are additional summaries of the saved results. Subtracting the two displayed Table I medians would give 960 additional infections through 2050, for example, instead of the paired estimate of 945.

For **2030 alone**, the reallocation decreases the percentage reduction in infections by 14.2 percentage points (10.8–20.9) and increases the reduction in deaths by 10.8 points (9.4–11.9). Both directions hold in all 2,000 paired draws of the main model. This is compelling evidence of a trade-off **conditional on this model**. The stability of its direction across plausible alternative behavioural models remains unknown.

The policy question is whether a service should accept more infections and pay more to avert additional deaths, and whether a third way of finding people with advanced disease would improve both outcomes. The paper spends more space reporting which strategies cross arbitrary cut-offs than helping a reader make that choice.

## Major objections that require reanalysis

### 1. The calibration target cannot be reproduced from the described cohort

**M83–87, M115, S48–64, Table B.** The explanation about a discrepancy of at most 0.5 percentage points compares two different age definitions. It misses a larger problem. I repeated the cleaning and aggregation locally without writing records. The current script reproduces the archived admission-age counts. Regrouping the same screened snapshot by year-end age gives the following audit.

| Measure | Under 20 | 20–29 | 30–39 | 40–49 | 50–59 | 60+ | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| Screened at year-end age | 102 | 1,001 | 806 | 754 | 557 | 147 | 3,367 |
| Positives implied by stored targets × those denominators | 13 | 192 | 242 | 364 | 296 | 63 | 1,170 |
| Current composite positive indicator at year-end age | 6 | 195 | 237 | 366 | 296 | 65 | 1,165 |
| Reactive or borderline-reactive screen alone at year-end age | 6 | 189 | 236 | 366 | 294 | 65 | 1,156 |

Age regrouping alone preserves the total number positive. It cannot explain 1,170 versus 1,165. In the youngest band the stored target is 12.75% versus 5.88% on either current year-end definition, a difference of 6.86 percentage points before rounding. The target denominators are inferred, so this finding establishes a provenance failure, not which historical definition was correct.

The code at `scripts/model/preprocess.R` lines 22–32, 92–112 and 153–170 counts `HEPC_IND` in the admission-age numerator. It can classify someone as positive through diagnostic history even after a non-reactive screen. The database extends beyond 2015. The manuscript calls the observation antibody prevalence. Screening over a 15-month window, status at admission and serostatus at a December snapshot are distinct measurements. Selection also varies markedly by age, with 102/112 screened under 20 versus 557/2,242 at 50–59.

**Required response.** Recover the dated extraction and code behind `data/calibration_targets.json`. Define the assay, borderline rule, date, age clock, eligibility, deduplication and handling of later diagnoses. Publish a reproducible aggregate numerator and denominator for every target. Compare screen-only and justified composite definitions at a common age and date, examine selection, refit, and show the change in the young contact multiplier and in both headline contrasts. Do not silently replace one undocumented target with another.

### 2. The stated censoring rule is false for the release fit

**S14–44, Table A.** The paper says follow-up was censored on 31 December 2017. In `preprocess.R` lines 114–124 only a *missing* release date invokes that cutoff. Any recorded release is an event. The current cleaned data have **2,236 stays with recorded end dates beyond the cutoff**, contributing about **779 additional person-years** beyond it. Of 33,557 stays the code counts 28,402 release events. Applying the stated cutoff to the same stays would remove those 2,236 events. The post-release tail calculation uses yet another restriction, requiring release before the cutoff.

This does not establish whether those late dates were observed releases, scheduled releases or another administrative date. The distinction changes the likelihood. The exposure includes the release day, while the subsequent gap uses the difference between dates. Check the day convention at both ends. The cohort filter retains all stays of anyone ever held for consumption, so the description of 8,725 people as being held **for** consumption on that date also needs an episode-level check.

**Required response.** Obtain the field definition and ascertainment end date. Reconstruct release and post-release risk sets, document censoring and event counts separately, and refit the two survival models where affected. Repeated stays contribute dependent observations. Compare uncertainty with a person-level bootstrap or frailty model. Propagate the revised estimates through calibration and scenarios. The algebra of both Stan likelihoods is reasonable for the assumed risk sets. The evidence supplied to them is the problem.

### 3. The behavioural distinction driving the result is imposed at release

**M62, M83, M186–198, S22–44 and S342–354.** A mixture model estimates membership in a class susceptible to return to custody. That quantity differs from observed resumption of injecting and from the probability of re-arrest before death. Nevertheless, 72.4% are assigned to immediate ongoing injecting and the remainder to permanent cessation. Nobody stops before first imprisonment, nobody in F stops except through prison, and nobody in X returns. Prison transmission and direct care for D are both zero.

The proof in S4.3 is correct. Holding F quotas fixed, X cannot feed back into the transmitting population. The identical 62.4% reductions for two programmes with 500 F slots are an excellent software check. They provide no independent evidence about the transmission effects of screening people who currently report cessation. The proof also establishes neither monotonicity in F quota nor a mortality advantage for X. Those are numerical results worth reporting.

**Required response.** Separate current injecting status from the risk of return to custody. At minimum compare models allowing cessation outside prison, resumption after cessation and imperfect classification at booking. Refit the altered structures to comparable observations. Test access for people never imprisoned and some residual risk in custody. Show where the sign or magnitude of the paired contrast changes. Explain how a clinic could identify these groups prospectively without knowing who will remain abstinent. State what happens to people who decline to disclose injecting.

### 4. The population that produces most of the mortality benefit is weakly constrained

**M85, M115–123, M190, S62–64 and Table F.** X contains a median 43,510 of 59,599 people in 2015. No calibration target measures X, its distribution of liver disease or its survival. At equilibrium, summing over X removes all internal flows. Its inflow is the fraction of releases assigned to cessation and its only exit is death. Its size therefore depends heavily on the assumed duration of life after cessation. The fit to the prison stock cannot validate this accumulation.

The [2017 pilot survey reported by Teo et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6902061/) supports 11,000 and a **credible** interval of 6,500–17,000. The authors have to justify mapping the survey category to current community injecting. The [larger Singapore network survey conducted in 2019](https://pubmed.ncbi.nlm.nih.gov/36919979/) estimated **3,470** (95% credible interval 1,540–7,830) from 2,802 respondents. Its [discussion](https://doi.org/10.1002/jia2.25973) explicitly compares the pilot and potential undercounting in custody. A different sampling mode and overlapping intervals preclude inferring a real decline from the two estimates. Omitting the second estimate leaves a major uncertainty unexplored.

**Required response.** Give the survey question, recall period, contact definition and prison coverage. Compare fits under each defensible population mapping. Seek independent checks on viraemia, disease stage and mortality by age and time since release. Test shorter and longer survival after cessation, a less restrictive oldest age band, and a declining epidemic. Show how each changes the size of X, the fraction reachable with 6,000 appointments and the number of preventable deaths. Explain the discrepancy with [Chaillon et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8174139/) using comparable populations and years. Their 148 incident cases in 2019 are also a model estimate.

### 5. The mortality model uses annual probabilities as continuous hazards

**S119–154, Tables C and L, `scripts/model/setup.R` lines 84–143.** [Lim et al., supplementary Table S2 and its conversion footnote](https://academic.oup.com/ije/article/47/2/550/4788359) list 0.027, 0.039, 0.014, 0.13 and 0.43 as transition probabilities and explicitly convert probabilities to instantaneous rates. The current model inserts these numbers directly into an ODE. S148 acknowledges the issue for progression but leaves the much larger mortality discrepancy unresolved.

| Source annual probability | Implemented hazard per year | Implied annual probability in isolation | Equivalent isolated hazard per year |
|---|---:|---:|---:|
| DC death 0.13 | 0.13 | 0.1219 | 0.1393 |
| HCC death 0.43 | 0.43 | 0.3495 | 0.5621 |

The HCC discrepancy is about eight percentage points. These isolated calculations use `1 − exp(−h)` and `−log(1 − p)`. They diagnose the scale of the issue. If the source probabilities are cumulative incidences with competing exits, a joint conversion is needed. Check that background mortality has not already been included. The all-cause SMR used as a non-liver multiplier is itself an approximation.

**Required response.** Trace each transition to its original estimand, reproduce the conversion for competing risks, apply genotype and cure effects on the appropriate scale, refit and rerun the comparisons. Report the 2015 denominator as well as the changes in 2030 and 2050. There is no basis for predicting the net change in relative reductions from the conversion alone. The unusually narrow 71.3–71.6% mortality interval cannot settle this issue.

### 6. The key intervention history is contradicted by the paper's own sources

**M50, M91–95, M180–194, Table K.** In the main untreated-history experiment, prison treatment alone reduces infections by 51.5%. With the 2019 start, the figure is 85.0%. The number of capped policies meeting the infection benchmark at the median goes from five to fifteen. This changes the reason to fund community screening. Yet the abstract reports only the mortality result from the earlier start.

[Wong et al., Tables 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8273645/) report treatment before 2019 and 681 people treated in 2019. A [later Singapore correctional health review](https://pmc.ncbi.nlm.nih.gov/articles/PMC12591527/) gives a rough estimate of around 2,000 treated with sustained response since 2019. Neither establishes national coverage. Both are useful checks on the historical scale. The repository projects about 3,189 **courses started** in prison in the first untreated-history programme year. Coverage, hospital catchment, repeat treatment and calendar year must be reconciled before comparing these numbers.

**Required response.** Use observed annual treatment volumes and plausible uncertainty to initialise 2026. Compare allocations conditional on that same history. If the history cannot be reconstructed, present both starts side by side as hypothetical experiments and remove any suggestion of a current forecast. The older scenario archive ends in 2030. Supply the corresponding long-term projections before extending the historical comparison to 2050.

### 7. The force of infection is algebraically coherent but the units need a defence

**M70–77, S79–101, Table E.** Three separate issues deserve an explicit answer.

1. [Smith et al., Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5889335/) is a much closer match than the vague attribution suggests. In the [published matrix](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/bd13/5889335/dca67bbb206c/nihms934111f2.jpg), participants are columns and contacts are rows. The observations cover three months, making the factor of four understandable. The under-20 participant's contacts aged 20–29 sum to 0.94 + 0.07 = 1.01. In the reverse direction 15.26 + 8.27 = 23.53. The 30–39 diagonal is 90.58 + 45.29 + 31.34 + 73.38 = 240.59. These are strong clues to the transformation, not proof of the authors' source history.
2. Summing across partner ages is natural. Summing across **participant** age bands generally does not give a per-person mean. If each column is a participant-age mean, combine columns using appropriate participant weights. Explain the division of the open 50+ group into two rows and two columns, including the quartered diagonal. Make the mapping reproducible and compare with age-weighted, more assortative and less assortative mixing. If exposures are directional, say so. Otherwise check reciprocity of implied sharing totals. The source covers male injectors in northern Vietnam and includes forms of equipment sharing beyond needles.
3. [Boelen et al.](https://doi.org/10.1371/journal.pone.0100749) distinguish a 0.57% infection probability per sharing event from transmission conditional on contamination. The ODE multiplies 0.0057 by the proportion of infectious partners. Justify the conditioning or describe the product as a fitted effective exposure rate. Even a perfectly recovered matrix would not identify the separate factors.

Multiplying one row by a constant can be absorbed by its fitted multiplier in the likelihood, as S101 explains. It changes the induced prior unless the log-prior centre and bounds move too. Altering relative partner weights can change the hazard pattern even after rescaling. Report effective contact intensities, sensitivity to the induced priors and the resulting changes in the allocation comparison.

### 8. Interval overlap conceals systematic calibration error

**M115–121, S212–292.** The first-arrest proxies for ages 30 and above are 251, 81, 18 and 1. In the 2,000-draw calibration cache the corresponding medians are about 301, 104, 26 and 3.7. All four proxies lie below the lower 2.5th percentile of their fitted means. The 11,000 community estimate lies above the fitted upper limit. Observations can fall outside intervals for latent means. The point is that the purported success of all 13 comparisons is a weak test.

- `scripts/check_calibration.R` lines 95–128 creates ranges centred on the targets under assumed distributions. The community range is 6,801–17,791, different from the reported survey interval of 6,500–17,000. Show both if both serve a purpose. Plot replicated observations drawn from the fitted observation model and report joint, age-specific and signed discrepancies.
- The same CNB series and the same 86.1% proxy drive entry and the arrest target. Drug type does not measure injecting, first detection need not be first imprisonment, and the entry multiplier cannot fall below one. At equilibrium, first arrests in an age band equal entry plus net ageing minus deaths in D. This accounting identity helps explain why the estimated entry scales sit close to the lower boundary. It is not independent confirmation of the proxy.
- Vary the injecting fraction by age, allow the entry bound to relax, and justify the Beta precision of 100 and negative-binomial size of 50. Compare a count model with overdispersion once the screened denominators are settled. Test sensitivity to removing each target family. A posterior-to-prior comparison and out-of-sample prediction would help more than another trace plot.

The 8,768 versus 8,725 comparison is a useful check on scale. These are different populations and the movement hazards came from the same records. Compare by age and avoid calling this independent validation.

### 9. An appointment quota is being described as a care pathway

**M18, M36, M97, M182, S318–340, Table H.** The year-start snapshot produces an expected number of starts. The solver then allows all eligible chronic infections in that stratum to compete for them, including people who arrive later or fail a course. A person who would have been screened can leave, while someone never counted in the screen can take a place. Consequently “full linkage from diagnosis to treatment” is too strong. The 60% and 80% variants reduce available starts. They cannot establish the effect of persistent barriers to care.

Three examples show why the distinction matters.

- With 6,000 F appointments the first-year median is 6,000 screens, but the lower 2.5th percentile is 5,739. Over five years the lower limit for total community screens is 38,781. Use “allocated” in the author summary.
- At 600/25%, Table H shows 429 starts and 826 completions. The footnote correctly explains transfers, but readers will interpret this as a cascade. Present place of initiation and place of completion separately or follow courses by origin.
- In the 2026 prison-only output, about 973 RNA-positive entries coexist with 3,189 starts. Prevalent cases and repeat courses can account for this. However, `process_row()` assigns prison “chronic_identified” directly from starts, and the cost formula omits launch testing for the existing prison stock. Neither diagnosis yield nor linkage can be estimated from that identity.

**Required response.** Compare the aggregate rule with a screened-and-diagnosed stock or an explicit eligibility approximation that prevents swapping. Vary reach, repeat attendance, delay and retreatment. Report screening encounters, unique people where identifiable, RNA tests, starts and cures with consistent denominators. Cost the initial diagnostic workup or show how many already had a usable result.

### 10. The outcome is a proxy for the WHO benchmark

**M54, M101, S371–387.** The [2023 WHO guidance, Table 2.1 and footnote e](https://iris.who.int/bitstream/handle/10665/373186/9789240078635-eng.pdf#page=27) supports the relative 80% and 65% figures. The [WHO incidence indicator](https://www.who.int/data/gho/data/indicators/indicator-details/GHO/hepatitis---new-infections) concerns new chronic infections. The manuscript integrates entry to acute infection, including reinfection. The model has a separate transition to chronic infection, delayed by the acute duration. During a rapid decline the two annual reductions need not agree even with constant clearance.

**Required response.** Report both annual acquisition events and incident chronic infections, integrating the acute-to-chronic flow across all strata, including people who move while acutely infected. Recalculate the five-strategy count and the joint results. Present incidence per person-time in the appropriate population alongside counts when entry changes. Retain the existing national-validation caveat. Avoid calling a subgroup event-count threshold “elimination”.

### 11. Conditional precision is being mistaken for robustness

**M109, M156, M200, S252–292 and S585–629.** The posterior sampling diagnostics are broadly reassuring for the chosen target. Eight synthetic datasets and 104 dependent parameter checks give little assurance about structural bias. The 95% coverage count of 99/104 checks the algorithm under its own assumptions. It offers no test of whether re-arrest measures injecting.

Two of 54 one-way endpoints failed the equilibrium check, at low transmission probability and low background SMR. See `output/tornado/failed_runs.csv` and the two run logs. There are 52 successful perturbations plus the base, giving 901 strategy rows. The small note in Fig C signals missing bars generally. `scripts/figures.py` lines 582–584 fills missing values with the base for plotting. A failed run can look exactly like no change. Mark the two failed endpoints explicitly and distinguish slow convergence from a different limiting state. Check the time-step error, clipping frequency and equilibrium horizon under extreme inputs.

The upper post-cure DC mortality hazard ratio yields a 59.4% mortality reduction under maximum screening **at one fitted vector**. It cannot update the probability of success across 2,000 draws. The separate early-stage-only scenario also yields 59.4%, but with a posterior interval. Keep these two experiments distinct. Propagate joint uncertainty in the influential fixed inputs and refit when the calibration predictions change. Present the proportion of draws as a conditional scenario result, never a guarantee.

### 12. The strategy ranking is too dependent on the authors' preferences

**M103–105, M170–176 and S502–537.** A drug-dominated budget and course count penalise much the same resource twice. Both outcomes also enter through a joint threshold met only by the uncapped strategy in the main run. Equal weights and min–max normalisation are consequential value judgements. The top score is 0.565 versus 0.559. Removing the course criterion makes annual screening of all eligible people rank first in the saved weight analysis. The 99.25% first-place frequency under equal weights and 16.6% under random weights answer different questions. Neither estimates stakeholder agreement.

Budget limits apply to median spending in the reported choice. With a S$400 million limit through 2050, the selected 8,000/50% option stays within budget in **84.45%** of draws. Its probability of being the best feasible option for liver deaths is **45.9%**. At S$450 million, 8,000/25% stays within budget in **85.45%** and is best in **84.25%**. These checks use the cumulative draw file and `output/decision_analysis/budget_rule.csv`. State the tolerated risk of overspending. A discounted 25-year sum says little about first-year affordability.

**Required response.** Put the paired outcomes and annual resource requirements first. Move TOPSIS to a clearly exploratory supplement. Show an allocation that maximises deaths averted subject to a specified infection constraint and budget, with probabilities of violating each. Compare targeted outreach by stage or time since release with the crude quota rule. Separate a service budget from economic value. Changing every price by a common multiplier preserves relative prices and cannot answer whether outreach to X is affordable.

## Mathematics and implementation that survive scrutiny

I found no sign error in the four-stratum movement matrix, the five infection-state equations, reinfection, stage flows or the population balance in S2. The positivity and finite-horizon arguments work for the stated initial conditions. The scaling argument concerns equilibria. It does not prove identifiability, uniqueness of equilibrium or convergence to it after 150 years. The Beta and negative-binomial parameterisations and the prior on log parameters agree with the sampler up to parameter-independent constants. The split ageing update and trapezoidal event counts are accurately distinguished from the Runge–Kutta treatment counters.

The following model choices still need a technical response.

- **Age and duration.** Moving 10% per year in continuous time gives a mean ten years in the youngest band absent other exits. A teenager entering shortly before 20 can remain there for years. The open 60+ band receives the same 60–74 mortality indefinitely. Compare narrower bands or cohort ageing, particularly for the large older X stock.
- **Treatment.** The exponential course clock gives about 63% completion by day 84 in isolation. It is not a fixed 12-week course. The model immediately stops infectiousness at initiation, pauses progression on treatment, applies the cure effect at completion and permits immediate repeat initiation after failure. With independent identical success on each attempt and no other exits, DC success of 0.549 becomes 90.8% after three completed attempts. Test a realistic delay, limited retreatment, correlated failure and a narrower duration distribution. Distinguish biological cure from its later ascertainment.
- **Disease history.** A single recovered state erases cure history on reinfection, instantly restoring the full stage-specific death hazard. A fixed genotype mix in every stage and repeat course ignores selection by progression and treatment failure. Show how these simplifications affect annual deaths and the relative advantage of X screening.
- **Numerical detail.** In S254–262 define the covariance indices as stored warm-up rows. `scripts/calibration/mcmc.R` includes the initial state in row one and updates before the next proposal. In S506 the description of constant columns needs a small correction. `normalise01()` returns one for a constant benefit and zero for a constant cost after reversal. Dropping non-discriminating columns avoids artificial distance contributions. I did not find evidence that this edge case changes the main ranking.

## Writing, structure and copy-editing

**Is it clear?** The opening question and the contrast between the two outcomes are clear. The title promises a broader study of elimination than the model can support. The central result gets buried under thresholds, sampler details, crossing years and strategy rankings. The section on earlier prison treatment comes after the budget recommendation, even though it reverses the incidence conclusion.

**Does it sound AI-generated?** Parts read like a polished template. M216 explicitly discloses drafting assistance. Style cannot establish who wrote a particular sentence. The telltale editorial problem is that several transitions announce a point, repeat it in general terms and then give the actual evidence. M50, M188, M192, M196 and M202 repeatedly restart the argument. The short closing aphorism sounds interchangeable with a campaign slogan. The concrete comparison of treatment starts with deaths averted sounds like this particular study. Keep that.

**Suggested title**

> How allocating hepatitis C screening after prison release affects infections and liver deaths in Singapore

**Suggested lead for the Results, pending reanalysis**

> With prison treatment starting in 2026, moving 4,000 of 8,000 annual appointments to people who had stopped injecting led to 43 fewer projected liver deaths and 804 more infections over five years. Programme spending rose by S$77 million. When prison treatment began in 2019, prison treatment alone crossed the infection benchmark by 2030. Under either history, all 15 capped programmes fell short of the mortality benchmark at the median.

**Suggested order.** Introduce the decision and its practical comparator. Report the size and stage distribution of the eligible groups and the main calibration discrepancies. Show the paired comparison under both histories, then the 600-appointment programme and the achievable range under lower uptake. Follow with long-term outcomes and spending. Move sampler diagnostics, exact crossing years for secondary strategies and the ranking exercise to the supplement. End with the measurements a service would need to choose an allocation.

| Location | Specific repair |
|---|---|
| M16–22 | Say “we projected” throughout. Name the untreated history and near-universal prison initiation. Replace “estimates of first arrests” with “drug-arrest counts used as a proxy for first imprisonment”. Specify that 2,000 draws apply to policy comparisons. Separate the final clause on prison benefit from the sentence on community screening. |
| M36–42 | “A third in liver deaths” is awkward. Use “liver deaths fell by one third”. Replace “received 6,000” with “were allocated 6,000 appointments”. Qualify “the one strategy” with “among those tested”. Distinguish a screening encounter from an antibody test plus possible RNA testing. |
| M46–54 | Cut “It leaves a different problem” and “These services face a practical question”. State the unmet decision once. Give the prior Singapore preprint more than one sentence. |
| M62, M77 | Replace “people injecting who had never been imprisoned” with “people who injected drugs and had never been imprisoned”. Use “in age group” instead of “of age group”. State explicitly that time since release is unrestricted. |
| M85 and S64 | Replace “95% confidence interval” with “95% credible interval” for the Teo survey. Distinguish the survey interval from the assumed lognormal interval in Fig 2. |
| M115–123 | Use “the model estimated” for ever injecting. “A further 7,332” obscures that D and F are already included in 59,599. Put the 4,000-draw baseline and 2,000-draw scenario summaries on a common set or label them. The scenario trajectory gives 59,845 people in 2015. The difference is consistent with separate draw sets. Calculate the 73% share within draws. |
| M129–154, Fig 3 | Replace “Infection fall” and “Death fall” with “Reduction in new infections” and “Reduction in liver deaths”. Define the error bars and horizontal offsets. Explain that the graph joins three tested allocations. Round 94.75% consistently, or report 1,895/2,000. |
| M160–176 | Use “first year below the benchmark on the median trajectory” instead of “mortality crossing”. Name the objective in the S$450 million sentence. Label both budget caps as illustrative. Explain that a point above the frontier may be feasible when programmes cannot be mixed. |
| M186–202 | The opening implies both groups' risks were measured. Say the model assigned the groups different risks. Delete “It does identify two outcomes worth following together”. Close with an actionable recommendation to record RNA positivity, stage and treatment starts by recent and past injecting history. |
| S44, S311, S327 | Use “We assumed that the fraction resuming injection equalled the fitted mixture proportion.” Replace “survey midpoint” with “survey point estimate”. The midpoint of 6,500 and 17,000 is 11,750. The example gives 675.53, correctly rounded to 676. |
| Tables F–L | Use thousands separators in F. Rename “P80” as “Draws meeting infection benchmark (%)”, “Chronic” as “Chronic detections” and “No.” as “Capped strategies meeting infection benchmark”. Put S$ million in the cost headings. “Table A” in all three rate columns needs a note identifying the lower, mean and upper vectors. Label the 6.953 row as a combined multiplier, not the extrahepatic HR of 1.47. |
| S633 | Separate the deterministic calibration seed 20261001 from the MCMC seed 20261101 and scenario seed 20261005. Add the Stan and weight-sampling seeds, software versions and exact analysis revision. |

I found few ordinary spelling errors. The terminology, wrong interval label, inconsistent denominators and missing qualifications are more consequential. Retain consistent British spelling. Keep the disclosure of AI assistance accurate and specific.

## Reference audit

**Verdict — the bibliography is largely traceable, but the citation-to-claim mapping is not ready for sign-off.** I counted 22 rendered manuscript entries and 37 supplement entries, with 43 distinct cited keys. All keys resolve locally. The 30 non-arXiv DOI records returned matching works in Crossref. I located both arXiv records separately. A matching record establishes existence, not the exact population, parameter or claim. The numbers below refer to the separate PDF reference lists.

| References | Finding and action |
|---|---|
| M1–3, M12 and S12–13, S17–18 | [van der Meer, Table 4](https://doi.org/10.1001/jama.2012.144878) reports a liver-failure HR of 0.07. [Morgan](https://doi.org/10.7326/0003-4819-158-5-201303050-00005) reports 0.23 for HCC in advanced disease. [Pageaux](https://doi.org/10.1186/s12879-022-07076-0) and [Dang](https://doi.org/10.1002/hep.30988) support liver-related mortality HRs of 0.40 and 0.34. Explain the mapping from observational comparisons to immediate causal effects in the model and the selection of patients who achieve SVR. |
| M4–6, M22 | [Grebely](https://pubmed.ncbi.nlm.nih.gov/30035835/) supports 8.5% for recent injecting. Preserve that denominator. Chaillon supports the qualitative Singapore comparison. [Hsiang, Fig 1 and care outcomes](https://www.smj.org.sg/sites/default/files/SMJ-63-86.pdf#page=3) supports 107/351 and 40.6% versus 63.2%. [C-LINK](https://doi.org/10.1093/ofid/ofac350) supports 16/22 versus 8/24. These trials do not estimate annual national linkage. |
| M7–9 and S6 | M50 gives the **per-protocol** SVR values. Wong's intention-to-treat comparison is 83.8% versus 98.2%. Label the analysis set. The [MOH speech, paragraph 9](https://www.moh.gov.sg/newsroom/speech-by-mdm-rahayu-mahzam--minister-of-state--mddi--and-moh--at-the--educate--test--treat-----mou-signing-ceremony-between-hcsa-highpoint-and-ttsh/) supports a goal of 600 in one year. [Park et al.](https://www.medrxiv.org/content/10.1101/2025.10.24.25338708v1.full) already use prison records, recidivism and treatment across settings. Explain cohort overlap, the different screening sample, changed compartments and the new decision being studied. Clarify whether this is an extension of the preprint. |
| M10–11, M16 and S4–5, S26–27 | The [interim guidance](https://www.who.int/publications/i/item/9789240028395) and [2023 guidance](https://www.who.int/publications-detail-redirect/9789240078635) exist. Cite the exact indicator and Table 2.1. Address the conditional probability and matrix aggregation problems in objections 7 and 10. |
| M13–15 and S1–3, S7–8 | The [age series](https://data.gov.sg/datasets/d_f174679381e9085e32869c32bdb01b87/view), [main drug series](https://data.gov.sg/datasets/d_2f6b9fdf036029715f43766db8b5c753/view), [death rates](https://data.gov.sg/datasets/d_0d64da52342e43d864bc84898ba6835f/view) and [resident counts](https://data.gov.sg/datasets/d_3cf667d761b4bdc6d4d3d3aeec37dea5/view) are identifiable. Archive row selections, release dates and the denominator for the 60–74 weighting. The internal arithmetic gives 10.1386 per 1,000. I did not independently recover every historical cell. Add the later survey discussed above. |
| S9–11, S14–16 | [van Santen](https://doi.org/10.1097/QAD.0000000000000450) and [Lee](https://doi.org/10.1093/infdis/jis385) concern different populations. Supply Table 3 extracts with comparator and adjustment definitions. I could not independently confirm the precise 4.73 cell. [Zhao](https://pubmed.ncbi.nlm.nih.gov/30558838/) concerns selected former substance users. [Thein](https://pubmed.ncbi.nlm.nih.gov/18563841/) gives stage-specific estimates. Credit Lim for collapsing stages. [Kanwal](https://doi.org/10.1002/hep.27095) reports 1.31 and 1.80 versus genotype 1. The local technical appendix in `docs/HepC_Modelling.zip` derives 1.36 and 1.93 against a geometric composite. Restore the derivation, weights and covariance assumptions. A geometric average of hazards does not generally equal a marginal hazard in a changing mixture. Justify applying these ratios to multiple distinct stage transitions. |
| S19–22 | [Micallef](https://doi.org/10.1111/j.1365-2893.2005.00651.x) supports 26% clearance. [Fasano](https://www.mdpi.com/1999-4915/16/11/1739) discusses the six-month definition, which does not imply an exponential mean. [Xiao](https://pubmed.ncbi.nlm.nih.gov/40922704/) supports the small genotype-3 DC comparison, 26/30 and 7/15 with reported pooled estimates 87% and 45%. It supplies no HCC-specific effect. Give exact locators for the other Table D values and check the assumed course length against [EASL](https://doi.org/10.1016/j.jhep.2020.08.018) and [guidance on decompensated cirrhosis](https://www.hcvguidelines.org/guidance/patients-with-decompensated-cirrhosis/). Price the same regimen whose efficacy is used. Replace the unexplained 0.8818 with documented source precision or reconcile it to 0.8810. S165 acknowledges the mismatch, while the arithmetic comment in `setup.R` remains wrong. |
| M17–19 and S28–32 | [Wong](https://doi.org/10.1002/jgh3.12139) contains conflicting course and weekly price bases. US$2,577 × 12 × [1.3066](https://data.gov.sg/datasets/d_b09aeaf8eb591c4bfe347b66148c6b53/view) gives S$40,405.30. [Parkway, item 783](https://www.parkwaylabs.com.sg/docs/parkwaylablibraries/test-catalogues/send-out-test-price.pdf#page=9) supports S$307. The [live DSC page](https://www.nhghealth.com.sg/nsc/about-dsc-clinic/dsc-patient-information/dsc-services/clinic-charges) gives **S$27** for a doctor and S$25.31 for antibody testing. Provide a dated copy supporting S$25 or update the assumption. I could not verify the [retail ribavirin listing](https://sgmeds.com/ingredients/ribavirin/) or its currency. The local cost file explicitly assumes SGD. Preserve that qualification. |
| M20–21 and S23–25, S33–37 | The method and software records are identifiable. Haario motivates the adaptive method. Document the specific modifications in code. Restore the missing [Talts arXiv identifier](https://arxiv.org/abs/1804.06788) in the PDF. Cantor, Hwang and Yoon, and Thokala support methods, not the chosen weights. Rcpp and [Kassis et al.](https://arxiv.org/abs/2609.00065) document software or preparation. Cite Stan and its interface for the survival fits. |

**Bibliographic copy-edit.** Compare the rendered entries with the source metadata. For example, `Hsiang, JC` becomes “Hsiang J” in M6. Use separated initials or full names. Inspect “Meer AJ van der” and “Santen DK van” under the intended journal style. Restore the full indexed subtitles for Thein and Morgan where required. The rendered web entries drop access dates stored in the BibTeX notes. Add dated source snapshots for changing prices. Give Table L a source or derivation per row, including the acute-duration range attributed to Grebely 2014 in `output/tornado/ranges.csv`. Several ranges are currently traceable only to another project document.

## Reproducibility, ethics and editorial decision

**What I checked.** I inventoried the 475 tracked files and reviewed the working tree, including the current model and survival code, calibration and scenario scripts, tests, saved results, older technical material, current Markdown, Word comments and rendered PDFs. I treated older examples and generated copies as supporting material. I checked the prison aggregates locally without exporting individual records. I did not independently re-read every observation in every historical output, refit the chains or rerun the policy simulations.

- All nine R test files passed. The current simulator reproduced the stored best-fit seroprevalence under `check_fit_current()`. Re-evaluating the log posterior at retained iterations 1, 20,001 and 39,991 in each of eight chains gave a maximum absolute discrepancy below 2 × 10⁻¹³.
- All 56 recorded source hashes matched. Reconstructing the nine generated tables in memory reproduced the Markdown blocks exactly. The 17 main scenarios' three reduction summaries agreed with the 34,000 endpoint rows. The five median infection passes, zero capped joint passes and 2,000 uncapped joint passes agree with those files.
- The saved median trajectories support 2036 and 2048 for prison treatment alone and mortality crossings in 2035, 2041 and 2028 for 8,000/25%, 8,000/75% and the uncapped reference. The 60% and 80% linkage and two regimen examples in S575–577 agree with their cumulative summaries.
- These checks establish considerable internal consistency. They cannot validate the observations, treatment history or extrapolation to 2050. A matching hash also cannot validate a hand-written interpretation.

**Fix the release package.** The current source of the paper is `docs/result/build.py` and its two Markdown inputs. The parent documentation still points in different directions. `docs/AGENTS.md` describes 12 parameters, prison counts, a different prior and an NPE workflow. `docs/structured_prompt.md` specifies a 2019 prison start and different prison testing. `docs/equations.tex` lines 65–66 apply a mortality multiplier to a different quantity. `docs/limitations_assumptions.md` still says 8,493 in prison and a viraemic multiplier of 9.52. The analysed main model uses 13 parameters, a 2026 start, 8,768 people and 6.9531. Identify superseded material unambiguously. Include a dated change history and the reasons for changing the primary analysis.

The archived MCMC configuration's source checksums differ from the present files. The numerical cross-check above mitigates this concern but cannot reconstruct the full run. Archive the exact source, environment and seed for each analysis. The cumulative draw files used for paired comparisons are present locally but untracked. Provide a durable aggregate archive or complete regeneration instructions. Add automated checks for the censoring cutoff, target construction, probabilities versus rates, missing sensitivity endpoints and all reported paired comparisons. The current provenance record omits some dependencies, including `scripts/calibration/model_metrics.R`, which defines the endpoints.

**Submission blockers.** M210–216 still lacks the ethics determination, consent or waiver, data custodian authorisation, approved access route, permanent code identifier, author contributions, funding and competing interests. The earlier preprint's ethics statement cannot settle the status of this analysis. Resolve the Word queries and replace the obsolete checklist with one mapped to the current manuscript. Do not release person-level records.

### Minimum response before resubmission

- [ ] Reconcile the antibody numerator, age clock and release dates. Supply the aggregate audit and updated fits.
- [ ] Correct or justify the mortality conversion and trace the exposure matrix, genotype inputs and regimen costs.
- [ ] Reassess population size, behavioural transitions and historical treatment jointly. Show which conclusions change.
- [ ] Compare acute acquisitions with new chronic infections. Report paired outcomes, reach and affordability under each credible history.
- [ ] Resolve source, ethics and reproducibility issues, then rewrite the title, abstract and discussion around the decision the evidence supports.

**Bottom line.** The strongest public health message is that a programme can report excellent progress on transmission while people with longstanding infection continue to die. The publishable contribution would be a credible estimate of the health and resource consequences of changing whom a programme reaches. The present study illustrates that possibility. Its main numerical policy claims still depend on unresolved data definitions and structural assumptions.

*Review methods.* The review used the scientific critical thinking and scientific writing workflows described by [Kassis, Agarwal, He, Patel and Brueckner (2026), Scientific Agent Skills, arXiv:2609.00065](https://arxiv.org/abs/2609.00065). The external checks concern public sources. Human verification of disputed data definitions and sources remains necessary.
