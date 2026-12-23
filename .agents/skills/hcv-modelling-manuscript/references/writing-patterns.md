# English writing patterns for epidemiological modelling

These are original reusable templates and illustrative rewrites, not extracted findings from the reference papers. Bracketed terms are placeholders. Hypothetical examples are not factual claims about the user's model. Use only if they match verified methods and outputs. Select natural phrasing rather than repeating a rigid template.

## 1. Sentence compression without loss of information

First identify the scientific predicate (what was estimated, changed, compared or assumed). Remove clauses that add no evidence; preserve population, time, comparator, metric, uncertainty and consequential assumptions. Replace abstract nouns with verbs. Use shared syntax for closely related results and split when the comparator or denominator changes.

| Verbose or imprecise | Concise, conditional alternative | Principle |
|---|---|---|
| In order to investigate the potential impact of different screening strategies, we conducted a series of simulations. | We evaluated alternative screening strategies. | Remove empty procedural scaffold. Add target/outcome only if needed. |
| A deterministic compartmental model was constructed by us for the purpose of characterising the dynamics of HCV transmission. | We developed a deterministic compartmental model of HCV transmission. | Direct verb, fewer nominalisations. |
| The model contains a number of different compartments that are divided according to the age of individuals. | Compartments were stratified by age. | Compress relative clause. |
| The data that we used for estimating the rates of release from prison were obtained from [source]. | Release rates were estimated from [source]. | Link parameter to source. |
| It was assumed in the model that the people who have ceased injecting drugs do not transmit the virus to other individuals through injection. | HCV transmission through injecting was restricted to people who currently inject drugs. | Define mechanism directly, if exact. |
| For the reason that no data were available on local mixing, we had to use the contact matrix from [setting]. | The contact matrix was informed by data from [setting], as local mixing data were unavailable. | Neutral provenance, no apology. |
| The results obtained from the simulation clearly indicated that the number of infections would be substantially reduced by the introduction of screening. | Screening was projected to reduce new infections by [x]% relative to [reference] by [year]. | Replace rhetoric with estimand. |
| It is important to note that the effectiveness of this strategy was not the same as that for the other strategies. | Effects differed by target population. | State the contrast. Quantify next. |
| There was a decrease in prevalence from [a]% to [b]%. | Prevalence declined from [a]% to [b]%. | Verb rather than noun. |
| In the case where the coverage of screening was increased, an increase in treatment demand could be observed. | Higher screening coverage increased projected treatment demand. | Model outcome, not observed. |
| When these two different interventions were compared with one another, it was found that the first strategy required fewer treatments than the second one. | Strategy A required fewer treatments than strategy B for [matched outcome]. | Name comparator and comparison conditions. |
| The results were not significantly influenced in any way by the sensitivity analysis. | Under [alternative], [estimate] changed by [x], while the ordering of [strategies] remained unchanged. | Specific robustness, no unjustified significance. |
| The strategy performed best and should therefore be adopted. | Among the evaluated strategies, [strategy] yielded the largest reduction in [outcome], but required [resource]. | Scope, metric, trade-off. |

Use compressed structures deliberately:

- Participial phrase: “Compared with [reference], [strategy] reduced [outcome] by [x], requiring [y] additional treatments.” Ensure the modifier attaches to strategy, not a person or unrelated outcome.
- Shared time/comparator: “Over [period], [strategy] averted [x] infections and [y] HCV-related deaths relative to [reference].” Both must share the comparator and period.
- Relative clause as appositive: “We used [strategy], which met [criterion], as a common benchmark.” Do not bury a material caveat.
- Parallel contrast: “Current PWID screening yielded greater reductions in incidence, whereas screening former PWID averted more HCV-related deaths.” Only if results support both claims and comparison is fair.
- Compact context: “At equivalent testing volumes, ...”; “Under the same prison treatment history, ...”; “Among those eligible for treatment, ...”.
- Sequential outcomes: “Incidence declined initially, reaching [x] by [year], before stabilising at [y].” Do not use “stabilised” for a still-changing series.

## 2. Claim calibration and useful modifiers

| Function | Prefer | Avoid unless justified |
|---|---|---|
| Empirical description | observed, recorded, reported, accounted for, ranged from | proved, demonstrated causally |
| Parameter inference | estimated, inferred, fitted, derived, informed by | established true value |
| Model assumptions | assumed, specified, held constant, restricted to, not explicitly modelled | obviously, necessarily, realistically |
| Projections | was projected to, would under [scenario], could under [conditions] | will, is guaranteed to |
| Model contrast | yielded, reduced, increased, averted, was associated with lower projected | significantly (no test), universally |
| Pattern | generally, predominantly, approximately, largely, progressively, initially, subsequently | always, completely, dramatically |
| Magnitude | quantify first; modest, limited, substantial only if context supports | remarkably, strikingly, highly effective |
| Possible explanation | may reflect, could reflect, is consistent with, may partly be attributable to | was driven by (unless supported by decomposition/mechanism) |
| Robustness | remained largely unchanged, retained its ordering, varied in magnitude, crossed the target | proved robust, unaffected in all cases |
| Practical implication | could be considered, may warrant evaluation, would require, depends on | is the optimal policy, should definitely implement |

Hedge the *inference*, not the observed number. “The projected reduction was [x]%” is clearer than “the projected reduction may have been approximately [x]%” when x is a computed estimate. One uncertainty marker is usually sufficient. “Could potentially” is redundant. Distinguish “under the assumed coverage” from “in practice”. Use “conservatively assumed” only with a supported direction for the relevant outcome; otherwise say “alternatively assumed”. Use “respectively” only for short parallel sequences where pairing is obvious. Do not alternate incidence and prevalence as synonyms.

## 3. Methods phrase bank

**Overview and data**

- “We developed a [model class] to characterise [process] among [population] in [setting].”
- “We evaluated [strategy families] over [period], varying [inputs] and assessing [outcome domains].”
- “[Data] were obtained from [source] and used to estimate [parameters].”
- “Age-specific [measure] was derived from [sample], collected between [dates].”
- “The data captured [population], rather than [broader population].”
- “In the absence of local [measurement], [specific input] was informed by [source].”

**Model structure and mechanisms**

- “The model comprised [n] states representing [dimension] and [m] states representing [dimension] (Fig 1).”
- “Each compartment was further stratified by [age/sex/other].”
- “Individuals entered the model as [initial state], with transitions to [states] governed by [rates].”
- “Following [event], individuals either [A] or [B], with probabilities determined by [parameter].”
- “The force of infection depended on [actual mechanism].”
- “Only [defined infectious/susceptible group] contributed to [process].”
- “Disease progression was modelled independently of [factor].”
- “Individuals achieving SVR [post-treatment transition], while [other path].”
- “Let [symbol] denote [quantity] for [index] at time [t]. The rate of [transition] was given by [equation], where [definitions].”
- “Background mortality was applied at [stratum]-specific rates.”
- “Further details of the model specification and parameter estimation are provided in [SI reference].”

**Calibration, fit and uncertainty**

- “We estimated [parameters] using [method], fitting modelled [measure] to observed [measure] during [period].”
- “The remaining parameters were fixed at [sources/values], or varied according to [distribution].”
- “Calibration was performed against [targets]; model projections were subsequently compared with [independent data if applicable].”
- “Uncertainty in [sources] was propagated through [draws/procedure].”
- “Estimates are summarised as [median/mean] and [interval type], calculated across [draws].”
- “All intervention scenarios were evaluated under corresponding parameter draws, allowing paired comparisons.”

**Intervention and comparison**

- “Screening was offered to [eligible group] at [interval], with [coverage] of [denominator] screened per [period].”
- “Individuals with [test result] were eligible for [confirmation/treatment], subject to [capacity/assumption].”
- “We evaluated [strategies] under alternative histories of [intervention].”
- “To isolate the effect of [attribute], we varied [attribute] while holding [features] constant.”
- “Incremental outcomes were calculated relative to [reference] within each [historical policy setting].”
- “To estimate the [resource] required to meet [specified target], we varied [coverage/capacity] across [range].”
- “The [strategy] was used as a benchmark because [predefined decision criterion].”
- “To examine whether [uncertain assumption] influenced [specific conclusion], we additionally considered [alternative].”

## 4. Results phrase bank

**Baseline and model fit**

- “The observed [measure] was [value] among [population].”
- “Estimated [measure] increased with age, peaking at [age], before declining to [value].”
- “Model estimates were broadly consistent with [observations], although [specific discrepancy].”
- “Under continued [policy], [outcome] was projected to decline from [a] in [year] to [b] in [year].”
- “Reductions in [outcome] were delayed relative to [other outcome], with [time pattern].”

**Intervention effects**

- “Compared with [reference], [strategy] averted [number] infections (95% [interval type] [lower, upper]) over [period].”
- “Targeting [group] yielded similar reductions in [outcome] to [strategy], although [difference].”
- “The largest reductions in [outcome] were observed in the model under [strategy], requiring [resource].” Prefer “were projected” when clarity requires.
- “The incremental effect of [strategy] was smaller following [prior history] than under [counterfactual], by [paired contrast].”
- “The relative ranking of strategies differed between [history A] and [history B].” Follow with numerical evidence; do not infer from isolated estimates.
- “At [coverage/capacity], [metric] declined to [value] by [date], whereas [alternative] remained above [threshold].”
- “Under [conditions], [number or proportion] of parameter draws met both [targets].”
- “Increasing [coverage] reduced [outcome] further, but increased [resource].”
- “The difference between [strategies] narrowed as [condition changed].”
- “Although [absolute measure] increased under [alternative], the relative ordering of [strategies] remained largely unchanged.”

**Useful paragraph patterns**

A. Trend → anchor → qualifier: “Under [reference], [trend]. By [time], [metric] reached [value with interval]. The decline was concentrated in [group], while [exception] (Fig X).”

B. Main contrast → quantified benefit → trade-off: “At [matched input], [strategy A] averted more [events] than [strategy B], with [contrast and interval]. In contrast, [strategy B] yielded [other benefit], requiring [resource].”

C. History-dependent finding → effect-size contrast → qualification: “The incremental effects of [community strategy] differed across prior prison treatment scenarios. Relative to [own reference], the strategy averted [x] infections under [history A] and [y] under [history B], with a paired difference of [z and interval]. [Mortality or resource contrast].” If only x and y exist, do not invent a paired difference; report the limitation of comparison.

D. Robustness linked to main result: “[Principal comparison]. This ordering persisted when [specific alternative], although [effect size change] (Fig Sx). Under [exception], however, [reversal or target change] (Fig Sy).”

E. Endpoint table in prose: “By [year], [selected strategy] yielded the largest reduction in [primary outcome] among those evaluated (Table X). The corresponding [resource and secondary outcome] were [values].” Do not read the entire table aloud.

## 5. Sensitivity analysis examples: main text and SI

The following examples are conditional templates. They illustrate how to state a rationale without making excuses, and how to repeat only what is necessary in Results and SI. Do not invent alternative analyses or outcomes.

### Example A: uncertain transmission in prison (structural)

Main Methods: “Transmission during incarceration was not modelled in the main analysis. To assess the implications of this assumption for the relative effectiveness of prison- and community-based interventions, we examined alternative scenarios with non-zero prison transmission (Section S6).”

Main Results: “Allowing transmission during incarceration [changed projected burden by x], while [ranking persisted or changed] (Fig Sx).”

SI: “In the main analysis, [definition of prison infectious/susceptible states and zero force of infection]. To assess how [uncertainty] influenced [comparison], we specified [equation/rate/source], varying [range] while retaining [other parameters and interventions]. [State whether recalibrated.] Under [alternative], [quantitative result relative to main analysis], with [impact on priority/target] (Fig Sx).”

### Example B: DAA effectiveness (parameter)

Main Methods: “SVR was assumed to depend on [actual strata]. We additionally varied SVR among current PWID to examine whether [specific effectiveness difference] affected the relative impacts of the evaluated strategies.”

Main Results: “Lower SVR among current PWID increased [treatment requirement or other actual outcome] by [value], but [effect on comparative outcome].”

SI: specify whether a 20% reduction is multiplication by 0.8 or subtraction of 20 percentage points; state base and alternative values, treated populations, treatment schedule, recalibration, uncertainty, reference and outcomes. Include both absolute and comparative results. Do not use “conservative” automatically.

### Example C: uncertain PWID population size / first arrest (parameter or structure)

Main Methods: “The first-arrest hazard was [implemented estimate/assumption], informed by [data]. To examine the implications of uncertainty in this hazard, we evaluated [actual alternatives] (Section Sx).”

SI: show the empirical denominator and rate definition, mapping from first arrest to rearrest if used, rationale for any multiplier, alternatives, effect on population calibration and group distribution, whether refitted, and downstream policy comparisons. Do not use general drug-user counts as PWID counts without documented conversion.

### Example D: historical coverage (policy or structural)

Main Methods: “To examine whether community screening effects depended on prior prison treatment, we repeated the same community strategies under [defined histories].”

Main Results: “Compared with [reference within each history], [community strategy] [effects]. The paired difference in incremental [metric] across histories was [value].”

SI: history dates, initial-state differences, programme assumptions, continued policy, matched comparator, outputs by each scenario. If alternative histories represent policy conditions central to the aim, this is **main scenario analysis**, not an ancillary robustness test. If testing uncertainty in documented historical coverage, a separate sensitivity analysis may be appropriate.

## 6. Figure and table caption templates

**Schematic:** “Fig 1. Schematic of the age-structured model of HCV transmission and treatment. [Panel/diagram] represents [population transitions], while [panel] represents [infection and disease progression]. Arrows denote [transition types]; [omitted stratification or flows] are not shown for clarity. [Definitions of symbols/abbreviations].”

**Observed vs projected:** “Fig 2. Observed and modelled [outcomes] by [population] during [period]. Rows correspond to [outcomes], and columns to [groups]. Points denote observed values, with vertical lines indicating [interval type] where available. Curves represent [central estimate] and shaded areas the corresponding [interval type]. The vertical dashed line indicates [intervention start]. [Units and abbreviations].”

**Scenario trajectories:** “Fig 3. Projected [outcome] under alternative [strategies] over [period]. Columns represent [target/history], while rows show [outcomes/populations]. Line colour indicates [coverage], as specified in the legend. [Reference line/curve] denotes [exact comparator]. Lines show [summary] and [ribbons/intervals if present].”

**Matched effect estimates:** “Fig 4. Incremental [outcomes] of [strategies] under alternative histories of [intervention]. Estimates were calculated relative to [comparator within history] using corresponding parameter draws. Points represent [summary], and horizontal lines denote [interval type]. [Colours and panels]. The vertical line denotes [zero difference / ratio of one, as applicable].”

**Elimination:** “Fig X. Projected [incidence or mortality] under combined [intervention] scenarios. [Rows/columns/axes]. Dashed lines indicate [exact target definition and unit]. [Summary and interval]. [Clarify whether target is assessed independently or jointly].”

**Endpoint table:** “Table X. Projected [outcomes] and [resource requirements] under selected intervention strategies by [date].” Footnotes: population denominator, period, annual/cumulative, comparator, coverage denominator, statistic and interval type; explain why scenarios selected in Methods. Do not include a column titled “elimination achieved” unless explicit verified criteria were applied.

## 7. Discussion, limitations and anti-defensive writing

| Defensive or overstated | Restrained alternative |
|---|---|
| Although data were not available, we nonetheless tried our best to estimate the actual parameter as accurately as possible. | [Parameter] was informed by [proxy source], as [local measurement] was unavailable. This may limit [specific inference]. |
| We acknowledge that there are several limitations, but the model still provides robust and valuable results. | The analysis did not capture [mechanism]. Allowing [tested alternative] [specific consequence]; uncertainty regarding [untested aspect] remains. |
| We did not model reinfection because it is extremely complicated and would require unavailable data. | Reinfection was not explicitly modelled, which may overestimate sustained reductions in viraemic prevalence where exposure continues. [Only if direction justified.] |
| Despite this limitation, our results can still be trusted. | The direction of [specific contrast] was unchanged under [alternative], although [uncertainty]. |
| It is very important to note that these results cannot be generalised to every population in the world. | Applicability to other settings will depend on [specific incarceration, mixing, access or treatment characteristics]. |
| This study proves that a comprehensive programme is the best solution for HCV elimination. | The projections suggest that combined interventions could [outcome] under [assumptions], with [resource/trade-off]. |

Paragraph structure: principal finding → relevant mechanism → comparison with prior research → implication and condition. A limitations paragraph: scope → consequence → evidence from sensitivity (if tested) → unresolved uncertainty. Do not write a generic positive sentence at the end of every limitation. Do not overuse “notably”, “importantly”, “interestingly”, “nevertheless”, “it is worth noting”. Use them only where they indicate a real logical relation.

## 8. Final editing passes

1. Argument pass: read only the aim, subsection headings, first sentence of each Results paragraph and Discussion conclusion. Can they form a coherent answer? Reorder before rewriting.
2. Scientific precision pass: check every subject, modifier, metric, denominator, time and comparator; use the ledger. Verify all thresholds, intervals and conditionality.
3. Compression pass: remove filler, repeated definitions and duplicated data. Prefer single verbs and natural sentence boundaries; avoid mechanically shortening technical explanations that need detail.
4. Claim-strength pass: distinguish observation, inference, projection and implication. Remove unsupported causality, statistical significance, equivalence, optimisation and efficiency language. Restore qualifiers where necessary.
5. Cross-document pass: match all headings, captions, labels, values, SI references, equations and parameter tables to the final analysis version. Render and inspect figures if available.
