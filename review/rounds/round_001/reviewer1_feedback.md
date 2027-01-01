# Adversarial review: "Allocation of hepatitis C screening after prison release in Singapore"

Reviewed 30 Dec 2026 at commit `acb4c0c`, branch `review/liver-deaths-recalibration`. This was a read-only
review: no research file was changed.

Two earlier reviews dated the same day exist: `docs/critical_review.md` and `docs/result/Audit.md`. This report
was formed independently first, then reconciled with them (§L). Where they already established a point, it is
cited and re-verified here, not argued again.

Status codes:

| Code | Meaning |
|---|---|
| C | Confirmed |
| SS | Strongly supported |
| PU | Plausible, unverified |
| AC | Requires author clarification |
| EE | Requires external evidence |
| CV | Requires computational verification |

★ marks issues that neither earlier review raised.

---

## A. Executive verdict

**Recommendation: Major revision, bordering on reject-and-resubmit.** The code is sound and the arithmetic
reproduces. The scientific claims go beyond what the design can show.

| Dimension | Assessment |
|---|---|
| Scientific contribution | Narrow. The paper's one distinctive idea is how earlier prison treatment changes the value of post-release screening. That effect disappears on a ratio scale (P1-1). An uncited preprint in the same setting has the same structure (`park2025`, in the bib). |
| Methodological validity | Weak where it matters. The F/X split, the prison scale, ~100% prison uptake and immediate post-cure HCC protection are assumptions, and they largely determine the headlines. Intervals condition on fixed clinical inputs. |
| Code reliability | High. The C++ right-hand side, likelihood, capacity logic, outcomes and costs match SI S2–S5. All 258 test checks pass. Mass balance holds to ~1e-6/yr. Prop. S4.3 reproduces to 1e-13. No P0 or P1 implementation defect was found. |
| Reproducibility | Mixed. Every manuscript number recomputes from the tracked draw files. The recorded model revision (`07c66bd`) is **not** the code that produced the results. There is no environment lock, and the Dockerfile would ship restricted records. |

**Strongest reasons to reject**

1. **The headline interaction is additive-scale only.** "Earlier prison treatment narrowed the prevention
   advantage by 13.3 points" does not hold on the ratio scale, i.e. the relative effect of prioritising F on the
   acquisitions that remain. There the two histories are the same: ratio-of-ratios 0.94 (0.83–1.05) at 1,000
   appointments. What remains is that fewer infections are left to prevent, which follows directly from
   assuming 99.995% prison uptake.
2. **The 5,000 and 8,000 contrasts mostly measure unused appointments.** "98.20% vs 6.90%" becomes 98.20% vs
   98.20% once unused slots are reassigned. These runs already exist in the repository.
3. **The group sizes come from assumptions, not data.** These sizes decide how far a quota reaches.
   - Modelled prison J = 1,733, against 8,725 people held.
   - X is 84% of the 11,000 survey target.
   - The X share of viraemia is 69–70% in every permanent-cessation fit, because π and X mortality fix it.
4. **The liver-death benchmark depends on an assumed cure effect on HCC.** It is met largely through HCC
   protection after cure, taken from observational data and applied immediately. At ψ_HCC = 0.88 (upper CI of
   its source) the headline strategy fails the 65% threshold: the tornado run gives 64.33%.

**Strongest arguments for publication**

- The question is legitimate and relevant to policy in a setting without opioid substitution therapy (OST):
  how does prior prison treatment change the trade-off between prevention and mortality for post-release
  services?
- Almost every weakness is disclosed in the SI.
- The implementation is clean and well verified.
- The burden reconciliation (S3.2 bound, S2.5 scale invariance) is a real methodological contribution.

**Work required:** reframing plus targeted reanalysis, not a redesign. Most required analyses already exist in
`output/` or need only a few scenario runs.

---

## B. First-principles assessment

**What the study is about.** It compares fixed shares of a community screening quota between two latent
groups, defined by a re-arrest mixture model:

- F: people who are re-imprisoned;
- X: people never re-imprisoned.

It does this under two assumed histories of prison treatment.

**The five levels**

| Level | Content |
|---|---|
| 1. Intended | Which post-release group to prioritise once prison treatment exists, weighing prevention, mortality and cost. GOAL.md also promises sequenced/greedy rules, a probabilistic sensitivity analysis (PSA) and a decision analysis. |
| 2. Model investigates | Static quotas with lost slots; F and X defined by re-arrest; near-instant prison treatment; no clinical care outside the programmes; an untreated 2015 baseline; fixed natural history. |
| 3. Results demonstrate | F tests prevent acquisitions and X tests prevent liver deaths; this is structural (Prop. S4.3). Each magnitude depends on how much infection prison treatment has already removed. Wasted capacity drives the high-capacity contrast. |
| 4. Manuscript claims | Earlier prison treatment "narrowed the prevention advantage"; above F size, giving the rest to X "met both benchmarks without a loss in prevention"; ~98% meet both benchmarks. |
| 5. Decision-makers can infer | Do not let capacity expire. Once prison treatment is mature, most untreated disease that drives mortality sits with people who stopped injecting. Measure untreated infection at and after release. Nothing operational about how to reach X. |

The decisive gap is between levels 3 and 4. Level 4 presents structural consequences as empirical findings.

**Is the aim meaningful?** Yes, in this form: *how much does mature prison treatment shift the value of
community HCV testing from preventing transmission to preventing liver deaths, and at what community capacity
does the trade-off vanish?* That aim does not need an F/X allocation rule that no service could implement.

**Could a simpler design answer it?** Mostly. The argument rests on three quantities:

- the untreated chronic stock in F and X at 2026 under each history (Table S8);
- acquisitions averted per course in F;
- liver deaths averted per course in X.

A stock-and-flow calculation with Table S8 numbers reproduces every headline direction. The dynamic model is
justified only by reinfection, repeated custody and delayed deaths, and the paper should say so.

**Most defensible reframing.**

- Title: *"How prison-based treatment changes the value of post-release hepatitis C testing in Singapore: a
  modelling study"*.
- Primary estimands:
  1. the untreated stock in each group in 2026 under each history;
  2. absolute acquisitions and liver deaths averted per 1,000 tests in each group;
  3. the capacity above which reassignable tests make allocation irrelevant.
- Lead with the 2019 (factual) history. Present the simultaneous start as a delayed-access stress test.

---

## C. Prioritised issue register

### P0: none confirmed

No single finding invalidates the question or the code. Together, P1-1, P1-2 and P1-3 do invalidate the
abstract and conclusions as written.

### P1: major

**P1-1 ★ The headline effect modification depends on the scale and largely restates an assumption.**
*C · Methodological/interpretation · Effort L*

- **Location.** Abstract Results and Conclusions; Results "How prison treatment changed…" ¶3; Discussion ¶1;
  S5.2; Table S11.
- **Evidence.** Recomputed from `output/scenarios_2026{,_j2019}/scenario_2030_draws.csv` over 2,000 paired
  draws (method in §K).

| Appointments | Additive Γ, pp (as reported) | Residual acquisitions F25/F75, 2026 history | Same, 2019 history | Ratio of ratios |
|---:|---|---|---|---|
| 600 | 12.98 (8.35–15.37) | 2.26 (1.42–4.46) | 2.28 (1.32–4.60) | 1.01 (0.90–1.07) |
| 1,000 | 13.30 (9.26–15.48) | 4.05 (1.65–19.2) | 3.85 (1.45–17.8) | 0.94 (0.83–1.05) |
| 2,000 | 6.65 (2.49–12.00) | 4.79 (1.50–54.6) | 4.27 (1.39–48.4) | 0.91 (0.81–1.00) |

  The share of F75's community-attributable prevention lost by moving to F25 is also unchanged: 0.47 vs 0.44
  at 1,000.
- **Problem.** Under the 2019 history, prison treatment alone gives an 84.4% reduction. At most 15.6 points
  remain for any community programme. The 13.3-point "narrowing" is that lost headroom, which follows from
  τ_J = 9.9/yr. It is not a change in the relative value of F.
- **Consequence.** The headline is true but close to a tautology. "Narrowed the advantage" invites the wrong
  inference that prioritising F matters less. In relative terms it matters as much as before. It matters less
  in absolute terms and against the WHO relative target, because that target is nearly met already.
- **Recommendation.** Report Γ on both scales. Interpret it as "less transmission remained to prevent". Give
  absolute acquisitions averted per 1,000 F tests under each history.
- **Verification.** Rerun the computation and add a ratio-scale column to Table S11.

**P1-2 The high-capacity contrast measures discarded appointments.**
*C · Design · Effort L · Raised in both earlier reviews*

- **Location.** Abstract sentences 5–6; Results ¶ on 5,000/8,000; Fig 3, lower rows; Table S9; Conclusions
  sentence 3.
- **Evidence.**
  - Under the `static` rule, S8000_F75 leaves about 4,750 F slots unused every year (services summary).
  - Under `static_spill`, run in the same batch, F25 and F75 both reach 98.20% at 8,000, and the paired
    mortality Δ is 0.00. At 5,000 they reach 90.20% and 83.55%.
  - Fig 3B is non-monotone (5,000 > 8,000), which is what wasted capacity would produce.
- **Reconciliation.** `critical_review.md` M1 says static and spill agree at 600–2,000. That is wrong at
  2,000: the mortality Δ is 12.23 under static and 8.08 under spill (Audit §2.1).
- **Recommendation.** Make `static_spill` the main rule, or show both. Restate the result as: "above the size of
  F, allocation does not matter if unused tests are reassigned."

**P1-3 Prison size, community size and the F/X split are fixed by assumptions.**
*C/SS · Model/calibration · Effort M*

- **Location.** Methods "Estimating the population at risk"; Results ¶2; S1.2; S3.2; Table S7.
- **Evidence.**
  - **Prison size.** J is 1,733 (1,176–2,631), but 8,725 people were held. The model prison has about 600–650
    antibody-positive people. The 3,367 screened alone had 1,156–1,165 recorded positives.
  - **Target denominator.** The antibody targets come from all screened drug-consumption detainees, but are
    fitted to J, which contains only people who have injected.
  - **Community size.** The first-arrest proxy (108/yr) caps D+F at about 1,880 (S3.2). The fit reaches 11,000
    by predicting 262 first arrests per year and putting 84% of the community in X.
  - **F/X split.** X's share of viraemia is 69.1–70.0% across six fits, including the 3,470 fit. That
    invariance follows from X* = (1−π)Σλ₂J / d̄_X.
  - **Meaning of π.** π is a re-arrest mixture weight, relabelled as "resumes injecting".
- **Consequence.** The size of F relative to the quota drives the whole argument. It rests on how the survey is
  interpreted and on an assumed injecting share.
- **Recommendation.**
  - Report J size and its antibody-positive count as posterior predictive checks in the main text, and state
    the denominator mismatch.
  - In the abstract and Fig 2, describe the 70% share as a consequence of the assumptions.
  - Refit with π = 0.6 and 0.85.
  - Show how the capacity threshold moves with F size. The 3,470 fit already does: 99.6% at 5,000.

**P1-4 Prison treatment is assumed at ~100%, and the headline history is the counterfactual.**
*C (assumption) / EE (real coverage) · Scenario design · Effort L–M*

- **Evidence.**
  - `j_annual_start_probability` is 0.99995, a hazard of 9.9/yr.
  - Wong 2021 (`prison2021`) reports treated patients only (1,001 patients; access "+460%"). It has no
    denominator of infected prisoners, so it cannot support any coverage value (verified from the abstract).
  - The prison-uptake sensitivity (0/50/90%) is run only under the 2026 history. The paper's own estimand, Γ,
    is never tested at realistic coverage.
  - 2019 is the factual history, yet the abstract leads with 2026.
- **Recommendation.**
  - Lead with the 2019 history.
  - Run Γ under the 2019 history at prison uptake 0.5 and 0.9 (`--j-start-year 2019 --j-probability …`).
  - Label 99.995% as a best case.

**P1-5 Liver-death attainment rests on fixed, optimistic natural-history and cure inputs.**
*C (values) / EE · Parameterisation · Effort M*

- **Evidence.**
  - **HCC dominance.** HCC causes 85% of baseline liver deaths.
  - **HCC hazard.** The effective CC/DC→HCC hazard is 0.069 × (1 + 0.78 × 0.93) = 0.119/yr. In isolation that
    is about 45% over five years, above every cited cohort: Japan 30% and the West 17% over five years
    (Fattovich 2004, verified).
  - **ψ_HCC = 0.34.** It comes from one propensity-matched cohort with CI 0.13–0.88 (Dang 2020, verified). The
    model applies it to cancer mortality immediately at sustained virological response (SVR).
  - **ψ_DC = 0.40.** `setup.R:148` attributes it to Pageaux 2022 (0.17–0.96). The abstract read in this
    review says DAA exposure was **not** associated with liver-related death. Status AC: the authors need to
    cite the exact estimate.
  - **φ_CC→DC = 0.07.** It comes from an interferon-era cohort.
  - **Tornado counterexample.** At ψ_HCC = 0.88, S8000_F25 at the posterior mode reaches 64.33% and fails the
    threshold (`output/tornado/tornado_results.csv`; Audit §2.5).
  - **Probabilities used as hazards.** 0.13 and 0.43 are annual probabilities entered as hazards (S2.3).
- **Consequence.** "98.2% met both benchmarks" depends on inputs whose own confidence intervals reverse it.
- **Recommendation.**
  - Rerun on paired posterior draws with ψ_HCC = 0.88, φ_CC→HCC = 0.5 and a Western HCC rate (~0.037).
    Report these beside the 98.2% result.
  - Either propagate natural-history uncertainty (merge the `psa/seeds-100` approach) or relabel every
    interval as conditional on fixed clinical inputs.

**P1-6 ★ The recorded model revision does not reproduce the results.**
*C · Reproducibility/integrity · Effort L*

- **Evidence.**
  - Every `mcmc_run_config.json` and `run_config.json` records `git_sha 07c66bd`. SI S7 says "model revision
    `07c66bd`".
  - At `07c66bd`, the main `community_pwid` in `data/calibration_targets.json` is 3,470, and `setup.R` has
    `p_CC_HCC = 0.014`.
  - The design that actually ran (11,000 on D+F+X, 0.069, 8.22%) stayed uncommitted until `acb4c0c` on
    30 Dec.
  - The run scripts record `git rev-parse HEAD` with no dirty-tree flag. `logs/frozen_20261223_dfx11000/`
    froze the entry scripts, but not `setup.R`, `sim.cpp` or `calibration/`.
- **Consequence.** Checking out the cited revision reproduces the retired model. HEAD is plausibly, but not
  provably, the code that ran.
- **Recommendation.**
  - Cite `acb4c0c` or a tag in S7, and state that the runs used an uncommitted tree later committed.
  - Rerun one main draw at HEAD and confirm it matches archived draw 1 exactly.
  - Record `git status --porcelain` and a source-tree hash in run configs.

**P1-7 ★ Novelty is overstated: the nearest prior work is not cited.**
*C (absence) / PU (content; medRxiv returned 403, so this summary relies on the listing) · Literature · Effort L*

- **Evidence.**
  - `park2025` (medRxiv 10.1101/2025.10.24.25338708) is in `references.bib` but cited zero times. It models
    HCV among PWID in Singapore, inside and outside prison, with an age-structured model. It tests strategies
    targeting current versus former PWID.
  - None of these is cited:
    - Stone 2017, *Addiction*;
    - Stone 2023, *Liver International*, the same prison-versus-community attainment design for New South
      Wales;
    - SToP-C (Hajarizadeh 2021, *Lancet Gastroenterology & Hepatology*);
    - Martin 2016, *Hepatology*.
- **Recommendation.**
  - Cite these and contrast them with the paper.
  - Disclose any overlap in authors, data or code.
  - Narrow the novelty claim to post-release screening of people who stopped injecting, under mature prison
    treatment.

**P1-8 The counterfactual has no HCV care outside the programmes.**
*C (design) · Scenario design · Effort M*

- **Evidence.**
  - There is no community treatment before 2026, and no background clinical care for decompensated cirrhosis
    (DC) or HCC at any time.
  - MOH has subsidised DAAs since 1 Oct 2018 (MOH speech, 25 Jul 2024, verified).
  - The 2015 baseline is an untreated equilibrium.
- **Consequence.** The X mortality benefit is inflated, because every DC or HCC case in X otherwise goes
  untreated. The WHO denominators are hypothetical.
- **Recommendation.** Add a treatment hazard for clinical presentation with DC or HCC, in every stratum from
  2018, and recompute the X advantage.

### P2: moderate

| ID | Status | Location | Problem | Recommendation | Effort |
|---|---|---|---|---|---|
| P2-1 | C | Abstract; Tables S9, S10, S12 "Both (%)" | Two-decimal attainment: 98.20 vs 98.30 is 2 of 2,000 draws. Binomial Monte Carlo SE is 0.3–1.1 pp, likely ×1.4 for MCMC autocorrelation. These are fractions of draws under fixed inputs. | Report whole % or k/2,000 with the MC SE. Call it "fraction of posterior projections". | L |
| P2-2 | C | Abstract; Results ¶ on 5,000 | "Allocation changed only liver deaths" at 5,000: the paired acquisition Δ is −0.00 (−2.65 to 0.00); 278 of 2,000 draws lose more than 1 pp; the minimum is −7.45. | Limit the claim to 8,000, or report the tail. | L |
| P2-3 ★ | C | Methods; S5.3; Results on spending | Allocations are compared at equal appointments, not equal cost. F25 costs S$8.5m more at 1,000. There is no common outcome metric, and the `scenarios_2026_money` runs (fixed budget) go unused. So "135 acquisitions vs 6 deaths" has no decision rule. | Use the fixed-budget comparison, or state that no allocation is recommended. | M |
| P2-4 | C | S5.3 | S$40,405 per course is a list price from before the subsidy, with mixed price years. Sofosbuvir/velpatasvir has been on the Standard Drug List since 1 Aug 2024 (NDF, verified). The US$2,577/week figure could not be verified. | Label it a list price. Add a negotiated-price scenario, e.g. ×0.3. | L |
| P2-5 | C | Methods outcomes; S5.1 | WHO incidence counts new *chronic* infections. The paper uses acquisitions including reinfections. Relative targets are national, not sub-population, criteria (WHO 2023 Table 2.1, fn e, verified). The absolute PWID target of ≤2/100 person-years is not reported. | Report incident chronic infections (S5.1 formula) and the ≤2/100 check. Call the thresholds "analogues". | M |
| P2-6 | C | Abstract Methods | "Calibrated … to an estimate of first imprisonments", but the fit exceeds that estimate 2.4-fold (predictive tail ≈ 0.07). | Reword (see §D). | L |
| P2-7 | C | S1.2; likelihood | Beta precision is 100 at every age, whatever the number screened (102–1,001) or the screening coverage (25–91%). The <20 target, 13/102 vs 6/102 reconstructed, drives the most extreme parameter: contact ×5.1, against ×0.04–0.06 elsewhere. | Refit with 6/102, and justify φ. | M |
| P2-8 | SS | Methods; S4.1 | "X" has no operational counterpart. The model assumes uniform sampling of people never re-imprisoned, 100% attendance, and annual re-testing of people already cured. ETT screened about 270 people in two years, with about 40% referred (MOH 2024, verified). | Call the split an analytical device. Add an attendance scenario below 100%. Reframe X as records-based recall of released people. | L–M |
| P2-9 ★ | C | `Dockerfile` | `COPY . .` with no `.dockerignore`, so the restricted `data/sps.csv` and `output/cleaned_data.rds` enter the build context. The image uses R 4.4.1, but the runs used R 4.5.1. There is no renv lock, and Python dependencies are unpinned. | Add `.dockerignore`. Pin R and packages. | L |
| P2-10 | C | `docs/equations.tex`; `docs/AGENTS.md` | The declared equation reference contradicts the code and SI (see the list below). `docs/AGENTS.md` and `structured_prompt.md` still call 3,470 the main target. | Regenerate from SI S2.4 or mark as superseded. These are protected files, so the author must act. | L |
| P2-11 | C | Table S12 | "Both (%)" describes a different programme (screen everyone) from the other columns (moving 500 of 1,000). | Split the column or rename it. | L |
| P2-12 | C | Refits; S3.3 | Six of seven refits exceed the repository's own R-hat 1.01 criterion (1.011–1.015). Only the worst is reported. | Report all, and check the decision contrasts chain by chain. | L |
| P2-13 | C | SI | Six `[VERIFY]` placeholders remain. Ethics, data access and code availability statements are missing. | Resolve before submission. | M |
| P2-14 ★ | C | Discussion ¶3 | Chaillon also applied 11,000 to ever-injectors (abstract verified), yet estimated 3,855 chronic infections against 1,858 here. "Years and inputs differ" does not explain a twofold gap from the same scale input. | Decompose the difference. | M |

P2-10 detail. `docs/equations.tex` differs from the code and SI in six places:

- ψ is applied to all-cause DC mortality;
- there is no SMR for viraemic people;
- entry uses the Cambodian shares;
- the main target is 3,470;
- n = 105;
- η denotes relapse.

### P3: minor

**Text slips (C)**

- S6 gives "5.8 to 6.7", but the table shows 5.7 (5.746).
- The return-0.10 mortality interval is written "0.0–1.1"; the lower bound is −0.03, so the sign is lost.
- "6 fewer deaths" is a median of 5.6.

**Mislabelled scenario (C).** "All eligible" is described as "unconstrained", but `scenarios_2026.R:166-174`
caps starts at the year-start chronic stock. Pass/fail is unaffected.

**Fragile code (C)**

- `scenarios_2026.R:141,522,575` hard-code the 150-year horizon.
- `sim.cpp:356-358` silently defaults `alpha_DC` to `alpha_DC_pos` (0.8818). The scenarios set it correctly.
- `sim.cpp:551-553` clips negative states without tallying them. The measured effect is ~1e-6/yr.

**Stale comments and guides (C)**

- `likelihood.R:16,67` still say 3,470 and 105.
- `scripts/model/README.md:9` says θ7 where it means θ13.
- `output/scenarios_2026/README.md` describes the retired design.
- `scenarios_2026_pwid_kajang/calibration_source.txt` is mislabelled.
- `docs/result/README.md` overstates what `provenance.json` contains: it holds hashes only.

**Duplication (C)**

- The stage-progression block appears three times in `sim.cpp`, and `idx()` is defined twice.
- `fx_incidence` counts F only.

The independent right-hand-side test mitigates these.

**Other (C)**

- Ten-year exponential age bands keep teenage entrants under 20 for a mean of ten years (acknowledged).
- `/Users/...` paths appear in tracked run configs.

---

## D. Manuscript review

### Major comments

1. **Reframe the central claim** (P1-1, P1-4). Suggested Conclusions sentence 1:
   *"With prison treatment from 2019, less transmission remained for community services to prevent, so moving
   appointments from people still injecting to people who had stopped cost fewer acquisitions in absolute
   terms; the relative reduction from prioritising people still injecting was unchanged."*
2. **Replace the high-capacity result** (P1-2):
   *"Above the number of people still injecting after release, allocation affected neither outcome when unused
   appointments were reassigned; when they were not, giving most appointments to people still injecting left up
   to 4,750 a year unused."*
3. **Report structural results as consequences of assumptions.** The 69.9% share follows from π, X mortality
   and the absence of treatment. Present it that way in the abstract and Fig 2.
4. **Lead with the 2019 history.** Present the simultaneous start as a delayed-access stress test.
5. **Place each sensitivity analysis next to the finding it tests:**
   - prison uptake next to Γ;
   - ψ_HCC next to the liver-death result;
   - spillover next to the high-capacity result.

   Remove the separate closing paragraph that lists them.
6. **Add the omitted literature** (P1-7). Use ETT's real throughput (~135 screens a year) as the scale
   reference for 600 versus 5,000–8,000 appointments.
7. **In the Discussion, state plainly that:**
   - the model's prison is about one-fifth the real size;
   - the comparator has no clinical care;
   - X has no current delivery mechanism.

### Section-level comments

- **Title.** It promises an allocation rule the paper does not deliver. See §B for an alternative.
- **Abstract.**
  - Too many numbers, and the counterfactual history leads.
  - 98.20% is false precision.
  - Methods does not say that clinical inputs are fixed.
  - Keep the last sentence ("That threshold depends on…"), and add that it also depends on prison uptake.
- **Introduction.**
  - ¶1 cites Chaillon for "people with a history of injecting drug use account for most HCV infections".
    Chaillon modelled only that group, so it cannot support a share of all infections. Use a national source.
  - ¶3 states the gap well, but it needs `park2025` and the prison literature.
- **Methods.**
  - Put the two decisive assumptions, with a rationale, at the start of "Screening strategies":
    - 99.995% prison initiation;
    - unused appointments are lost.
  - "Treatment removed people from the infectious numerator at initiation" is a strong assumption. Flag it.
- **Results.**
  - Give the denominator in every sentence that reports a percentage reduction.
  - Split "Progress towards elimination": it mixes three programmes and two histories.
- **Discussion.** In ¶4, drop "probably underestimates liver deaths". The net direction is not established:
  a smaller cohort pulls one way, an HCC hazard above the cohort evidence the other (P1-5).
- **Conclusion.** Sentence 3 does not follow from the results (P1-2), and sentence 1 overstates (P1-1).

### Sentence-level edits

| Location | Original | Problem | Revision |
|---|---|---|---|
| Abstract, Methods | "We calibrated the population … to an estimate of first imprisonments." | The fit exceeds the estimate 2.4-fold. | "…and constrained it by a proxy count of first imprisonments, which the fitted model exceeded 2.4-fold." |
| Abstract, Results | "98.20% of projections met both elimination benchmarks, similar to … (98.30%)" | False precision, and "elimination" overstates. | "98% of posterior projections met both modelled thresholds, as did annual screening of everyone eligible." |
| Abstract, Conclusions | "…met both benchmarks without a loss in prevention." | An artefact of lost capacity (P1-2). | See major comment 2. |
| Results, "HCV infection after release" | "Consequently, 69.9% … were in the group who had stopped." | Reads as an empirical finding. | "Under permanent cessation, the model placed 69.9% … in the group who had stopped; this share was nearly invariant across fits (Table S7)." |
| Results ¶3 | "Earlier prison treatment narrowed the difference in acquisitions between allocations by 13.3 points" | True on the additive scale only. | Add: "On the ratio scale the effect of reallocation was unchanged (ratio of ratios 0.94, 0.83–1.05)." |
| Methods | "Both histories assumed an annual probability of treatment initiation in prison of 99.995%" | Hides how large the assumption is. | "…a treatment-initiation hazard of 9.9 a year (mean 37 days to start) for everyone in prison with chronic infection, a best-case assumption" |
| Discussion ¶1 | "The choice of whom to reach therefore depended on capacity as well as on which outcome…" | The dependence on capacity is mostly lost slots. | "…depended on which outcome the programme valued and, when unused appointments could not be reassigned, on capacity." |

Wording to check throughout:

- "elimination": these are modelled analogues of the targets;
- "enough to screen nearly everyone": true only at the median at 5,000;
- "met": a fraction of draws, not a probability;
- "probably underestimates": the direction is unsupported.

---

## E. Supplementary Information review

**Strengths.**

- S2.4 gives complete equations and a population-balance proof.
- S2.5 shows scale invariance, and S3.2 gives the incompatibility bound.
- Proposition S4.3 is verified numerically to 1e-13.
- The model can be rebuilt from S2–S4, and the code matches.

**Problems**

1. **Defensive density.** Many caveats come without direction or size: S1.1 boundary conventions, S2.3 scale
   paragraph, end of S4.4. State the direction and size of each, or cut it.
2. **Material the main text needs:**
   - the S3.2 bound (D+F ≤ 1,880);
   - J = 1,733 vs 8,725 held;
   - Proposition S4.3;
   - Table S8.
3. **The parameter justification sits outside the SI.** S1.4 points to `docs/assumption_justification.md`.
   Move it into the SI as a parameter table with ranges, and link each range to the sensitivity analysis it
   feeds.
4. **Table S4 inputs are rounded and do not reproduce the stored constants** (0.8810 vs 0.8818).
5. **Table S12 columns mix programmes** (P2-11).
6. **S7 cites the wrong revision** (P1-6), and data availability is still `[VERIFY]`.
7. **ψ_DC source** (P1-5).
8. **Missing:**
   - incident chronic infections;
   - all refit convergence diagnostics;
   - parameter uncertainty ranges.

---

## F. Code review

### Verified correct

- **Force of infection:** orientation, the ×4 factor, θ row scaling, a numerator that excludes t, and the
  zero-denominator guard.
- **Movement:** the generator, mortality, and the placement of ψ and φ.
- **Table values:** Tables S3 and S4 match `setup.R`.
- **Treatment and capacity:**
  - treatment hazards;
  - capacity at the annual reset;
  - eligibility excluding t;
  - retreatment consumes capacity and is costed again;
  - bisection.
- **Outcomes:** calendar alignment; trapezoid rule for annual outcomes and RK4 for event counters.
- **Cost and calibration:** the cost formula, likelihood constants, priors and bounds, and MCMC settings.

### Findings

None of these changes the reported results.

| File:line | Finding | Minimal correction | Changes behaviour? |
|---|---|---|---|
| run configs; `scripts/run_*` | `git rev-parse HEAD` is recorded with no dirty flag (P1-6). | Record `git status --porcelain` and a source-tree hash. Refuse a dirty tree unless `--allow-dirty`. | No |
| `Dockerfile` | Restricted data are in the build context (P2-9). | Add `.dockerignore` covering `data/sps.csv`, `output/cleaned_data.rds` and `logs/`. | No |
| `sim.cpp:356-358` | Silent fallback to `alpha_DC_pos`. | Default to `alpha_DC_neg`, or `stop()` when τ > 0 and the value is missing. | No for current callers |
| `scenarios_2026.R:166-174, 254-265` | The "unconstrained" programme is capped at the year-start stock. | Relabel it, or set `cap = Inf` for `ideal`. | Relabel: no. `Inf`: small (2.17 → 1.74 incidence at one draw). |
| `scenarios_2026.R:141,522,575` | Hard-coded 150-year horizon. | Use `targets$equilibrium_horizon_years`. | No |
| `sim.cpp:551-553` | Clipped mass is not tallied. | Accumulate it, and warn above 1e-6 × W. | No |
| `decision_analysis.R:124-139` | Frontier slopes on duplicate points (Audit §4). | Collapse ties before the dominance loop. | Decision outputs only; not in the manuscript |
| `sbc_mcmc.R:48-59` | The seed is reused (Audit §4). | Continue the RNG stream. | SBC only |
| `likelihood.R:16,67`; `scripts/model/README.md:9` | Stale comments. | Edit them. | No |

### Missing tests that would protect the scientific claims, by priority

1. Proposition S4.3: with the F quota fixed, an X quota of 0 or 6,000 gives identical incidence.
2. `static` and `static_spill` are equal below F saturation and differ above it.
3. Hand-calculated `screen_plan` K_s, RNA_s and cost on a toy state.
4. A full `run_sim` mass-balance check over one policy year.
5. A fixed-draw regression on three or four Table S9 cells.
6. Scenarios use `alpha_DC_neg`.

---

## G. Cross-artifact consistency report

| Claim or component | Manuscript | SI | Code | Output | Status |
|---|---|---|---|---|---|
| Community 10,272 (6,830–15,617); X share 69.9% | Abstract, Results | S3.4, Table S7 | `predict_2015_posterior.R` | `mcmc_reference/model_prediction_2015_draws.csv` | Consistent |
| J 1,733 vs 8,725 held | Results ¶2 | S3.2 | — | same | Consistent; scientifically unresolved (P1-3) |
| 18.8 / 6.4; 5.5 / 5.3; Γ 13.3 | Abstract, Results | S5.2, Table S11 | `scenarios_2026.R` | `scenario_2030_draws.csv` (both histories) | Numbers consistent; scale-dependent (P1-1) |
| 98.20 / 6.90 / 98.30 | Abstract | Table S9 | `static` | same | Numbers consistent; driven by lost slots (P1-2); false precision (P2-1) |
| Prison 99.995% | Methods | S4.2 | `scenarios_2026.R:136-137` | — | Consistent; unsupported by the cited source (P1-4) |
| HCC 0.069 × genotype 3 | Methods | S2.3, Table S3 | `setup.R` | — | Consistent; the effective 0.119 is never stated |
| ψ_DC 0.40 | — | S2.2 | `setup.R:148` (Pageaux) | — | Source conflict (AC) |
| Model revision | — | S7: `07c66bd` | HEAD `acb4c0c` | configs: `07c66bd` | **Inconsistent** (P1-6) |
| Equation reference | — | S2 | `sim.cpp` | — | **`docs/equations.tex` inconsistent** (P2-10) |
| Main target 11,000 on D+F+X | Methods | S1.3 | `calibration_targets.json` | fits | Consistent; `docs/AGENTS.md` and `structured_prompt.md` stale |
| "Unconstrained" all-eligible | Results | S4.1 | capped at year-start stock | — | Minor mismatch (P3) |
| Regimen range | — | S6 text 5.8 vs Table S12 5.7 | — | regimen/norbv | Text slip (P3) |
| Return 0.10 at 8,000 | Discussion "0.0–1.1" | S6 | — | relapse10: −0.03 | Sign lost (P3) |
| 135 acquisitions / 6 deaths / S$8.5m | Results | S5.4 | — | `paired-outcomes.csv.gz` | Consistent |
| Table S8 stocks and starts | Results | Table S8 | — | services summary (medians only) | Consistent; intervals cannot be recomputed per draw |
| Fig 3 | Results | — | `build.py` | draws | Consistent; the non-monotone panel B reveals P1-2 |
| GOAL.md deliverables (PSA, sequenced/greedy, decision analysis) | absent | "not used" (S7) | implemented | `output/` | Thesis goal ≠ paper content; state the scope |

---

## H. Missing analyses

| Analysis | Question | Essential? | Could change conclusions? | Simplest implementation |
|---|---|---|---|---|
| Γ on the ratio scale, plus absolute acquisitions averted per 1,000 tests | Is the interaction real, or only headroom? | **Yes** | Yes, the headline | Existing draws |
| `static_spill` as the main rule | Allocation or wasted capacity? | **Yes** | Yes, the abstract | Existing outputs |
| 2019 history at prison uptake 0.5 and 0.9 | Does Γ survive realistic uptake? | **Yes** | Yes | 2 runs |
| ψ_HCC 0.88, φ_CC→HCC 0.5 and HCC 0.037, on paired draws | Does liver-death attainment survive plausible clinical inputs? | **Yes** | Yes, the 98% claim | 3 runs with `--param-file` |
| J size and antibody positives as a predictive check | Does the model reproduce the prison? | **Yes** (reporting) | Framing | Existing outputs |
| Background DC/HCC care from 2018 | Is the X mortality benefit inflated? | Recommended | Possibly | Code change and rerun |
| Refit at π 0.6 and 0.85 | Is the F/X split robust? | Recommended | Possibly | 2 refits |
| Fixed-budget comparison | What does a budget buy in each group? | Recommended | Framing | `scenarios_2026_money` |
| Incident chronic infections; ≤2/100 person-years | WHO-aligned endpoint | Recommended | Unlikely | S5.1 formula |
| Attendance below 100% | Is saturation realistic? | Optional | Possibly | One parameter |
| <20 target of 6/102 | Is the <20 contact multiplier an artefact? | Optional | Unlikely | 1 refit |

**Removable without loss:**

- two of the three injecting-share refits;
- the "age shares only" and "chronic burden" rows (one SI line);
- the genotype 10%/50% rows;
- one of the two ribavirin rows.

None of them tests an assumption that could reverse a conclusion.

---

## I. Adversarial defence questions

**Editor**

1. What does this add to `park2025` and to Stone 2023?
2. Which history describes Singapore, and why does the abstract lead with the other?
3. Who would deliver screening to "people who stopped injecting and were never re-imprisoned"?

**Epidemiologist**

4. The antibody targets come from all detainees. What fraction injected, and what prevalence does that imply
   among those who did?
5. Teo surveyed "people who inject drugs". What evidence puts 84% of them among people who have stopped?
6. With the same 11,000, why does Chaillon estimate twice the chronic burden?

**Modeller**

7. On the ratio scale the interaction disappears. Why is the additive scale the right one?
8. Is the 69–70% X share anything other than (1−π)/d̄_X?
9. What is Γ at 50% prison uptake under the 2019 history?
10. Which cohort supports a CC→HCC hazard of 0.119/yr?

**Biostatistician**

11. What does "98.20%" estimate, and what is its Monte Carlo SE?
12. Why use equal Beta precision when 102–1,001 people were screened per age, with 25–91% coverage?
13. Are the decision contrasts stable across chains in refits that fail R-hat?

**Health economist**

14. What does a fixed budget buy in each group?
15. Is S$40,405 the 2026 public-sector price after Standard Drug List listing?
16. Why discount costs but not events?

**Research software engineer**

17. Checking out `07c66bd` gives the retired model. Which commit produced Table S9?
18. Why are the restricted records in the Docker build context?

**Policymaker**

19. ETT screens about 135 people a year. What should I do with 600 tests, not 8,000?
20. If prison treatment already reaches almost everyone, is the binding constraint community allocation or
    linkage to care after release?

---

## J. Revision roadmap, in dependency order

1. **Fixes to claims that need no new runs.**
   - Report Γ on the ratio scale (P1-1).
   - Make `static_spill` the main rule (P1-2).
   - Correct the provenance, and check one draw reproduces exactly (P1-6).
2. **Checks and corrections.**
   - Report J size and antibody positives (P1-3).
   - Resolve the ψ_DC source (P1-5).
   - Fix the Dockerfile (P2-9).
   - Regenerate or retire `equations.tex` (P2-10).
3. **Reanalyses.** These can run in parallel. **Do not rewrite prose until they are done.**
   - 2019 history at prison uptake 0.5 and 0.9 (P1-4).
   - ψ_HCC, φ and the HCC rate on paired draws (P1-5).
   - Background clinical care (P1-8).
   - The π refits (P1-3).
4. **Framing.**
   - Retitle, and lead with the 2019 history.
   - Place each sensitivity analysis next to the finding it tests.
   - Move the S3.2 bound, Proposition S4.3 and Table S8 into the main text.
   - Add the omitted literature (P1-7).
   - Present X as an analytical device (P2-8).
5. **Reproducibility.**
   - Add a dirty-tree guard, a renv lock and `.dockerignore`.
   - Add the tests listed in §F.
   - Archive the per-draw services files.
6. **Writing.**
   - Apply the §D edits.
   - Round attainment to whole percentages.
   - Fix the P3 slips.
   - Resolve the `[VERIFY]` placeholders.
   - Update the stale guides.
7. **Optional.**
   - Attendance below 100%.
   - The <20 refit.
   - The fixed-budget comparison.
   - Prune the redundant refits.

---

## K. Review coverage and limitations

**Read in full**

- `docs/result/Manuscript.md`;
- `docs/result/Supplementary Information.md`;
- `docs/critical_review.md`;
- `docs/result/Audit.md` (§§1–4);
- `docs/AGENTS.md`;
- root `README.md`, `GOAL.md`, `TODO.md` and `DONE.md`;
- the guides for `docs/`, `docs/result/`, `data/`, `output/` and `scripts/`.

**Read by delegated reviewers** (findings re-checked where stated)

- `scripts/model/{sim.cpp,setup.R,genotype.R}`, `scripts/calibration/*` and `scripts/scenarios_2026.R`;
- `docs/equations.tex` and `tests/*`;
- the scenario and calibration outputs cited above;
- `docs/result/{build.py,review.py,provenance.json}`;
- `Dockerfile`, `requirements.txt` and `.gitignore`.

**Figures inspected:** `model.png`, `burden.png`, `allocation.png`.

**Not inspected**

- `data/sps.csv` and `output/cleaned_data.rds`: restricted; aggregates only.
- `preprocess.R` and the Stan survival fits: not rerun.
- `decision_analysis.R`, `cell_values.R`, and the greedy and two-phase families: not used in the manuscript,
  beyond what Audit found.
- `figures.py`.
- The Word and PDF builds.
- The `psa/seeds-100` branch.
- `docs/HepC_Modelling.zip`.

**Executed**

- `Rscript scripts/run_tests.R --scope all`: 9 files, 258 checks, 0 failures, 9.2 s.
- Short scratch simulations:
  - mass balance: residual ~1e-6/yr;
  - Proposition S4.3: differences ≤ 2.6e-13;
  - acute-stock balance against `annual_events`: agreement to 2e-5;
  - 2015 equilibrium: 2016 matches 2015 to 1e-5;
  - time step 1/365 vs 1/3650: difference ~1e-6.
- An independent recomputation, with R `quantile` type 7, of:
  - every abstract and Results number;
  - Tables S6–S12;
  - draw pairing;
  - the `static_spill` contrast.

  All match after rounding, apart from the three P3 text slips.
- Ratio-scale Γ:
  - join the F25 and F75 `incidence_reduction` values by draw within each history;
  - residual ratio = (1 − r25)/(1 − r75);
  - ratio of ratios = exp(log ratio₂₀₁₉ − log ratio₂₀₂₆).

  The scratch script was temporary. It can be rebuilt in about 20 lines of `data.table`.
- `git show 07c66bd:` on the targets file and `setup.R`.

**Not run**

- Calibration, MCMC or the full scenario driver.
- `build.py` and `review.py`: both overwrite tracked files.
- Any new sensitivity scenario. All proposed reanalyses are unexecuted.

**External evidence**

- *Verified:*
  - population surveys: Teo 2019, Quaye 2023 (full text);
  - prior modelling: Chaillon 2021 (abstract), Stone 2017 and 2023, Martin 2016;
  - prison treatment: Wong 2021 (abstract), Hajarizadeh 2021;
  - targets, policy and pricing: WHO 2023, the 2024 MOH ETT speech, the NDF listing;
  - cure effects and natural history: Dang 2020, Morgan 2013, Fattovich 2004, Yoshida 1999, Micallef 2006;
  - transmission and mortality inputs: Boelen 2014, Smith 2018, Larney 2020.
- *Partially verified:* `park2025` (listing only), van Santen 2014 (secondary source), van der Meer 2012.
- *Not verified:*
  - the Wong 2019 weekly price;
  - Ikeda 1993;
  - the Pageaux 2022 estimate behind ψ_DC = 0.40.

**Remaining uncertainties**

- Whether HEAD is exactly the code that ran.
- Real prison treatment coverage.
- The share of detainees who inject.
- The content of `park2025` and any author overlap.

---

## L. Reconciliation with the earlier reviews

**Agreed and re-verified**

- wasted capacity;
- prison size and target denominator mismatch;
- the structural X share;
- overconfidence from fixed inputs;
- ~100% prison uptake;
- no background clinical care;
- the ψ_HCC tornado counterexample;
- the operational meaning of X;
- the Park preprint;
- Monte Carlo precision;
- refit R-hat.

**Corrected.** `critical_review.md` M1 says static and spill agree at 600–2,000. At 2,000 they differ: mortality
Δ 12.23 vs 8.08.

**New in this review**

- P1-1: the effect modification depends on the scale.
- P1-6: provenance points to the wrong revision.
- P2-3: allocations compared at equal appointments but unequal cost.
- P2-9: restricted data in the Docker build context.
- P2-10: details of `equations.tex` contradicting the code.
- P2-14: the twofold burden gap with Chaillon.
- The conflict over the ψ_DC source.
- The misused citation in Introduction ¶1.
- The omitted prison-modelling literature.
- The Standard Drug List pricing.

### Final self-check

- **The question itself was challenged.** §B replaces the allocation framing with headroom and leverage per test.
- **The code is faithful, so the vulnerabilities are in the assumptions.** This is the review's central
  conclusion.
- **Assumptions that could reverse a conclusion:**
  - prison uptake → Γ;
  - ψ_HCC and the HCC hazard → liver-death attainment;
  - reassignment of unused slots → the high-capacity claim;
  - π and the survey interpretation → F size → the capacity threshold.
- **Proportion.** P3 items are grouped, and none was promoted.
- **Strength of evidence.** P1-1 and P1-6 were computed or checked directly. P1-7's claim about `park2025`'s
  content rests on a listing and is marked PU.
