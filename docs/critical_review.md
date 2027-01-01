# Adversarial review: "Allocation of hepatitis C screening after prison release in Singapore"

Reviewed 30 Dec 2026 against commit `acb4c0c` (branch `review/liver-deaths-recalibration`):
`docs/result/Manuscript.md` and `Supplementary Information.md` read in full, plus `scripts/model/sim.cpp`,
`scripts/scenarios_2026.R`, `scripts/calibration/{likelihood,model_metrics}.R`, the main MCMC outputs
and `output/scenarios_2026/scenario_2030_summary.csv`.

**What was run:** `Rscript scripts/run_tests.R --scope unit` (7 files pass) and `--scope integration`
(2 files pass). Read-only queries of saved outputs (below). **Not run:** calibration, MCMC,
scenario simulations, `review.py`/`build.py` (they overwrite tracked files). The Singapore Prison Service
(SPS) record-level data were not inspected. No external literature was checked in this pass. Claims about
cited papers are flagged where they need checking.

## 1. Verdict

Major revision, close to reject in its current framing. The model code is careful and internally tested.
The problem is upstream of the code. The headline contrast is either **built in by assumption** or, at high
capacity, **an artefact of discarding appointments**. The model also **cannot reproduce the prison
population**, which is the mechanism the paper is about. The quoted probabilities of meeting the WHO targets
condition on fixed natural history, so they are much too confident.

**The strongest case for rejection.** Three things drive the paper's three findings. (i) In the model,
X cannot transmit (S4.3 proves it), so moving tests from F to X must cost prevention. (ii) Prison treatment
is set at an initiation hazard of about 9.9 a year, and F returns to prison about every two years. Earlier
prison treatment therefore must shrink what community screening of F can add. (iii) Once unused
appointments are reassigned, which the repository has already simulated, allocation stops mattering at
5,000 to 8,000 appointments. What remains to estimate is magnitude. That magnitude depends on a population
scale chosen by interpretation (a survey of people who inject applied to ever-injectors) and on a prison
size the model misses by a factor of five.

## 2. Five levels: intent, model, results, claims, legitimate inference

| Level | Content | Gap |
|---|---|---|
| Intended (GOAL.md, `structured_prompt.md`) | Sequenced and greedy allocation rules, a decision analysis with chance constraints and discounted events, and a probabilistic analysis over all inputs | None of these appear in the paper. The driver runs them (`two_phase`, `greedy`, `_sp`, money mode) and the SI says it "does not use" them |
| Model investigates | Fixed F/X shares with unused slots **lost**, near-universal prison treatment, permanent cessation, no community treatment before 2026, untreated 2015 baseline | The comparison mixes allocation with wasted capacity |
| Results show | Within these assumptions: F tests prevent infections and X tests prevent liver deaths; the size of each depends on the prison history | Mostly structural; magnitude depends on scale |
| Manuscript claims | "Earlier prison treatment narrowed the prevention advantage"; "giving the remaining appointments to people who had stopped met both benchmarks without a loss in prevention" | The second claim is true, but the paper's own spillover runs show the 25-vs-75 contrast at 8,000 is about using capacity, not about allocation |
| Decision-makers can infer | Don't let screening capacity go unused. Prevalence among current injectors is not enough to target screening. People leaving prison with untreated infection are worth counting | Much less than the abstract implies; nothing about an operational X programme |

## 3. Major issues

### M1. At 5,000 and 8,000 appointments the allocation contrast measures discarded capacity

Under `static`, "Unused appointments stayed with their assigned group" (Methods). At 8,000 and 75% to F, F
uses 1,233 of 6,000 slots (Table S8), so about 4,800 appointments are thrown away. The repository already
contains the spillover version (`S8000_F75_sp`; values from `output/scenarios_2026/scenario_2030_summary.csv`):

| Strategy | Liver-death ratio 2030/2015 | P(both targets) |
|---|---:|---:|
| `S8000_F25` | 0.273 | 0.982 |
| `S8000_F75` (slots lost) | 0.399 | 0.069 |
| `S8000_F75_sp` (slots reassigned) | 0.270 | 0.982 |
| `S5000_F75` (slots lost) | 0.471 | 0.000 |
| `S5000_F75_sp` | 0.306 | 0.836 |

The abstract's 98.20% vs 6.90%, the "12.5 points (6.7–16.3)" liver-death contrast at 8,000 and half of
Fig 3 therefore show the cost of an allocation rule no programme manager would use. At 600 to 2,000
appointments `static` and `static_spill` give the same results, so the low-capacity findings stand.

**Fix (no new runs):** report `static_spill` as the main family, or present both. Rewrite the
high-capacity result as "above the size of F, allocation does not matter if unused appointments are
reassigned". **Could this change the conclusion?** Yes, for the abstract's final two Results sentences and
the third Conclusions sentence.

### M2. The model cannot reproduce the prison, and the antibody targets are fitted to the wrong denominator

- Fitted J = 1,733 (1,176–2,631) against 8,725 held for drug consumption.
- J has about 459 viraemic people (`model_prediction_2015_draws.csv`). With J viraemic share 0.27 and
  seroprevalence near 0.35, that implies roughly 600 to 650 antibody-positive people in the whole modelled
  prison. Among the 3,367 detainees screened (39% of those held), **1,156 to 1,165 were recorded
  antibody-positive** (Table S2). The modelled prison cannot hold the positives that were actually observed
  in a subset of it.
- The six antibody proportions describe all screened drug-consumption detainees. The model fits them to J,
  which contains only people who have injected. If, as the Hong Kong share implies, most detainees never
  injected, the targets understate prevalence among people who inject. If instead most detainees did
  inject, J is about five times too small. Either way, fitting proportions while ignoring counts hides the
  conflict. S2.5 shows the proportions are invariant to scale, so the data barely touch the scale that
  determines how far a fixed quota reaches.
- Screening coverage ranges from 91% (<20) to 25% (50–59) of people held (Table S2). That pattern points to
  selective testing, but the Beta(φ = 100) term treats every age as equally informative and unselected.

**Fix:** (a) make J's size, or its antibody-positive count, a target or at least a reported posterior
predictive check in the main text. (b) State what share of detainees inject. This could be estimated from
SPS admission-offence or urine data if available. Then either restrict the antibody targets to people who
inject or model a non-injecting detainee stratum. (c) Show how the high-capacity threshold moves with J
scale. **Could this change the conclusion?** Yes. The threshold claim ("once capacity exceeded the number of
people still injecting after release") depends on F ≈ 1,250, and F is fed only by prison releases.

### M3. The population scale comes from an interpretive choice, and the 70% "finding" is structural

- Teo 2019 estimated people **who inject drugs**. The main fit applies 11,000 to D + F + X, so the model
  reaches the target with 8,569 people who stopped and only 1,675 current injectors (D + F). The survey's
  object becomes mostly former injectors. The paper's argument that a contact "may have stopped injecting"
  explains some slippage, not a factor of 6.6.
- Hitting 11,000 needs 262 first imprisonments a year against a proxy of 108 (2.4×). S3.2 proves that the
  proxy caps D + F at about 1,880. The data conflict, and the negative binomial (size 5) together with
  entry bounds ≥ 1 decide the outcome. The abstract still says the model was "calibrated … to an estimate
  of first imprisonments". The fit rejects that estimate, so the wording should change.
- The X share of viraemia stays at 69–70% across all six permanent-cessation fits (Table S7), including the
  3,470 refit. That invariance says the share is set by π = 0.724, X mortality and the absence of treatment,
  not by the data. S2.2 shows X* ∝ (1−π)·releases / d̄_X. Present it as a consequence of assumptions. At
  present it is reported as an empirical result in the abstract and in Fig 2.
- π is a mixture weight for **re-arrest** (Table S1 note). Treating it as the share who **resume injecting**
  equates people who inject without arrest with X, and people re-arrested for non-injecting use with F.
  Both errors move the F/X split, which is the paper's central quantity. Add a sensitivity on π (for
  example 0.6 and 0.85, refitted).

### M4. The uncertainty intervals and target probabilities are overconfident

Only the 13 calibrated parameters vary. Natural history (progression, ψ, φ, μ_DC, μ_HCC), π, the release and
re-arrest hazards, the SMR, the contact pattern, prices and the initiation probabilities are all fixed
(S3.3, S7). Two results show what this does:

- "Prison only" liver-death reduction 29.1% (28.1–30.1): a two-point interval for a four-year projection of
  liver mortality.
- Reporting 98.20% against 98.30% to two decimals. The Monte Carlo standard error alone is about 0.3
  points with 2,000 draws, so the two numbers are indistinguishable. Neither is a probability of meeting
  the targets. Each is the share of draws meeting them given one set of fixed clinical inputs.

GOAL.md lists "probabilistic analysis over all inputs" as deliverable 1. It exists on `psa/seeds-100` and
has not been merged. **Fix:** at least propagate natural history, ψ/φ and π by drawing them alongside θ in
the scenario driver. Report target attainment to whole percentages with a clear statement of what it
conditions on. Until then, call the intervals "posterior intervals for the calibrated parameters only" in
the abstract.

### M5. Prison treatment is set near 100%, and the main history in the abstract is the counterfactual

- `j_annual_start_probability` = 0.99995, which means a hazard of 9.9 a year and a mean of about 37 days to
  start, uncapped, for every chronic person in J (`scenarios_2026.R:137`). With F re-imprisoned roughly
  every two years, F is almost fully treated through prison. The paper's headline narrowing (13.3 points)
  mostly restates this assumption.
- Singapore began prison DAA treatment in 2019 (the manuscript cites Wong et al. 2021). The 2019 history is
  therefore the factual one and 2026 is the counterfactual. The abstract leads with the counterfactual
  (18.8 points) and gives the factual history second.
- Sensitivity to prison uptake (0/50/90%, Table S12) is run only under the 2026 history. The paper's key
  estimand, the modification Γ by prison history, is never tested under realistic coverage.
- Wong et al. 2021 presumably reports actual treatment numbers and uptake in Singapore prisons; **verify**.
  If so, those data could anchor a realistic prison coverage in place of an assumed one.

**Fix:** lead with the 2019 history. Run the 2019 history at J coverage 0.5 and 0.9 (`--j-start-year 2019
--j-probability …`) and report Γ under each.

### M6. The counterfactual world has no HCV care outside the programmes

- The model allows no community treatment before 2026 and no background clinical care at any time. D is
  never treated. The 2015 reference is an untreated equilibrium. In reality, people with decompensated
  cirrhosis or HCC present to hospitals and are treated there. DAAs were also available in Singapore's
  community before 2026 (**verify** the subsidy timeline).
- Consequences: (a) the 2015 denominators for the WHO relative targets are hypothetical, not Singapore's
  2015. (b) The liver-death benefit of screening X is inflated, because the comparator lets every DC/HCC
  case in X go untreated. (c) "Prison only" costs and effects are not those of current practice.
- **Fix:** add a background clinical-care hazard for DC and HCC (and optionally CC) in every stratum from a
  stated year, and report the X mortality advantage with it on. Describe the 2015 baseline as "untreated
  equilibrium" wherever WHO targets are mentioned.

### M7. Liver-death outcomes rest on immediate observational effects of cure in HCC

HCC accounts for 34.9 of 41.1 liver deaths a year (85%). Cure cuts the HCC death hazard from 0.43 to 0.146
(ψ_HCC = 0.34, Dang et al. 2020) and the CC→HCC rate by 77% (φ = 0.23), both immediately at SVR.
`setup.R:148-149` records ψ_HCC 95% CI 0.13–0.88. These are confounded observational associations; the
SI concedes the exchangeability problem (S2.3). The "NC and CC only" sensitivity does not isolate ψ_HCC.
**Fix:** one-way runs at ψ_HCC = 0.88 and 1.0 and φ_CC_HCC = 0.5; report how the X mortality advantage and
target attainment change. This is the single cheapest analysis that could reverse "X screening prevents
liver deaths enough to meet the 65% target".

### M8. The policy lever has no operational counterpart

The model assumes a programme can identify and sample uniformly from "people released from prison who
stopped injecting and were never re-imprisoned" (8,494 people), with 100% attendance, and can reach nearly
all of them every year at 8,000 appointments. X is defined by the absence of contact with services. The
paper never says who would invite these people or how. The obvious real-world lever is recall of everyone
released in the past N years from SPS records, regardless of injecting status. That mixes F and X, and
`structured_prompt.md` item 4 places it out of scope. Educate, Test, Treat! works through halfway houses at
release, which is again not an F/X split. **Fix:** either reframe the comparison as "outreach to people who
inject (F)" versus "records-based recall of people released (F + X)", or state in the Discussion that the
F/X split is an analytical device with no current delivery mechanism, and add attendance below 100%.

## 4. Moderate issues

1. **Mismatched discounting.** Costs are discounted at 3% and events are not (Methods). The specification
   requires both to be discounted. Without a cost-effectiveness ratio this changes nothing yet, but S$ per
   death averted is implied by S11 and would be biased.
2. **Equal precision across ages.** The Beta term uses φ = 100 at every age, whatever the number screened
   (102 to 1,001). Either justify it as deliberate overdispersion for structural error or use n-based
   precision. This decides how much the under-20 group (13% target vs 6% reconstructed) drives the
   contact multiplier of 5.1.
3. **Unresolved data discrepancy.** Below age 20 the target implies 13/102 positives, but the records give
   6/102 (Table S2, `[VERIFY]`). It matters because the <20 contact multiplier is the most extreme
   parameter. Refit with 6/102 or show that it makes no difference.
4. **Exponential ageing with ten-year bands.** Teenage entrants stay below 20 for a mean of ten years
   (S2.2, acknowledged), which inflates under-20 person-time and confounds age-specific contact. This is
   minor for the allocation question but should be listed as a limitation.
5. **Probabilities entered as hazards.** μ_DC 0.13 and μ_HCC 0.43 are annual probabilities used as hazards
   (S2.3 acknowledges this). Liver deaths are already "likely underestimated"; this adds to the bias in the
   same direction.
6. **Wording that overstates.** "Calibrated … to an estimate of first imprisonments" (M3). "Met both
   elimination benchmarks" for an acquisition measure that WHO does not use (the SI states this; the
   abstract does not). "Earlier prison treatment narrowed the prevention advantage" without noting that
   the narrowing follows from the ~100% assumption.
7. **Table S12.** The "Both (%)" column refers to a different programme (screening everyone eligible) from
   the other columns (the 500-of-1,000 transfer). Split it into a separate table or rename it.

## 5. Code, tests and reproducibility

**Correct as far as I checked:** the `sim.cpp` RHS matches the SI's equations (S2.4) for D/F/J/X, liver
progression, φ/ψ placement, relapse and capacity bisection. The trapezoidal annual events in
`model_metrics.R` match S5.1. The prior is data-independent (`likelihood.R:25-35`), contrary to the
contract (below). The test suite covers indexing, likelihood, an independent RHS and pipeline wiring.

Findings:

1. **The authoritative contract is stale.** `docs/AGENTS.md` (called authoritative in `AGENTS.md`) says the
   main community target is 3,470, the main entry share is Cambodian, the MCMC prior is Normal(best fit,
   0.20) and equilibrium is checked over five years. The code and the paper use 11,000, the Hong Kong
   8.22% share, a fixed zero-centred prior and a ten-year window. `docs/structured_prompt.md` also says the
   main target is 3,470. Anyone rebuilding from the contract would reproduce the wrong analysis. The file
   is protected, so the author must make this update.
2. **Folders whose status is unclear.** `output/scenarios_2026_comm11000` and `scenarios_2026_pwid_kajang`
   predate the 23 Dec redesign (11,000 is now the main analysis; Kajang is now `share_kajang`). Check their
   `calibration_source.txt`, then delete them or label them as superseded in `output/README.md`.
3. **Mass clipped silently.** `sim.cpp` sets negative states to zero after each day without recording how
   much mass is removed. Accumulate the clipped mass and assert it stays below, say, 1e-6 of the total.
   This changes no results if the solver behaves.
4. **No test for the M1 behaviour.** No test asserts that `static` and `static_spill` agree below
   saturation and differ above it. One test would have made the M1 artefact visible.
5. **Two-decimal output.** `build.py` prints target probabilities to two decimals; round to whole
   percentages (M4).
6. **Known open items.** `cost_evidence.csv` has unquoted commas (TODO item 8). The ribavirin price comes
   from an online retail listing in an unstated currency. Ethics, data access and code availability are all
   still `[VERIFY]`. That is acceptable for a draft but blocks submission.
7. **Restricted data.** SPS records cannot be shared, but the paper's survival fits and targets enter only
   as aggregates (Tables S1–S2). Shipping those aggregates with `mcmc_draws.csv` would let a reader rerun
   every projection. Say so in the availability statement.

## 6. Manuscript

- **Title and aim.** "Allocation of hepatitis C screening" promises a decision rule. The paper compares
  three fixed shares, one of which wastes capacity. Either deliver the sequenced/greedy and spillover
  results (already computed) or retitle around what is shown, for example "How prison treatment changes
  the value of post-release HCV screening in Singapore: a modelling study".
- **Introduction.** The gap is stated in one paragraph (para 3) and is sound. Add the evidence that
  matters for the question: real prison treatment coverage in Singapore since 2019, and what is known
  about cessation and relapse after release.
- **Methods.** Move the 99.995% assumption and the "unused appointments stay" rule into the first
  paragraph of the strategies section, with their justification. They drive the results. The
  population-at-risk section is clear and candid. Keep it.
- **Results.** The order follows the aim. Fold the sensitivity analyses into the paragraphs whose findings
  they test (prison coverage next to Γ; ψ next to the liver-death results; spillover next to the
  high-capacity result), not into a closing list. State denominators (whole model vs post-release) in
  every sentence that gives a percentage reduction.
- **Discussion.** It is candid about the population-size problem. It should also say plainly that (i)
  the X-cannot-prevent-infections result is structural, (ii) the model's prison is five times smaller than
  the real one, and (iii) the comparator has no clinical care. The final paragraph (measure how many people
  leave prison with untreated infection) is the paper's most defensible contribution. Make it the main
  message.

## 7. Prioritised actions

| # | Action | New runs? | Could change a headline? |
|---|---|---|---|
| 1 | Report `static_spill` alongside or instead of `static`; rewrite the high-capacity claims (M1) | No | Yes |
| 2 | Lead with the 2019 history; run Γ at J coverage 0.5/0.9 under the 2019 history (M5) | 2 scenario runs | Yes |
| 3 | ψ_HCC = 0.88/1.0 and φ_CC_HCC = 0.5 one-way runs (M7) | 3 scenario runs | Yes (liver-death target) |
| 4 | Report J size and antibody-positive count against SPS; decide on the denominator for the antibody targets (M2) | Check: none; fix: refit | Possibly |
| 5 | Background clinical care for DC/HCC (M6) | Code change + rerun | Possibly (X benefit) |
| 6 | Propagate natural history and π uncertainty, or relabel the intervals; whole-percent probabilities (M4) | Merge PSA or relabel | Changes the confidence of every claim |
| 7 | π sensitivity, refitted (M3) | 2 refits | Possibly (F/X split) |
| 8 | Reframe the X arm as records-based recall or state that it has no delivery mechanism (M8) | No | Framing |
| 9 | Update `docs/AGENTS.md` and `structured_prompt.md`; label stale output folders (§5) | No | No |
