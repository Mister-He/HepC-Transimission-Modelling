# 09 Intervention mechanism, counterfactuals and economic/decision analysis (reviewer A6)

Recomputations are in `review/technical_audit/checks/a6_*`. Line numbers refer to `scripts/scenarios_2026.R` at sha256 `a2f73…`. This differs from the snapshot (`b604d…`) only by the `--background-care` lines 42–48, 152 and 738.

## 1. How appointments become treatment (verified in code)

| Step | Implementation | Assessment |
|---|---|---|
| Eligible pool | Year-start N = u+a+c+r in F or X; people on treatment excluded (`screen_plan`, :170-183) | Correct as specified |
| Tests | S = min(quota, N); RNA tests = S(a+c+r)/N; RNA-positive = S(a+c)/N; capacity K = S·c/N·linkage | Matches SI S4.1 |
| Starts | Hazard −log(0.01)/yr on all chronic in the stratum, capped at K in the ODE (:143-145, :217, `sim.cpp` capacity events) | Pooled. The cap can be filled by people never "screened" (mid-year releases, new chronic infections), but total starts stay ≤ K |
| Memory | None. The same people can be re-sampled every year | Acknowledged (Manuscript.md:71) |
| Attendance | 100%; linkage 1.0 in the main analysis | Upper bound |
| X identification | Uniform random sampling of everyone who has stopped injecting; no identification cost | No delivery mechanism (Manuscript.md:69, :125) |
| Prison | Hazard −log(5e-5) ≈ 9.9/yr (mean 37 days); no cap; tests costed per entry (`j_tests`, :159-168) | Upper bound. Stock at launch is treated without tests |
| Double counting | A course started in J and finished in F/X is not recounted; retreatment is recounted | None found |
| Unused slots | `static`: lost. `static_spill`: moved to the other group (`stratum_tests`, :417-420) | Verified |

Recomputed eligibility in 2026 (`a6_contrasts2.out`, medians):

- F eligible: 1,233. F chronic: 388.
- X eligible: 8,494. X chronic: 970.
- Under S8000_F75, 6,000 F slots with 1,233 used leaves about 4,767 unused each year. This matches "about 4,800".

## 2. Counterfactual structure

- **Baseline:** the untreated equilibrium of 2015 (no prison, community or hospital DAA ever). This is also the denominator for every percentage.
- **Shared inputs across histories:**
  - Both histories share the draw sample (same rows, ids identical: `a6_contrasts.out`).
  - Both share the 2015 state and every fixed input.
  - They differ only in when J treatment starts: 2016–2025 at equilibrium versus J from 2019.
- **Pairing:** contrasts are paired within draw. Γ is a within-draw difference-in-differences.
- **Costs:** costs before 2026 are excluded.

## 3. Issues: scenarios and intervention (SCN)

### SCN-01 (P2): "Below 5,000 neither group had spare capacity" is false at 2,000 appointments

- **Evidence status:** Computationally reproduced.
- **The claim:** Manuscript.md:99 says "Below 5,000 appointments neither group had spare capacity, and reassignment changed the results little."
- **Spare capacity exists at 2,000:** S2000_F75 gives F 1,500 slots against 1,233 eligible (95% UI 839–1,900). Slots go unused every year in most draws (`a6_contrasts2.out`).
- **The contrast changes by about a third:**
  - 2026 history: liver-death contrast F25 − F75 is 12.2 (8.3–15.3) with slots lost, versus 8.1 (3.8–10.4) with reassignment.
  - 2019 history: 8.9 versus 6.3.
- **Consequence:** part of the 2,000-appointment mortality advantage of X allocation is also a lost-capacity artefact.
- **Minimal fix:** correct the sentence and report the `_sp` contrast at 2,000.

### SCN-02 (P3): the "−0.3 points" reassignment contrast is mislabelled

- **Evidence status:** Computationally reproduced.
- **The claim:** Manuscript.md:99 says the reassigned 25% and 75% allocations differ by −0.3 points (−0.5 to 0.0) in liver deaths at 8,000.
- **What the data show:**
  - S8000_F25_sp − S8000_F75_sp is exactly 0.00 (0.00–0.00).
  - −0.25 (−0.50 to 0.03) is S8000_F25 − S8000_F25_sp, that is, static versus reassigned at 25%.
- **Related SI error:** the SI says "The 25% rows are unchanged by reassignment at these ceilings". This is not exact at 5,000 and 8,000.
- **Minimal fix:** relabel.

### SCN-03 (P2): the "narrowing" by earlier prison treatment (Γ) is mostly a floor effect

- **Evidence status:** Computationally reproduced (`a6_residual.out`).
- **Different residuals:** prison treatment alone already leaves very different amounts of acquisitions to prevent in 2030: 48.6% of the 2015 count (2026 history) versus 15.6% (2019 history).
- **Scaled by that residual, the 1,000-appointment transfer loses almost the same share in both histories:**
  - 39.4% (27.5–45.4) of residual acquisitions in the 2026 history.
  - 36.5% (23.4–42.5) in the 2019 history.
  - 40.0% at 50% coverage from 2019, and 42.5% at 50% from 2026.
- **Interpretation:** Γ = 13.3 points mainly reflects that earlier prison treatment removes acquisitions regardless of allocation. It does not show that allocation matters less. The absolute statement ("adds little prevention": 5.5 pp ≈ 6 acquisitions in 2030) is valid. The causal reading of "earlier treatment narrowed the difference" (abstract, Discussion :115) overstates the interaction.
- **Minimal fix:** report the contrast relative to the prison-only residual next to the percentage points.

### SCN-04 (P1): the comparator has no background DAA or hospital care, so the liver-death benefit is overstated

- **Evidence status:** Confirmed through source inspection. Magnitude needs further computational verification.
- **What is missing:**
  - The comparator has no treatment of DC/HCC outside the programmes.
  - It has no community DAA before 2026 (subsidised DAAs in Singapore from about 2018).
- **Effects:**
  - The 2030 decline under prison-only (29.1%) is understated.
  - The F/X stock at launch is overstated.
  - The mortality gain from reaching X is inflated.
- **What the manuscript says:** it acknowledges this (Manuscript.md:127) but does not quantify it.
- **Concurrent fix:** a `--background-care` flag was added to `scenarios_2026.R` after the snapshot. No outputs exist yet.
- **Minimal fix:** run the 2026 and 2019 histories with background care (for example annual probabilities 0.2 and 0.5 from 2018) and report the S1000/S8000 contrasts and benchmark shares. No recalibration is needed because the 2015 state is unchanged.

### SCN-05 (P2): the 99.995% prison initiation probability drives the prevention conclusion

- **Evidence status:** Computationally reproduced. External evidence is needed.
- **Prison treatment alone in the 2019 history:**
  - Acquisitions decline 84.4% and liver deaths 50.8% by 2030.
  - The acquisition benchmark (decline ≥ 80%) is met in 80% of draws with no community screening (decision outputs).
- **Lower coverage:** at 50% coverage from 2019 the transfer loss is −17.9 points, close to the 2026-history value.
- **Missing data:** actual uptake is an unfilled `[VERIFY]` (Manuscript.md:20).
- **Minimal fix:** obtain Singapore Prison Service treatment counts. Present the 50% and 90% runs as co-primary until then.

### SCN-06 (P2): X is assumed identifiable, invitable and fully attending

- **Evidence status:** Confirmed through source inspection. External evidence is needed.
- **The X pool:** 8,494 people, including people who stopped injecting decades earlier.
- **What is assumed:**
  - They are sampled at random.
  - No outreach or identification cost.
  - Attendance is 100%.
- **Why it matters:** these assumptions make X allocations cheaper and more productive than any feasible programme. The record-recall alternative is discussed but not modelled (Manuscript.md:125).
- **Minimal fix:** add an attendance parameter and outreach cost per X test, and model a registry-recall arm that mixes F and X.

### SCN-07 (P3): memoryless re-sampling and the pooled cap bias against F-heavy allocations at middle capacities

- **Evidence status:** Plausible but unverified.
- **Mechanism:** at 1,000 F75, 750 of 1,233 people in F are tested each year at random. A programme with memory would reach everyone in two years. X (6%/yr sampling) loses little from re-sampling.
- **Direction:** a small understatement of the yield of F allocations. Partly offset by reinfection in F.
- **Minimal fix:** state the direction, or add a "tested-recently" sub-compartment.

### SCN-08 (P3): prison test costs omit the stock at launch, and starts are not tied to tests

- **Evidence status:** Confirmed through source inspection.
- **Details:** `j_entries` costs tests only for entrants (:159-168). About 3,800 prison starts in 2026 come largely from the stock at launch, which is never tested in the model.
- **Status:** acknowledged in SI S5.3.
- **Effect:** small; it slightly understates prison-only cost in the 2026 history.

### SCN-09 (P3): stale result documents

- **Evidence status:** Confirmed through source inspection.
- **Stale scenario README:** `output/scenarios_2026/README.md` "结果摘要" table lists 17 scenarios with obsolete values: J-only 50.5%/23.2% versus current 51.4%/29.1%, and S$134,000 per liver death averted. The folder now holds 287 strategies from the 23 Dec batch.
- **Stale specification:** `docs/structured_prompt.md` item 1 still names 3,470 as the main target. The main target is 11,000 on D+F+X.
- **Unredrawn figures:** decision figures from 22 Dec (`output/decision_analysis/README.md` says so).
- **Minimal fix:** regenerate or strike the stale text and figures.

### SCN-10 (P2): manuscript cites supplementary content that does not exist

- **Evidence status:** Confirmed through source inspection.
- **Empty Table S13:** the SI contains only the markers `<!-- S13 -->`/`<!-- end S13 -->`. Manuscript.md:97, :105 and :111 cite Table S13 for the coverage and post-SVR results. I verified those numbers from the outputs (file 08 §2).
- **Missing R rows:** the S9/S10 legend refers to "Rows marked R" for reassignment. There are none, yet Manuscript.md:99 cites Tables S9–S10 for reassigned results.
- **Minimal fix:** rebuild the SI (`docs/result/build.py`) and add the `_sp` rows.

### SCN-11 (P3): percentage points on different denominators are presented as a trade-off

- **Evidence status:** Computationally reproduced.
- **Different baselines:** in 2015 there were 107 (73–170) acquisitions/yr and 40.7 (27–65) liver deaths/yr (`no_treatment_trajectory.csv`).
- **In absolute terms:** "−18.8 vs +6.4 points" in 2030 is about 20 acquisitions versus about 2.6 liver deaths.
- **No exchange rate given:** the manuscript gives no weighting between the two outcomes. The decision analysis provides one (the λ table) but it is unreported.
- **Minimal fix:** give absolute counts and the implied acquisitions per death.

### SCN-12 (P3): "a quarter is enough to screen nearly everyone in F" at 5,000 holds only at the median

- **Evidence status:** Computationally reproduced.
- **Details:** 1,250 slots against F eligible 1,233 (839–1,900). F is not fully screened in roughly half the draws.
- **Minimal fix:** qualify the statement in the abstract and at Manuscript.md:99.

## 4. Economics and decision analysis

Cost model (`config`, `add_cost` :237-252):

- **Unit prices:**
  - SOF/VEL: US$2,577/wk × 12 × 1.3066 = S$40,405.30.
  - Antibody S$25.31, RNA S$307, consultation S$25.
- **Pricing conventions:** flat nominal prices; price year "2026" but drug price 2019 and exchange rate 2025; discounted 3% to 2026; costs only (events undiscounted in the manuscript).
- **Cost composition (`scenario_item_totals.csv`):** DAA is 98.9% of prison-only cost, 98.3% of S1000_F25, 95.7% of S8000_F25 and 94.7% of SInf.

### ECO-01 (P2): drug price assumption dominates all spending figures

- **Evidence status:** Confirmed through source inspection. External evidence is needed.
- **Source of the price:** the SOF/VEL discount-scenario price from Wong 2019, carried flat. It is not a Singapore procurement price (`cost_evidence.csv`).
- **Other unit costs:** patient-charge proxies.
- **Sensitivity is uninformative:** the 0.5/1.5 multiplier only rescales totals and cannot change any ranking.
- **Price may be far too high:** current subsidised or generic DAA prices could be a fraction of this. Every S$ figure, and every choice in money mode, scales almost one-for-one with this input.
- **Minimal fix:** use an ACE/MOH net price or a plausible range. Vary drug price separately from diagnostic costs in money mode.

### ECO-02 (P2): budget impact is presented through cost-effectiveness machinery

- **Evidence status:** Confirmed through source inspection.
- **What is missing from costs:** DC/HCC care, transplant and averted-care savings.
- **Missing outcomes and benchmark:** no QALYs or DALYs, and no willingness-to-pay threshold.
- **Effect on the decision rules:** `decision_analysis.R` still computes ICERs (S$47k–S$4.2m per discounted liver death) and a "minimum cost subject to P(meet) ≥ 0.9" rule. With savings excluded, minimum cost favours rules that treat later or fewer people.
- **What the manuscript does:** it correctly reports no cost per event (Manuscript.md:75).
- **Problem:** the repository's decision outputs and READMEs present these ratios as decision criteria.
- **Minimal fix:** label all of this as budget impact, or add downstream costs and QALYs before using ICER or frontier language.

### ECO-03 (P2): the efficiency-frontier code mishandles ties, so the frontier is wrong

- **Evidence status:** Computationally reproduced (`a6_frontier.py/.out`).
- **Bug location:** `decision_analysis.R:124-139`.
  - The dominance test requires strict improvement, so identical strategies stay "frontier".
  - Examples: TP075 = TP100 at 5,000; F50_sp = F75_sp = EQ4000 at 8,000.
  - Their 0/0 ICER is NaN. `which(head(icer,-1) > tail(icer,-1))` drops the NA, so the extended-dominance loop stops early.
- **Result:**
  - The main 2026–2050 liver-death frontier has 43 rows. The correct frontier with ties merged has 9.
  - ICERs on the repository frontier are non-monotone (e.g. 767k followed by 52k).
- **Correct frontier, main history, 2026–2050, liver deaths:**

  | Strategy | Discounted cost | Discounted liver deaths averted |
  |---|---|---|
  | S600_TR100_1y_025 | S$49.1m | 380 |
  | S1000_TR100_1y_025 | | |
  | S600_GL1 | | |
  | S1000_GL1 | | |
  | S2000_GL1 | | |
  | S2000_GL2 | | |
  | S5000_GL2 | | |
  | S8000_GL2 | | |
  | SInf | S$99.9m | 595 |

  ICERs rise from S$69k to S$1.19m per discounted liver death averted. No static rule is on the frontier.
- **Minimal fix:** merge exact ties before computing ICERs, and treat NaN as a tie.

### ECO-04 (P2): chance-constrained choices sit at the Monte Carlo boundary

- **Evidence status:** Computationally reproduced.
- **Main history, joint target, P ≥ 0.9:** S5000_F25 is chosen with P = 0.902. The MCSE is 0.66 pp, so a different seed could exclude it.
- **2019 history, mortality target:** S2000_EQ1260 is chosen at P = 0.900 exactly.
- **Near-identical costs:** the top feasible strategies' discounted costs differ by less than 1% (S$87.35–88.54m).
- **Unstable per draw:** `p_chosen_cheapest_feasible` is 0.41–0.53.
- **Contradiction:** the constraint treats shares of draws as probabilities, against the manuscript's own caveat. Natural history is not propagated (UNC-01).
- **Minimal fix:** report the MCSE, use ties within MCSE, and apply chance constraints only after a full probabilistic analysis.

### ECO-05 (P2): the specified main analysis (two-phase and greedy rules, decision analysis) was run but not reported

- **Evidence status:** Confirmed through source inspection, plus computation.
- **What the specification asked for:** `docs/structured_prompt.md` items 7–8 make sequenced two-phase rules and the greedy GL(λ) rule the main controls. Static shares are comparators. It also calls for chance constraints, a λ* table and discounted events.
- **What the manuscript reports:** static F25/F75 only. SI S7 states that the sequenced, greedy and budget families are not used.
- **What the decision outputs show:**
  - The featured static rules are off the liver-death frontier (ECO-03).
  - The greedy rules are optimal within capacity for λ above about 1.4–2.7 (`lambda_flip_table.csv`).
  - The cheapest feasible joint-target rule under the 2019 history is S2000_GL1 (P 0.918, S$30.1m).
- **Consequence:** the manuscript's allocation conclusions concern dominated strategies.
- **Minimal fix:** either report the two-phase and greedy families with the corrected frontier, or justify the change of scope explicitly.

### ECO-06 (P3): discounting is inconsistent across the analysis

- **Evidence status:** Confirmed through source inspection.
- **The variants:**
  - Manuscript: costs discounted, events undiscounted (Manuscript.md:75; SI S5.4 juxtaposes them).
  - Greedy values and `decision_analysis.R`: both discounted.
  - Specification item 8: both discounted.
- **Minimal fix:** use one rule throughout, and report both in sensitivity.

### ECO-07 (P3): the greedy rule is "out of sample" by row only

- **Evidence status:** Computationally reproduced (`a6_train_eval.out`).
- **Row-disjoint:** training and evaluation rows do not overlap.
- **But not parameter-disjoint:**
  - 4 of 100 training θ are identical to evaluation θ (Metropolis–Hastings repeats).
  - 14 training rows are adjacent to evaluation rows in the chain.
- **Not out of sample with respect to the model:** training and evaluation draws come from the same posterior.
- **Path mismatch:** value per course is learned on the prison-only path and applied to screened paths.
- **Noisy flip points:** λ* flips among GL rules at 5,000 differ by less than 1 discounted death, which is noise.
- **Minimal fix:** de-duplicate θ, describe the rule as "trained on a disjoint posterior subsample", and suppress flips within MCSE.

### ECO-08 (P3): cost comparisons across histories are window artefacts

- **Evidence status:** Confirmed through source inspection.
- **Details:** prison-only costs S$40.1m (2026 history) versus S$5.9m (2019 history) in 2026–2030 because pre-2026 spending is excluded. Γ for cost (Table S11) is therefore not a statement about total cost.
- **Status:** acknowledged at Manuscript.md:125.
- **Minimal fix:** keep the caveat beside Table S11.
