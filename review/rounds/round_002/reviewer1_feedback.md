# Second-round review

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"

**Reviewed:** 31 Dec 2026, by the author of the first-round `adversarial_review.md`.

**Material read:**
- `review/normal_audit/response_to_reviewers.md`;
- the revised `docs/result/Manuscript.md` (read in full);
- the revised Supplementary Information: S1–S3, S6, S7 and Tables S11–S13;
- the new code paths and the new outputs.

**Scope:** read-only. No research file was changed.

Issue IDs carry over from round 1 (P1-x, P2-x). New issues are numbered R2-x. Status codes are as in round 1:

| Code | Meaning |
|---|---|
| C | Confirmed (verified against outputs or code) |
| SS | Strongly supported |
| PU | Plausible, unverified |
| AC | Requires author clarification |

---

## 1. Verdict

**Major revision, but much closer.** The revision is substantive and honest. Specifically:

- The authors accepted the two central criticisms: lost capacity, and the scale dependence of the interaction.
- They ran nearly every analysis requested.
- They reported one result that weakens their own headline: hospital care.
- They moved structural results out of the "findings" voice.

Every new number I checked reproduces from the output files (§5).

**Three problems now stand between the paper and acceptance.** All three come from how the new results are used. None needs a large new simulation.

1. **The lost-appointment rule still drives two headline sensitivity statements.** This is the fix agreed in M1/P1-2, but it was not applied to the new analyses (R2-1).
2. **The paper now has a reference case that the authors concede is unrealistic on three counts, and it still leads with it.**
   - Treatment in prison is near-universal.
   - Unused appointments are lost.
   - There is no hospital care.

   The most realistic combination the revision already ran gives a different, simpler message (R2-2).
3. **The single-year 2030 liver-death benchmark penalises survival.** This is shown by the authors' own hospital-care run. The paper describes the result as the benchmark being "sensitive to care". The actual mechanism is that the metric gets worse when treatment keeps people alive (R2-3).

When these are fixed, I expect to recommend minor revision. Two conditions apply:
- the `park2025` overlap is disclosed;
- the provenance of the new runs is fixed.

---

## 2. Assessment of the responses

| Round-1 item | Response | Assessment |
|---|---|---|
| P1-1 Scale dependence of Γ | Ratio of ratios added to Table S11; Abstract, Results and Discussion reworded | **Resolved.** I re-verified the values, and the ratio stays near 1 at lower prison coverage as well (§5). The absolute numbers are still missing; see R2-4. |
| P1-2 / M1 Lost capacity | Reassignment family reported beside every static row; new unit test | **Resolved for Tables S9–S10. Not applied to the new sensitivity analyses** (R2-1). |
| P1-3 / M2–M3 Prison and population scale; π | Predictive check reported (577 vs 1,165; 3 of 4,000 draws); π refits at 0.60/0.85; structural framing | **Largely resolved.** The prison-count check is exactly what was needed. The π refits have a consistency problem (R2-5). |
| P1-4 / M5 Prison coverage; lead history | Lead with 2019; 2019 history at 90%/50% coverage | **Resolved.** At 50% coverage under 2019 the loss (17.9 pp) is about the same as the old headline. The Discussion states this candidly. |
| P1-5 / M7 Cure effects and HCC rate | ψ 0.88/1.0, φ 0.5, HCC rate 0.037 on paired draws (Table S13); effective rate 0.119 stated | **Resolved as analysis.** The attainment figures quoted from it use the lost-slot rule (R2-1). The ψ_DC source is still `[VERIFY]`. |
| P1-6 Provenance | S7 corrected; `git_dirty_files` added to the calibration scripts | **Partly resolved.** The new scenario runs carry the same defect, because `scenarios_2026.R` records no dirty flag and the revision is uncommitted (R2-6). |
| P1-7 Literature and novelty | Stone 2017/2023, SToP-C, Martin 2016 and Park 2025 cited; title narrowed | **Resolved in text.** The Park 2025 overlap disclosure is still `[VERIFY]`. That is a submission blocker, not an optional item (R2-8). |
| P1-8 / M6 No care outside the programmes | `tau_background` option; 50%/yr from 2018 under both histories; tested | **Analysis well done; interpretation incomplete** (R2-3). The Abstract omits it (R2-7). |
| P2-1 Precision | Whole percentages; MCSE stated; "not probabilities" | Resolved. |
| P2-2 5,000 tail | 278/2,000 reported | Resolved. |
| P2-3 Equal appointments, not equal cost | Stated; no preferred allocation claimed | Acceptable. With no allocation claimed, a fixed-budget comparison is optional. |
| P2-4 Drug price | Labelled as a list price; proportional scaling stated | Acceptable. |
| P2-5 Chronic incidence; absolute target | Not done; benchmarks called proxies | **Acceptable** for this paper, given the proxy wording. |
| P2-6 First-imprisonment wording | Reworded | Resolved. |
| P2-7 Beta precision; <20 refit | Refit done, results unchanged; precision kept as a limitation | Acceptable. "Selective testing" explains why neither precision choice is right; it does not justify φ = 100. Say only that. |
| P2-8 Operational X | Called an analytical device; recall alternative discussed | Resolved. Attendance below 100% remains optional. |
| P2-9 Docker | `.dockerignore` and R 4.5.1 | **Resolved** (verified). |
| P2-10 Stale contract | `docs/AGENTS.md` and `structured_prompt.md` updated; `equations.tex` marked superseded | Acceptable, provided `equations.tex` is not distributed as supplementary material. |
| P2-11 Table S12 column | Renamed | Resolved. |
| P2-12 Refit R-hat | All ten reported (9 above 1.01) | **Partly resolved.** "Read with caution" is not enough for the two π refits, which now support a Discussion claim (R2-5). |
| P2-13 `[VERIFY]` placeholders | Placeholders listed | Open: 7 in the SI and 5 in the Manuscript. |
| P2-14 Chaillon gap | Explained as not caused by scale; sources named, not decomposed | Acceptable. |
| P3 | Mostly fixed. Horizon, duplication and paths are left unchanged | Acceptable. The `alpha_DC` guard was verified (`sim.cpp:424`). |

---

## 3. New and remaining issues

### R2-1 (P1, C): the lost-appointment rule still drives the new sensitivity statements

The authors agreed that results using the static rule at high capacity measure lost capacity (M1/P1-2). They still quote static-rule attainment from the new runs. I recomputed both rules from `scenario_2030_draws.csv`:

| Run | Statement in manuscript | Static (lost slots) | With reassignment |
|---|---|---|---|
| ψ_HCC 0.88, 2026 start, 8,000 × 25% F | Abstract and Results: "10% … met both" | 10.4% | **25.2%** |
| ψ_HCC 0.88, 2019 start, 8,000 × 75% F | (Table S13) | 63.3% | **100%** |
| Hospital care, 2019 start, 8,000 × 75% F | Discussion: "with 75% in only 35%" | 34.5% | **100%** |
| Hospital care, 2026 start, 8,000 (any) | "no projection reached the 65% decline" | 0% | 0% (unchanged) |

At 8,000 appointments even the 25% allocation leaves about 750 F slots unused each year. That explains why the ψ 0.88 figure rises from 10% to 25% with reassignment.

The Discussion sentence "but with 75% in only 35%" reintroduces exactly the artefact the revision removed elsewhere.

**Required:**
- State every attainment figure at high capacity under reassignment, or under both rules.
- Delete or qualify the "35%" sentence.
- Update the Abstract's "10%".

### R2-2 (P1, SS): lead with a realistic reference, not the stress-test combination

The revision concedes three things:
- near-universal prison uptake is "the largest plausible effect";
- lost appointments are an artefact;
- the no-care comparator overstates the benefit of reaching X.

Yet the projections still pair the 2019 history with lost slots and no hospital care. The runs for a more realistic composite already exist: 2019 history, reassignment, and hospital care for DC/HCC. They give a clearer message.

In this composite (2,000 paired draws; my computation):

- **The trade-off at 1,000 appointments.** Moving 500 appointments to X:
  - costs 5.3 pp (3.3–10.8) of acquisitions decline and gains 3.2 pp (2.1–4.4) of liver-death decline in 2030;
  - in absolute terms, means 37.8 (22.8–69.3) more acquisitions and 3.7 (3.0–4.5) fewer liver deaths over 2026–2030, and 38.5 (28.4–51.4) fewer liver deaths over 2026–2050;
  - adds S$5.2m (4.3–6.4) of discounted spending.
- **At 8,000 appointments with reassignment,** every allocation meets both thresholds in 100% of draws. At 5,000 the shares are 99% (25% to F) and 95% (75% to F).

A message such as *"once prison treatment is established and spare appointments can move, allocation affects attainment little above about 5,000 appointments; below that it trades a few tens of acquisitions for a few liver deaths over five years"* is better supported than the current Abstract. It also does not depend on the three assumptions the authors themselves have weakened.

**Recommended:**
- Name one realistic reference case and report it first: 2019, reassignment, hospital care at a stated plausible range.
- Present the current reference and the 2026 start as stress tests.
- The hospital-care probability needs a range, not one value: for example 25%/50%/75%, or anchored to local DC/HCC treatment data. Two further runs per history are cheap.

### R2-3 (P1, C): the 2030 liver-death benchmark worsens when people are kept alive

From `scenario_trajectories.csv`, median annual liver deaths:

| Year | No hospital care, screen all | Hospital care 50%/yr, screen all |
|---|---|---|
| 2015 | 40.7 | 40.7 |
| 2020 | 40.7 | 30.5 |
| 2024 | 40.7 | 33.5 |
| 2030 | 11.0 | **15.6** |

Cumulative liver deaths over 2026–2030 with screening of everyone eligible: 73.8 without hospital care against **98.3 with it** (2026 start).

Adding treatment therefore raises both 2030 liver deaths and 2026–2030 liver deaths. Hospital care from 2018 keeps people with DC and HCC alive. Once cured, they stay in their stage for life, with residual liver mortality of 0.40 × 0.13 and 0.34 × 0.43 = 0.146 a year. That pool then dies within the measurement window.

The conclusion "no projection with a 2026 start reached the 65% decline" is therefore mainly a property of the metric: a single-year rate against an untreated 2015. It is not evidence that screening fails. The paper currently presents it as "the benchmarks are sensitive to care outside the programmes", which invites the wrong reading.

**Required:**
1. Explain the mechanism in one sentence.
2. Report cumulative liver deaths from 2018 (when hospital care starts), or life-years, beside the 2030 relative benchmark for the hospital-care runs.
3. Note that cured people with HCC never leave the HCC state. With a residual hazard of 0.146 a year indefinitely, the model treats DAA cure in HCC as deferring cancer death, which is a structural choice. State it in S2.

### R2-4 (P2, C): the Conclusions rest on absolute numbers that are only given for the counterfactual history

The first Conclusions sentence says moving appointments "costs few acquisitions in absolute terms". The only absolute counts in the paper are for the 2026 start: 135 acquisitions, 6 liver deaths, S$8.5m. The response lists the absolute measure as "not done", but it can be computed from the existing `scenario_cumulative_draws.csv`.

Under the 2019 history at 1,000 appointments, moving 500 appointments to X:

| Measure | 2026–2030 | 2026–2050 |
|---|---|---|
| Additional acquisitions | 39.3 (23.7–71.3) | — |
| Liver deaths averted | 6.7 (5.5–8.1) | 46.7 (34.1–62.7) |
| Added discounted spending | S$5.6m (4.6–6.9) | — |

Report this row in the Results and cite it in the Conclusions. Over 2026–2050, X screening averts more liver deaths than the number of extra acquisitions over 2026–2030. That relationship is the paper's most useful quantitative finding for decision-makers, and it is currently invisible.

### R2-5 (P2, C): the π refits change π but keep re-arrest hazards fitted at π = 0.724

The `pi060` and `pi085` variants set `pi_recid` and keep λ3 = (0.548, …, 0.265) from `setup.R:157`. In the mixture model (S1.1), those λ3 are estimated *conditional on* π = 0.724. Changing π alone produces a re-arrest curve that no longer fits the SPS intervals.

This matters for the π = 0.85 claim. That refit moves the model prison "closer to the recorded antibody-positive count" (1,008 vs 1,165), but part of the gain may come from contradicting the re-arrest data the model is built on.

**Recommended:**
- Refit the re-arrest mixture with π fixed at 0.60 and 0.85 (a profile fit; the Stan model exists).
- Use the conditional λ3 in the refits.
- At minimum, report the implied cumulative re-arrest at 1, 2 and 5 years against the observed curve.

The same applies to the return-to-injecting refits, as noted by Audit §2.3. These refits also exceed the R-hat criterion (1.008 and 1.013), so lengthen their chains when rerunning.

### R2-6 (P2, C): the new runs repeat the provenance defect

The calibration scripts now record `git_dirty_files`. `scripts/scenarios_2026.R` does not: zero matches for `porcelain` or `git_dirty`.

The new analyses were run from the uncommitted 31 Dec working tree. That covers:
- Table S13: hospital care, cure effects and the 2019 coverage runs;
- the new refits.

That tree includes `sim.cpp` with `tau_background` and clipping accounting. `logs/frozen_20261230_adv/` froze only `scenarios_2026.R`. So the situation round 1 identified now applies to every new table.

The response says that re-running two archived draws "at that revision" reproduced them exactly. I did not verify this (status AC).

**Required:**
- Commit and tag the revision state.
- Add the dirty flag to the scenario driver.
- Cite the tag in S7, including the folders behind Table S13.

### R2-7 (P2, C): Abstract

**Length.** It is now about 420 words; most target journals allow 250–300. It reports seven sensitivity results in the Results paragraph. Keep the lead history, the reassignment result, and the two assumptions that most change the answer: prison coverage and hospital care. Move the rest to the Results.

**Background care.** The authors ask whether the Abstract should report it. **Yes.** It is the single assumption that removes liver-death attainment under a 2026 start and halves the mortality contrast. Report it with the R2-3 interpretation and the cumulative measure.

**Sentence-level:**
- "and on a ratio scale the effect of the transfer was unchanged": good. Add the number (0.94, 0.83–1.05).
- "a quarter of the appointments was enough to screen nearly everyone still injecting": correct at 8,000. At 5,000 it holds only at the median. Use "most" or restrict it to 8,000.

### R2-8 (P2, C): items that block submission

- **The `park2025` overlap disclosure** (Introduction `[VERIFY]`). Park 2025 shares an author, setting and model structure, so the editor will treat undisclosed overlap as a redundant-publication question. Before submission, state:
  - what is shared: cohort, code, calibration targets, figures;
  - what is new.
- **Ethics and data access, contributions and repository statements** (Declarations).
- **The ψ_DC source** (SI `[VERIFY]`). The round-1 literature check could not find 0.40 (0.17–0.96) in Pageaux 2022, whose abstract reports no link with liver-related death. If no source exists, use the ψ = 1.0 run as the reference for DC, or say the value is an assumption.

### R2-9 (P3, C): wording

- **Discussion ¶1.** "A programme that reassigns spare appointments loses nothing by starting with people still injecting." This is true only above F saturation. Below it, starting with F forgoes liver deaths: 6.7 over 2026–2030 at 1,000 under 2019. Suggested revision: "…once capacity exceeds the number of people still injecting after release, a programme that reassigns spare appointments loses nothing by starting with them."
- **Results, 2019 coverage paragraph.** Add the ratio of ratios at reduced coverage: 0.99 (0.86–1.09) at 90% and 1.09 (0.94–1.23) at 50%. This shows the narrowing is headroom at every coverage.
- **Discussion ¶6, "most projections then missed the liver-death benchmark even at 8,000 appointments".** This is the static rule (10%). Under reassignment it is still most (75% miss), so the sentence survives, but cite the reassignment figure.
- **Response document.** "Γ stays at 13–15 points at every coverage" is correct. As the manuscript itself says, it follows from comparing histories at equal coverage, so it is not independent evidence of robustness.

---

## 4. Required before the next round

| # | Action | New runs? |
|---|---|---|
| 1 | Restate all high-capacity attainment figures under reassignment (R2-1) | No |
| 2 | Report the absolute 2019-history trade-off (R2-4) | No |
| 3 | Explain the 2030 metric under hospital care and add cumulative deaths from 2018 (R2-3) | No (or one extraction run) |
| 4 | Define a realistic reference case (2019, reassignment, hospital care) and lead with it; add a hospital-care range (R2-2) | 2–4 scenario runs |
| 5 | Refit the re-arrest mixture at fixed π and rerun the π refits with longer chains (R2-5) | 2 Stan fits, 2 refits |
| 6 | Commit and tag; add the dirty flag to the scenario driver; cite the tag (R2-6) | No |
| 7 | Shorten the Abstract and add hospital care (R2-7) | No |
| 8 | Resolve the Park 2025 disclosure, ψ_DC source and Declarations (R2-8) | No |

Items 1–3 and 6–8 change text only. Do item 4 before rewriting the Abstract, because it changes the lead numbers.

---

## 5. Verification record

All computations used R 4.5.1 with `data.table` and quantile type 7, reading only the output files.

**Reproduced exactly** (median and 95% interval):

| Result | Value |
|---|---|
| 2019 history at 90% coverage | −8.61 pp (−15.40 to −5.83); Γ 14.63 |
| 2019 history at 50% coverage | −17.91 pp (−25.89 to −13.39); Γ 13.74 |
| Hospital care, 2026 start | −18.11 / +3.49 pp |
| Hospital care, 2019 start | −5.25 / +3.18 pp; Γ 12.85 |
| ψ 0.88, mortality contrast | +3.89 (2026 start), +3.75 (2019 start) |
| ψ 0.88, screening of everyone eligible | 68.35% meet both thresholds; liver deaths reduced by 65.2% |
| Hospital care, 2026 start, screening of everyone eligible | 0% meet both |

**New in this round:**

- Ratio of ratios at reduced coverage: 1.09 (0.94–1.23) at 50%, 0.99 (0.86–1.09) at 90%, and 0.94 (0.83–1.04) with hospital care.
- Attainment under both rules for the ψ and hospital-care runs (R2-1).
- Liver-death trajectories and cumulative deaths with and without hospital care (R2-3).
- The 2019-history and hospital-care absolute counts (R2-2, R2-4).

**Code checks:**
- `Rscript scripts/run_tests.R --scope all`: **all 10 test files pass**, including the new `test_allocation.R`.
- `.dockerignore` excludes `data/sps.csv`, `output/cleaned_data.rds` and `logs/`; the image uses `rocker/r-ver:4.5.1`.
- The `alpha_DC` guard is present (`sim.cpp:424`).
- `tau_background` is validated as length 16, finite and non-negative.
- `git_dirty_files` is recorded in `run_calibration.R` and `run_mcmc_reference.R` but not in `scenarios_2026.R`.
- The `pi060` and `pi085` variants change only `pi_recid`.

**Not verified:**
- the two-draw replay at `acb4c0c`;
- the new refits' calibration diagnostics beyond the R-hat values in S3.3;
- the Word and PDF builds;
- `review/technical_audit/`, which the response does not answer and this review does not assess.
