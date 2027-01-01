# Response to Reviewer 2, round 3 (technical)

**Task:** T-R4-RB2. **Answers:** `review/rounds/round_003/reviewer2_feedback.md` and `reviewer2_issue_status.csv`.
**Starting snapshot:** `fc9e8cf`. **Date:** 1 January 2027.

Thank you for the second review, and for reproducing the refit, PSA and frontier numbers from the saved draws. We took your
verdict as the agenda. We ran the reference case on every refit posterior and on the PSA (V2-01), corrected the letter
claims you found unsupported (V2-12), and made the P3 corrections. The Abstract, reference-case Results and Discussion ¶1,
¶5 and ¶6 are reviewer 1's text in this round (`rebuttal_reviewer1.md`). We supplied the numbers for those paragraphs and
say below where each is answered.

Status vocabulary: **ADDRESSED** (changed or run, with the evidence named); **PARTIALLY_ADDRESSED** (part done, the rest
stated); **JUSTIFIED_NO_CHANGE** (current choice kept, with the reason); **DEFERRED** (not done in this round, with what
would close it); **BLOCKED** (needs data or a decision only the author or a data custodian can supply); **UNRESOLVED**.

## 1. The reference case on the refit and PSA posteriors (V2-01; STR-01 and STR-02 folded in)

We ran the reference case (prison treatment from 2019, hospital care at 0.5 from 2018, spare appointments reassigned) on all 12 refit posteriors, 500 draws each, and on the probabilistic analysis (PSA), 1,000 draws. Each was repeated with a 2026 prison start, giving Γ and the ratio of ratios. We also added the 2019-history runs for the two return-to-injecting refits (ω = 0.032 and 0.10 a year) that were missing from `refit_summary.csv` (STR-01). The batch ran from a frozen copy (`logs/ref_case_20270101.sh`; manifest `logs/frozen_20270101_ref/MANIFEST.txt`, differences from `fc9e8cf` listed). All 26 runs had every draw valid. Summaries are in `output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`, written by `scripts/audit_response.R`, which reproduces the main-fit Abstract numbers exactly. The new SI section S8.4 reports them. Attainment is given as draws out of N with Monte Carlo SE, as you asked.

**What holds.**
- *Direction of the trade-off at 1,000 appointments.* It holds in every posterior: both 95% intervals exclude zero in all 12 refits and in the PSA.
  - Acquisitions: −3.0 (−5.4 to −2.0) at ω = 0.10 to −6.5 (−18.0 to −3.6) with the dispersed *c* prior. Main fit −5.2 (−10.8 to −3.3); PSA −5.6 (−11.8 to −2.5).
  - Liver deaths: +0.6 (0.4–0.8) at ω = 0.10 to +5.3 (3.8–6.3) with the revised liver chain. Main fit +3.2; PSA +3.6.
- *Ratio of ratios.* It stays near 1 in every posterior: 0.90–1.02 across the 12 refits, with 0.97 (0.90–1.03) and 1.01 (0.97–1.05) for the return-to-injecting refits, and 0.94 (0.82–1.08) in the PSA. Every interval includes 1.
- *Earlier prison treatment narrows the contrast in every posterior.* Γ is positive throughout. It is 12.8 (9.0–15.0) in the main fit, 5.8 (3.6–8.3) at ω = 0.10, 6.9 with 10-year careers, 7.0 at π = 0.60, 9.3 at ω = 0.032, 10.0 with 20-year careers or the revised chain, 12.4–14.1 in the others, and 12.8 (6.8–16.5) in the PSA.
- *Return to injecting (STR-01).* This was the one mechanism you flagged as able to reverse the reference-case conclusion, because screening X can then prevent infection. The contrast at 1,000 keeps its sign but shrinks: at ω = 0.10 the liver-death gain is a fifth of the main fit's. Prioritising people still injecting still prevents more infections.

**What does not hold, and what we changed.**
- *"Allocation matters little above about 5,000 appointments" is a main-fit statement.*
  - At 5,000 with reassignment, the allocation contrast stays a few points wide with return to injecting or π = 0.85. Acquisitions: −2.3 (−6.8 to −0.5) at ω = 0.032, −3.3 (−7.2 to −0.3) at ω = 0.10 and −2.0 (−5.0 to −0.5) at π = 0.85. The liver-death upper bound is 3.7 to 4.0, and 3.1 in the PSA.
  - At 8,000 every median is within 0.5 points.
- *The 95% joint attainment at 5,000 is fragile, as your V2-01 suspected.*
  - The main-fit minimum over allocations is 1,899/2,000 (95.0%, MCSE 0.5).
  - Across the refits it is 181/500 (36.2%, MCSE 2.1) with 10-year careers, 331–392/500 (66–78%) for `jcount`, the liver and revised chains, 20-year careers and π = 0.60, 456/500 (91.2%) for dispersion, 479/500 (95.8%) for the *c* prior, and 499–500/500 with return to injecting or π = 0.85. The PSA gives 764/1,000 (76.4%, MCSE 1.3).
  - The shortfall is always the 2030 liver-death benchmark: acquisitions pass in at least 96% of draws from 2,000 appointments in every posterior.
  - In four refits attainment at 5,000 is identical across allocations, so it reflects capacity, not allocation.
  - At 8,000 the minimum is 469/500 (93.8%, MCSE 1.1) with 10-year careers, at least 98.2% in the other refits, and 955/1,000 (95.5%, MCSE 0.7) in the PSA.
- *Absolute liver-death counts (V2-02).*
  - Over 2026–2030 the transfer averts 3.7 (3.0–4.5) liver deaths in the main fit, against 2.3 (1.9–2.8) with the liver refit and 2.3 (1.4–3.0) with the revised refit.
  - Over 2026–2050: 38.5 (28.3–51.4), 27.7 and 26.5.
  - Across all refits: 1.5–4.2 over 2026–2030 and 7.3–45.8 over 2026–2050.

We sent these numbers and draft wording to reviewer 1, who owns the Abstract, reference-case Results and Discussion ¶1 in this round. Reviewer 1 adopted the following wording (`rebuttal_reviewer1.md`):
- The Abstract's 5,000-appointment sentence now says it holds "in 95% of main-fit projections". Where more people resumed injecting, allocation still changed the declines by about 2 points (up to 7 at the 95% bounds). At 8,000 the medians differed by less than 0.5 points in every refit.
- The Abstract adds that the liver deaths averted were about a third fewer with alternative liver-progression inputs, and that the direction of the trade-off held in every refitted alternative.
- The Conclusions now read "allocation matters little above about 5,000 appointments a year in the main fit and above about 8,000 under every structural alternative".
- The sentence in Results on reaching both benchmarks with prison treatment from 2019 is qualified as a main-fit result and cites the refit and PSA attainment (36–100% and 76% at 5,000; 94–100% and 96% at 8,000).
- The reference-case Results paragraph gives the refit ranges.
- Discussion ¶1 gives 6–13 points and the refit range of liver deaths averted.

Table S12 now also shows the ratio of ratios for the return-to-injecting refits: 0.97 (0.90–1.03) and 1.01 (0.97–1.05).

## 2. Substantive (P2) items

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0159 | V2-01 | ADDRESSED | See §1. |
| ISSUE-0002 | STR-01 | ADDRESSED | The two return-to-injecting refits now have 2019-history runs in both the Table S12 configuration (`scenarios_2026_relapse032_j2019`, `relapse10_j2019`) and the reference case (`_ref`, `_bg`). The reference-case conclusion keeps its direction under return to injecting. The liver-death gain from prioritising F shrinks to 1.7 (1.2–2.4) at ω = 0.032 and 0.6 (0.4–0.8) at ω = 0.10, and the acquisition loss stays −5.5 and −3.0 (§1, SI S8.4). |
| ISSUE-0001 | STR-02 | ADDRESSED | (b) The cessation refits now also run in the reference case: Γ is 6.9 (10-year careers) and 10.0 (20-year careers and revised), against 12.8 in the main fit. With return to injecting and π = 0.60 it is 5.8–9.3 (§1). (a) The Discussion's lead sentence is reviewer 1's text; we supplied the reference-case range and asked for it to be made conditional. The sentence now reads "by 13 percentage points … in the main fit, and by 6–13 points" under the alternatives, with the conditions named. |
| ISSUE-0160 | V2-02 | ADDRESSED (numbers; text by reviewer 1) | We computed the cumulative liver-death differences on the liver and revised posteriors in the reference case (§1). Reviewer 1 now gives the absolute figures in the Abstract and Discussion as a range from the main fit to these refits, and states that the main-fit counts come from a liver chain that overstates 2015 liver deaths. |
| ISSUE-0012 | MAT-08 | ADDRESSED (numbers; text by reviewer 1) | As V2-02. |
| ISSUE-0004 | DAT-01 | PARTIALLY_ADDRESSED | The conflict between the three scale data remains a reported finding; closing it needs detainee route data. On your point that the PPC omits the prison stock: S8.3 now reports the modelled-to-observed ratios beside the p-values. The main fit gives 0.50 (0.33–0.77) for antibody-positive people in prison (577 against 1,165), rising to 0.68 in `jcount`, and 2.4 (1.6–3.7) for first arrests. It also says that the stock enters the likelihood only in `jcount`. |
| ISSUE-0006, ISSUE-0009 | DAT-03, STR-03 | BLOCKED | The mapping of Teo 2019 to D+F+X can only be verified by the survey authors, whom we have not been able to consult. The manuscript reports D+F and the X share, and the Discussion says the capacity thresholds scale with this estimand. |
| ISSUE-0011 | STR-05 | DEFERRED | The heroin-era back-cast needs an entry series before 2000 that we do not have. It is disclosed with the direction of bias stated as uncertain. |
| ISSUE-0142 | MS-05 | BLOCKED | The 13 `[VERIFY]` markers (ethics, funding, Park 2025 overlap, prison uptake) are for the investigator. We removed one of them, the 0.032 source at SI S3.4, because the Methods now give the source (MS-13 below). |

## 3. New P3 items

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0155 | R3-5 | ADDRESSED | The sentence was complete in the Markdown and in the Word output; the globs in backticks probably garbled it in your view. S7 now names the folders (`p025`, `p025_j2019`, `p075`, `p075_j2019`; `pi060`, `pi060_j2019`, `pi085`, `pi085_j2019`) and cites `logs/frozen_20261231_second/MANIFEST.txt`. It states that the frozen `scripts/` and `data/` match `fc9e8cf` except for `audit_response.R` and one README. It also cites the new reference-case batch and its manifest. No tag exists yet; the investigator will create one at submission. |
| ISSUE-0158 | R3-9 | ADDRESSED | We reran `scripts/audit_response.R` at `fc9e8cf`. All nine outputs, including `refit_summary.csv` and `ppc_replicated.csv`, were byte-identical to the committed files, because the committed files had already been regenerated after both fixes (the `key` column and the per-fit seed). No number changes. The script has since gained two columns and two files (ratio of ratios; reference case), which leave the existing values unchanged. |
| ISSUE-0161 | V2-03 | ADDRESSED | PSA table: π main value corrected to 0.724. |
| ISSUE-0162 | V2-04 | ADDRESSED | You are right: our sentence was false for infections averted and misdescribed the method. S7 now says that one frontier is computed over all strategies of all families and capacities, for each history, horizon and benefit. With liver deaths averted over 2026–2050, every static allocation is dominated or extendedly dominated under both histories; the frontier is the sequenced rule at 600 and 1,000 appointments, the greedy rule and unlimited screening. With infections averted, the frontier is the sequenced rule at 600 and 1,000 and the static F75 allocation at 2,000 and 5,000. We checked this against `efficiency_frontier.csv`. The same error in our earlier letter (G08, ECO-05) is withdrawn. |
| ISSUE-0163 | V2-05 | ADDRESSED | `run_mcmc_reference.R` and `run_calibration.R` now compare the run root with the repository's top level. From a frozen copy they write "frozen copy outside the repository tree: see code_md5 and the batch MANIFEST.txt" instead of an empty list. Past run configs are unchanged; their `code_md5` fields remain the identification, as you found. |
| ISSUE-0164 | V2-06 | ADDRESSED | Your reading was correct. `preprocess.R` groups `positive`/`screened` by age at admission and `n_in_prison` by age on 31 Dec 2015. From the current extract, admission-age grouping gives 15/122 (12.3%), 191/995 (19.2%), 241/803 (30.0%), 361/747 (48.3%), 296/557 (53.1%) and 61/143 (42.7%). These are close to the stored 12.75/19.18/30.02/48.28/53.14/42.86%. Year-end-age grouping gives 6/102, 195/1,001, 237/806, 366/754, 296/557 and 65/147. So the stored targets appear to be admission-age proportions, and the <20 gap is mainly a difference in age definition, not in extract. SI S1.2 and `data/README.md` now say this. Because the model's prison ages are current ages, the year-end definition (as in `u20_6`) is the consistent one, and it changed nothing material. |
| ISSUE-0166 | V2-08 | ADDRESSED | S8.3 now calls the replicated check a consistency check under the assumed observation model (Beta precision 100, NB size 5, log SD 0.245) with little power against known misfits. It reports the first-arrest and prison-stock ratios beside it (DAT-01 above). The S8.1 sentence "as close to the targets as the main one" now reads "p-values 0.20–0.97, a range similar to the main fit's; … a consistency check, not a test of fit". |
| ISSUE-0167 | V2-09 | PARTIALLY_ADDRESSED | (a) Now stated in S8.2: the ranges for NC→CC and the GT3 cancer multiplier have the main value at their upper end, so part of the PSA shift (e.g. 25.9% against 29.1%) reflects the liver correction, not wider uncertainty. (b) We did not change the code, because the reported PSA runs, including the new reference-case PSA, used it. S8.2 states that ρ was redrawn with the cure probabilities held fixed, and bounds the effect: over ρ 0.74–0.82 the probabilities would change by at most 0.018 (DC without ribavirin), 0.002 (with ribavirin) and 0.0005 (no cirrhosis). (c) Already stated. |
| ISSUE-0168 | V2-10 | ADDRESSED | S8.1 now states that the cessation hazard moves never-imprisoned people from D into X. It gives your figures: 18%, 10% and 13% of the inflow to X (`cess10`, `cess20`, `revised`), and 8%, 4% and 5% of its chronically viraemic inflow. It adds that the share rises after prison treatment starts, that a release-record programme could not reach these people, so the X arm is slightly overstated, and that a later version could route them to an unscreened group. |
| ISSUE-0170 | V2-12 | ADDRESSED | Corrected here. CAL-09: the new refits did **not** use the main fit's chain length. They used 15,000 warm-up plus 15,000 retained evaluations per chain, against 20,000 plus 40,000, as SI S3.3 states; our "same chain length" was wrong. SCN-07 and STR-09 now have text in the SI (below). On "cess20 above 1.01": its largest R-hat is 1.0102, so S8's "four refits exceed 1.01, by at most 0.003" is literally true but could mislead. Reviewer 1's caveat (R3-4) now gives the range 1.010–1.013 with the shorter chains. |
| ISSUE-0171 | V2-13 | ADDRESSED | The Table S12 note now says that every refit row (Community 3,470 to Return 0.10, the fixed-π refits and the S8.1 refits) uses 500 draws from its own posterior, the S8.2 runs 1,000 and the rest 2,000. It gives the Monte Carlo SE of a share (at most 2.2, 1.6 and 1.1 points). S8.2 gives the MCSE of its shares (1.0 at 88%). |
| ISSUE-0172 | V2-15 | ADDRESSED | The guard in `sim.cpp` now bounds the summed exit rate of any compartment. It adds the largest HCV-state rate, treatment rates, movement, mortality, force of infection, liver progression, ageing, cessation and relapse, instead of taking the largest single rate. It stops if that bound times dt exceeds 2.5. It only stops runs, so outputs are unchanged, and the test suite passes (10 files, 320 PASS). |
| ISSUE-0165, ISSUE-0169, ISSUE-0173 | V2-07, V2-11, V2-14 | see reviewer 1's letter | Reassigned to reviewer 1 (Tables S9–S10 note; Methods attribution; Discussion ¶1 duplicate). |

## 4. Round-1 P3 items you found partial or unresolved

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0108 | CAL-09 | ADDRESSED | See V2-12: the letter claim is corrected, and the SI was already right. |
| ISSUE-0067 | SCN-07 | ADDRESSED | SI S4.1 now states the direction. Sampling is memoryless, so people screened negative earlier are as likely to be retested as people never screened. A programme with screening history would find prevalent infection sooner when the quota is below the stock. So the model, if anything, understates the benefit of appointments for X, whose stock exceeds its quota in most allocations. |
| ISSUE-0104 | STR-09 | ADDRESSED | SI S2.1 now says that the matrix is not reciprocal, that the row multipliers break any symmetry further, and that each row is read as relative exposure, not mutual sharing events. |
| ISSUE-0097 | SI-02 | ADDRESSED | New "Timeline" paragraph at the start of SI S4. It covers the 2015 equilibrium, the shared 2016–2025 history, prison treatment from 2019 or 2026, hospital care from 2018, programmes 2026–2050, the 2016 equilibrium check (incidence and liver deaths within 0.1% of 2015), and no use of observed 2016–2025 data. Eligibility depends on stratum and stage, not age. |
| ISSUE-0068 | SCN-08 | ADDRESSED | SI S5 now costs the omitted launch round: about S$0.2 million once at the 2015 equilibrium (1,733 antibody and 577 RNA tests). It is the same in every community strategy, so it changes no contrast. |
| ISSUE-0076 | MS-13 | ADDRESSED | The `[VERIFY]` at SI S3.4 is replaced with the source the Methods give: a maximum-likelihood estimate of the X→F hazard from a pilot analysis of the same re-imprisonment records. |
| ISSUE-0093 | MAT-05 | ADDRESSED | In S4.4 the RK4 step is now $\Delta t$, the weights $\nu_j$ and the event flux $g$. δ is kept only for the equilibrium log-change, w only for the injecting share, and b only for recorded drug use. |
| ISSUE-0094 | MAT-09 | ADDRESSED | The `setup.R` comment on `q` now reads "transmission coefficient per contact-matrix unit per year (effective; SI S2.1), not a per-event probability". |
| ISSUE-0100 | XA-09 | ADDRESSED | `GOAL.md` now describes the PSA as over the fixed inputs without refitting, and the strategy selection as the efficiency frontier (TOPSIS retired). `structured_prompt.md` labels the 11,000 target as current since 23 Dec. |
| ISSUE-0106 | STR-11 | ADDRESSED | SI S2.2 now states that people with DC or HCC keep injecting, being arrested and being released at their stratum's rates. |
| ISSUE-0103 | PAR-07 | PARTIALLY_ADDRESSED | SI S2.1 now states that q acts only through the prior centre, and that the 20–29 and 30–39 multipliers sit about two prior SDs (−2.9, −3.3; SD 1.5) below it. We did not re-centre, because these rows are well identified (posterior SD 0.27 and 0.35). |
| ISSUE-0059 | MAT-12 | PARTIALLY_ADDRESSED | SI S3 now discloses that reaching the check by year 150 depends on the infection seed: a tiny seed can fail, and such draws are rejected rather than accepted at a non-endemic state. No warm start was added. |
| ISSUE-0074 | MS-09 | ADDRESSED | S8.3 now gives the modelled-to-observed ratio for antibody-positive people in prison, 0.50 (0.33–0.77), beside the PPC. The Results sentence is reviewer 1's text; we asked for "reproduced prevalence in prison" to become a statement about the age pattern that also reports this ratio. The Results now say that the model "followed the age pattern of prison antibody prevalence, although the modelled prison held about half the observed antibody-positive detainees (posterior predictive ratio 0.50, 0.33–0.77; S8.3)". |
| ISSUE-0079 | MS-16 | BLOCKED | The ETT throughput `[VERIFY]` is for the investigator. |
| ISSUE-0088 | XA-08 | PARTIALLY_ADDRESSED | The calibration and MCMC configs record git state (now correct from frozen copies, V2-05). Scenario runs record the command in `draw_validity.txt` and are identified by the batch manifests; `scenarios_2026.R` itself still writes no code hash. |
| ISSUE-0086 | REP-06 | DEFERRED | `provenance.json` hashes outputs only. Adding code hashes needs a change to `build.py` (reviewer 1's build). Noted for the next version. |
| ISSUE-0044 | REP-02 | BLOCKED | The CI fix can be verified only after a push; pushing is the investigator's decision. |
| ISSUE-0045 | REP-03 | DEFERRED | No lockfile (renv) in this round. |
| ISSUE-0005 | DAT-02 | ADDRESSED | See V2-06. |
| ISSUE-0024 | MAT-06 | JUSTIFIED_NO_CHANGE | The hazards are used in `liver` and `revised`. The main fit keeps probabilities, following the author's decision of 31 December, and SI S2.3 states this. |
| ISSUE-0051, ISSUE-0052 | PAR-06, STR-04 | JUSTIFIED_NO_CHANGE | Corrected inside `revised` only, with the effects not separable (stated). The reference-case runs of `revised` (§1) now carry these corrections into the headline configuration. |
| ISSUE-0038 | ECO-05 | ADDRESSED | See V2-04. |
| ISSUE-0070, ISSUE-0071 | ECO-06, ECO-07 | JUSTIFIED_NO_CHANGE | The two discounting rules are stated. The frontier is a secondary analysis, and the greedy cell values are disclosed as learned on overlapping draws. We did not rerun the decision analysis in this round. |
| ISSUE-0096 | SCN-09 | JUSTIFIED_NO_CHANGE | The 22 Dec frontier/TOPSIS images are flagged as retired in `output/decision_analysis/README.md` and are not cited. |
| ISSUE-0098 | SI-03 | DEFERRED | The PSA table is in the SI. A full sourced input table in the SI, instead of `docs/assumption_justification.md`, is left for the submission version. |
| ISSUE-0017, ISSUE-0023, ISSUE-0031, ISSUE-0035, ISSUE-0053, ISSUE-0054, ISSUE-0055 | DAT-06, DAT-05, UNC-04, ECO-01, STR-08, PAR-05, STR-12 | DEFERRED / JUSTIFIED_NO_CHANGE as in round 2 | No change. These are disclosed and need record-level re-estimation or data we do not hold. |
| ISSUE-0110, ISSUE-0113, ISSUE-0114, ISSUE-0121 | COD-01, COD-04, COD-06, NUM-03 | DEFERRED | Refactoring of the scenario driver and a tail-draw step study are deferred. The guard change (V2-15) bounds the step more conservatively. |

## 5. Files changed in this round (reviewer 2's ownership)

- `scripts/audit_response.R`: ratio of ratios in `refit_summary.csv`; section 9, reference case (`reference_case_summary.csv`, `reference_case_attainment.csv`).
- `scripts/model/sim.cpp` (V2-15), `scripts/run_mcmc_reference.R` and `scripts/run_calibration.R` (V2-05), the `scripts/model/setup.R` comment (MAT-09).
- `logs/ref_case_20270101.sh`, `logs/frozen_20270101_ref/`, and the new scenario folders listed in `logs/README.md`.
- `docs/result/review.py` (audit block): the return-to-injecting 2019 pairs, giving their ratio of ratios in Table S12.
- SI S1.2, S2.1, S2.2, S3, S4 (Timeline, S4.1, S4.4), S5, S7 and S8 (including the new S8.4), and the Table S12 note; `data/README.md`, `GOAL.md`, `docs/structured_prompt.md`; `output/README.md` and `output/scenarios_2026_audit/README.md`.
