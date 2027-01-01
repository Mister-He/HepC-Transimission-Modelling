# Response to Reviewer 2, round 4 (technical)

**Task:** T-R5-RB2. **Answers:** `review/rounds/round_004/reviewer2_feedback.md` and `reviewer2_issue_status.csv`.
**Starting snapshot:** `baf7bf7` (`refs/review/round4-baseline`). **Date:** 1 January 2027. No new model runs.

Thank you for recomputing every cell of the reference-case tables from the draws, and for the bit-identity check. We
accept all eight new items. The three factual errors (V3-01 to V3-03) and the two configuration labels (V3-04, V3-05)
are corrected in text. Of the nits, V3-06 is corrected in a code comment, V3-07 in code and V3-08 in S8.4. The
Abstract, Results and Discussion are reviewer 1's text in this round (`rebuttal_reviewer1.md`). We supplied the numbers
for them and say below where each item is answered.

Status vocabulary: **ADDRESSED** (changed, with the evidence named); **PARTIALLY_ADDRESSED** (part done, the rest
stated); **JUSTIFIED_NO_CHANGE** (kept, with the reason); **DEFERRED** (not done, with what would close it);
**BLOCKED** (needs the author or a data custodian); **UNRESOLVED**.

## 1. New items (V3-01 to V3-08)

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0181 | V3-01 F and X swapped in S8.4 | ADDRESSED | S8.4 now reads "from F to X", and the π = 0.85 sentence reads "25% or 50% for F and 51.2% (MCSE 2.2) with 75%". This matches S2000_F25 100%, F50 98.0% and F75 51.2% in `reference_case_attainment.csv`. |
| ISSUE-0164, ISSUE-0005 | V3-02 (V2-06, DAT-02) provenance of the prison targets | ADDRESSED | You are right, and our round-3 explanation was wrong. We re-checked: the stored proportions equal 13/102, 192/1,001, 242/806, 364/754, 296/557 and 63/147, with residuals of at most 3 × 10⁻¹³ in count. The denominators are the year-end-age counts (`n_in_prison` in `output/prison_2015_counts.csv`), the model's current-age definition. On those denominators the current extract gives 6, 195, 237, 366, 296 and 65 positives. The stored numerators therefore come from an earlier extract or positivity definition, and the gap is mainly below age 20 (13 against 6 of the same 102 people). Admission-age grouping comes within 0.5 points but never matches exactly. SI S1.2 and `data/README.md` now say this. The `u20_6` sensitivity is unchanged. |
| ISSUE-0174 | V3-03 (= reviewer 1 R4-1) robustness sentence at 5,000 | ADDRESSED (numbers and S8.4; Results text by reviewer 1) | We sent reviewer 1 the 95% bounds for all 13 posteriors (table in §2). The bounds exceed 1.5 points in six of the 11 refits (ω 0.032, ω 0.10, π 0.85, prison stock, liver hazards, weaker data) and in the PSA. Medians move beyond 0.5 points only in the three refits with more resumption, and for liver deaths with the prison-stock term (0.9). S8.4 lists them all. The Results sentence now names the same six refits and the PSA, with bounds up to −7.2 and 4.0. |
| ISSUE-0182 | V3-04 "shares unchanged" with the liver refit | ADDRESSED (text by reviewer 1) | The Discussion sentence is now scoped to the configuration without hospital care (Table S12). It adds the reference-case minimum at 5,000, 95.0% in the main fit against 66.8% with the liver refit (S8.4). The claim about relative comparisons is kept for the contrasts. |
| ISSUE-0183 | V3-05 Γ from two configurations | ADDRESSED (Discussion by reviewer 1; S8 by us) | Discussion ¶1 is labelled as the reference case. The π and cessation paragraphs give both configurations: 7.2 from 13.3 without hospital care, and 7.0 against 12.8 in the reference case; 10.3 / 10.0; 7.1 / 6.9. The S8 preamble now says that S8.1–S8.3 use the configuration without hospital care and S8.4 the reference case, with Γ 12.8 against 13.3 as the example (ISSUE-0177). |
| ISSUE-0184 | V3-06 guard criterion not sufficient | ADDRESSED (comment; criterion kept) | We tried the sufficient condition 2·total·Δt < 2.785. It stopped two test configurations that are stable in practice (Δt = 0.1 with a bound of 15.8 a year; a one-day step with 607 a year). The Gershgorin bound is conservative there. We kept the screen at total·Δt < 2.5 and rewrote the `sim.cpp` comment to call it a heuristic. The comment states the sufficient condition and notes that the checked draws meet it too: total·Δt is 0.047–0.055, so 2·total·Δt is at most 0.11. Only the comment changed, and the code is identical to `baf7bf7`. |
| ISSUE-0185 | V3-07 provenance message and git-unavailable case | ADDRESSED | `run_calibration.R` and `run_mcmc_reference.R` now share one helper, `git_provenance()`. It returns "git unavailable or not a repository" when `git` fails or returns nothing, instead of treating `NA` as a frozen copy. It returns "frozen copy, not the repository top level" when the top level differs from ROOT (true for `logs/frozen_*`, which lies inside the repository). Otherwise it returns `git status`. We checked all three cases: the live tree, `logs/frozen_20270101_ref` and a non-repository directory. |
| ISSUE-0186 | V3-08 minimum over allocations biased low | ADDRESSED | S8.4 now says that the minimum over allocations is the smallest of several correlated estimates, so it is biased low. The MCSE treats the thinned sampler rows as independent. Differences of one or two MCSE between posteriors should not be read as real. |

## 2. The 5,000-appointment bounds (ISSUE-0174)

Reference case, reassigned allocations, F25 − F75 in percentage points, median (2.5–97.5%), from
`output/scenarios_2026_audit/reference_case_summary.csv`. An asterisk marks a bound beyond ±1.5.

| Posterior | Acquisitions | Liver deaths |
|---|---|---|
| Main | −0.0 (−0.9 to 0.0) | 0.0 (0.0–1.5) |
| Return 0.032 | −2.3 (−6.8* to −0.5) | 1.6 (0.1–3.7*) |
| Return 0.10 | −3.3 (−7.2* to −0.3) | 0.5 (0.0–0.8) |
| Resuming 0.60 | 0.0 (0.0–0.0) | 0.0 (0.0–0.0) |
| Resuming 0.85 | −2.0 (−5.0* to −0.5) | 1.9 (0.1–4.0*) |
| Cessation 10 y | 0.0 (0.0–0.0) | 0.0 (0.0–0.0) |
| Cessation 20 y | 0.0 (−0.0 to 0.0) | 0.0 (0.0–0.0) |
| Liver hazards | 0.0 (−0.7 to 0.0) | 0.0 (0.0–2.2*) |
| Wide *c* prior | −0.0 (−0.8 to 0.0) | 0.0 (0.0–1.3) |
| Revised | 0.0 (−0.0 to 0.0) | 0.0 (0.0–0.1) |
| Prison stock | −0.4 (−1.9* to 0.0) | 0.9 (0.0–2.4*) |
| Weaker data | −0.1 (−1.4 to 0.0) | 0.2 (0.0–1.9*) |
| PSA | −0.0 (−2.6* to 0.0) | 0.1 (0.0–3.1*) |

## 3. Reviewer 1 items in our sections

| Issue | Comment | Status | Response |
|---|---|---|---|
| ISSUE-0175 | R4-2 "less than 0.5" at 8,000 | ADDRESSED | S8.4 now says "at most 0.5 points", with the largest median −0.50 for acquisitions at ω = 0.032 (−0.5002). Reviewer 1 made the same change in the Abstract and Results. |
| ISSUE-0176 | R4-3 attainment attributed to capacity | ADDRESSED | In S8.4, where attainment at 5,000 is the same for every allocation, the shortfall is now attributed to the liver-death benchmark at that number of appointments. The Results sentence is reviewer 1's. |
| ISSUE-0177 | R4-4 S8 preamble | ADDRESSED | See ISSUE-0183. |
| ISSUE-0180 | R4-7 S7 provenance of the S8.4 runs | ADDRESSED | S7 now says that the S8.4 runs used a frozen copy with no solver, driver or input differences from `fc9e8cf`. `baf7bf7` changes the model code only in the stability check, a setup comment and the provenance label. Five draws with defaults and with cessation, hospital care and return to injecting on gave identical outputs in 30 of 30 comparisons (`review/technical_audit/checks/r4_bit_identity.log`). The scenario driver's checksum warning on the stored posteriors is expected. We repeated the check against the current working tree after the round-4 edits, which changed only comments in `sim.cpp`, and again got 30 of 30 identical. |

## 4. Residual items (statuses restated; no new work)

| Issue | Comment | Status | Note |
|---|---|---|---|
| ISSUE-0006, ISSUE-0009 | DAT-03, STR-03 estimand of the 11,000 | BLOCKED | Only the survey authors can confirm the D+F+X mapping. The 5,000 and 8,000 thresholds scale with it, as the Discussion says. |
| ISSUE-0025 | MS-05 `[VERIFY]` markers | BLOCKED | Author-only submission blockers, in both the Manuscript and the SI. |
| ISSUE-0079 | MS-16 throughput of the treatment unit | BLOCKED | Author. |
| ISSUE-0044 | REP-02 CI on the pushed commit | BLOCKED | Needs the investigator to tag and push. |
| ISSUE-0004 | DAT-01 prison-stock conflict | JUSTIFIED_NO_CHANGE | Disclosed with the ratios 0.50 and 2.4. Closing it needs detainee route data. |
| ISSUE-0011 | STR-05 back-cast | JUSTIFIED_NO_CHANGE | Needs pre-2000 entry data. The liver refits bracket the absolute level. |
| ISSUE-0017, 0023, 0024, 0031, 0035, 0051, 0052, 0053, 0054, 0055, 0070, 0071, 0096; V2-09 | Accepted limitations | JUSTIFIED_NO_CHANGE | As stated in the SI. You accepted them in round 4. |
| ISSUE-0045 | REP-03 package lockfile | DEFERRED | Before submission. |
| ISSUE-0086 | REP-06 provenance hashes outputs only | DEFERRED | Adding input and code hashes to `provenance.json` would close it. |
| ISSUE-0088 | XA-08 scenario driver writes no code hash | PARTIALLY_ADDRESSED | The calibration configs record code hashes. For scenario runs, the batch manifests (`logs/frozen_*/MANIFEST.txt`) cover them. A hash in `scenarios_2026.R` output remains deferred. |
| ISSUE-0098 | SI-03 full sourced input table | DEFERRED | For submission. |
| ISSUE-0110, 0113, 0114 | COD-01, COD-04, COD-06 refactoring | DEFERRED | No reported number depends on it. |
| ISSUE-0121 | NUM-03 time-step study on tail draws | DEFERRED | The guard bound sits about 50-fold below its limit on the checked draws (ISSUE-0184). |

## 5. Files changed in this round (reviewer 2's ownership)

- SI S1.2 (V3-02), S7 (R4-7), the S8 preamble (R4-4) and S8.4 (V3-01, V3-03, V3-08, R4-2, R4-3); `data/README.md` (V3-02).
- `scripts/model/sim.cpp`: guard comment only (V3-06). `scripts/run_calibration.R` and `scripts/run_mcmc_reference.R`:
  `git_provenance()` (V3-07).
- Tests: `Rscript scripts/run_tests.R` gives 10 files, 320 PASS, 0 FAIL. Bit identity of the working `sim.cpp` against
  `fc9e8cf`: 30 of 30, using `review/technical_audit/checks/r4_bit_identity.R` with the new side pointed at the working file.
