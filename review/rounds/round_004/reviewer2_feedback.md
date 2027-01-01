# Reviewer 2 (technical), round 4

**Task:** T-R4-REV2. **Snapshot:** `refs/review/round4-baseline` = `baf7bf7` (parent `fc9e8cf`), reviewed read-only.
**Inputs:** the integrated response (`review/rounds/round_003/integrated_rebuttal.md`, Part B and the reviewer-2 items of
Part A), Manuscript and SI, `scripts/`, `logs/ref_case_20270101.sh` and its logs and manifest, the `*_ref`/`*_bg`/`*_j2019`
scenario folders, `output/scenarios_2026_audit/reference_case_summary.csv` and `reference_case_attainment.csv`.
**Date:** 1 January 2027. I did not read reviewer 1's round-4 feedback.
**Per-issue status:** `reviewer2_issue_status.csv`, 144 rows: the 121 round-1 issues, V2-01 to V2-15 and the new
V3-01 to V3-08. **Check scripts and logs:** `review/technical_audit/checks/r4_*`.

## Verdict

**Minor revision.** No P0 or P1 issue remains open for analysis. The two substantive round-3 items, V2-01 (the
reference case never run on the refits or the PSA) and V2-02 (absolute liver-death counts from the main fit), are
resolved. Both were answered with the runs I asked for, and every new number reproduces from the saved draws.

Three P2 items remain, all **BLOCKED** on the author and not on further analysis:
- DAT-03 and STR-03: the mapping of the 11,000 estimate to D+F+X. The 5,000 and 8,000 thresholds scale with it, and the
  paper says so.
- MS-05: the 8 `[VERIFY]` markers in the Manuscript and 5 in the SI. These block submission.

The eight new items are all P3 or nits. Three are factual errors in new text and should be fixed before submission:
- V3-01: F and X are swapped in SI S8.4.
- V3-02: the new explanation of the prison targets is wrong.
- V3-03: a Results robustness sentence is false for four posteriors.

V3-04 and V3-05 need their configurations labelled. V3-06 to V3-08 are nits.

The revision now says plainly what the refits show. The 95% joint attainment at 5,000 appointments is a main-fit result
(1,899/2,000), falling to 36–96% on the structural refits and 76% in the PSA. What holds everywhere is the direction of
the trade-off at 1,000 appointments, a ratio of ratios near 1, and Γ > 0. I consider the claims as now worded supported
by the outputs.

## 1. Numerical verification (independent of the letter)

| Check | Result | Evidence |
|---|---|---|
| Batch completeness | 26 runs (11 refits × `_ref`/`_bg`, 2 × `relapse*_j2019`, `psa_ref`/`psa_bg`). Every `draw_validity.txt` has valid = requested. `REF_CASE_DONE`, 0 `FAILED` lines. | `logs/ref_case_20270101*.log` |
| Run settings | `_ref`: j_start 2019, background care 0.5 from 2018, `static_spill`. `_bg`: j_start 2026, same care. PSA pair shares `--psa-seed 20261231`. | `draw_validity.txt` command_args |
| Code that ran | The frozen copy's md5s equal `fc9e8cf` for `sim.cpp`, `scenarios_2026.R` and the targets; the manifest lists no diff. | `logs/frozen_20270101_ref/MANIFEST.txt` |
| Round-4 `sim.cpp` vs the `fc9e8cf` code that produced the runs | `identical()` TRUE in 30/30 comparisons: 5 main-posterior draws; 150-year untreated, stratum-capped and cell-capped years; defaults and with cessation 0.1, hospital care 0.5 and return 0.1 all on. The guard change cannot alter any reported output. | `r4_bit_identity.log` |
| Guard margin | Summed bound 17–20 per year, × dt ≈ 0.05, against the limit of 2.5. | `r4_bit_identity.log` |
| `reference_case_summary.csv` | Every cell recomputed in pure Python from `scenario_2030_draws.csv` and `scenario_cumulative_draws.csv` for all 13 posteriors. Covers contrasts at 1,000/5,000/8,000, cumulative acquisitions and liver deaths over 2026–2030 and 2026–2050, Γ and ratio of ratios (paired by seed and draw, 100% paired), and the 5,000+ minimum. **0 mismatches.** | `r4_recompute.py`, `.log` |
| `reference_case_attainment.csv` | Joint pass counts for all 9 reassigned allocations × 13 posteriors: 0 mismatches. | same |
| Letter and SI claims about those tables | Acquisitions pass in ≥96% from 2,000 in every posterior (minimum 96.0%, cess10) ✓. 8,000 minimum 469/500 (cess10), ≥98.2% elsewhere, PSA 955/1,000 ✓. Attainment at 5,000 identical across allocations in cess10, cess20, π 0.60 and revised ✓; also in relapse10 and π 0.85, at 100%. Shortfall always on the liver-death benchmark ✓. | same |
| Main-fit Abstract claims | "Neither decline by more than 1.5 points in 95% of main-fit projections" at 5,000: draws exceeding 1.5 points are 0.7% for acquisitions and 2.5% for liver deaths ✓. "At 8,000 … by less than 1 point in every projection": maximum 0.70 and 0.92 ✓. | inline check, reported here |
| Prison-only acquisition pass | 83% main, 34–93% across refits ✓. | `reference_case_attainment.csv` |
| Tests | 10 files, 320 PASS, 0 FAIL. The working tree matched the baseline afterwards, apart from the coordinator's state files. | `r4_tests.log` |

## 2. Round-3 substantive items

| Item | Round-4 status | Note |
|---|---|---|
| **V2-01** reference case on refits and PSA | RESOLVED | See §1. The Abstract, Results and Conclusions now confine the 5,000 statement to the main fit and put "8,000 under every structural alternative" beside it. |
| **V2-02 / MAT-08** absolute liver deaths | RESOLVED | "About a third fewer" is fair: 38% fewer over 2026–2030, 28% over 2026–2050. The refit range of 1.5–4.2 is given in the Discussion. V3-04 covers one sentence that overgeneralises. |
| **STR-02** (P0-conditional, round 1) | RESOLVED, residual P3 | The cessation refits are now in the reference case: Γ 6.9 and 10.0 against 12.8, ratio of ratios 0.92–0.96. The Discussion's lead sentence is now conditional. What remains is stated: cessation outside prison is unmeasured, and cess10, cess20 and revised have R-hat up to 1.013 on half-length chains (caveat added; long rerun deferred). |
| **STR-01** return to injecting | RESOLVED | Both ω refits now run under the 2019 history and in the reference case. The contrast keeps its sign: the liver-death gain falls to 1.7 and 0.6, with Γ 9.3 and 5.8. |
| **DAT-01** prison-stock conflict | ACCEPTED LIMITATION (P3) | The ratios 0.50 and 2.4 are now beside the PPC. `jcount` carries the conflict into the reference case (attainment at 5,000 is 66%). |
| **DAT-03 / STR-03** estimand | BLOCKED (P2) | Author or survey authors only. |
| **STR-05** back-cast | ACCEPTED LIMITATION (P3) | Downgraded: the liver refits now bracket the absolute liver-death level. |
| **MS-05** `[VERIFY]` | BLOCKED (P2) | 8 markers in the Manuscript and 5 in the SI. |

## 3. Round-3 P3 items (V2-03 to V2-15) and round-1 P3 residuals

Resolved and verified against the text or code:
- **V2-03:** the PSA table gives π = 0.724.
- **V2-04 / ECO-05:** the S7 frontier description is corrected and matches `r3_frontier.log`.
- **V2-05:** code diff checked; nits in V3-07.
- **V2-07, V2-08, V2-11, V2-14:** text changes checked.
- **V2-10:** the 18/10/13% and 8/4/5% figures match my `r3_cessation_x.log`.
- **V2-12:** the letter is corrected, and SCN-07, STR-09 and SI-02 now have SI text.
- **V2-13:** MCSE bounds added.
- **V2-15:** the guard change is bit-neutral; nit in V3-06.
- **Round-1 P3 items:** MAT-09, MAT-12, SCN-07, SCN-08 (S$0.22 m arithmetic checked), MS-09, MS-13, SI-02, XA-09, PAR-07, STR-09, STR-11, CAL-09 and MAT-05. For MAT-05, *w* still names the (x_X, Z_X) partition in the S4 proof, a nit.

**V2-06 is not resolved** (V3-02). V2-09 is an accepted limitation: the cure-probability effect is bounded at ≤0.018.

The deferred code items (COD-01/04/06, NUM-03, REP-03, REP-06, SI-03, XA-08 scenario hash) and the disclosed data items
are accepted as stated. None affects a reported number.

## 4. New issues (round 4)

**V3-01 (P3). F and X swapped in SI S8.4.**
- "transferring 500 of 1,000 appointments from X to F reduced the decline in acquisitions" should read **from F to X**.
  That is the direction everywhere else in the paper (the Table S12 and S13 titles and the contrast definition) and in the data
  (F25 − F75 < 0).
- "with π = 0.85 they did so in 98–100% of draws with 25% or 50% for X and 51.2% with 75%" should read **for F**.
  The data give S2000_F25 100%, F50 98.0% and F75 51.2%.

**V3-02 (P3). The V2-06 explanation is wrong; it reopens DAT-02 as PARTIAL.** The stored targets are exactly
13/102, 192/1,001, 242/806, 364/754, 296/557 and 63/147, with an error below 5 × 10⁻¹⁶. Those denominators are the
**year-end-age** denominators in `output/prison_2015_counts.csv`. Admission-age grouping (15/122, 191/995, …) comes
within 0.45 points but never exactly (`r4_v206_ages.log`). So the targets are year-end-age proportions with an earlier
extract's numerators. The <20 gap is 13 against 6 positives on the same 102 people: a difference in extract or
positivity definition, not in age grouping. SI S1.2 ("appear to be grouped by age at admission … mainly a difference in
age definition") and `data/README.md` should be corrected back to that. The conclusion that `u20_6` changes nothing
material still stands.

**V3-03 (P3). A Results robustness sentence is false for four posteriors.** The Results say: "At 5,000 appointments
with reassignment the contrasts stayed within 1.5 points at both 95% bounds except where more people resumed
injecting". The 95% bounds in `reference_case_summary.csv` break 1.5 points for:
- `liver`: liver-death bound 2.2;
- `jcount`: −1.9 and 2.4;
- `disp`: 1.9;
- the PSA: −2.6 and 3.1.

Either list these posteriors or say "within about 3 points".

**V3-04 (P3). "Shares unchanged" with corrected liver progression holds only outside the reference case.** The
Discussion says that after the liver refit "the rankings and the shares of projections meeting the benchmarks were
unchanged". That is true in the Table S12 configuration: S8000_F25 is 98.2% in the main fit and 99.2% in the liver refit.
In the reference case the minimum attainment at 5,000 falls from 95.0% to 66.8% (liver) and 69.4% (revised). Those are
the quantities the Abstract qualifies. Scope the sentence to its configuration, or add the S8.4 figures. The neighbouring
claim that relative comparisons are unaffected holds for the contrasts, which have the same sign and similar size.

**V3-05 (P3). Γ from two configurations in one Discussion.** ¶1 uses reference-case values: "13 … in the main fit, and
6–13". The cessation and π paragraphs use the no-hospital-care values: "7.2 from 13.3", "10.3 instead of 13.3",
"7.1", "Γ 7.2–12.9". The ratios of ratios quoted beside them are the same in both configurations, but the Γ values are
not (12.8 against 13.3; 7.0 against 7.2). Label the configuration, or use the reference case throughout.

**V3-06 (nit). The guard criterion is not a sufficient condition.** The Jacobian of a compartmental flow has
zero-sum columns. Gershgorin's discs then give |λ| ≤ 2 × (maximum exit rate), so the real-axis condition is
2·total·Δt < 2.785, not total·Δt < 2.5. It is moot here: total·Δt ≈ 0.05. Change it or reword the comment.

**V3-07 (nit). Wording and an edge case in the V2-05 provenance message.**
- The message says "frozen copy outside the repository tree", but `logs/frozen_*` is inside it.
- If `git` is unavailable, `NA` is treated as a frozen copy.

**V3-08 (nit). The "minimum over allocations" statistic is biased low.** It is the minimum of six correlated binomial
estimates, so it is biased low. The MCSE also treats thinned MCMC rows as independent, which S8.4 states. Differences
of one or two MCSE between refits should not be read as real.

## 5. Conditions for acceptance (technical)

1. Fix V3-01, V3-02 and V3-03 (text only, no reruns).
2. Label configurations for V3-04 and V3-05 (text only).
3. Author-only: resolve the `[VERIFY]` markers (MS-05); tag the snapshot and push so CI can confirm REP-02; state the
   D+F+X mapping decision (DAT-03).

No further model runs are needed for the technical review.

## 6. Files

- `review/rounds/round_004/reviewer2_feedback.md` (this file) and `reviewer2_issue_status.csv`.
- Checks in `review/technical_audit/checks/`:
  - `r4_recompute.py` and `.log`;
  - `r4_bit_identity.R` and `.log`;
  - `r4_v206_ages.log`;
  - `r4_tests.log`;
  - `r4_build_status.py`.
- No research file was modified, and nothing was committed.
