# Reviewer 1: round 3 feedback (T-R3-RV1)

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"
**Snapshot reviewed:** `fc9e8cf` (`review/round3-baseline`, checked out clean in the main checkout), 1 Jan 2027.
**Inputs read:** `review/rounds/round_002/integrated_rebuttal.md` (overview, Part B in full, the Part A status lines), `validation_report.md`, `round_summary.md` and `round_003/round_manifest.json`; `docs/result/Manuscript.md` in full; SI S7 and the relevant parts of S1, S3, S6 and S8; the outputs listed in §4. I did not read `reviewer2_feedback.md`.
**Verification standard:** every status below comes from the artefacts (outputs, code and text at `fc9e8cf`), not from the letter. Where I reproduced a number, §4 gives the script and the value.

---

## 1. Verdict

**Minor revision. No P0 or P1 issue remains. Four P2 issues remain: three new (R3-1 to R3-3) and one carried over (P2-12/R3-4). There are also author-only submission blockers (P2-13/R2-8), which reviewers cannot close.**

The revision responded to every round-2 item with new analysis rather than new wording, and every number I recomputed reproduces (§4). The realistic reference case is now named in the Methods and used in the Abstract. The π refits are now internally consistent, with λ3 refitted at fixed π and main-length chains (R-hat 1.004). The hospital-care range has been run. The paper also reports the one result that weakened a claim (Γ at π 0.60).

What remains concerns **interpretation, not computation**:

1. **R3-1.** In the reference case, attainment depends only on the liver-death component. The paper's own Discussion says that component penalises survival when hospital care is present. The Abstract nevertheless leads with reference-case attainment ("at least 95% at 5,000"). The paper cannot both call the benchmark a poor guide under hospital care and headline it under hospital care.
2. **R3-2.** The Abstract and Results set 38 extra acquisitions over 2026–2030 against 39 fewer liver deaths over 2026–2050. The letter (R2-4) explicitly declined to make exactly this cross-horizon comparison.
3. **R3-3.** "Γ depends on π" is true but incompletely stated. In every refit (π 0.60/0.85, cessation at 10/20 years, revised, liver, hospital care) the ratio-of-ratios stays between 0.90 and 1.02. Additive Γ varies (7–13 pp) only because prison treatment alone leaves different headroom. The robust finding is therefore stronger than the paper now claims, and the Discussion sentence "the narrowing attributed to prison treatment did not [hold]" invites a misreading.
4. **R3-4 (P2-12 carried).** The Discussion quotes the cessation-10, cessation-20 and revised refits quantitatively (10.3, 7.1, 83%, 96%, 93%, 9.4), although their R-hat values are 1.010–1.013 and the main text carries no caveat. This is the same standard applied to the π refits in round 2 (R2-5).

**Publication-readiness.** Once R3-1 to R3-4 are fixed (text changes plus, optionally, one short rerun), the science is fit for a specialist public-health or modelling journal. The submission blockers are separate and owned by the author: Park 2025 overlap, ethics and data access, declarations, and the remaining `[VERIFY]` items (7 in the Manuscript, 6 in the SI).

---

## 2. Status of previous items

Status key: **R** resolved · **PR** partially resolved · **U** unresolved · **RO** reopened · **A** acceptable as stated (a limitation the authors acknowledge, needing no further analysis).

### Round 1

| Item | Status | Evidence at `fc9e8cf` |
|---|---|---|
| P1-1 Scale dependence of Γ | **R** | Ratio-of-ratios is in Results (0.94, 0.83–1.05) and in Table S11. It is reproduced, and also holds at 50%/90% prison coverage and in every refit (§4.3). See R3-3 on how the refit result is worded. |
| P1-2 / M1 Lost capacity (static vs spill) | **R** | Tables S9–S10 and S13 now use reassignment; the Results ψ_HCC 0.88 sentence gives 25% reassigned (10% static). Reproduced. |
| P1-3 / M2–M3 Prison scale, population, π | **R** | Prison predictive check (577 vs 1,165; 3 of 4,000 draws) in Results. π refits consistent (R2-5). The proxy is framed as a proxy, and the records favour π 0.724 (log-likelihood −316/−229 at 0.60/0.85; `output/rearrest_profile_pi.csv`). |
| P1-4 / M5 Prison coverage; lead history | **R** | The 2019 history leads. 90%/50% coverage runs are reported with Γ and ratio-of-ratios; reproduced. |
| P1-5 / M7 Cure effects, HCC rate | **R** | ψ_HCC 0.88/1.0, φ 0.5 and HCC 0.037 are in Table S13. The effective rate 0.119 and the direction of bias are stated in Methods. |
| P1-6 Provenance | **PR** | A commit now exists (`fc9e8cf`). The frozen copy used for the second-round runs (`logs/frozen_20261231_second/`) matches `fc9e8cf` in `scripts/` and `data/` except for `audit_response.R`, a post-processing fix, and one README. So the runs can be reproduced from the commit in practice. However, S7 still cites only `acb4c0c` and does not cite `fc9e8cf`, and its last sentence is cut off (R3-5). The scenario driver still has no dirty-tree flag, only an MD5 warning. There is no tag and no replay log. Downgraded to P3. |
| P1-7 Literature / novelty | **PR** | Literature fixed. Park 2025 overlap drafted in the Introduction, but `[VERIFY]` remains: an author blocker (see P2-13). |
| P1-8 / M6 No care outside programmes | **R** | Reference case with hospital care from 2018; 25/50/75% range; mechanism stated. Reproduced (§4.2). See R3-1 for how attainment is used under it. |
| P2-1 Precision | R | Whole percentages and MCSE stated. |
| P2-2 Tail at 5,000 | R | 278 and 46 of 2,000 reported. |
| P2-3 Equal appointments, not cost | A | Stated; no preferred allocation claimed. |
| P2-4 Drug price | A | List price labelled; proportional scaling stated. |
| P2-5 Chronic incidence proxy | A | Benchmarks called proxies. |
| P2-6 First-imprisonment wording | R | "The fit therefore rejects the proxy." |
| P2-7 Beta precision | R | S3.2 reworded as requested in round 2. |
| P2-8 Operational X | R | Called an analytical device. |
| P2-9 Docker | R | Verified in round 2; unchanged. |
| P2-10 `equations.tex` | A | Letter confirms it is not distributed. |
| P2-11 Table S12 column | R | — |
| P2-12 Refit R-hat | **PR → R3-4** | π refits R (1.004). Cess10/cess20/revised/cprior remain 1.010–1.013 but are now cited quantitatively in the Discussion (line 130). |
| P2-13 `[VERIFY]` / declarations | **U (author)** | 7 in the Manuscript (Introduction ×3, Discussion ×1, Declarations ×3) and 6 in the SI. This is a submission blocker that reviewers cannot close. |
| P2-14 Chaillon gap | A | Unchanged; acceptable. |
| P3 (slips: 5.8/5.7, sign of −0.03, "6") | R | Spot-checked: the −0.03 sign is restored (Discussion ¶5); "6" is now 5.6 (4.1–7.2). |

### Round 2

| Item | Status | Evidence |
|---|---|---|
| R2-1 Static rule in new sensitivity statements | **R** | Results ψ 0.88: 25% reassigned (10% static). Discussion: "75% with unused appointments reassigned". Hospital care 2019 × 8,000: "every allocation … every projection". Reproduced. |
| R2-2 Realistic reference case | **R**, with a new issue R3-1 | Methods ¶ defines it; Abstract and Results lead with it. All reference-case numbers reproduce: 5.2 (3.3–10.8); 3.2 (2.1–4.4); 37.8/3.7/38.5; S5000 reassigned 98.6%/95.0%; the p025/p075 rows. |
| R2-3 Benchmark penalises survival | **R** in the Discussion, **not carried through** (R3-1) | Mechanism stated; cumulative counts given; 74→98 reproduced. |
| R2-4 Absolute counts, 2019 history | **R**, with a new issue R3-2 | 39 (24–71), 6.7 (5.5–8.1), S$5.6m reproduced; 2026–2050 counts 62/47 given. |
| R2-5 π refits with stale λ3 | **R** | `calibration_targets.json` variants carry the conditional λ3; it matches `rearrest_profile_pi.csv`. R-hat 1.004; Γ 7.2 and 12.9 reproduced. |
| R2-6 Provenance of new runs | **PR** (P3) | See P1-6. |
| R2-7 Abstract | **R** | 341 words (by `wc`). Leads with the reference case; hospital care and mechanism included. Length is for the author to decide per journal. |
| R2-8 Submission blockers | ψ_DC **R**; Park 2025 and declarations **U (author)** | ψ_DC explanation (SVR vs no SVR in previous DC) is correct for the estimand. |
| R2-9 Wording | **R**, with one residual | Suggested sentence adopted, but it now sits next to its predecessor, so Discussion ¶1 says the same thing twice (R3-6). |

---

## 3. New issue register (round 3)

| ID | Severity | Evidence status | Location | Problem | Required change |
|---|---|---|---|---|---|
| **R3-1** | **P2** | Confirmed (§4.4) | Abstract Results sentence 2; Results ¶ "In the reference case…"; Conclusions sentence 1 | In the reference case, joint attainment is determined entirely by the liver-death component. Every allocation of ≥2,000 meets the acquisition benchmark in ≥99% of draws. Prison treatment alone meets it in 83% (the same test gives 80% without hospital care), and misses it only through the liver-death benchmark. The gap is large: 2,000 × 25% meets both in 4.0% of draws with hospital care against 76.3% without, and S5000_F75 95.0% against 99.8%. The paper's own Discussion says this single-year benchmark "penalises survival" under hospital care and that cumulative deaths are "the better measure". Yet the Abstract and Conclusions headline reference-case attainment ("at least 95% … 77% at 5,000 if hospital treatment were 75%") and derive "allocation matters little above about 5,000" partly from it. The 77% figure falls as hospital care *improves*: an artefact presented as a finding. | Either (a) drop attainment from the reference-case headline and state the ≥5,000 conclusion from the contrasts, which are ≈0 acquisition and small liver-death differences at 5,000/8,000 with reassignment; or (b) report attainment for the reference case with the liver-death reference re-based to a comparator that also has hospital care (e.g. 2025 or prison-only in 2030), and label the 2015-based figure as not meaningful under hospital care. (a) needs text only. In the Abstract, replace "With 5,000 or more appointments, every allocation reached both elimination benchmarks in at least 95% of projections (77% at 5,000 if hospital treatment were 75% a year)" with e.g. "With 5,000 or more appointments and spare appointments reassigned, the allocation no longer changed acquisitions and changed liver deaths by less than one point". Check the last figure against the outputs before use. |
| **R3-2** | **P2** | Confirmed | Abstract Results sentence 1; Results ¶ reference case | "38 more acquisitions against 3.7 fewer liver deaths over 2026–2030, and 39 fewer liver deaths over 2026–2050". Juxtaposing 38 and 39 reads as near-parity over the same horizon. The matching 2026–2050 acquisition count is 60 (30–153). The letter (R2-4) rejected exactly this cross-horizon comparison, so the text now does what the authors argued against. | Report both outcomes on both horizons: "38 (23–69) more acquisitions and 3.7 (3.0–4.5) fewer liver deaths over 2026–2030; 60 (30–153) and 39 (28–51) over 2026–2050". Apply the same fix in the Results. |
| **R3-3** | **P2** | Confirmed (§4.3) | Discussion ¶5 ("The direction of the trade-off held across this range; its size, and the narrowing attributed to prison treatment, did not"); Discussion ¶6 (cess10/cess20 Γ); Abstract (no mention) | Across π 0.60/0.85, cessation at 10/20 years, revised, liver and hospital care, the ratio-of-ratios at 1,000 appointments is 0.90–1.02 (medians; all intervals include or approach 1). Additive Γ ranges from 7.1 to 13.3 because prison-only acquisition reduction in 2019 ranges from 76.6% to 87.3%. The proportional effect of allocation is therefore invariant to the prison history in every structural alternative tested. This is the paper's most robust and most transferable result. As written, the Discussion says the narrowing "did not" hold, which a reader will take to mean the prison-history finding is fragile. What is fragile is its additive size, and that follows mechanically from headroom. | Replace the sentence with, e.g.: "The direction of the trade-off held across this range. Its size in percentage points, and therefore the narrowing between histories, varied with how much transmission prison treatment alone left (Γ 7.2–12.9 points), but on a ratio scale the effect of allocation was the same under both histories in every refit (ratio of ratios 0.90–1.02)." Add a column for ratio-of-ratios to the refit table (S8/Table S12). |
| **R3-4** | **P2** | Confirmed (`refit_summary.csv` `max_rhat`) | Discussion ¶6 (line 130) | Carried from P2-12. The cess20 (R-hat 1.010), cess10 (1.013) and revised (1.013) refits support specific numbers in the Discussion: 10.3 (5.8–14.0), 7.1 (2.7–12.2), 83%, 96%, 93%, >99% and 9.4 (6.0–13.3). These numbers carry no convergence caveat in the main text. The π refits were rerun at main length for exactly this reason. | Either rerun these three at main chain length (the π reruns show this is feasible overnight), or add one clause in the Discussion: "these refits used shorter chains (R-hat up to 1.013; S3.3) and their intervals are approximate." Rerunning is preferable, because Γ at cessation 10 years is now a headline sensitivity. |
| **R3-5** | P3 | Confirmed | SI S7, paragraph 3, last sentence | The sentence is cut off: "The hospital-care runs at 0.25 and 0.75 (…) and the refits at a fixed proportion resuming injecting" ends with no verb or location. S7 cites `acb4c0c` but not `fc9e8cf`, although the new runs' frozen scripts match `fc9e8cf` (apart from `audit_response.R`). | Complete the sentence (folders, `logs/second_round_20261231.sh`, `logs/frozen_20261231_second/MANIFEST.txt`). State that the frozen scripts match `fc9e8cf` except for `audit_response.R`, and cite the tag once it exists. |
| **R3-6** | P3 | Confirmed | Discussion ¶1, sentences 4–5 | Two consecutive sentences say the same thing: "Once capacity exceeded … allocation mattered only if unused appointments could not be moved" and "Once capacity exceeds … a programme that reassigns spare appointments loses nothing…". ¶1 then quotes the no-hospital-care figure 6.7 (5.5–8.1) as its closing number, although the paper now leads with the reference case (3.7, 3.0–4.5). | Delete the first sentence. Give the reference-case figure first: "3.7 (3.0–4.5) over 2026–2030 in the reference case; 6.7 without hospital care". |
| **R3-7** | P3 | Confirmed | Abstract Results sentence 3 | "With a 2026 prison start the transfer cost 18.1 points (13.4–25.1)" is a reference-case-with-2026-start figure (hospital care at 50%). It reproduces, but it appears nowhere in the Results or Discussion, whose 2026-start figures are 18.8 (no care) and the liver-death value 3.5. | Add the acquisition contrast to the Discussion hospital-care sentence ("…while the acquisition contrast was 18.1 (13.4–25.1) …"), or say "without hospital care" and use 18.8 in the Abstract. |
| **R3-8** | P3 | Confirmed (§4.2) | Discussion ¶8; Table S13 note | Attainment with screening of everyone eligible under a 2026 start flips from 98% at 25% hospital care to 0% at 50%. The underlying liver-death reduction is 66.3 (65.2–66.6) against 61.7 (60.7–62.1). The posterior width of this quantity is about 1.5 points, so "share of projections meeting 65%" behaves as a step function of a fixed input and conveys no posterior uncertainty. The paper's wording, "98% … at 25%; at 75%, none did", reads as a large substantive change. | Report the median liver-death reduction with its distance from 65% (the audit already produced `distance_to_threshold.csv`) alongside or instead of shares wherever intervals are this narrow. One sentence in Methods: "Shares near 0 or 100% can flip with small changes in fixed inputs because the posterior spread of the 2030 reduction is narrow." |
| **R3-9** | P3 | Plausible; requires computational verification | `output/scenarios_2026_audit/refit_summary.csv` vs `scripts/audit_response.R` | The frozen copy of `audit_response.R` used for the batch differs from `fc9e8cf` in two ways. It used `data.table(key = …)`, which sets a sort key, not a column, and the fix notes this. It also used a global rather than a per-fit seed. Some columns of `refit_summary.csv` (e.g. contrast or PPC p-values) may therefore come from the pre-fix code. The Γ and contrast values I recomputed independently match, so the quoted numbers are unaffected. | Rerun `audit_response.R` at `fc9e8cf` (post-processing only, minutes), confirm `refit_summary.csv` is unchanged or regenerate it, and note the result in the validation report. |

No P0 or P1 issues were found.

---

## 4. Verification performed

Environment: R 4.5.1 in the main checkout at `fc9e8cf` (read-only). Scratch scripts: `$CLAUDE_JOB_DIR/tmp/r6.R`–`r9.R`.

### 4.1 Tests

`Rscript scripts/run_tests.R --scope all` gives **10 test files pass, 0 failures**. This includes the new `prior_mean/prior_sd` overwrite guard.

### 4.2 Reference case and hospital-care range (`r6.R`, `r7.R`)

| Run (1,000 appointments, F25 − F75) | Acquisition contrast (pp) | Liver-death contrast (pp) | S5000 reassigned, F25/F75 both (%) | SInf both (%) | SInf 2030 LD reduction (%) |
|---|---|---|---|---|---|
| Care 25%, 2026 | −18.4 (−25.4 to −13.6) | 4.5 (2.6–6.8) | 10.3 / 10.3 | 98 | 66.3 (65.2–66.6) |
| Care 25%, 2019 | −5.3 (−11.0 to −3.3) | 3.9 (2.6–5.4) | 100 / 99.2 | 100 | 74.5 |
| Care 50%, 2026 | −18.1 (−25.1 to −13.4) | 3.5 (2.0–5.4) | 0 / 0 | 0 | 61.7 (60.7–62.1) |
| **Care 50%, 2019 (reference)** | **−5.2 (−10.8 to −3.3)** | **3.2 (2.1–4.4)** | **98.6 / 95.0** | 100 | 71.5 |
| Care 75%, 2026 | −17.9 | 2.8 | 0 / 0 | 0 | 58.4 |
| Care 75%, 2019 | −5.2 (−10.7 to −3.2) | 2.7 (1.8–3.8) | 84.0 / 77.1 | 100 | 69.3 |

Cumulative counts at 1,000 appointments, F25 vs F75 paired:

| Run | Extra acquisitions 2026–30 | Liver deaths averted 2026–30 | Liver deaths averted 2026–50 |
|---|---|---|---|
| Reference | 37.8 (22.8–69.3) | 3.7 (3.0–4.5) | 38.5 (28.4–51.4) |
| 2019 history, no hospital care | 39.3 (23.7–71.3) | 6.7 (5.5–8.1) | 46.7 (34.1–62.7) |

All of these match the Manuscript and the letter.

### 4.3 Ratio-of-ratios across refits (`r8.R`)

Paired by draw and seed, 1,000 appointments: [(1−r25)/(1−r75)] in 2019 ÷ the same in 2026.

| Fit | Ratio of ratios | Γ (pp) | Prison-only acquisition reduction, 2019 / 2026 (%) |
|---|---|---|---|
| Main | 0.94 (0.83–1.05) | 13.3 | 84.4 / 51.4 |
| π 0.60 | 0.96 (0.86–1.04) | 7.2 | 77.0 / 47.1 |
| π 0.85 | 1.02 (0.91–1.06) | 12.9 | 84.1 / 48.9 |
| Cessation 10 y | 0.96 (0.87–1.04) | 7.1 | 76.6 / 47.1 |
| Cessation 20 y | 0.92 (0.84–1.02) | 10.3 | 81.5 / 49.8 |
| Revised | 0.90 (0.82–1.02) | 10.1 | 83.2 / 51.3 |
| Liver | 0.91 (0.79–1.05) | 13.1 | 87.3 / 54.3 |
| Hospital care 50% | 0.94 (0.83–1.04) | 12.8 | 85.1 / 53.0 |

Basis of R3-3: additive Γ tracks the headroom that prison treatment alone leaves, and the ratio does not move.

### 4.4 Which benchmark binds in the reference case (`r9.R`)

| Run | Scenario | Both (%) | Acquisition benchmark (%) | Liver-death benchmark (%) | Median LD reduction (%) |
|---|---|---|---|---|---|
| 2019, no care | J_only | 0 | 80.0 | 0 | 50.8 |
| 2019, no care | S2000_F25 | 76.3 | 99.2 | 76.8 | 66.8 |
| 2019, no care | S5000_F75_sp | 99.8 | 100 | 99.8 | 76.4 |
| Reference | J_only | 0 | 82.7 | 0 | 51.9 |
| Reference | S2000_F25_sp | 4.0 | 99.4 | 4.0 | 62.1 |
| Reference | S5000_F75_sp | 95.0 | 100 | 95.0 | 68.7 |

Basis of R3-1: hospital care lowers the measured 2030 liver-death *reduction* while lowering cumulative liver deaths.

### 4.5 Provenance

- `.git/HEAD` is `review/liver-deaths-recalibration`, i.e. `fc9e8cf`. There is no tag under `.git/refs/tags`.
- `diff -rq logs/frozen_20261231_second/{scripts,data}` against the working tree shows only `audit_response.R` (seed placement and `key` column fix), `scripts/model/README.md` and `__pycache__`.
- The frozen `MANIFEST.txt` records base `acb4c0c` plus 16 modified files and 2 new files.
- `data/calibration_targets.json` variants `pi060`/`pi085` carry `model_params.lambda3` equal to `output/rearrest_profile_pi.csv`.

---

## 5. Fresh independent audit: remaining observations (no action required unless noted)

- **Headline claim vs evidence.** The Conclusions ("allocation matters little above about 5,000 appointments a year; below that it trades a few tens of acquisitions for a few liver deaths over five years") are supported by the contrasts. They do not need attainment shares, which is why R3-1 is fixable by deletion.
- **What the paper is now about.** After three rounds the defensible contribution is: (i) under a prison history close to Singapore's, the allocation trade-off is small in absolute terms; (ii) its proportional size does not depend on whether prison treatment came first (R3-3); (iii) single-year relative mortality benchmarks mislead when background care prolongs survival (R2-3). Point (iii) is general and worth one sentence in the Abstract Conclusions; it already has half a sentence. The title still fits.
- **Acquisition benchmark is nearly met by prison alone.** Prison treatment alone from 2019 meets the 80% acquisition benchmark in 80–83% of draws, and in the reference case it is prison treatment, not community screening, that delivers the acquisition target. The Results ¶ "leaving at most 15.6 points for any community programme" says this. It could be stated once in the Discussion as a policy point: community screening capacity in Singapore matters mainly for liver deaths.
- **Hospital care applies to D (never imprisoned) as well.** This is appropriate, because it represents usual care. Methods says "for anyone with chronic infection in any setting", so no change is needed.
- **Abstract length.** 341 words; the author decides per journal.
- **Residual limitations correctly stated and not re-raised:** the modelled prison is smaller than the real one; entry held at 2015; X is an analytical device; list price; proxy benchmarks.

---

## 6. Minimal change list (in order)

1. **R3-1:** remove or re-base reference-case attainment in the Abstract, Results ¶ and Conclusions. Text only.
2. **R3-2:** give both horizons for both outcomes. Text only.
3. **R3-3:** reword the Discussion sentence on π and cessation; add a ratio-of-ratios column to the refit table. Post-processing only: reuse the pairing in `r8.R`.
4. **R3-4:** rerun cess10, cess20 and revised at main chain length, or add a caveat clause.
5. **R3-5 to R3-9:** editorial fixes and a post-processing rerun of `audit_response.R`.
6. **Author:** Park 2025 overlap, declarations, remaining `[VERIFY]` items, tag `fc9e8cf` or its successor.

Once items 1–4 are done, I do not expect to raise further scientific issues. A fourth round is needed only to confirm them.
