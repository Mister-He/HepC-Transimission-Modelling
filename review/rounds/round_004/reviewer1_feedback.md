# Reviewer 1: round 4 feedback (T-R4-REV1)

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"
**Snapshot reviewed:** `refs/review/round4-baseline` = `baf7bf7` (parent `fc9e8cf`), read-only, 1 Jan 2027.

**Read:**
- `git diff fc9e8cf baf7bf7` for the Manuscript, SI, `scripts/` and `output/scenarios_2026_audit/`.
- The revised Manuscript in full.
- SI S7, S8 preamble and S8.3–S8.4.
- `review/rounds/round_003/integrated_rebuttal.md`: overview and the Part A status lines.
- `logs/ref_case_20270101{,_A,_B}.log` and `logs/frozen_20270101_ref/MANIFEST.txt`.
- `review/technical_audit/checks/r3_bit_identity.log`.

I did not read `reviewer2_feedback.md` for round 4, and I have not contacted reviewer 2.

**Standard applied:** each status below was checked against the artefacts (draw files, summary tables, text at `baf7bf7`), not against the letter. §4 lists what I recomputed.

---

## 1. Verdict

**Minor revision, close to acceptance on scientific grounds.**

- **P0/P1:** none.
- **P2:** one new issue, R4-1. It is a wrongly stated robustness boundary and needs a text change only.
- **P3:** six minor issues, R4-2 to R4-7.
- **Author-only items:** the submission blockers still open are the Park 2025 overlap, the Declarations and the `[VERIFY]` markers (7 in the Manuscript, 5 in the SI). These are the author's to close, not the reviewers'.

**What the revision does:**

- It answers all nine round-3 items in the artefacts.
- It goes further than I asked on R3-1: the reference case (2019 prison history, hospital care at 50% a year, reassignment) was rerun on all 11 refit posteriors and on the probabilistic analysis, each with a paired 2026-start run. That is 26 runs, all draws valid, launched from a frozen tree identical to `fc9e8cf`.

**The one claim that changed (attainment at 5,000 appointments is main-fit only) is handled honestly:**

- The Abstract now bases the ≥5,000 statement on allocation contrasts, not on attainment.
- The Conclusions distinguish "about 5,000 in the main fit" from "about 8,000 under every structural alternative".

**Why the science is now fit to publish:**

- At 1,000 appointments, the transfer costs prevention and gains liver deaths in every posterior; all 95% intervals exclude zero.
- Its ratio-scale effect is the same under both prison histories in every fit (ratio of ratios 0.90–1.02; every interval includes 1).
- Its absolute size is small: 1.5–4.2 liver deaths against 31–49 acquisitions over five years.

These three statements are what the data support, and the paper now says exactly them.

**What remains:** one inaccurate enumeration of which alternatives break the 1.5-point bound (R4-1) and a handful of consistency and wording points (R4-2 to R4-7). The Abstract has grown to 461 words (R4-6).

---

## 2. Status of round-3 items

| Item | Verdict | Evidence at `baf7bf7` |
|---|---|---|
| **R3-1** Reference-case attainment headlined despite the benchmark artefact | **Resolved**, with a residual (R4-3) | Option (a) was taken. The Abstract and Conclusions no longer quote reference-case attainment. The Results ¶ states that the liver-death benchmark alone decides joint attainment: prison alone meets the acquisition benchmark in 83% of draws (34–93% across refits), and every allocation of ≥2,000 meets it in ≥99% (≥96% in every refit). It says allocations are compared by contrasts. All these values reproduce from `reference_case_attainment.csv` and the draw files. Reference-case attainment on the refits has returned in the stress-test section and in S8.4, however (R4-3). |
| **R3-2** Cross-horizon juxtaposition | **Resolved** | The Abstract and Results give both outcomes on both horizons: 38 (23–69) and 3.7 (3.0–4.5); 60 (30–153) and 39 (28–51). These reproduce (`reference_case_summary.csv`, main). |
| **R3-3** Γ wording vs ratio-of-ratios | **Resolved**, with slight overreach in the Abstract (R4-5) | Discussion ¶5 reworded essentially as suggested. A ratio-of-ratios column is now in `refit_summary.csv` and the reference-case summary. The values 0.90–1.02 across refits and 0.94 (0.82–1.08) in the probabilistic analysis reproduce. |
| **R3-4** Short-chain refits quoted without caveat | **Resolved** (caveat option) | Discussion ¶6: "used shorter chains than the main fit (largest R̂ 1.010–1.013; S3.3), so their intervals are approximate". Rerunning would be better, but the caveat meets the requirement. |
| **R3-5** S7 truncated; `fc9e8cf` not cited | **Resolved** | The sentence is completed with folders, batch script and manifest. It states that the frozen trees match `fc9e8cf` except `audit_response.R`, which I confirmed by diff. |
| **R3-6** Discussion ¶1 duplicate; stress-test figure first | **Resolved** | Duplicate removed; 3.7 (3.0–4.5) reference case given first, then 1.5–4.2 across refits, then 6.7 without hospital care. |
| **R3-7** Abstract 18.1 not in main text | **Resolved** | Discussion hospital-care sentence now gives 18.1 (13.4–25.1) and 5.2 (3.3–10.8). |
| **R3-8** Knife-edge attainment shares | **Resolved** | A Methods sentence was added. The Discussion now reports the 2030 liver-death decline at 25/50/75% care as medians (66.3, 61.7, 58.4) and notes the ~1.5-point spread. These match my round-3 computation. |
| **R3-9** `refit_summary.csv` from the pre-fix `audit_response.R` | **Resolved** | The file was regenerated. The diff adds only the ratio-of-ratios column and fills the two relapse rows' 2019 columns. Every existing value is unchanged, so the pre-fix code did not affect any reported number. |

### Carried items

| Item | Verdict | Evidence |
|---|---|---|
| P1-6 / R2-6 Provenance | **Resolved** (P3 residual R4-7) | Both snapshots are committed refs. The round-3 and round-4 runs were launched from frozen trees with manifests that diff clean against `fc9e8cf`. `run_calibration.R` now labels frozen-copy runs explicitly instead of recording a misleading clean `git status`. A public tag for the release remains an author task. |
| P1-7 / R2-8 / P2-13 Park 2025, declarations, `[VERIFY]` | **Unresolved (author)** | 7 markers in the Manuscript (Introduction ×3, Discussion ×1, Declarations ×3) and 5 in the SI. This is a submission blocker outside the reviewers' remit. |
| All other round-1/2 items | Unchanged from round 3 (resolved or acceptable) | No regression found. |

---

## 3. New issue register (round 4)

| ID | Severity | Evidence status | Location | Problem | Required change |
|---|---|---|---|---|---|
| **R4-1** | **P2** | Confirmed (§4.1) | Results ¶ "In the reference case…", sentence beginning "At 5,000 appointments with reassignment the contrasts stayed within 1.5 points at both 95% bounds except where more people resumed injecting…"; SI S8.4 "Allocation at 5,000 and 8,000" | The text names only the two return-to-injecting refits and π = 0.85 as exceptions. Three other refits also break the 1.5-point bound at 5,000 with reassignment: jcount (acquisitions −0.4, −1.9 to 0.0; liver deaths 0.9, 0.0 to 2.4), liver (liver deaths 0.0 to 2.2) and disp (0.0 to 1.9). So does the probabilistic analysis (−2.6 and 3.1). S8.4 mentions the probabilistic analysis but not jcount, liver or disp. The 5,000 boundary is the claim that changed in this revision, so its stated scope must be exact. The Conclusions' "about 8,000 under every structural alternative" remains correct: at 8,000, the 95% bounds exceed 1.5 only in the relapse refits, whose medians are ≤0.5. | Replace with, e.g.: "At 5,000 appointments with reassignment, the medians were within 0.5 points except where more people resumed injecting after stopping or after release (medians −2.0 to −3.3 for acquisitions and 0.5 to 1.9 for liver deaths); the 95% bounds exceeded 1.5 points in six of 11 refits and in the probabilistic analysis (up to −7.2 and 4.0)." Make the same correction in S8.4. |
| R4-2 | P3 | Confirmed (§4.1) | Abstract Results: "at 8,000 the medians differed by less than 0.5 points in every refit"; Results: "every median was within 0.5 points"; S8.4 | For relapse032 the 8,000 acquisition median is −0.5002 points, so "less than 0.5" is false by rounding. "Within 0.5" is acceptable. | Use "by at most 0.5 points" throughout. |
| R4-3 | P3 | Confirmed | Results ¶ "With prison treatment from 2019, 2,000 appointments…": "In the reference case on the refitted posteriors, the least favourable allocation of 5,000… reached both benchmarks in 36–100%… mostly because of the capacity rather than the allocation, against 94–100% and 96% at 8,000 (S8.4)"; S8.4 "Attainment" paragraph | Two paragraphs earlier, the paper says reference-case allocations are compared by contrasts, not attainment, because under hospital care the 2030 liver-death benchmark penalises survival. It then reports reference-case attainment on the refits and attributes shortfalls to "capacity". In every refit, the component that fails is the liver-death benchmark, the same artefact-prone measure (`reference_case_attainment.csv`: acquisition pass ≥96.6% at 5,000 in every posterior). "Capacity" is only part of the explanation. The letter's item 2 also motivates the "about 8,000 under every structural alternative" boundary by attainment, whereas the Abstract and Results now ground it in contrasts. | Either delete the sentence from the Results (S8.4 keeps the numbers for completeness), or rephrase it as: "…36–100%, limited in every case by the 2030 liver-death benchmark, which hospital care depresses (see Discussion)." State the 5,000/8,000 boundary only in terms of contrasts. |
| R4-4 | P3 | Confirmed | SI S8 preamble: "All S8 comparisons use the configuration without hospital care and with unused appointments kept in their group…" | S8.4 uses hospital care at 0.5 and reassignment, which contradicts the preamble. | Insert "S8.1–S8.3 use…; S8.4 uses the manuscript's reference case." |
| R4-5 | P3 | Confirmed | Abstract Conclusions: "The proportional effect of allocation does not depend on when prison treatment began." | This is a null claim stated as a fact. The evidence is that the ratio of ratios is near 1 with every interval including 1, across intervals as wide as 0.82–1.08. The "proportional effect" is also undefined in the Abstract: it is the ratio of acquisitions remaining under 25% vs 75% allocation. | Replace with: "On a ratio scale, the effect of allocation on remaining acquisitions was similar under both prison histories in every fit." |
| R4-6 | P3 | Confirmed (`wc -w`) | Abstract | 461 words, up from 341 in round 3. Most public-health journals allow 250–350. The Results paragraph now carries refit ranges that belong in the main text. | The author should trim for the target journal. Candidates for removal: the "alternative liver-progression inputs" clause and the parenthetical "(up to 7 at the 95% bounds)". |
| R4-7 | P3 | Confirmed | SI S7 / S8.4 | The S8.4 runs were launched from a tree identical to `fc9e8cf`, whereas the reviewed snapshot is `baf7bf7`. `baf7bf7` changes `sim.cpp` only in the RK4 stability guard, which the bit-identity log shows leaves outputs unchanged at 0 difference, and `setup.R` only in a comment. S7 says neither. Because the `sim.cpp` MD5 changed, every existing posterior will now trigger the scenario driver's checksum warning. | Add one sentence to S7: "The S8.4 runs used `fc9e8cf`; the later commit changes only the solver's stability check and a comment, and reproduces outputs bit for bit (`review/technical_audit/checks/r3_bit_identity.log`)." |

No P0 or P1 issues were found.

---

## 4. Verification performed

Environment: R 4.5.1, main checkout at `baf7bf7` (read-only). Scratch scripts: `$CLAUDE_JOB_DIR/tmp/r10.R`.

### 4.1 Reference-case summaries (`reference_case_summary.csv`, cross-checked with draw files)

Contrasts at 5,000 reassigned, F25 − F75, pp (median, 95% interval):

| Fit | Acquisitions | Liver deaths | Bound >1.5? |
|---|---|---|---|
| main | −0.0 (−0.9 to 0.0) | 0.0 (0.0 to 1.5) | no |
| relapse032 | −2.3 (−6.8 to −0.5) | 1.6 (0.1 to 3.7) | yes (named) |
| relapse10 | −3.3 (−7.2 to −0.3) | 0.5 (0.0 to 0.8) | yes (named) |
| pi085 | −2.0 (−5.0 to −0.5) | 1.9 (0.1 to 4.0) | yes (named) |
| **jcount** | −0.4 (**−1.9** to 0.0) | 0.9 (0.0 to **2.4**) | **yes, not named** |
| **liver** | 0.0 (−0.7 to 0.0) | 0.0 (0.0 to **2.2**) | **yes, not named** |
| **disp** | −0.1 (−1.4 to 0.0) | 0.2 (0.0 to **1.9**) | **yes, not named** |
| psa | −0.0 (**−2.6** to 0.0) | 0.1 (0.0 to **3.1**) | yes (named in S8.4 only) |
| cess10, cess20, pi060, revised, cprior | ≈0 | ≤1.3 | no |

8,000 reassigned: all medians are within 0.5 points. Relapse032's acquisition median is −0.5002, exactly at 0.5 rather than below it (R4-2); pi085 is −0.38 and relapse10 −0.23.

At 1,000 appointments in every posterior:
- acquisition medians −3.0 to −6.5 and liver-death medians 0.6 to 5.3, with all intervals excluding 0;
- liver deaths averted 1.5–4.2 over 2026–30 and 7.3–45.8 over 2026–50;
- Γ (reference configuration) 5.8–14.1;
- ratio of ratios 0.90–1.02, and 0.94 (0.82–1.08) in the probabilistic analysis.

All of these match the Manuscript and S8.4.

### 4.2 Attainment (`reference_case_attainment.csv`)

- Prison alone meets the acquisition benchmark in 82.7% (main), 34.0–92.8% (refits) and 74.1% (probabilistic analysis).
- The minimum acquisition pass over allocations with ≥2,000 appointments is 99.35% (main) and ≥96.0% in every refit.
- The lowest joint attainment at 5,000 is 95.0% (main), 36.2–100% (refits) and 76.4% (probabilistic analysis). In every posterior it is within 1.5 points of the liver-death pass rate (largest gap: pi060, 78.4 vs 79.8).
- The lowest joint attainment at 8,000 is 93.8% (cess10), ≥98.2% in the other refits and 95.5% in the probabilistic analysis.

These match the text (basis of R4-3).

### 4.3 Provenance and code

- `logs/ref_case_20270101.log` ends with `REF_CASE_DONE`, and there is no `FAILED` line in lanes A and B.
- The frozen tree `logs/frozen_20270101_ref` records HEAD `fc9e8cf` with an empty diff. Against `baf7bf7` it differs in `sim.cpp` (guard only), `setup.R` (comment), `run_calibration.R` and `run_mcmc_reference.R` (provenance field), `audit_response.R` (new §9) and `data/README.md`.
- The new RK4 guard sums per-process rate bounds instead of taking their maximum, so it is more conservative and remains far below the limit at daily steps. It is a check, not dynamics. `r3_bit_identity.log` shows identical outputs (max |diff| = 0) for untreated, capped and cell-capped years on three draws.
- `refit_summary.csv`: the diff against `fc9e8cf` only adds the ratio column and fills the relapse rows.
- `Rscript scripts/run_tests.R --scope all` gives **10 test files pass**.

---

## 5. Fresh audit: other observations (no change required)

- **The paper's claims now match its evidence.** The three robust statements in §1 are exactly what the Abstract, Results and Discussion say, and the fragile quantities are labelled as such: additive Γ, attainment shares, absolute liver-death counts, and the π/cessation dependence.
- **The reference case is credible, but it is not an estimate.** The hospital-care rate (50%) and near-universal prison uptake are both assumptions the Methods and Limitations state. Their joint effect on the reference-case contrasts has not been explored (hospital care 25–75% was run with prison uptake fixed at 99.995%/yr). This is optional: each was shown separately to leave the direction and the ratio-of-ratios unchanged.
- **Prison count check.** The ratio 0.50 (0.33–0.77) compares the modelled antibody-positive prison population with the 1,165 found among the 39% of detainees screened. The true count is therefore higher, and the ratio is an upper bound on agreement. The Results wording ("held about half") is fair. A clause in S8.3 noting the lower bound would make it exact.
- **The decision-analysis frontier (S7)** now distinguishes the liver-death and infection benefit measures and no longer implies a recommended allocation. This is acceptable.

---

## 6. Minimal change list

1. R4-1: correct the 5,000-appointment exception list in the Results and S8.4 (text only).
2. R4-2 and R4-5: wording.
3. R4-3: remove reference-case refit attainment from the Results or label it as benchmark-limited, and state the 5,000/8,000 boundary in contrast terms only.
4. R4-4 and R4-7: one sentence each in the SI.
5. R4-6: the author trims the Abstract for the target journal.
6. Author: Park 2025 overlap, Declarations, `[VERIFY]` markers, release tag.

After items 1–4, I have no further scientific objections. A fifth review round is not needed for these items. The coordinator or reviewer 2 can confirm them by diff.
