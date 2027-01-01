# Response to the second-round review

**Manuscript:** "How prison treatment changes the value of post-release HCV screening in Singapore: a modelling study"

**Review answered:** `.claude/worktrees/adversarial-review/review/normal_audit/second_round_review.md` (31 Dec 2026), items
R2-1 to R2-9 and the round-1 items it reassessed. The first-round response is `response_to_reviewers.md` in this folder.

**State of the revision:** the uncommitted working tree on `review/liver-deaths-recalibration`, 31 Dec 2026. The
technical-audit session edited the same drafts in parallel; its answers are in `review/technical_audit/` and are not
repeated here. All 10 test files pass.

**New runs:** `logs/second_round_20261231.sh` ran the hospital-care range (R2-2) and the π refits (R2-5) from 01:16 to 09:25 on 1 Jan 2027, after the technical-audit batch, from a frozen copy of the scripts and data (`logs/frozen_20261231_second/MANIFEST.txt`). Every step completed and every draw was valid. The final rebuild of the Manuscript and SI (`review.py`, `build.py`) and the full test suite (10 files, 296 checks, 0 failures) ran after it.

Each item ends with a status: ADDRESSED, PARTIALLY_ADDRESSED, JUSTIFIED_NO_CHANGE, DEFERRED, BLOCKED (needs the author) or UNRESOLVED.

We thank the reviewer for checking the numbers against the outputs. Every figure the review computed reproduces in our
own recomputation. The review's three central points were right, and all three changed the paper:
- the reassignment fix had not been carried into the new analyses;
- the paper led with a stress test rather than a realistic case;
- the 2030 liver-death benchmark penalises survival.

---

## R2-1. The lost-appointment rule still drove the new sensitivity statements

**Agreed.** Every high-capacity attainment figure from the new runs is now given under reassignment, and the static
figure follows in brackets where it is still useful.

| Statement | Before | Now |
|---|---|---|
| ψ_HCC 0.88, 2026 start, 8,000 appointments (Results; SI S6) | 10% met both | 25% with reassignment, whatever the allocation (10% at 25% for F without it) |
| Hospital care, 2019 start, 8,000 × 75% F (Discussion; SI S6) | "only 35%" | every allocation met both in every draw with reassignment; 35% is given only as the no-reassignment value |
| ψ_HCC 0.88, Discussion "most projections then missed…" | static 10% | adds "75% with unused appointments reassigned" |
| Abstract "10%" | in the Abstract | removed; the shortened Abstract (R2-7) no longer reports ψ attainment |

**Table S13.** The attainment columns are now "8,000 · 25% R", "8,000 · 75% R" and "All eligible", all with
reassignment (`docs/result/build.py`). This also moves two values the paper did not quote: ψ_HCC 1.0, from 12% to
27%, and φ 0.5, from 85% to 90%.

**Status:** ADDRESSED.

## R2-2. Lead with a realistic reference case

**Agreed.** The Methods now name a reference case: prison treatment from 2019, unused appointments reassigned, and
hospital treatment of DC and HCC from 2018 at an assumed 50% a year. They describe the projections without hospital
care, with lost appointments, or with a 2026 prison start as stress tests. The Abstract and the first paragraph of
the allocation Results now report the reference case first. These are the reviewer's numbers, reproduced:
- **Prevention lost / liver deaths gained:** 5.2 pp (3.3–10.8) and 3.2 pp (2.1–4.4).
- **Absolute events:** 38 (23–69) more acquisitions and 3.7 (3.0–4.5) fewer liver deaths over 2026–2030; 39 (28–51)
  fewer liver deaths over 2026–2050.
- **Added spending:** S$5.2m (4.3–6.4).
- **Attainment with reassignment:** at least 95% of projections meet both thresholds at 5,000 appointments, and all
  at 8,000.

The Conclusions now carry the reviewer's suggested message in our words: allocation matters little above about 5,000
appointments, and below that it trades a few tens of acquisitions for a few liver deaths.

**Hospital-care range.** We ran probabilities of 25% and 75% a year under both histories, with 2,000 paired draws each and all draws valid (`output/scenarios_2026_bgcare/p025*`, `p075*`, `logs/second_round_20261231.sh`). Table S13 now has both rows.

| Hospital care a year | Liver deaths gained, 2019 history (pp) | Prevention lost, 2019 history (pp) | Γ | Both thresholds at 5,000, reassigned (25% / 75% F) | All eligible, both, 2026 start |
|---|---|---|---|---|---|
| 25% | 3.9 (2.6–5.4) | 5.3 (3.3–11.0) | 13.0 (9.1–15.2) | 100% / 99% | 98% |
| 50% (reference) | 3.2 (2.1–4.4) | 5.2 (3.3–10.8) | 12.8 (9.0–15.0) | 99% / 95% | 0% |
| 75% | 2.7 (1.8–3.8) | 5.2 (3.2–10.7) | 12.7 (8.9–14.9) | 84% / 77% | 0% |

- **Robust to the rate:** the acquisition contrast and Γ. The liver-death gain moves within about ±0.7 points, and at 8,000 appointments more than 99% of projections reach both thresholds at every rate.
- **Sensitive to the rate:** attainment at 5,000 appointments falls to 77% at 75% a year. With a 2026 start, whether any projection meets the liver-death threshold flips between 25% (98% with screening of everyone eligible) and 50%.

**Changes:**
- **Abstract:** "at least 95% of projections (77% at 5,000 if hospital treatment were 75% a year)".
- **Manuscript:** a range sentence in the reference-case Results paragraph, and the 2026-start attainment at 25% and 75% in the comparator paragraph of the Discussion.
- **SI:** S6 note to Table S13.

We could not find Singapore data on treatment of decompensated cirrhosis or liver cancer, so the Methods say the 50% value is an assumption.

**Status:** ADDRESSED. The sourced value for hospital care is BLOCKED on the author.

## R2-3. The 2030 liver-death benchmark worsens when people are kept alive

**Agreed. The mechanism is now stated** (Abstract, Discussion, SI S6):
- Hospital care from 2018 averts liver deaths before 2026.
- People cured with DC or HCC remain in that stage with residual liver mortality of about 0.05 and 0.15 a year.
- Deaths deferred from 2018–2025 therefore fall in 2026–2030.

**Cumulative measures added.** With screening of everyone eligible:
- **Paired increase in 2026–2030 liver deaths with care:** 24.6 (16.4–39.6) under a 2026 start and 16.8
  (11.2–27.3) under the 2019 history.
- **Liver deaths summed from 2018 through 2030:** about 361 with care against 400 without under a 2026 start, and
  285 against 311 under the 2019 history.

These 2018–2030 figures are sums of annual medians, because per-draw annual deaths before 2026 are not stored. They
show the direction, not an interval. The Discussion now calls the single-year relative benchmark a poor guide when care
outside the programmes changes survival, and calls cumulative deaths the better measure.

**Structural note (S2.2).** Next to the ψ_DC source, the SI now states that cured people with DC or HCC stay in that
stage for life. The model therefore treats cure at those stages as deferring rather than removing liver death.

**Not done:** life-years. They would need a new per-draw output; the cumulative counts answer the question.

**Status:** ADDRESSED. Life-years are JUSTIFIED_NO_CHANGE (cumulative counts given instead).

## R2-4. Absolute numbers under the 2019 history

**Agreed.** The spending paragraph now opens with the 2019-history counts at 1,000 appointments without hospital care:
- 39 (24–71) more acquisitions;
- 6.7 (5.5–8.1) fewer liver deaths over 2026–2030;
- S$5.6m (4.6–6.9).

The 2026-start counts follow, with the liver-death figure now given to one decimal: 5.6 (4.1–7.2) instead of "6". The
technical-audit session had already added the 2026–2050 counts to the same paragraph: 62 and 47 under the 2019
history. We kept that sentence rather than duplicating it, as agreed with that session.

**One point where we differ.** The review suggests saying that over 2026–2050 screening people who had stopped averts
more liver deaths than the extra acquisitions over 2026–2030. We have not written this, because it compares events
over different horizons. Over the same 2026–2050 horizon:
- **Without hospital care:** 62 (31–159) more acquisitions against 47 (34–63) fewer liver deaths.
- **In the reference case:** 60 (30–153) against 39 (28–51).

The paper reports both horizons side by side and leaves the weighting to the reader, consistent with its statement that
no allocation is preferred.

**Status:** ADDRESSED. The cross-horizon comparison is JUSTIFIED_NO_CHANGE (reason above).

## R2-5. The π refits kept re-arrest hazards fitted at π = 0.724

**Agreed. The re-arrest mixture has been refitted at fixed π.**
- **Model and script:** `rearrest_rate.stan` gained an optional fixed-π flag; with π free the log density is
  unchanged, and `preprocess.R` passes `fix_pi = 0`. A new script, `scripts/model/rearrest_profile.R`, rebuilds
  the re-arrest intervals exactly as `preprocess.R` does.
- **Check:** the free fit reproduces `setup.R` (π = 0.724; λ3 within 0.001).
- **Output:** aggregates only, in `output/rearrest_profile_pi.csv`.

| π | λ3, ages <20 … 60+ | Log likelihood vs free fit | Re-arrested by 1 / 2 / 5 years |
|---|---|---|---|
| 0.724 (estimated) | 0.549, 0.478, 0.469, 0.471, 0.384, 0.265 | 0 | 26.1 / 42.5 / 64.0% |
| 0.60 (fixed) | 0.602, 0.558, 0.555, 0.548, 0.478, 0.388 | −316 | 24.8 / 39.2 / 55.6% |
| 0.85 (fixed) | 0.458, 0.367, 0.353, 0.366, 0.291, 0.191 | −229 | 24.6 / 41.8 / 68.6% |
| Kaplan–Meier from the records | | | 26.8 / 43.7 / 63.3% |

**What this means.** The records clearly favour π near 0.72 within this cure model. SI S1.1 now says so, and says the
π refits test a proxy error the records cannot reveal, not a better-supported alternative. The variants `pi060` and
`pi085` now carry their conditional λ3 (`data/calibration_targets.json` `model_params`; new check in
`tests/unit/test_targets.R`).

**Refits.** Both refits were rerun with the conditional λ3 and chains as long as the main fit: 20,000 warm-up proposals and 39,999 retained iterations per chain, eight chains. Both converged, with largest R-hat 1.004 for each and minimum bulk ESS 3,247 (π 0.60) and 2,633 (π 0.85). Each ran 500 paired draws under both prison histories, and all were valid.

| | π 0.60 | Reference (0.724) | π 0.85 |
|---|---|---|---|
| Share of viraemia after release in X | 82.7% (81.3–83.9) | 69.9% | 45.0% (43.3–46.6) |
| Antibody-positive in prison (recorded 1,165) | 387 (265–615) | 577 (384–896) | 948 (649–1,481) |
| 2026 start: prevention lost / liver deaths gained (pp) | 12.2 (5.3–24.8) / 8.8 (5.6–12.3) | 18.8 / 6.4 | 18.6 (14.0–23.2) / 2.3 (1.3–3.7) |
| 2019 history: prevention lost / liver deaths gained (pp) | 4.8 (1.8–15.2) / 6.5 (4.3–8.8) | 5.5 / 5.3 | 5.6 (4.0–8.9) / 3.2 (2.2–4.3) |
| Γ (pp) | 7.2 (3.0–11.8) | 13.3 | 12.9 (9.4–15.7) |
| 8,000 appointments, both thresholds, 25% / 75% F, 2026 start | 90% / 1% | 98% / 7% | 100% / 91% |

**What changed compared with the 30 Dec refits (fixed λ3, shorter chains).**
- **The share of viraemia in X moves further:** 82.7% and 45.0%, against 79.7% and 52.0% before.
- **π 0.60:** the 2026-start prevention loss is smaller (12.2 against 16.4), and the liver-death gain larger (8.8 against 8.1).
- **π 0.85:** the liver-death gain falls from 3.9 to 2.3 points. Antibody-positive detainees reach 948, against 1,008 before, still below the recorded 1,165.
- **A claim changed: Γ.** At π 0.60 the narrowing between prison histories roughly halves, to 7.2 points (3.0–11.8), because with fewer people resuming injecting there is less transmission for prison treatment to remove. The paper previously reported a narrowing of 13–15 points at every prison coverage and cited the 30 Dec π refits only for the direction of the trade-off. (The technical-audit refit with a ten-year mean injecting career also gives a narrowing near 7 points; see S8.) The Discussion now says that the size of the trade-off, and the narrowing attributed to prison treatment, both depend on π. The direction of the trade-off still holds across the range.

**Changes:**
- **Manuscript:** Discussion, π sentences. They also say that the records favour the estimated π, so these refits test a proxy error.
- **SI:** S3.3 (R-hat for the two refits), S3.4 (share of viraemia in X), S6 ("Refitted populations", with both histories and Γ), and Tables S7, S12 and S13 (rebuilt).
- **Build:** `docs/result/review.py` now expects main-length chains for these two fits.
- **Round-1 letter:** its summary table and its M2, M3 and P2-12 entries now give these values and note the change.

**Status:** ADDRESSED. The result weakens one claim (Γ depends on π); the paper now says so.

## R2-6. Provenance of the new runs

**Partly done; one step needs the author.**
- **Scenario driver:** the technical-audit session changed `scripts/scenarios_2026.R` so that each run records its
  command arguments and warns when the posterior's model and setup checksums differ from the code. As agreed between
  the sessions, we did not edit that file.
- **Batches:** both the technical-audit batch and our second-round batch freeze `scripts/` and `data/` before running
  and write a `MANIFEST.txt` with the git revision, the uncommitted diff and the checksums of every source file
  (`logs/frozen_20261231_second/MANIFEST.txt`).
- **Commit and tag: not done.** The repository rules allow commits only when the author asks. We have asked the author
  to approve a commit and tag of the revision state. S7 will cite the tag once it exists.
- **The two-draw replay:** the earlier replay was run into a scratch folder and its log was not kept, so the reviewer
  could not verify it. We will repeat it at the tag and record the log in `review/`.

**Status:** PARTIALLY_ADDRESSED. Run records and frozen manifests are in place; the commit, tag and replay log are BLOCKED on the author.

## R2-7. Abstract

**Done.**
- **Length:** about 320 words, down from about 420. Most sensitivity results moved to the Results.
- **Content:** it now leads with the reference case and reports hospital care with the R2-3 interpretation. It gives
  the ratio of ratios with its interval (0.94, 0.83–1.04, the hospital-care pair) and drops the "a quarter of the
  appointments…" sentence.
- **Still above 300 words.** We kept the cumulative counts and the hospital-care mechanism, the two additions the
  review asked for. The author can trim further for a specific journal.

**Status:** ADDRESSED (length for a specific journal left to the author).

## R2-8. Items that block submission

- **ψ_DC source: resolved.** 0.40 (0.17–0.96) is the adjusted hazard ratio in Pageaux et al. 2022 for liver-related
  death **with versus without sustained virological response** in people with previous decompensated cirrhosis. The
  "no association" in their abstract refers to DAA exposure, a different comparison. The model applies ψ_DC only to
  cured people, so the source matches the estimand. The SI `[VERIFY]` is replaced by this explanation. A ψ_DC = 1 run
  is in the technical-audit batch.
- **Park 2025: drafted, needs the author.** The Introduction now states:
  - the shared author;
  - the shared Singapore Prison Service detention records for 2007–2017 and model type;
  - what is new: calibration targets and scale, the comparison of prison histories, and capped allocation with and
    without reassignment.

  A narrower `[VERIFY]` remains for the author to confirm which code, targets and figures are shared, and to state this
  in the cover letter.
- **Declarations (ethics, data access, contributions, repository).** These still need the author; they are listed below.

**Status:** ψ_DC ADDRESSED; Park 2025 disclosure and declarations BLOCKED on the author.

## R2-9. Wording

- **Discussion ¶1.** Revised as suggested. It now reads "once capacity exceeds the number of people still injecting
  after release, a programme that reassigns spare appointments loses nothing by starting with them; below that,
  starting with them forgoes liver deaths". It gives the 6.7 (5.5–8.1) figure.
- **Results, coverage paragraph.** Added the ratio of ratios at reduced coverage, 0.99 (0.86–1.09) at 90% and 1.09
  (0.94–1.23) at 50%, both reproduced. The text now says the narrowing reflects headroom at every coverage.
- **Discussion ¶6.** Now cites the reassignment figure (75% miss).
- **"Γ stays at 13–15 at every coverage."** The Results now say this similarity is not independent evidence of
  robustness, because both histories were compared at equal coverage.

**Status:** ADDRESSED.

## Round-1 items the review reassessed

- **P2-7.** S3.2 now says only that selective testing explains why neither precision choice is right, and that the value
  100 is an assumption.
- **P2-10.** `docs/equations.tex` is not part of the Supplementary Information and will not be distributed with it.
- **P2-12.** As R2-5: the two π refits are rerun with main-fit chain lengths. The other refits keep their shorter chains
  and their R-hat values are listed in S3.3.
- **P2-13.** The remaining `[VERIFY]` markers are listed below.

**Status:** P2-7 ADDRESSED; P2-10 JUSTIFIED_NO_CHANGE; P2-12 ADDRESSED for the π refits (R-hat 1.004); the other eight refits keep shorter chains, PARTIALLY_ADDRESSED; P2-13 BLOCKED on the author.

---

## Items still open for the author

1. **Commit and tag** the revision state (R2-6), so S7 can cite it.
2. **A sourced value or range** for hospital treatment of DC and HCC. The 25% and 75% runs bracket 50%, but none of
   the three is an estimate.
3. **Park 2025:** confirm the shared code, targets and figures, and state them in the cover letter.
4. **Declarations:** ethics and data access, contributions and disclosures, repository link.
5. **Other `[VERIFY]` markers:**
   - national source for the injecting share of infections;
   - prison treatment uptake since 2019;
   - Educate Test Treat throughput;
   - local prices;
   - genotype and response sources;
   - the pilot return rate;
   - archived aggregate draw files.
6. **Abstract length** for the target journal (about 320 words now).

Sources checked for this response:
- [Pageaux et al. 2022, BMC Infectious Diseases 22:94](https://pmc.ncbi.nlm.nih.gov/articles/PMC8796427)
- [Park et al. 2025, medRxiv 10.1101/2025.10.24.25338708](https://www.medrxiv.org/content/10.1101/2025.10.24.25338708.full.pdf)
