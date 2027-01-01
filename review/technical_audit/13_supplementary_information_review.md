# 13. Supplementary Information review (reviewer A7)

**Versions.** I reviewed the snapshot SI (2ab23c…, 689 lines). It changed during the review to 679631… (716 lines). Table S13 is now populated, R rows were added to Tables S9–S10, a ratio-of-ratios column was added to S11, shares are now rounded to whole numbers, and refit R-hat values are disclosed.

## Reconstructability

An experienced modeller could largely rebuild the model from the manuscript and SI. S2.4 gives all 480 derivatives. Initial conditions (S3.1), ageing (S2.2), entry (S1.3), the movement generator, numerical method (S4.4: RK4 daily, 42-step bisection at capacity crossings, clipping, a split first-order ageing step), capacity mechanics (S4.1–S4.2), likelihood, priors and bounds (S3.2), sampler (S3.3), seeds (S7: sample seed 20261005) and the full parameter values (Tables S1, S3, S4, S5; S2.1 contact matrix; S2.2 mortality) are all given. I verified every value against setup.R, scenario_policy_config.json and mcmc_run_config.json; all match.

**Missing or unclear.**

1. **SI-01 (P3).** The selection of the 4,000 draws for 2015 predictions and the separate 2,000 used for Table S6 is not described. The MCMC seed (20261101; chain seeds SEED+1000+i) is not stated.
2. **SI-02 (P3).** The annual simulation timeline from the 2015 snapshot to 2026 is described only implicitly: untreated years 2016–2025 under the 2026 history, 2016 used as an equilibrium check, and prison treatment only from 2019 to 2025 under the 2019 history. Also missing: whether F/X capacity applies to all ages (it does: tau ages 1–6), and the scheme for daily trapezoidal outcome integration in relation to RK4.
3. **SI-03 (P3).** The SI relies on repository files (`docs/assumption_justification.md`, `logs/adv_review_20261230.sh`, output paths). A journal SI should include the assumption table itself.
4. **SI-04 (P3).** Line 192 says the model uses the annual inputs directly "except for progression to cancer". But 0.069 is also an annual probability (1 − 0.7^{1/5}) entered as a hazard (S2.3, l. 203), so the exception is misleading.
5. **SI-05 (P3).** The prison testing-cost rule (entry-based) omits the initial stock (acknowledged). The cost formula charges one consultation per start but none per screen, which is inconsistent with "consultation" in the main text. The author should confirm this is intended.

## Issues

| ID | Sev | Status | Location | Problem | Correction | v2 |
|---|---|---|---|---|---|---|
| SI-06 | P1 | Confirmed through source inspection | Table S13 | Empty at the snapshot, yet cited by the manuscript for central claims. | Populated in v2; all cells verified. | fixed |
| SI-07 | P2 | Computationally reproduced | Note to Tables S9–S10 | "The 25% rows are unchanged by reassignment at these ceilings, and at 600 and 1,000 appointments reassignment changed no result." F25 ≠ F25_sp at 5,000 and 8,000 (8,000: M 72.71 vs 72.97; cost 82.3 vs 83.2). S1000_F75_sp differs from S1000_F75 by up to 4.76 pp in some draws (same medians). | "Reassignment leaves the 25% rows unchanged at 600–2,000 appointments and changes them by less than 0.6 points at 5,000–8,000; at 600–1,000 it leaves medians unchanged." Better still, add the 25% R rows. | persists |
| SI-08 | P2 (fixed) | Confirmed through source inspection | Tables S9–S10 | "Rows marked R" did not exist. | Added in v2; verified. | fixed |
| SI-09 | P2 | Confirmed through source inspection | S7 | "model revision 07c66bd". The setup.R that ran (md5 42230e…) is not the 07c66bd version; the code was uncommitted at run time. | Cite acb4c0c and the md5 hashes recorded in mcmc_run_config.json. | persists |
| SI-10 | P3 | Computationally reproduced | S3.3 | Snapshot said only the total_unfitted refit warranted caution, but 6 of 7 refits had R-hat > 1.01. | v2 lists all seven. | fixed |
| SI-11 | P3 | Computationally reproduced | S6 text vs Table S12 | "5.8 to 6.7" vs 5.7 in the table. | v2 says 5.7. | fixed |
| SI-12 | P3 | Confirmed through source inspection | Tables S9–S12 | The snapshot reported shares to two decimals despite saying "to whole percentages". | v2 rounds. The 500-draw refit rows need their own MCSE (up to 2.2 points). | partly fixed |
| SI-13 | P3 | Confirmed through source inspection | S2.3, S2.2, S4.4 | Notation. Δ is used both for the day length (S4.4) and for the allocation contrast (S5.2). ω is the return hazard (S2.2) and also the RK4 weights (S4.4). τ is the treatment hazard while t is a state, renamed z only in S2.4. q is both the transmission scale and q_i, the first-arrest shares (S3.2). | Rename the RK4 weights, the day length and the age shares. | persists |
| SI-14 | P3 | Requires author clarification | 7 `[VERIFY]` placeholders (l. 72, 169, 205, 226, 414, 555, ~714) | Covers the ψ_DC source (the Pageaux abstract reports no association), the genotype weights and scales, regimen sources, the 0.032 source, prices, archive and data access. The ψ_DC issue is substantive because ψ_DC enters the mortality benefit of reaching X. | Resolve. Consider adding ψ_DC = 1 to the S13 one-way analyses. | persists |
| SI-15 | P3 | Confirmed through source inspection | Fig 1 / S4.2 | D has no treatment initiation, but Fig 1 panel B does not show this. | Add to the caption. | persists |
| SI-16 | P3 | Confirmed through source inspection | S5.1 / S4.4 | Annual outcomes use daily trapezoids of state-based flows, while events use RK4 stage integration. The two schemes coexist without an error statement. | One sentence on the size of the discrepancy (e.g. a solver check). | persists |

## Cross-references and numbering

- Tables S1–S13 are numbered sequentially and every one is cited.
- The manuscript citations "S4–S6" for costs should be S5.3. "(S2)" for the genotype adjustment should be S2.3. "(S1.2)" is used for the below-20 discrepancy and is correct.
- S4.3 (proposition) is correct for the static family with ω = 0. The SI correctly states that it fails with spillover or relapse.
