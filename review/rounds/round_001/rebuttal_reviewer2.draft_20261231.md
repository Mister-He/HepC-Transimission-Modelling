# Response to the technical audit of 30 December 2026

To the reviewers of the adversarial technical, mathematical and computational audit
(`review/technical_audit/`, issue register of 141 rows, 121 after duplicates).

Date: 31 December 2026 (results of the overnight refits added 1 January 2027).
Branch: `review/liver-deaths-recalibration`, working tree on top of `acb4c0c`.

Thank you for a careful and fair audit. You found that the software is correct, and the problems lie
upstream of the code: model structure, the data the calibration targets measure, liver natural history and
the scope of the uncertainty statements. We accept that diagnosis. This letter states what we changed,
what we ran, what the new analyses show and what we could not do. Each answer gives the issue ID from
`issue_register.csv`. Duplicates are answered under their lead ID (listed at the end).

## 1. Summary

**Decision on scope.** The author decided (31 December) to keep the current main fit and to add the
structural corrections you asked for as refitted sensitivity analyses. The model is not
re-parameterised in place. Every refit uses the full pipeline (Nelder–Mead, reference MCMC,
2015 predictions, scenario projections under both prison histories). We report them as explicit
structural axes beside the main results, following your recommendation to reframe the findings as
conditional on these axes (roadmap stage 1, point 2).

**What changed.**

- *Model code (all options default-off; at defaults the main model is bit-identical, tested).*
  `sim.cpp` has an injecting-cessation hazard D, F → X outside prison (`cessation_rate`). It also has
  band-specific ageing (`age_rate`), a count of background-care starts, an RK4 stability guard, a stop on
  non-finite states and a one-year limit on capped runs. Calibration variants can now replace any
  `setup.R` input (`model_params`) and the log c prior (`prior_c_sd`). An optional one-sided likelihood
  term covers the prison antibody-positive stock.
- *Scenario driver.* New options for attendance, X outreach cost, start rates scaled by the screened
  share, and a probabilistic analysis over the fixed inputs (`--psa-seed`). Background-care starts are
  now counted and costed separately. The driver checks clipped mass and warns when the posterior's
  code hashes differ.
- *Seven new refits* (`cess10`, `cess20`, `liver`, `cprior`, `disp`, `jcount`, `revised`) and eight
  main-posterior runs (PSA over fixed inputs under both histories, ψ_DC = 1, screened-share starts under
  both histories, attendance 70% with X outreach, counted background care under both histories).
- *Reanalysis of saved outputs* (`scripts/audit_response.R`): replicated-data PPC, residual-relative and
  cumulative contrasts, distance to threshold with MCSE, posterior contraction and correlations.
- *Decision analysis.* The frontier bug is fixed, and the rerun is written to `output/decision_analysis/`.
- *Reproducibility.* We committed an allow-list `.dockerignore` and fixed CI (fails on a missing
  package; R 4.5.1; versions printed). Batch scripts are now tracked, batches run from a frozen copy of
  the whole `scripts/` and `data/` trees with a manifest, and run configurations record code hashes
  and the command.
- *Documents.* We made the manuscript and SI corrections listed under G07–G11, added a new SI section S8
  (technical-audit sensitivity analyses) and synchronised the reference documents. `docs/equations.tex`
  is marked superseded.

**What the new analyses show.** {{SUMMARY_FINDINGS}}

**What we could not do.** We could not obtain new data: the injecting share among detainees, prison DAA
uptake, Singapore's DAA net price, or a verified Singapore injecting-career length. Nor did we rebuild
the seroprevalence targets beyond the reconstructed <20 numerator, back-cast heroin-era entry, add a
diagnosed-status flag, add QALYs, or resolve the author-only `[VERIFY]` items (ethics, funding, Park 2025
overlap). These are listed in §4 with the reason and what would close each.

## 2. Responses to the principal objections (executive verdict)

**(1) The prison-history finding is largely structural (STR-02, P0 conditional; G01).** Agreed. In the
main model, an entrant to D is imprisoned before death in {{P_ARREST_MAIN}} of cases, after a mean of
{{YEARS_MAIN}} years injecting (posterior mode; `refit_summary.csv`). We added the cessation hazard you
specified (E1) and refitted with injecting careers of 10 and 20 years without arrest (`cess10`,
`cess20`) and with 15 years in the combined `revised` structure. {{CESS_RESULTS}}

The floor effect (SCN-03) is now reported in the manuscript. Measured against the acquisitions
remaining in 2030 under prison treatment alone, the transfer of 500 of 1,000 appointments forwent 39%
(27–45) of them with a 2026 prison start and 37% (23–43) with prison treatment from 2019. The 13.3-point
narrowing is therefore almost entirely a change in what remains to prevent. The Results already said
this qualitatively, and the ratio-of-ratios (0.94, 0.83–1.05) agrees.

**(2) The F/X trade-off is defined, not estimated (G01, G03).** Agreed. The manuscript calls X an
analytical device and states that X cannot transmit by construction. We now report the trade-off
conditional on π across 0.60–0.85 (refits `pi060`, `pi085`, from the 30 December batch), on cessation
outside prison (`cess10`, `cess20`, `revised`) and on relapse (`relapse032`, `relapse10`). π also varies
uniformly over 0.60–0.85 in the PSA. {{PI_RESULTS}} We did not refit π after excluding foreigners and
deaths from the "cured" fraction (PAR-04/DAT-06), because that needs a re-estimation of the Stan
re-arrest model on the record-level data. The π range brackets the likely effect, and we state the
contamination in the Methods.

**(3) Liver deaths rest on a progression model about 10× too fast early (G05).** Agreed. The `liver`
refit replaces NC→CC 0.027 with the onset-equivalent rate 0.0087 = −log(1 − 0.16)/20 (Thein 2008, 16%
cirrhosis 20 years after infection). It converts the annual probabilities to hazards (CC/DC→HCC
−log(0.7)/5 = 0.0713; μ_DC 0.139; μ_HCC 0.562) and drops the genotype-3 multiplier on the Japanese HCC
base (PAR-02). {{LIVER_RESULTS}}

**(4) Targets do not describe the modelled population; uncertainty omits the drivers (G02, G03,
G06).** Partly addressed; see G02, G03 and G06 below. The PSA over fixed inputs (E6) is the main new
uncertainty analysis. {{PSA_RESULTS}}

## 3. Point-by-point responses

Status: **Done** = changed and verified; **Run** = new analysis reported; **Text** = wording corrected;
**Deferred** = not done, with the reason; **Disagree** = we keep the current choice, with the reason.

### G01 — Exit from injecting only through prison; X from a re-arrest proxy

| ID | Status | Response |
|---|---|---|
| STR-02 | Run | Cessation hazard added (`sim.cpp` `cessation_rate`); refits `cess10`, `cess20`, `revised`, each projected under both histories. See §2(1) and SI S8. |
| STR-01 | Run/Text | The relapse refits (0.032, 0.10) are reported beside every ranking claim (Table S12). The Methods state that X is an administrative proxy for cessation. No external X→F hazard for Singapore exists; 0.032 is a pilot estimate from the same records (now stated, MS-13). |
| UNC-02 | Run | π 0.60/0.85 refits (30 Dec) with S1000/S8000 contrasts in Table S12; π is also in the PSA (U(0.60, 0.85)). |
| DAT-06 | Deferred | λ2/λ3/π come from all drug-consumption detainees and re-arrest for any offence. A drug-only or injecting-only restriction needs route data, which SPS records lack. Stated as a limitation. The π range covers the plausible effect on the F/X split. |
| MS-06 | Text | The Conclusions now quantify the cost of the transfer (5.5 points at 1,000 appointments, 2019 history). |
| SCN-05 | Run | The 50% and 90% prison-coverage runs under the 2019 history are in Table S13 and the Abstract. We found no published Singapore prison treatment counts; the `[VERIFY]` request to SPS stands. |
| PAR-05 | Text/Deferred | The SI now states that releases are recorded only from 2008 (stays ending earlier are absent; left truncation not modelled) and keeps the note on 2,236 post-cutoff release dates. Re-estimating the release hazard with a strict cutoff needs the Stan refit on record-level data; we judged it second-order (the release hazard enters the F/X split only through π·λ2). |
| STR-12 | Deferred | Checking the pooled π against the stay-order distribution needs record-level work. Listed in §4. |

### G02 — Calibration data versus model quantities (prison)

| ID | Status | Response |
|---|---|---|
| DAT-01 | Run | Refit `jcount` adds a one-sided term: model antibody-positive J ≥ 1,165 (log SD 0.25). {{JCOUNT_RESULTS}} A non-injecting detainee stratum (option a in TODO) needs the injecting share among detainees, which we do not have. |
| DAT-02 | Run/Text | We could rebuild only the <20 numerator (6/102) reliably from the current extract. Refits `u20_6` (30 Dec) and `revised` use it. The other five numerators differ by ≤5 positives (195/237/366/296/65 vs 192/242/364/296/63), and their proportions are within 0.02 of the stored ones. `data/README.md` documents both sets. The u20_6 refit left the headline contrasts unchanged (Table S12). |
| CAL-04 | Run | Refit `disp` with Beta precision 50 and NB size 2. {{DISP_RESULTS}} The binomial-n alternative needs a vector precision; we did not implement it, because it tightens the fit at ages 20–59, where the fit is already good (PPC p 0.54–0.92). |
| CAL-05 | Text | The first-arrest proxy is a derived count (CNB × injecting share, rounded). Its share uncertainty is not propagated. This is disclosed, and the share variants (Cambodian, Kajang) bracket it. The <20 numerator inconsistency is resolved in `data/README.md`. |
| IDN-03 | Run | `revised` and `u20_6` test whether the 140-fold contact gradient is compensation for the <20 target. {{IDN03_RESULTS}} |

### G03 — Population scale

| ID | Status | Response |
|---|---|---|
| DAT-03, STR-03 | Text/Run | Table S7 and the Results report D+F (1,675) and X (83.8%) directly. The 3,470 variant targets the same D+F+X. A D+F = 11,000 mapping was the retired November design; it requires about 7× more current injectors and fits the prison targets poorly (S3.4). We did not re-run it. The survey authors have not been contacted (§4). |
| DAT-04 | Text | The first-arrest misfit (262 vs 108) is reported as a finding in the Abstract, Methods and S3.2. The replicated-data PPC p-value for the total is 0.14 (two-sided). |
| IDN-02 | Run | Refit `disp` (weaker dispersions) tests whether the scale is a dispersion-weighted compromise. See G02. |
| STR-05 | Deferred | Back-casting heroin-era entry from the CNB series needs a time-varying entry model before 2015 and a new equilibrium definition, which would be a redesign. It is acknowledged in the Methods and Discussion (direction: lower liver deaths, offset by the high HCC rate). Listed in §4. |
| IDN-05, MS-12 | Text | The Methods now state the entry lower bound of 1 and that the bound and the prior dominate the multipliers above age 50. |

### G04 — Baseline and comparator

| ID | Status | Response |
|---|---|---|
| SCN-04 | Run | Background hospital care (0.5/yr from 2018, both histories) is in Table S13 and the Discussion. Its starts and costs are now counted (MAT-14): {{BG_RESULTS}} |
| ECO-08 | Text | The caveat stays: pre-2026 costs are excluded, so cross-history cost comparisons reflect the window. |
| MAT-12 | Disagree (minor) | The equilibrium check (last decade of 150 years) rejects non-converged draws; all reported draws pass. A warm start would not change any reported number. |

### G05 — Liver natural history and post-cure effects

| ID | Status | Response |
|---|---|---|
| MAT-08 | Run | `liver` and `revised` refits (§2(3)). With the onset-equivalent rate and the genotype mix, cumulative cirrhosis 20 years after infection is 20% (Thein 16%), against 50% in the main model. |
| MAT-06, MAT-07 | Run/Text | Probabilities are converted to hazards in `liver` and `revised`. SI S2.3 now states that 0.069 is itself a probability. The main fit keeps the published inputs, and the Discussion states the direction. |
| PAR-02 | Run | The genotype-3 multiplier on the HCC base is dropped in `liver` and `revised` (effective CC→HCC 0.071 instead of 0.119). In the PSA it varies uniformly between 1 and 1.93. |
| STR-06 | Run | Instead of NC sub-stages (a state-space change), the liver refit uses the onset-equivalent rate. An Erlang chain would lower early cirrhosis further. We state this. |
| MS-05 | Run/Deferred | ψ_DC = 1 one-way run: {{PSIDC_RESULTS}}. The author-only `[VERIFY]` items (ethics, funding, contributions, Park 2025 overlap, repository link) remain for the author. |
| MS-08 | Text | The Methods now name every post-cure modifier (CC→HCC 0.23, CC→DC 0.07, DC death 0.40, HCC death 0.34; DC→HCC unchanged). |
| PAR-08 | Text | The HCC SVR (with-RBV value) and the RBV-free costing are now noted; the regimen sensitivity runs both. |
| PAR-09 | — | Agreed; the post-cure sensitivities (ψ_HCC 0.88/1.0, φ 0.5) remain, and ψ, φ are now in the PSA. |

### G06 — Uncertainty limited to 13 parameters

| ID | Status | Response |
|---|---|---|
| UNC-01 | Run | PSA over fixed inputs (E6): natural history, post-SVR effects, mortality, prison rates (joint Stan draws), π, unit prices (DAA 25–100% of list), 1,000 draws per history. {{PSA_DETAIL}} The Methods define the 13-parameter intervals once and point to S8. |
| IDN-01, CAL-08 | Run | Contraction of log c against its truncated prior is 0.04 (`identifiability_contraction.csv`). Refit `cprior` widens its prior SD from 0.5 to 1.5: {{CPRIOR_RESULTS}} |
| ECO-04 | Text | The chance-constrained choice (P = 0.902, MCSE 0.66 points) is a tie with its neighbours. S7 says so, and the choice is not reported as a recommendation. |
| UNC-03 | Run/Text | Cumulative 2026–2050 contrasts and the distance to threshold are now reported (`contrast_cumulative.csv`, `distance_to_threshold.csv`; Results). The non-monotone single-year endpoint is explained in S8. |
| UNC-04 | Text/Deferred | The tornado stays as a posterior-mode one-way analysis of the 2030 pass flags. It is labelled so and replaced in the argument by the refits and the PSA. Refitting each tornado input was not done. |
| UNC-05 | Text | Shares are whole percentages, and the MCSE is stated for 2,000 draws (1.1 points) and 500 draws (2.2 points). |
| CAL-12 | Text | The draw subsets (4,000 / 2,000 / 500) and their seeds are now stated (Methods, S7). |
| IDN-04 | Text | Agreed: the 50+ parameters are prior-dominated (contraction 0.13–0.57) and harmless for the headline contrasts. Stated. We did not pool them, to keep the main fit unchanged. |

### G07 — Intervention mechanics

| ID | Status | Response |
|---|---|---|
| STR-07 | Run/Text | The Methods now describe the pooled-cap mechanics. A sensitivity run scales the start rate by the screened share (`--screened-hazard`, both histories): {{SCREENED_RESULTS}} |
| SCN-06 | Run | Attendance 70% with S$50 outreach per X test: {{ATTEND_RESULTS}}. A registry-recall arm mixing F and X lies between the static allocations (Discussion). |
| SCN-01 | Done (v2) | Corrected in the 30 Dec revision (12.2 → 8.1 points). |
| SCN-07 | Text | Memoryless annual re-sampling favours yield in later years. Stated in S4.1. |
| SCN-08 | Deferred | The launch test round of the prison stock is not costed. It is a one-off cost common to all strategies within a history. Stated. |
| SCN-12 | Text | Abstract and Results corrected: a quarter of 5,000 appointments covers F in about half of the projections. |

### G08 — Pre-specified analyses and costing

| ID | Status | Response |
|---|---|---|
| ECO-03 | Done | `efficiency_frontier()` now marks exact ties "tied" and asserts finite ICERs. In the rerun, main-history frontier rows fell from 189 to 48. Unit tests were added. |
| ECO-05 | Run/Text | The rerun frontier confirms your point. Over 2026–2050, static F25 and F75 are dominated or extendedly dominated in every capacity pool. The X-first two-phase rule (25% to F for one year, then 100%) and the greedy rule form the frontier at 1,000 and 8,000 appointments under both histories. We report this in S7 and give the reasons the main text keeps the static rules as the estimand: they isolate the allocation contrast, and the greedy values are learned on the fixed inputs. The Methods now name the specified families and say where they are reported. |
| ECO-01 | Run/Deferred | No verified Singapore net price exists. The PSA draws the DAA price at 25–100% of the 2019 list price, and the text says "illustrative". |
| ECO-02 | Text | Spending is labelled programme budget impact (Methods, S5.3). The decision-analysis README notes that its "cost per" outputs are not cost-effectiveness ratios. |
| ECO-06 | Text | The main text counts events undiscounted. The decision analysis discounts both, and S7 states it. |
| ECO-07 | Deferred | The greedy cell values are not in the main text. De-duplicating the training θ and retraining would need `cell_values.R` reruns; listed in §4. |
| MS-18 | Text | "Illustrative" is added. |
| SI-05 | Text | S5.3 states one consultation per start and none per screen (author decision). |

### G09 — Labelling and presentation

| ID | Status | Response |
|---|---|---|
| XA-01 | Text | Relabelled: with both allocations reassigned, results are identical in >95% of projections (max 1.7 points). The −0.2 (−0.5 to 0.0) figure is now described as F25 without vs F75 with reassignment. |
| XA-02 | Text | The note to Tables S9–S10 is corrected (25% rows change by <0.6 points at 5,000–8,000; at 1,000, medians are unchanged but <1% of draws change, by up to 4.8 points). |
| XA-03 | Text | The Abstract names the history (2026: 7% vs 98%; 2019: 98% vs 100%). The Results give 278 (2026) and 46 (2019). |
| SCN-03 | Text | Residual-relative contrasts are added to the Results (39% vs 37%). |
| SCN-10 | Done (v2) | Table S13 and the R rows exist. |
| SCN-11, UNC-06 | Text | Absolute cumulative contrasts for 2026–2050 are in the Results (1,000 appointments: 211 more acquisitions and 66 fewer liver deaths with a 2026 start; 62 and 47 with 2019). |
| XA-06 | Done (v2) | — |
| MS-09, MS-10, MS-13, MS-14, MS-15, MS-16, MS-17, MS-19 | Text | All applied as proposed. MS-16 is reworded conditionally, because we could not verify Chaillon's population mapping. |

### G10 — Provenance, confidentiality, reproducibility

| ID | Status | Response |
|---|---|---|
| REP-01 | Done | `.dockerignore` is an allow-list for `data/` and excludes `sps.csv` and `cleaned_data.rds` at any depth. |
| REP-02, REP-03 | Done | CI stops on a failed package install, uses R 4.5.1 (as the runs and the image do) and prints package versions. No lockfile (renv) was added; see §4. |
| REP-04 | Done | `logs/*.sh` and `logs/README.md` are tracked. Batches freeze the whole `scripts/` and `data/` trees, run with `--root` on the copy and write `MANIFEST.txt` (revision, uncommitted diff, md5). Run configs and `draw_validity.txt` record `command_args` and `code_md5`. |
| XA-07 | Text/Done | S7 cites `acb4c0c` and the recorded md5 values. The 31 Dec runs are fully identified by their manifest. |
| REP-05 | Done | The scenario driver warns when the posterior's `sim_cpp_md5`/`setup_md5` differ from the current files. It currently warns for the main posterior, because `sim.cpp` gained default-off options; check_fit_current() re-simulates the fit and confirms bit-identity. |
| REP-06 | Deferred | `provenance.json` still hashes inputs, not code. The code is now identified by the run manifests. |
| REP-07 | Done | MANUAL updated (10 files, ~10 s); `test_allocation.R` is in the tracked set. |
| XA-08 | Done | Run configs record `git_dirty_files` and code hashes. |
| XA-12 | Done | Word/PDF copies rebuilt with the revised Markdown. |

### G11 — Reference documents and notation

| ID | Status | Response |
|---|---|---|
| MAT-01–05, XA-09 | Done | `docs/equations.tex` carries a superseded banner listing its differences from SI S2.4 and `sim.cpp`. `docs/AGENTS.md`, `docs/structured_prompt.md`, MANUAL §10, the script and output guides are synchronised. |
| MAT-05 (SI-13) | Text | Notation is de-collided: day length δ, RK4 weights w, first-arrest shares ϖ, contrasts Δ, return hazard ω. |
| MAT-09 | Done | SI S2.1 already interprets qe^θC as an effective coefficient per year. |
| MAT-15, XA-13 | Text | Fig 1 caption corrected (no NC progression after recovery; D not treated). |
| CAL-11, DAT-10, SCN-09 | Done | Docs corrected (prior, SBC, default fit, "c pinned" replaced by contraction 0.04; scaled entry; SPS years; stale README tables removed). |
| SI-02, SI-03, SI-16 | Text | S4.4 now gives the numerical error statements; S8 adds a table of the fixed inputs with ranges and sources (the PSA distributions). SI-02's timeline is in S4/S5. A full copy of `assumption_justification.md` is not inlined. |

### G12 — Age structure and background mortality

| ID | Status | Response |
|---|---|---|
| STR-04, PAR-06 | Run | `revised` uses ageing out of <20 at 1/5 a year and 60+ background mortality including 75+ (21.88/1,000). {{AGE_RESULTS}} An age-varying SMR (overdose at young ages) has no Singapore source and was not added. |
| DAT-09 | — | ρ = 0.78 is in the PSA (Beta, 0.74–0.82) and the genotype-3 10%/50% runs. |

### G13 — Mixing and contact prior

| ID | Status | Response |
|---|---|---|
| STR-08 | Deferred | A high-risk subgroup would double the active state space. It is not identified by the current data. Stated. |
| PAR-07 | Deferred | Re-centring the contact prior changes the main fit. The posterior moves 2 prior SD from the centre, which the contraction table now documents. |
| STR-09, STR-10, STR-11 | Text | Non-reciprocity, structural zeros and no injecting in prison are stated in S2. |

### G14 — Convergence and checks

| ID | Status | Response |
|---|---|---|
| CAL-06 | Run | Replicated-data PPC for every fit (`ppc_replicated.csv`). Main: seroprevalence p 0.54–0.92, first-arrest composition 0.62, total 0.14, community 0.83. |
| CAL-09 | Run/Text | New refits use the same chain length. Their R-hat values are reported in S8 ({{RHAT}}), and refits above 1.01 are flagged. |
| CAL-10 | Text | The SBC claim is limited to self-consistency under the assumed model. |

### G15 — Numerics and code hygiene

| ID | Status | Response |
|---|---|---|
| NUM-02, MAT-11 | Done | Clipped mass above 1e-6 of the population stops the scenario driver and is outside the support in calibration (logged). |
| MAT-10 | Done | RK4 stability guard (fastest rate × dt > 2.5 stops) and non-finite-state stop, both tested. |
| MAT-13 | Done | A capped run longer than one year is rejected (tested). |
| MAT-14 | Done | Background starts are counted (`background_starts`) and costed apart (`cost_background_sgd`), tested. |
| COD-02 | Done | A new test checks R's trapezoid incidence against the solver's fall in susceptibles in a closed population (agreement 1e-4). While writing it we found that three test lines read columns off by one (`1 + state_cols()`); they are fixed. This was the COD-01 hazard in practice. |
| COD-03 | Done | The first simulation error per process is logged instead of silently becoming −Inf. |
| COD-01, COD-04, COD-06 | Deferred | Behaviour-preserving refactors are postponed until results are final, as the roadmap advises. |
| NUM-01 | Done | Noted in the `sim.cpp` header and SI S4.4. |
| NUM-03 | Deferred | The step-size study is not repeated on tail draws. The guard now catches instability directly. |

## 4. Items not done, and what would close them

| Item | Issues | Why not now | What would close it |
|---|---|---|---|
| Injecting share among detainees; non-injecting J stratum | DAT-01, E4 | No route variable in SPS records | SPS admission offence or urine data |
| Back-cast heroin-era entry | STR-05, DAT-04 | Redesign of the 2015 reference | CNB series 1980s–2015 and a non-equilibrium start |
| π excluding foreigners and deaths | PAR-04, DAT-06, STR-12 | Stan re-estimation on record-level data | Nationality and death linkage in the extract |
| Full rebuild of all six prison targets | DAT-02 | Only the <20 numerator differs materially | Custodian confirmation of the screening extract |
| Diagnosed-status flag | STR-07 | Adds a state dimension | Screened-share bound reported instead |
| QALYs and downstream care costs | ECO-02 | Outside the present question | Singapore liver-care costs and utilities |
| Verified DAA net price | ECO-01 | Not public | MOH or hospital procurement data |
| Survey authors on the 11,000 estimand | DAT-03 | Not contacted | Correspondence with Teo et al. |
| Ethics, funding, Park 2025 overlap, repository link | MS-05 | Author-only | Author |
| Code refactors; lockfile | COD-01/04/06, REP-03 | After results are final | renv snapshot at submission |
| Retrained greedy values | ECO-07 | Greedy is not in the main text | `cell_values.R` with de-duplicated θ |

## 5. Duplicates

CAL-01→DAT-01; CAL-02→STR-03; CAL-03, DAT-11→STR-05; PAR-01→MAT-08; PAR-04→UNC-02; DAT-07→CAL-04;
PAR-03→MAT-06; CAL-07→UNC-01; MS-07→STR-07; XA-05→SCN-01; DAT-08→ECO-01; XA-10→ECO-05; SI-04→MAT-07;
MS-11→UNC-05; COD-07→ECO-07; SCN-02→XA-01; SI-13→MAT-05; COD-05→STR-04; XA-11→CAL-09.

## 6. Where to find everything

- Code changes: `scripts/model/sim.cpp`, `scripts/calibration/{targets,likelihood,model_metrics}.R`,
  `scripts/scenarios_2026.R`, `scripts/decision_analysis.R`, `scripts/audit_response.R`, `data/calibration_targets.json`.
- Tests: `tests/integration/test_independent_rhs.R`, `tests/unit/{test_targets,test_decision}.R` (all 10 files pass).
- Runs: `logs/audit_refits_20261231.sh` (manifest in `logs/frozen_20261231_audit/MANIFEST.txt`, local).
- Outputs: `output/calibration/sens_<variant>/`, `output/scenarios_2026_<variant>[_j2019]/`, `output/scenarios_2026_audit/`.
- Documents: `docs/result/Manuscript.md`, `docs/result/Supplementary Information.md` (new S8).
