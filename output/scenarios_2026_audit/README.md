# output/scenarios_2026_audit/

Generated. These are the analyses answering the 30 Dec 2026 technical audit (`review/technical_audit/`;
author response in `review/technical_audit/rebuttal_letter.md`). Nothing here is a source file.

**Main-posterior runs** (`logs/audit_refits_20261231.sh`, lane B): `scripts/scenarios_2026.R` with
1,000 draws (sample seed 20261005) and `--families static_spill`. Each folder has the usual scenario
outputs.

| Folder | Flags | Audit issue |
|---|---|---|
| `psa/`, `psa_j2019/` | `--psa-seed 20261231`: fixed inputs drawn per posterior draw, not refitted (`psa_inputs.csv`) | E6, UNC-01 |
| `psidc1/` | `--param-file psidc1.rds` (ψ_DC = 1) | MS-05 |
| `screened/`, `screened_j2019/` | `--screened-hazard`: F/X start rate × share screened | STR-07 |
| `attend070/` | `--attendance 0.7 --x-outreach-sgd 50` | SCN-06 |
| `bgcare_p050/`, `bgcare_p050_j2019/` | `--background-care 0.5`, with background starts counted and costed apart | SCN-04, MAT-14 |
| `psa_ref/`, `psa_bg/` (1 Jan 2027) | PSA in the reference case: `--psa-seed 20261231 --background-care 0.5`, with `--j-start-year 2019` (`psa_ref`) or a 2026 start (`psa_bg`); 1,000 draws; `logs/ref_case_20270101.sh` | V2-01 |

The structural refits are in `output/calibration/sens_<variant>/` and `output/scenarios_2026_<variant>[_j2019]/`
(variants `cess10`, `cess20`, `liver`, `cprior`, `revised`, `jcount`, `disp`). Reference-case runs of every refit
(these seven plus `pi060`, `pi085`, `relapse032`, `relapse10`) are in `output/scenarios_2026_<variant>_ref/` (2019 history,
hospital care 0.5) and `_bg/` (2026 start, hospital care 0.5); `relapse032_j2019` and `relapse10_j2019` add the 2019 history
without hospital care (1 Jan 2027, `logs/ref_case_20270101.sh`; V2-01, STR-01).

**Derived tables**: `scripts/audit_response.R`, from saved outputs only. Rerun it after the batch.

| File | Content |
|---|---|
| `ppc_replicated.csv` | Replicated-data posterior predictive p-values of the 2015 targets, every fit (CAL-06); seed 20261231 reset per fit |
| `contrast_relative.csv` | F25 − F75 in points and as a share of the events remaining under prison only (SCN-03) |
| `contrast_cumulative.csv` | Cumulative events, F25 − F75 and prison only, 2026–2030 and 2026–2050 (SCN-11, UNC-06) |
| `distance_to_threshold.csv` | 2030 reduction minus the WHO threshold; joint share with its Monte Carlo SE (UNC-03, UNC-05) |
| `refit_summary.csv` | Every refit: 2015 fit, injecting-career diagnostics at the mode, R-hat/ESS, contrasts, Γ |
| `run_summary.csv` | The same contrasts for the main-posterior runs above |
| `reference_case_summary.csv` | Reference case per posterior (main, 11 refits, PSA): 1,000/5,000_sp/8,000_sp contrasts, minimum joint attainment at ≥5,000 as k/N with MCSE, cumulative S1000 liver deaths and acquisitions, Γ and ratio of ratios (V2-01) |
| `reference_case_attainment.csv` | Same posteriors: joint WHO attainment k/N, %, MCSE, single-benchmark pass rates and gaps for prison only, S2000–S8000 `_sp` and unlimited screening |
| `psa_input_rank_correlation.csv` | Spearman correlation of each PSA input with key outcomes |
| `identifiability_contraction.csv`, `identifiability_top_correlations.csv` | Posterior contraction vs the truncated prior; largest posterior correlations (IDN-*) |
