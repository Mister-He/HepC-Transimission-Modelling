# Which group should be offered screening after release?

The decision is whether earlier treatment in prison changes the trade-off between preventing acquisitions and preventing liver deaths when allocating annual appointments. No prospective registration was located. These are retrospective questions formulated before drafting. The allocation experiment uses the 23 December 2026 main fit (11,000 on D + F + X). Each of seven refits repeats it with 500 draws.

|Claim and status|Estimand and allocation|Evidence in results-ledger.tsv and source|
|---|---|---|
|A. Supported within model|Higher prevalence during injecting can coexist with more viraemia after cessation. Fig 1 explains the mechanism. Fig 2 compares prevalence and case share.|main and alternative .prevF, .prevX, .Xshare in model_prediction_2015_draws.csv. Viraemia differs from antibody positivity.|
|B. Conditional|How much infection remains at launch? Table S8 reports 2026 chronic stocks and starts by stratum.|2026 and _j2019 S8000_F75 in scenario_annual_services_costs.csv. Counterfactual histories.|
|C. Conditional|Does prior treatment modify the allocation effect? Fig 3 compares paired percentage-point changes. S5 gives the interaction.|2026, _j2019 and interaction by ceiling in scenario_2030_draws.csv. Cessation permanent.|
|D. Conditional|Consequences for event counts and costs. S5 reports horizon extension.|cum in paired-outcomes.csv.gz. Simultaneous start only. Equal ceilings do not ensure equal activity.|
|E. Supported within model|Both thresholds likely at 5,000 or 8,000 appointments once F is screened in full and the rest go to X.|joint in both grids. S5 gives fractions by strategy. Proxy endpoints preclude certification.|
|F. Supported within model|Changing the population definition changes the population scale and return to injecting changes the share outside the transmitting group.|DFX and Xshare refits, S3. No causal decomposition of the difference between fits.|
|G. Conditional|Allocation contrasts under refitted populations.|_quaye3470, _share_*, _total_unfitted, _burden, _relapse* rows in S12 (500 draws). Switch years and fixed-expenditure rankings are not reported.|

Article order: decision and local evidence, integrated model, calibration and comparisons, distribution, history interaction, remaining deaths and spending, transportability. SI order: data and survival (S1), equations (S2), calibration and refits (S3), intervention implementation (S4), endpoints and full comparison (S5), alternative assumptions (S6), reproducibility (S7).
