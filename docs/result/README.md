# Hepatitis C screening after prison release in Singapore

The paper compares two uses of the same annual appointment ceiling. The two prison treatment starts are hypothetical histories. Both support comparisons in 2030. Only the simultaneous start in 2026 has cumulative event draws through 2050.

| Document | Read | Word with author queries | Source |
|---|---|---|---|
| Article | [PDF](Manuscript.pdf) | [Word](Manuscript.docx) | [Markdown](Manuscript.md) |
| S1 Supplementary Information | [PDF](Supplementary%20Information.pdf) | [Word](Supplementary%20Information.docx) | [Markdown](Supplementary%20Information.md) |

Read the [point-by-point response](Response.md) alongside the [original referee report](rebuttal.md). The final section of the response is the source for the [current reporting checklist](../S1_Checklist.docx). The report is a supplied review document. It is not a source of individual records.

## Revision record

- **November 2026**. The archived policy scenarios use the 13-parameter posterior, fixed log-scale priors and a ten-year stability comparison. The community target was D plus F. They assume near-universal initiation in prison without competing risks, and entry-based prison testing. They measure acute acquisitions. The 2019 history stops in 2030.
- **15 December 2026, reviewed draft at 283dc6c**. The first pair of documents used the simultaneous start as the primary comparison. Older model descriptions in the parent contract, structured prompt, equations and limitations notes describe different assumptions. For the estimates in these documents, use S1–S5 and the archived configuration. The historical scripts in `scripts/paper/` and records in `docs/paper/` concern a previous paper.
- **15 December 2026, calibration change at 4336a3f**. The working target file now counts D plus F plus X and adds screened prison counts. The separate deterministic fit in `output/calibration/r_20261215_prisonpwid/` informs S3.5 only. Do not combine a posterior fitted to these targets with the legacy scenario summaries. The archived target file for the policy results is `output/calibration/r_20261103_agepop/targets.json`.
- **15 December 2026, referee revision**. The change from five to fifteen capped acquisition passes under earlier treatment motivated a side-by-side presentation of histories. The new analyses use stored draws, including paired contrasts, an illustrative budget rule and observation replicates. The response details unresolved measurement issues, refits and author declarations. We have no verified historical treatment reconstruction, chronic-incidence series or replacement scenario fits.

- **16 December 2026**. Fig 1 and the integrated model description follow the data, model and treatment sequence in [Park et al.](https://www.medrxiv.org/content/10.1101/2025.10.24.25338708v1). The editable diagram source in [model.tex](model.tex) adapts slide 1 of [Model schematic.pptx](../../Model%20schematic.pptx) to the five infection states in the simulator. The build embeds a vector figure in the PDF and generates [model.png](model.png) for Word and Markdown. Supplement S2.4 works through the example in the caption. The archived analysis is unchanged.
- **21–22 December 2026, injecting share**. Entry and the first-arrest proxy now use the age-specific share of people who use drugs who inject (Cambodia 2012–13; Kajang 7.34% as a sensitivity) instead of the heroin or methamphetamine main-drug share. Only the age composition of first arrests is fitted, and the entry prior is half-normal with SD 2.5. The fit, MCMC, SBC, every scenario folder, the decision analysis and the tornado were regenerated, and every number in both documents was checked against them. The checks in `review.py` and `build.py` now encode the new paired totals (782, 47, S$79.7 million), predictive value 0.5355 and the S7 risk-limit choices at S$500 and 550 million (none qualifies at 400 or 450). The genotype-3 10% run has 1,998 valid draws, read from its `draw_validity.txt`. The 15 December prison-count fit is no longer described in S3.5.

## Rebuild and checks

Run these commands from the repository root with Python 3.9+, base R, Pandoc with citeproc, XeLaTeX with TikZ and the standalone class, and Poppler (pdftocairo).

```sh
python3 -B docs/result/review.py
python3 -B docs/result/build.py
python3 -B docs/result/build.py --checklist
```

The first command verifies aggregate inputs and prints paired results. The second refreshes generated Markdown tables, the predictive plot, Word files, PDFs and provenance. The third overwrites the Word checklist from the response. Preserve Word-only replies separately. Edit text in the Markdown sources, outside marked generated tables. Dated claims and other narrative numbers still need author review after any input change.

- `review.py` reads saved results only. It checks the age denominators and implied count discrepancy, missing one-way runs, conversion arithmetic and complete matched sets. It reproduces the article contrasts by seed and draw. The new predictive figure uses base R with seed 20261215.
- `paired-outcomes.csv.gz` holds a compact copy of the 34,000 aggregate strategy rows used here, with only the keys and the 2030 and 2050 cumulative events and spending. It contains no patient data. The original local file is `output/scenarios_2026/scenario_cumulative_draws.csv`. The annual endpoint draws for each history are under their respective scenario directories. Replace the compact archive deliberately if changing analysis versions.
- `calibration-check.png` is generated from the historical age-specific predictions. `provenance.json` records hashes of available files at document build time, numeric and cited lines, the observation check and Word queries. It does not reconstruct historical runtime versions. The latest release dates and censoring indicators cannot be verified from the aggregate archive alone.
- No model refit or policy simulation is part of the document commands. The reviewed source and the active branch differ. Verify the underlying observation definitions, mortality conversions, regimen assumptions and cohort authorisation before using these results to make clinical or programme decisions.
