# Hepatitis C screening after prison release in Singapore

The [30 December scientific and software audit](Audit.md) reviews the author drafts at `acb4c0c`.
Its [verification script](audit.R) reads aggregate results. Run `Rscript docs/result/audit.R` from
the repository root, adding `--replay` for a one-draw solver check. Both files are maintained
separately from the manuscript build.

## 23 December 2026 author drafts

The manuscript and supplement report the 23 December 2026 design (model 07c66bd): the main calibration, seven refits (ten after 30 December), and matched screening projections for each (main and 2019 history with 2,000 draws, refits with 500). See S7 for remaining evidence gaps. The two Word documents and their PDFs are the distribution copies.

The two Markdown documents are editable sources. Run `python3 -B docs/result/build.py` from the root with Python 3, Git, Pandoc, XeLaTeX, Arial and pdftocairo. This consumes the local calibration and scenario outputs under `output/`. It overwrites generated tables and documents. Keep the December inputs if replacing calibration outputs. Review prose against the ledger after any change. The scripts do not run simulations.

- `claim-evidence-map.md`, `analysis-map.md` and `scenario-outcome-dictionary.md` explain the argument, the allocation of evidence, and the matched estimands.
- `review.py` creates `results-ledger.tsv` and `provenance.json` from draw-level inputs, including the archived paired-outcomes file. The ledger uses unrounded point estimates and intervals. Paths starting with a revision refer to Git objects.
- `build.py` generates the population and allocation plots and renders the model diagram from model.tex. All three PNGs are generated. The Word and PDF copies contain the figures.
- The revision history below concerns earlier versions; the referee report and response were removed and remain in git history.

| Document | Read | Word with author queries | Source |
|---|---|---|---|
| Article | [PDF](Manuscript.pdf) | [Word](Manuscript.docx) | [Markdown](Manuscript.md) |
| S1 Supplementary Information | [PDF](Supplementary%20Information.pdf) | [Word](Supplementary%20Information.docx) | [Markdown](Supplementary%20Information.md) |

## Revision record

- **November 2026**. The archived policy scenarios use the 13-parameter posterior, fixed log-scale priors and a ten-year stability comparison. The community target was D plus F. They assume near-universal initiation in prison without competing risks, and entry-based prison testing. They measure acute acquisitions. The 2019 history stops in 2030.
- **15 December 2026, reviewed draft at 283dc6c**. The first pair of documents used the simultaneous start as the primary comparison. Older model descriptions in the parent contract, structured prompt, equations and limitations notes describe different assumptions. For the estimates in these documents, use S1–S5 and the archived configuration. 
- **15 December 2026, calibration change at 4336a3f**. The working target file now counts D plus F plus X and adds screened prison counts. The separate deterministic fit in `output/calibration/r_20261215_prisonpwid/` informs S3.5 only. Do not combine a posterior fitted to these targets with the legacy scenario summaries. The archived target file for the policy results is `output/calibration/r_20261103_agepop/targets.json`.
- **15 December 2026, referee revision**. The change from five to fifteen capped acquisition passes under earlier treatment motivated a side-by-side presentation of histories. The new analyses use stored draws, including paired contrasts, an illustrative budget rule and observation replicates. The response details unresolved measurement issues, refits and author declarations. We have no verified historical treatment reconstruction, chronic-incidence series or replacement scenario fits.

- **16 December 2026**. Fig 1 and the integrated model description follow the data, model and treatment sequence in [Park et al.](https://www.medrxiv.org/content/10.1101/2025.10.24.25338708v1). The editable diagram source in [model.tex](model.tex) adapts slide 1 of [Model schematic.pptx](../../Model%20schematic.pptx) to the five infection states in the simulator. The build embeds a vector figure in the PDF and generates [model.png](model.png) for Word and Markdown. Supplement S2.4 works through the example in the caption. The archived analysis is unchanged.
- **21–22 December 2026, injecting share**. Entry and the first-arrest proxy now use the age-specific share of people who use drugs who inject (Cambodia 2012–13; Kajang 7.34% as a sensitivity) instead of the heroin or methamphetamine main-drug share. Only the age composition of first arrests is fitted, and the entry prior is half-normal with SD 2.5. The fit, MCMC, SBC, every scenario folder, the decision analysis and the tornado were regenerated, and every number in both documents was checked against them. The checks in `review.py` and `build.py` now encode the new paired totals (782, 47, S$79.7 million), predictive value 0.5355 and the S7 risk-limit choices at S$500 and 550 million (none qualifies at 400 or 450). The genotype-3 10% run has 1,998 valid draws, read from its `draw_validity.txt`. The 15 December prison-count fit is no longer described in S3.5.
- **23 December 2026, main analysis redesign**. The main community target is Teo 2019 (11,000) against D + F + X; Quaye 2023 (3,470) is the `quaye3470` variant. The injecting share is the Hong Kong 2015 registry share weighted by Singapore's drug mix (8.22%, first-arrest proxy 108); Cambodia and Kajang are the `share_cambodia` and `share_kajang` variants. Cirrhosis to cancer is 0.069 a year (other genotypes). Methods text in both documents and S1.4 describe this design.
- **29 December 2026, results from the 23–25 December batch**. Every result in both documents now comes from `output/calibration/mcmc_reference/`, `sens_<variant>/mcmc/` and the matching `output/scenarios_2026*` folders; `review.py` reads no Git archive. `paired-outcomes.csv.gz` was regenerated from the new `scenario_cumulative_draws.csv`. With about 1,250 people injecting after release, a quarter of 5,000 or 8,000 appointments screens them all, so the 8,000 contrast changes liver deaths only; the headline contrast is therefore 500 of 1,000 appointments (Table S12). Table S5 compares the main fit with the 3,470 refit, and the earlier b56b76f fit is no longer shown.
- **30 December 2026, adversarial reviews** (`docs/critical_review.md` and the fuller `adversarial_review.md`). Retitled. The 2019 history leads; unused appointments reassigned (`static_spill`, rows R in Tables S9–S10) beside every static result; Γ also on the ratio scale (Table S11); new Table S13 (2019 history at prison coverage 0.9/0.5; ψ_HCC 0.88/1.0, φ 0.5, HCC rate 0.037, background hospital care) from `logs/adv_review_20261230.sh` and `logs/adv_refits_20261230.sh`; prison size and antibody-positive count as a predictive check (S1.2); refits for π 0.6/0.85 and the <20 target 6/102; whole-percent target attainment; intervals relabelled as conditional on fixed inputs; prior prison-modelling literature cited.

## Rebuild and checks

Run these commands from the repository root with Python 3.9+, base R, Pandoc with citeproc, XeLaTeX with TikZ and the standalone class, and Poppler (pdftocairo).

```sh
python3 -B docs/result/review.py
python3 -B docs/result/build.py
```

The first command verifies aggregate inputs and prints paired results. The second refreshes generated Markdown tables, the predictive plot, Word files, PDFs and provenance. Edit text in the Markdown sources, outside marked generated tables. Dated claims and other narrative numbers still need author review after any input change.

- `review.py` reads saved results only. It checks the age denominators and implied count discrepancy, missing one-way runs, conversion arithmetic and complete matched sets. It reproduces the article contrasts by seed and draw. The new predictive figure uses base R with seed 20261215.
- `paired-outcomes.csv.gz` holds a compact copy of the 34,000 aggregate strategy rows used here, with only the keys and the 2030 and 2050 cumulative events and spending. It contains no patient data. The original local file is `output/scenarios_2026/scenario_cumulative_draws.csv`. The annual endpoint draws for each history are under their respective scenario directories. Replace the compact archive deliberately if changing analysis versions.
- `provenance.json` records SHA-256 hashes of the input files read at document build time, nothing more. It does not reconstruct historical runtime versions. The latest release dates and censoring indicators cannot be verified from the aggregate archive alone.
- No model refit or policy simulation is part of the document commands. The reviewed source and the active branch differ. Verify the underlying observation definitions, mortality conversions, regimen assumptions and cohort authorisation before using these results to make clinical or programme decisions.
