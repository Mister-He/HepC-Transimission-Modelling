# Hepatitis C elimination among people who have injected drugs in Singapore

The manuscript asks how screening after release affects new infections and deaths from earlier infection when the number of appointments is fixed. The main comparison starts treatment in 2026. The earlier prison start in 2019 is a sensitivity analysis. These are projections for the modelled population.

| Document | Read | Review with comments | Edit source |
|---|---|---|---|
| Research article | [PDF](Manuscript.pdf) | [Word](Manuscript.docx) | [Markdown](Manuscript.md) |
| S1 Supplementary Information | [PDF](Supplementary%20Information.pdf) | [Word](Supplementary%20Information.docx) | [Markdown](Supplementary%20Information.md) |

## What to review

The Word comments identify missing source details and author decisions. Priorities include the prison data permissions, historical treatment coverage, exact contact matrix, age definition for antibody targets, advanced-stage treatment assumptions and unit prices. The source for the Singapore burden describes a majority with an injecting history. A precise national percentage requires further evidence.

The documents are drafts. Author review of the evidence, declarations, ethics, public repository identifier and submission requirements remains open. The older checklist and supporting records under `docs/paper/` relate to a previous version.

## Rebuild

From the repository root, run `python3 docs/result/build.py` with Python 3.9 or later, Pandoc with citeproc, XeLaTeX and a full TeX distribution. The command reads saved aggregate CSV files and figures. It does not require the individual prison records or run calibration or policy projections.

Edit prose in the two Markdown sources. The build replaces table blocks between matching HTML comments and regenerates the two Word documents, the two PDFs and [provenance.json](provenance.json). Keep a separate copy of any Word revisions or comment replies before rebuilding. The Word table of contents can be refreshed in Word. The PDF contents include page numbers.

The provenance record lists source hashes, numeric and cited lines, reference keys, section-level evidence and author queries. It records the inputs to the draft. Changes to model outputs require a fresh review of the narrative numbers, static tables, equations, interpretations and figures. The project bibliography and citation style are in the parent directory. The older command in `scripts/build_paper.py` recreates the superseded documents.
