# docs/

Specifications, methods notes and manuscript material. Source unless marked generated.

| Item | What it is | Status |
|---|---|---|
| `AGENTS.md` | Model contract and calibration rules for agents | source |
| `structured_prompt.md` | Task specification of the 22 Dec 2026 redesign (targets, relapse, policy families, decision analysis), with the 23 Dec main-design changes and the 30–31 Dec review variants noted | source |
| `critical_review.md` | Adversarial review of the 29 Dec 2026 manuscript, model and code (30 Dec 2026), with prioritised actions | source |
| `../.claude/worktrees/adversarial-review/review/adversarial_review.md` | Second, fuller adversarial review (30 Dec 2026, P1–P3 register); reconciled with `critical_review.md`. Both are addressed in the drafts and in TODO.md | source |
| `equations.tex` | Former model equations, likelihood and screening allocation. **Superseded** (banner added 31 Dec 2026, with the list of known differences): ψ on all-cause DC/HCC mortality and on `t`, one SMR, Cambodian shares, 3,470 main target, n = 105, no force-of-infection definition, no ageing operator, no cessation. Current equations: SI S2.4 and `scripts/model/sim.cpp` | source (stale, historical) |
| `summary_methods.md`, `summary_assumptions.md` | Short methods and assumptions summaries | source |
| `summary_results.md` | Results summary of the last production run | source, written from `output/`; stale until the redesign batch is rerun |
| `limitations_assumptions.md` | Assumptions and limitations with their manuscript locations | source |
| `assumption_justification.md` | Every parameter and assumption: value, source setting, why it transfers to Singapore, verdict, uncertainty coverage (23 Dec 2026) | source |
| `instructions.md` | Working instructions for review and refactor passes | source |
| `references.bib`, `plos.csl` | Bibliography and citation style for the manuscript build | source |
| `S1_Checklist.docx` | Reporting checklist | source |
| `2026-09-18.pptx`, `2026-10-02.pptx` | Meeting slides | source |
| `HepC_Modelling.zip` | Archive supplied by the user (untracked) | input |
| `result/` | Built manuscript, SI and review material; see `result/README.md` | generated (`result/build.py`) |
