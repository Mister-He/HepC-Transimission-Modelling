# 08 Uncertainty and sensitivity analysis (reviewer A6)

Scope: how far the reported intervals, the shares of draws meeting the benchmarks and the one-way, coverage, post-SVR and refit analyses support the allocation conclusions. This is a read-only audit. Recomputations are in `review/technical_audit/checks/a6_*.R|py` and their outputs are in the matching `a6_*.out` files.

Files changed since `checks/snapshot_start.txt`:

- `scripts/scenarios_2026.R`: sha256 `b604d…` → `a2f73…`. A concurrent editor added a `--background-care` option (lines 42–48, 152). The saved outputs predate this change.
- All other audited files (`tornado.R`, `cell_values.R`, `decision_analysis.R`, the config, `Manuscript.md` and the SI) match the snapshot hashes.

## 1. What is propagated

| Source of uncertainty | Propagated? | Where |
|---|---|---|
| 13 calibrated parameters (6 contact multipliers, 6 entry multipliers, `c`) | Yes. 2,000 posterior draws, the same rows (seed 20261005) in every history, so contrasts are paired | `scenarios_2026.R:117-136`; verified identical draw ids for main and j2019 (`a6_contrasts.out`) |
| Natural history (progression, μ_DC/HCC, SVR) | No. One-way runs at the posterior mode only | `tornado.R` |
| Post-SVR relative risks ψ, φ | One-way runs on the posterior (ψ_HCC 0.88 and 1.0, φ_CC→HCC 0.5) | `output/scenarios_2026_postsvr/` |
| π (the F/X split at release) | No. Tornado range 0.714–0.734 is the statistical CI only. No refit | `output/tornado/ranges.csv` |
| Prison movement λ2, λ3 | Tornado only | same |
| Prison coverage | Scenario analyses (0, 50, 90%, both histories) | `scenarios_2026_jcov/` |
| Linkage, stages, regimen, inflow, genotype 3 | One-way scenario runs on the posterior | SI Table S12 |
| Population target, injecting share, relapse | Refits with 500 draws each | SI Table S12 |
| Prices | A multiplier of 0.5 or 1.5 on total cost only, which is pure proportional scaling | `scenarios_2026.R` cost_sensitivity loop |
| A probabilistic analysis over fixed inputs | "on a separate branch", not reported | SI S7 |

## 2. Recomputed key results (`a6_contrasts.R`, `a6_sens.R`, `a6_cum.R`)

Every manuscript number checked below reproduces from the saved per-draw files.

- **1,000 appointments, F25 − F75, 2026 history:** acquisitions −18.8 (−25.8 to −13.9), liver deaths +6.4 (3.8–9.4).
- **1,000 appointments, F25 − F75, 2019 history:** acquisitions −5.5 (−11.2 to −3.4), liver deaths +5.3 (3.5–7.2).
- **Γ (2019 contrast minus 2026 contrast):** acquisitions 13.3 (9.3–15.5).
- **Prison coverage under the 2019 history:** acquisitions −8.6 at 90% and −17.9 at 50%.
- **ψ_HCC 0.88:** liver deaths +3.9 (2026) and +3.7 (2019). At ψ_HCC 1.0: +3.6 in both.
- **φ_CC→HCC 0.5:** +5.9 (2026) and +4.8 (2019).
- **Share of draws meeting both benchmarks, 2026 history:** S8000_F25 98.2%, S8000_F50 94.5%, S8000_F75 6.9%, all `_sp` 98.2%, SInf 98.3%.
- **Same shares under ψ 0.88:** S8000_F25 10.4%, SInf 68.3%.
- **Cumulative to 2030, 1,000 appointments:** +135 acquisitions, 6 liver deaths averted, +S$8.5m.
- **Cumulative to 2030, 8,000 appointments:** 32 liver deaths averted, +S$14.7m.
- **Robustness of the sign:** no one-way input, coverage level, post-SVR variant or refit reverses the sign of either allocation contrast. The only exception is prison coverage 0%, where the liver-death contrast is −1.0 (−2.5 to 1.9).

## 3. Issues

### UNC-01 (P1): intervals and benchmark shares are much too narrow because natural history is fixed

- **Evidence status:** Computationally reproduced.
- **Narrow interval:** under SInf the 2030 decline in liver deaths is 73.2% (95% UI 71.9–73.4) in the 2026 history.
- **One input moves it far more:** in the tornado (posterior mode), ψ_HCC alone moves S8000_F25 from 64.3% to 84.6% (`a6_tornado.out`).
- **Benchmark sits inside that range:** the 65% benchmark lies within the tornado range but outside the posterior UI. "98% of projections" therefore reflects the choice of what to propagate, not the evidence.
- **Other sensitive inputs:** φ_CC→HCC and ψ_DC each move the result by 2–3 points.
- **Fragility at the threshold:** in the psi088 run the UI is 63.8–65.5, so the share of draws meeting the benchmark is decided by tenths of a point.
- **What the manuscript says:** it does state that the shares "are not probabilities" (Manuscript.md:73, :127). Yet the abstract and Results still lead with 98% versus 7% (Manuscript.md:12, :111).
- **Minimal fix:** run the existing probabilistic analysis over the fixed natural-history and post-SVR inputs on the main posterior and report it. Report shares of draws only from that run, or drop them in favour of the distance to the benchmark.

### UNC-02 (P1): π, which sets the F/X split, is effectively untested

- **Evidence status:** Confirmed through source inspection.
- **Why it matters:** π = 0.724 defines who is in F and who is in X. The manuscript states the ~70% X share of viraemia "is set by the assumed proportion who stop injecting" (Manuscript.md:85, :117).
- **Tornado range is too narrow:** it varies π only within its statistical CI, 0.714–0.734 (`output/tornado/ranges.csv`). The S1000 acquisition contrast then moves by 0.5 points. The structural error of the proxy (re-imprisonment taken as injecting) is not represented.
- **No refit:** "we did not refit the model with other values of this proportion" (Manuscript.md:123).
- **Partial evidence of sensitivity:** the relapse refits do show the conclusions move. At 0.10/yr the acquisition loss falls from −18.8 to −9.2 points and X's share of viraemia falls to 40%.
- **Minimal fix:** refit with π at, for example, 0.55 and 0.85 (or a π hyperprior), and rerun the S1000/S8000 contrasts.

### UNC-03 (P2): the single-year annual-count endpoint is non-monotone and makes benchmark shares unstable

- **Evidence status:** Computationally reproduced (`a6_psi.out`).
- **The anomaly:** ψ_HCC = 1.0 (no benefit of cure on cancer death) yields a slightly larger 2030 decline in liver deaths than ψ_HCC = 0.88. This holds in every one of the 2,000 paired draws (+0.04 to +0.11 pp).
- **Consequence for the reported shares:** SInf's share of draws meeting both benchmarks rises from 68.3% to 76.2%. S8000_F25 rises from 10.4% to 11.7%.
- **Likely mechanism:** depletion (harvesting). Earlier deaths in 2026–29 lower the count in 2030.
- **Implications:**
  - A single-year annual count rewards depletion.
  - Benchmark shares near a threshold amplify noise-sized differences.
  - The manuscript text ("10%… 68%") rests on this.
- **Minimal fix:** report cumulative or averaged liver deaths alongside the 2030 rate. Report the distance to the threshold, not shares, when the UI straddles it.

### UNC-04 (P2): the tornado is not a coherent sensitivity analysis

- **Evidence status:** Confirmed through source inspection, plus a computational summary.
- **How it is run:** at the Nelder–Mead mode, without refitting (`tornado.R:2-7, 98-104`).
- **Problems:**
  - Changing q, κ, ι1 or natural history without refitting breaks the 2015 calibration. q_low fails to reach equilibrium (`failed_runs.csv`), and the 2015 denominator changes.
  - The ranges are mostly 95% CIs, not plausible structural ranges. Examples: π ±0.01, p_NC_CC ±0.0016.
  - Only the 2026 history is run.
  - Outputs are pass/fail flags per policy (29 flips). The allocation contrast that is the paper's estimand is never summarised.
- **My summary of the contrast at S1000** (`a6_tornado.out`):
  - q dominates the acquisition swing (20.2 pp, not refitted).
  - ψ_HCC dominates the liver-death swing (2.7 pp), followed by q (2.0) and SMR (0.8).
  - There is no sign reversal.
- **Where it is cited:** SI S6 cites the tornado only as "the same pattern".
- **Minimal fix:** either refit for transmission inputs or restrict the tornado to post-calibration inputs. Use plausible ranges. Report the contrast, not pass flags.

### UNC-05 (P3): false precision in shares of draws

- **Evidence status:** Confirmed through source inspection.
- **Main tables:** SI Tables S9 and S10 report "Both (%)" to two decimals (90.20, 0.05). The legend says they are reported to whole percentages because the Monte Carlo SE is up to 1.1 points.
- **Refits:** Table S12 refit rows use 500 draws, where the MCSE is up to 2.2 pp, yet report 99.15 and 97.40.
- **Minimal fix:** round to whole percentages and state the MCSE per number of draws.

### UNC-06 (P3): the headline estimand ignores where the effects fall in time

- **Evidence status:** Computationally reproduced.
- **2030 versus 2050:** the 2030 contrast at 1,000 appointments is 6 liver deaths averted. Through 2050 it is 66 (48–88).
- **Acquisitions grow too:** from 135 to 211 over the same extension.
- **Where it appears:** the long-horizon figures appear only in SI S5.4. The allocation trade-off a planner faces is dominated by the post-2030 years.
- **Minimal fix:** give cumulative 2026–2050 contrasts in the main Results, with discounting stated.

## 4. Essential sensitivity analyses that are missing

1. A probabilistic analysis over natural history, post-SVR relative risks, π and prison rates on the main posterior (UNC-01). It exists on another branch.
2. Refits at alternative π (UNC-02).
3. Background hospital DAA treatment of DC/HCC and of the community from 2018. The flag was added after the snapshot but has not been run (SCN-04 in file 09).
4. Drug price as a non-proportional input. Price does not change rankings within a fixed test capacity, but it does in money mode and for costs (ECO-01).
5. Screening attendance below 100%, as distinct from the linkage multiplier.
6. The two-phase and greedy rules, and money mode, in the reported results (ECO-05).
