# 11 — Technical reproducibility (reviewer A5)

Snapshot `acb4c0c` plus uncommitted changes. Several files in this area changed while I was
reviewing, apparently from the concurrent remediation:
- `Dockerfile`: `FROM rocker/r-ver:4.4.1` → `4.5.1`, with comment lines about `.dockerignore`.
- A new **untracked** `.dockerignore`.
- `run_calibration.R` / `run_mcmc_reference.R` now record `git_dirty_files`.

Findings below are against the snapshot. Each notes its current status.

## What reproduces (verified)

| Claim | Evidence |
|---|---|
| Tests pass locally (R 4.5.1, Rcpp 1.1.0, RcppArmadillo 14.6.3.1, macOS) | `checks/a5_tests.log`: 10/10 files, 276 checks |
| A stored main-run result regenerates from tracked code + tracked fit + tracked posterior | Draw 1, 17 strategies: max rel. diff **4.7e-15** vs `scenario_cumulative_draws.csv` (`checks/a5_reproduce_draw1_vs_stored.csv`) |
| Results do not depend on core count | No RNG inside `evaluate_draw`. The draw sample comes from `set.seed(20261005)`; MCMC chains use `set.seed(SEED+1000+i)` with `mc.set.seed = FALSE` (`run_mcmc_reference.R:92-93`, `mcmc.R:31`) |
| `docs/result/provenance.json` matches the files on disk | `checks/a5_provenance_check.py`: **50/50 sha256 match**, 0 missing. 8 of the 50 listed files are untracked (`output/scenarios_2026_jcov/j2019_j0{50,90}/…`, `output/scenarios_2026_postsvr/*/…`) |
| The stored fit matches the current `setup.R` + `sim.cpp` | `check_fit_current()` passes (test suite). The posterior's recorded `setup_md5` `42230e0a…` equals the current `setup.R` |
| Outputs vs code modification times | Scenario outputs date from 24 Dec 09:38. `sim.cpp` was modified on 30 Dec 22:13 (uncommitted: background-care option and `alpha_DC` guard) and `scenarios_2026.R` on 30 Dec 22:13. Both changes are bit-neutral on the main path (reproduction above). The newer sensitivity runs (`_postsvr`, `_jcov/j2019_*`, 30 Dec) post-date HEAD and are untracked |

## Issues

### REP-01 (P1 at snapshot; remediation in progress, uncommitted) — The Docker image would contain the confidential prison records
Snapshot `Dockerfile`:
```dockerfile
WORKDIR /workspace
COPY . .
```
At the snapshot there was no `.dockerignore`. `data/sps.csv` (individual SPS records, 4.0 MB) and
`output/cleaned_data.rds` are both present in the working tree (git-ignored but on disk), so
`docker build .` copies them into an image layer. Any pushed or shared image would then distribute
record-level data. `docker-compose.yml` also mounts the whole repo, which is acceptable because it
stays local.

Current state: an untracked `.dockerignore` now excludes `data/sps.csv`, `output/cleaned_data.rds`,
`logs/`, `.git/`, `.claude/` and `*.zip`. It is **not committed**, so a fresh clone still lacks it.

Minimal correction: commit `.dockerignore`. Safer still, replace `COPY . .` with explicit
`COPY scripts/ tests/ data/calibration_targets.json data/scenario_policy_config.json … ./`, an
allow-list that cannot leak a newly added restricted file.

Verification:
```sh
docker build -t t . && docker run --rm t ls data output | grep -E 'sps|cleaned'   # expect nothing
```
I did not run a build (no Docker builds permitted). Evidence status: Confirmed through source
inspection. No reanalysis needed.

### REP-02 (P2, Empirically verified) — CI has failed on every push since at least 19 Dec 2026
`gh run list` shows the last 6 runs on `review/liver-deaths-recalibration` and `psa/seeds-100` all
ended in `failure`. The latest, run 52711069173 for HEAD `acb4c0c`, shows:
```
download of package 'jsonlite' failed ...
Error in read_targets(...): Package jsonlite is required to read calibration_targets.json
##[error]Error: 4 test file(s) failed.
```
Run 51024913059 shows a Python `SyntaxError: f-string: unterminated string`.

The install step (`.github/workflows/ci.yml:47-52`, `install.packages(..., quiet = TRUE)`) does not
fail when a download fails. Tests then fail later, so the cause looks like a test failure. No commit
in this period has been verified by CI. The code itself passes locally (`a5_tests.log`).

Minimal correction: use `r-lib/actions/setup-r-dependencies@v2`, or add
`stopifnot(all(sapply(pkgs, requireNamespace, quietly = TRUE)))` after the install. Re-run CI. No
reanalysis.

### REP-03 (P2, Confirmed through source inspection) — Computational environment not pinned
- No `renv.lock` or package-version manifest. `MANUAL.md:132-137` says "R (4.4 or later)" and installs current CRAN.
- CI uses R **4.4.1** (`ci.yml:37`). The calibrations and MCMC recorded R **4.5.1** (`mcmc_run_config.json:r_version`). The Dockerfile was 4.4.1 at the snapshot and is 4.5.1 now.
- `requirements.txt` pins only matplotlib and pillow; pandas and scipy are unpinned.
- `scripts/figures.py` needs the `scientific-visualization` skill files from `~/.claude/skills/…`, outside the repo and unversioned (`MANUAL.md` §4). The manuscript figures therefore cannot be rebuilt from the repository alone.
- No run records package versions: `run_config.json` / `mcmc_run_config.json` record R, git sha and md5s, but not Rcpp or RcppArmadillo versions.

The model uses fixed-step RK4 with no library numerics, so version drift is unlikely to change
numbers beyond about 1e-12. The figure stack is the real risk.

Minimal correction:
- Add `sessionInfo()`-derived package versions to the run configs. One line: `pkgs = sapply(c("Rcpp","RcppArmadillo","jsonlite"), function(p) as.character(packageVersion(p)))`.
- Pin all of `requirements.txt`.
- Vendor the figure style file the skill provides, or record its hash.
- Align CI to 4.5.1.

### REP-04 (P2, Confirmed through source inspection) — The orchestration that produced the results is not tracked
- `output/README.md` names `logs/dfx11000_20261223.sh` (all main and variant runs), `logs/adv_review_20261230.sh` and `logs/adv_refits_20261230.sh` as the producers of the reported outputs.
- `.gitignore:27` ignores `logs/`, so none of these scripts is in the repository.
- The per-draw cumulative outputs (`scenario_cumulative_draws.csv`, 785 MB for the main run) are ignored (`.gitignore`), yet `scripts/decision_analysis.R` reads them.

From a clean clone, therefore:
- the exact flags of each sensitivity run must be reconstructed from `draw_validity.txt` and the READMEs;
- the decision-analysis tables can be regenerated only by re-running every scenario batch. That is many CPU-hours: about 5 s per draw for the 17 original strategies at 2,000 draws, and much more for all families.

Minimal correction: track the batch `.sh` files. One `git add -f logs/*.sh`, or move them to
`scripts/batch/`. Alternatively write the exact command line into each run's `draw_validity.txt`
(`commandArgs()`), which is KISS. Optionally archive the per-draw CSVs (Zenodo/OSF) with their
sha256 in `provenance.json`.

### REP-05 (P3, Computationally reproduced) — The posterior's code hash is recorded but never compared
`output/calibration/mcmc_reference/mcmc_run_config.json` records `sim_cpp_md5 = d8ba6580…` (= HEAD).
The current `sim.cpp` md5 is `bb9f06f6…` (uncommitted edits), and `git_sha` `07c66bd` is not HEAD.
`scenarios_2026.R:89` checks the Nelder–Mead fit (`check_fit_current`) but does not check that the
posterior was sampled under the current model. I showed by reproduction that today's edit is
bit-neutral on the main path, but nothing in the code enforces that.

Minimal correction: in `scenarios_2026.R`, after reading `mcmc_run_config.json` (already read at
`:111-114` for the variant), warn when `sim_cpp_md5`/`setup_md5` differ from the current files.
`check_fit_current` already guards the model contract, so a warning is enough.

### REP-06 (P3, Confirmed through source inspection) — Generator and source are the same file; provenance covers inputs only
`docs/result/build.py:51,93` writes filled-in numbers back into `docs/result/Manuscript.md` and
`Supplementary Information.md` with `path.write_text(s)`. `review.py:130-134` overwrites
`results-ledger.tsv` and `provenance.json`. Hand edits and generated numbers therefore live in the
same tracked file, so a diff cannot separate them. `provenance.json` hashes 50 result files but no
code. During the review an untracked temporary directory `docs/result/tmpiayx8xbj/` appeared,
presumably from a concurrent `build.py` run.

Minimal correction: add the sha256 of `scripts/model/sim.cpp`, `setup.R` and `scenarios_2026.R` to
`provenance.json`, and track or record the 8 untracked provenance files. Keep the in-place build
(YAGNI), but run it only from a clean tree.

### REP-07 (P3, Confirmed through source inspection) — MANUAL run instructions out of date
- `MANUAL.md:161-164` says "9 test files; a few minutes" and "All 9 test file(s) passed". There are now 10 files (`tests/unit/test_allocation.R`, **untracked**), and the suite runs in 9 s.
- R "4.4 or later" (see REP-03).
- The Docker run command in MANUAL §4 did not mention the confidentiality exclusion (REP-01).

Minimal correction: update these lines and commit `test_allocation.R`.

## Reproduction recipe (verified pieces)
```sh
Rscript scripts/run_tests.R --scope all                                   # 9 s, 276 checks
Rscript review/technical_audit/checks/a5_dt_convergence.R 1 365           # ~40 s; reproduces draw 1 of the main run to 4.7e-15
python3 -I review/technical_audit/checks/a5_provenance_check.py           # 50/50 hashes
```
