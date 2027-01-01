"""r5_build_status.py -- round-5 reviewer 2. Builds review/rounds/round_005/reviewer2_issue_status.csv from the
round-4 file: updates the items the round-5 revision answered (V3-01..V3-08, V2-06 / ISSUE-0005) and adds the
round-5 nits V4-01..V4-04. Other rows are carried over unchanged (no text or code of theirs changed in
baf7bf7..9e48371 except as listed). Run from the repository root:  python3 -I review/technical_audit/checks/r5_build_status.py
"""
import csv
from collections import Counter
R4 = "review/rounds/round_004/reviewer2_issue_status.csv"
OUT = "review/rounds/round_005/reviewer2_issue_status.csv"
U = {
 "ISSUE-0005": ("RESOLVED", "-", "SI S1.2 and data/README.md now state year-end-age denominators with an earlier extract's numerators (13/102 ... 63/147, sum 1,170; current 6..65, sum 1,165), matching r4_v206_ages.log."),
 "V2-06": ("RESOLVED", "-", "As ISSUE-0005."),
 "V3-01": ("RESOLVED", "-", "S8.4 now 'from F to X' and '25% or 50% for F'; matches reference_case_attainment.csv (S2000 F25 100, F50 98.0, F75 51.2 for pi085)."),
 "V3-02": ("RESOLVED", "-", "As ISSUE-0005."),
 "V3-03": ("RESOLVED", "nit", "Results and S8.4 now list the six refits (relapse032, relapse10, pi085, jcount, liver, disp) plus the PSA whose bounds exceed 1.5, max -7.2 / 4.0; the five within (cess10, cess20, pi060, cprior, revised) and medians >0.5 only in the resumption refits and jcount LD 0.9: all checked against reference_case_summary.csv. Label nit in V4-01."),
 "V3-04": ("RESOLVED", "-", "Discussion scoped 'without hospital care ... (Table S12)' and adds 66.8% vs 95.0% in the reference case (S8.4) - both verified."),
 "V3-05": ("RESOLVED", "-", "Discussion labels both configurations: 13.3/12.8, 7.2/7.0, 10.3/10.0, 7.1/6.9, Gamma 7.2-12.9 vs 7.0-12.4, RoR 0.90-1.01 for the other refits; S8 preamble separates S8.1-S8.3 from S8.4. All values verified against refit_summary.csv and reference_case_summary.csv."),
 "V3-06": ("RESOLVED", "-", "Criterion kept, comment now calls it a heuristic and states the sufficient condition; checked draws meet 2*total*dt <= 0.11. Diff is comment-only (no non-comment line changed)."),
 "V3-07": ("RESOLVED", "nit", "git_provenance() tested (r5_git_provenance.log): repo root -> git status; logs/frozen_* -> 'frozen copy, not the repository top level'; non-repository and git off PATH -> 'git unavailable'. Residual nit V4-04."),
 "V3-08": ("RESOLVED", "-", "S8.4 states the downward bias of the minimum and the independence assumption of the MCSE."),
}
NEW = [
 ("V4-01", "nit", "NEW", "nit", "Refit labels differ between places: Results 'weaker-data refit' / S8.4 'refit with weaker data' vs the S8.1 heading 'Weaker observation model (disp)'; Results 'liver-progression refit' vs S8.4 'liver-hazard refit'. Use the S8.1 names."),
 ("V4-02", "nit", "NEW", "nit", "Abstract: 'about a third fewer deaths with alternative liver-progression inputs' now follows the 2026-2050 figures only, where the reduction is 28% (liver) to 31% (revised); over 2026-2030 it is 38%. Acceptable as 'about'; 'a quarter to a third' would be exact."),
 ("V4-03", "nit", "NEW", "nit", "Abstract: 'by about 2 points where more people resumed injecting' - the acquisition medians are 2.0-3.3 (S8.4); 'about 2-3 points'."),
 ("V4-04", "nit", "NEW", "nit", "run_calibration.R still sets git_sha with system('git rev-parse HEAD', intern = TRUE) in the working directory and without tryCatch, so without git the run stops before git_provenance() can report 'git unavailable' (run_mcmc_reference.R wraps it). Pre-existing; wrap it as in run_mcmc_reference.R."),
]
rows = list(csv.DictReader(open(R4)))
out = []
for r in rows:
    s, sev, ev = U.get(r["issue_id"], (r["status_r4"], r["residual_severity"], "Carried from round 4: " + r["evidence"]))
    if r["status_r4"] == "NEW" and r["issue_id"] not in U:
        s = "NEW"
    out.append({"issue_id": r["issue_id"], "r1_id": r["r1_id"], "r1_severity": r["r1_severity"], "status_r4": r["status_r4"],
                "status_r5": s, "residual_severity": sev, "evidence": ev})
for iid, sev0, s, sev, ev in NEW:
    out.append({"issue_id": iid, "r1_id": iid, "r1_severity": sev0, "status_r4": "", "status_r5": s, "residual_severity": sev, "evidence": ev})
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print(len(out), "rows", Counter(o["status_r5"] for o in out))
print("residual P2:", [o["issue_id"] for o in out if o["residual_severity"] == "P2"])
print("PARTIAL:", [o["issue_id"] for o in out if o["status_r5"] == "PARTIAL"])
