"""r4_build_status.py -- round-4 reviewer 2. Builds review/rounds/round_004/reviewer2_issue_status.csv from the
round-3 status file, with the round-4 verdict for each item that was not RESOLVED in round 3, plus rows for the
round-3 new issues V2-01..V2-15 and the round-4 new issues V3-01..V3-08. Items RESOLVED in round 3 were re-checked
only where the round-4 diff touched their text or code; none regressed.
Run from the repository root:  python3 -I review/technical_audit/checks/r4_build_status.py
"""
import csv

R3 = "review/rounds/round_003/reviewer2_issue_status.csv"
OUT = "review/rounds/round_004/reviewer2_issue_status.csv"
C = "review/technical_audit/checks/"

# issue_id -> (status_r4, residual_severity, evidence)
U = {
 "ISSUE-0001": ("RESOLVED", "P3", "Cessation refits now run in the reference case: Gamma 6.9/10.0/10.0 vs 12.8 main, RoR 0.90-0.96, direction holds (r4_recompute.log, 0 mismatches). Discussion para 1 now conditional ('13 in the main fit, 6-13' under the named alternatives). Residual: cessation outside prison is unmeasured (stated); cess10/cess20/revised R-hat 1.010-1.013 with short chains (caveat added, long rerun deferred)."),
 "ISSUE-0002": ("RESOLVED", "-", "relapse032/relapse10 run with 2019 history (Table S12 config) and in the reference case: contrast keeps sign, LD gain 1.7 and 0.6, Gamma 9.3 and 5.8, RoR 0.97 and 1.01 (reproduced, r4_recompute.log)."),
 "ISSUE-0004": ("ACCEPTED_LIMITATION", "P3", "Conflict stated; S8.3 now reports modelled/observed ratios (AP in J 0.50, first arrests 2.4) and that the stock enters only jcount; jcount carried into the reference case (5,000 attainment 66.2%). Needs detainee route data."),
 "ISSUE-0005": ("PARTIAL", "P3", "REOPENED explanation, see V3-02: stored proportions equal (13,192,242,364,296,63)/(102,1001,806,754,557,147) to machine precision, i.e. year-end denominators with an earlier extract's numerators; admission-age proportions only approximate (r4_v206_ages.log). SI S1.2 and data/README.md now give a wrong provenance. u20_6 sensitivity unaffected."),
 "ISSUE-0006": ("BLOCKED", "P2", "D+F vs D+F+X mapping needs the survey authors. D+F and X share reported; Discussion says capacity thresholds scale with the estimand. The 5,000/8,000 thresholds in the Abstract and Conclusions inherit this."),
 "ISSUE-0009": ("BLOCKED", "P2", "as ISSUE-0006"),
 "ISSUE-0011": ("ACCEPTED_LIMITATION", "P3", "Back-cast needs pre-2000 entry data; disclosed with direction uncertain. Absolute liver-death level now bracketed by the liver/revised refits (1.5-4.2 averted 2026-2030), so downgraded."),
 "ISSUE-0012": ("RESOLVED", "-", "Abstract/Results/Discussion qualify the main-fit counts: 'about a third fewer' with liver-progression inputs (2.3 vs 3.7 is 38% fewer over 2026-2030, 27.7 vs 38.5 is 28% over 2026-2050); refit range 1.5-4.2 reproduced. See V3-04 for one unscoped sentence."),
 "ISSUE-0017": ("ACCEPTED_LIMITATION", "P3", "Deferred, disclosed; pi refits 0.60/0.85 now also in the reference case."),
 "ISSUE-0023": ("ACCEPTED_LIMITATION", "P3", "No change; disclosed."),
 "ISSUE-0024": ("ACCEPTED_LIMITATION", "P3", "Hazards in liver/revised only (author decision 31 Dec, stated S2.3); both refits now in the reference case."),
 "ISSUE-0025": ("BLOCKED", "P2", "8 [VERIFY] markers in the Manuscript, 5 in the SI (one removed at S3.4). Author-only submission blockers."),
 "ISSUE-0031": ("ACCEPTED_LIMITATION", "P3", "No change; tornado labelled, superseded by PSA/refits."),
 "ISSUE-0035": ("ACCEPTED_LIMITATION", "P3", "No change; price illustrative."),
 "ISSUE-0038": ("RESOLVED", "-", "S7 now says one frontier over all strategies per history/horizon/benefit; infections frontier includes S2000/S5000 F75, as in r3_frontier.log."),
 "ISSUE-0044": ("BLOCKED", "P3", "CI fix unverifiable until pushed (investigator)."),
 "ISSUE-0045": ("DEFERRED", "P3", "No lockfile."),
 "ISSUE-0051": ("ACCEPTED_LIMITATION", "P3", "In revised only; revised now run in the reference case."),
 "ISSUE-0052": ("ACCEPTED_LIMITATION", "P3", "As ISSUE-0051."),
 "ISSUE-0053": ("ACCEPTED_LIMITATION", "P3", "Deferred, stated."),
 "ISSUE-0054": ("ACCEPTED_LIMITATION", "P3", "Deferred, stated."),
 "ISSUE-0055": ("ACCEPTED_LIMITATION", "P3", "Deferred, stated."),
 "ISSUE-0059": ("RESOLVED", "-", "SI S3 discloses seed dependence and that failing draws are rejected."),
 "ISSUE-0067": ("RESOLVED", "-", "SI S4.1 states memoryless sampling and its direction (understates benefit for X when quota < stock)."),
 "ISSUE-0068": ("RESOLVED", "-", "SI S5 costs the launch round: 1,733 x S$25.31 + 577 x S$307 = S$0.22 m, common to every strategy (arithmetic checked)."),
 "ISSUE-0070": ("ACCEPTED_LIMITATION", "P3", "Two discounting rules stated; DA not rerun."),
 "ISSUE-0071": ("ACCEPTED_LIMITATION", "P3", "Overlap disclosed; DA not rerun."),
 "ISSUE-0074": ("RESOLVED", "-", "Results now 'followed the age pattern ... held about half the observed antibody-positive detainees (ratio 0.50, 0.33-0.77)'."),
 "ISSUE-0076": ("RESOLVED", "-", "SI S3.4 [VERIFY] replaced with the source given in Methods."),
 "ISSUE-0079": ("BLOCKED", "P3", "ETT throughput [VERIFY] for the investigator."),
 "ISSUE-0086": ("DEFERRED", "P3", "provenance.json still hashes outputs only."),
 "ISSUE-0088": ("PARTIAL", "P3", "Calibration/MCMC configs fixed (V2-05); scenarios_2026.R still writes no code hash; batch manifests cover it."),
 "ISSUE-0093": ("RESOLVED", "P3", "S4.4 now Delta t, nu_j, g. Nit: w is still used for the partition (x_X, Z_X) in the S4 proof, not only for the injecting share as the letter says."),
 "ISSUE-0094": ("RESOLVED", "-", "setup.R comment on q corrected (code diff)."),
 "ISSUE-0096": ("ACCEPTED_LIMITATION", "P3", "Retired images flagged, not cited."),
 "ISSUE-0097": ("RESOLVED", "-", "SI S4 'Timeline' paragraph added (2015 equilibrium, shared 2016-2025, 2016 check, eligibility by stratum/stage)."),
 "ISSUE-0098": ("DEFERRED", "P3", "Full sourced input table left for submission."),
 "ISSUE-0100": ("RESOLVED", "-", "GOAL.md deliverables describe PSA without refitting and frontier; TOPSIS marked retired."),
 "ISSUE-0103": ("RESOLVED", "P3", "SI S2.1 states the ~2 prior SD displacement (-2.9, -3.3; SD 1.5); re-centring not required given posterior SD 0.27/0.35."),
 "ISSUE-0104": ("RESOLVED", "-", "SI S2.1 states non-reciprocity and row-wise reading."),
 "ISSUE-0106": ("RESOLVED", "-", "SI S2.2 states DC/HCC keep injecting and moving at stratum rates."),
 "ISSUE-0108": ("RESOLVED", "-", "Letter claim corrected (15k+15k vs 20k+40k); SI was already right."),
 "ISSUE-0110": ("DEFERRED", "P3", "Refactor deferred."),
 "ISSUE-0113": ("DEFERRED", "P3", "Hard-coded indices remain."),
 "ISSUE-0114": ("DEFERRED", "P3", "Driver size unchanged."),
 "ISSUE-0121": ("DEFERRED", "P3", "No tail-draw dt study; guard bound now about 50x below its limit on main and option-on draws (r4_bit_identity.log)."),
}
NEW = [
 ("V2-01", "P2", "RESOLVED", "-", "26 runs (11 refits x ref/bg, 2 relapse j2019, PSA ref/bg), every draw valid, REF_CASE_DONE, no FAILED. All reference_case_summary/attainment values reproduced independently, 0 mismatches (r4_recompute.log). Frozen code = fc9e8cf (manifest md5); round-4 sim.cpp bit-identical (r4_bit_identity.log). Headline corrected to 'in the main fit' / '8,000 under every alternative'."),
 ("V2-02", "P2", "RESOLVED", "-", "As ISSUE-0012."),
 ("V2-03", "P3", "RESOLVED", "-", "PSA table pi main value 0.724."),
 ("V2-04", "P3", "RESOLVED", "-", "As ISSUE-0038."),
 ("V2-05", "P3", "RESOLVED", "P3", "Code compares ROOT with git top level (diff). Nits in V3-07."),
 ("V2-06", "P3", "PARTIAL", "P3", "New explanation is wrong: see V3-02 / ISSUE-0005."),
 ("V2-07", "P3", "RESOLVED", "-", "Note to Tables S9-S10 reworded (reviewer 1 text)."),
 ("V2-08", "P3", "RESOLVED", "-", "S8.3/S8.1 call the PPC a consistency check and report the ratios."),
 ("V2-09", "P3", "ACCEPTED_LIMITATION", "P3", "(a) stated; (b) not recomputed but bounded in S8.2 (<= 0.018); (c) stated."),
 ("V2-10", "P3", "RESOLVED", "-", "S8.1 gives 18/10/13% and 8/4/5%, matching r3_cessation_x.log."),
 ("V2-11", "P3", "RESOLVED", "-", "Discussion para 2 attribution widened."),
 ("V2-12", "P3", "RESOLVED", "-", "Letter corrected; SCN-07, STR-09, SI-02 text now present in SI."),
 ("V2-13", "P3", "RESOLVED", "-", "Table S12 note gives draws per row and MCSE bounds."),
 ("V2-14", "P3", "RESOLVED", "-", "Duplicate Discussion sentence removed."),
 ("V2-15", "P3", "RESOLVED", "P3", "Guard sums per-process maxima; outputs bit-identical. Nit in V3-06."),
 ("V3-01", "P3", "NEW", "P3", "SI S8.4 swaps F and X twice: 'transferring ... from X to F reduced the decline in acquisitions' (everywhere else, and in the data, the transfer is F -> X); and 'with pi = 0.85 ... 98-100% with 25% or 50% for X and 51.2% with 75%' (data: S2000_F25 100%, F50 98%, F75 51.2%, so 'for F')."),
 ("V3-02", "P3", "NEW", "P3", "V2-06 answer misattributes the targets: stored proportions are exactly k/n with year-end denominators (13/102, 192/1001, 242/806, 364/754, 296/557, 63/147, error < 5e-16); admission-age grouping gives 15/122 etc., off by up to 0.45 pp. The gap at <20 is 13 vs 6 positives on the same 102 denominator, i.e. an extract/definition difference, not age grouping. Correct SI S1.2 and data/README.md."),
 ("V3-03", "P3", "NEW", "P3", "Results: 'At 5,000 appointments with reassignment the contrasts stayed within 1.5 points at both 95% bounds except where more people resumed injecting' is false for liver (LD upper 2.2), jcount (-1.9, 2.4), disp (1.9) and the PSA (-2.6, 3.1) (reference_case_summary.csv)."),
 ("V3-04", "P3", "NEW", "P3", "Discussion (liver refit): 'the rankings and the shares of projections meeting the benchmarks were unchanged' holds in the Table S12 configuration (S8000_F25 98.2 vs 99.2) but not in the reference case, where the 5,000 minimum falls from 95.0% to 66.8% (liver) and 69.4% (revised). Scope the sentence to its configuration or cite S8.4."),
 ("V3-05", "P3", "NEW", "P3", "Discussion mixes two configurations for Gamma without labels: para 1 uses reference-case values (13 main, 6-13), later paragraphs the no-hospital-care values (13.3; 7.2; 10.3; 7.1) against the same '13'. Label each or use one configuration."),
 ("V3-06", "P3", "NEW", "nit", "RK4 guard: for a compartmental (Metzler, zero column sum) Jacobian, Gershgorin puts eigenvalues in discs centred at -d with radius d, so |lambda| <= 2*max exit; the sufficient real-axis condition is 2*total*dt < 2.785, not total*dt < 2.5. Moot in practice (bound 17-20/yr, total*dt ~0.05)."),
 ("V3-07", "P3", "NEW", "nit", "V2-05 message says 'outside the repository tree' but logs/frozen_* is inside it; and if git is unavailable the NA top level is treated as a frozen copy. Wording/edge case only."),
 ("V3-08", "P3", "NEW", "nit", "'Attainment ... minimum over allocations' is a minimum of six correlated binomial estimates and is biased low; MCSE treats thinned MCMC rows as independent (S8.4 says so). Acceptable as reported; do not read differences of 1-2 MCSE between refits."),
]
rows = list(csv.DictReader(open(R3)))
out = []
for r in rows:
    if r["issue_id"] in U:
        s, sev, ev = U[r["issue_id"]]
    else:
        s, sev, ev = "RESOLVED", "-", "Resolved in round 3; not touched by the round-4 diff, or touched without regression."
    out.append({"issue_id": r["issue_id"], "r1_id": r["r1_id"], "r1_severity": r["r1_severity"], "status_r3": r["status_r3"],
                "status_r4": s, "residual_severity": sev, "evidence": ev})
for iid, sev0, s, sev, ev in NEW:
    out.append({"issue_id": iid, "r1_id": iid, "r1_severity": sev0, "status_r3": "NEW" if iid.startswith("V2") else "",
                "status_r4": s, "residual_severity": sev, "evidence": ev})
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
from collections import Counter
print(len(out), "rows"); print(Counter(o["status_r4"] for o in out))
print("residual P2:", [o["issue_id"] for o in out if o["residual_severity"] == "P2"])
