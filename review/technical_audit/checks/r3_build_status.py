"""r3_build_status.py -- round-3 reviewer 2. Writes review/rounds/round_003/reviewer2_issue_status.csv: one row per
distinct round-1 issue (121), with ISSUE-nnnn, round-3 status, residual severity and evidence. P0-P2 statuses are the
lead reviewer's (below); P3 rows come from checks/r3_p3_status.csv (helper pass, spot-checked), with lead overrides.
Run: python3 -I review/technical_audit/checks/r3_build_status.py"""
import csv, json
ROOT = "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
A = ROOT + "/review/technical_audit/checks/"
reg = [r for r in csv.DictReader(open(ROOT + "/review/technical_audit/issue_register.csv")) if not r["Duplicate of"]]
iid = {}
for x in json.load(open(ROOT + "/review/issue_registry.json"))["issues"]:
    for c in x["original_comments"]:
        if c["reviewer"] == "reviewer2": iid[c["comment_id"]] = x["issue_id"]
S = "RESOLVED"; P = "PARTIAL"; U = "UNRESOLVED"
lead = {  # ID: (status, residual severity, evidence)
 "STR-02": (P, "P2", "cessation_rate in sim.cpp; refits cess10/cess20/revised converged; Gamma 7.1/10.3/10.1 vs 13.3 reproduced (r3_recompute.log); S8.1 and Discussion state the condition. Residual: refits never run in the new reference case (V2-01); Discussion lead still says 'about 13 points' unconditionally"),
 "STR-01": (P, "P2", "X-as-proxy stated (MS Methods); relapse refits in Table S12 but 2026 history only, not 2019 or reference case (refit_summary draws_2019 empty) -> V2-01"),
 "UNC-02": (S, "-", "pi060/pi085 refits with lambda3 profiled at fixed pi (rearrest_profile_pi.csv), main chain length, R-hat 1.004; both histories; Gamma 7.2/12.9 reproduced; text says size not direction holds"),
 "DAT-01": (P, "P2", "jcount refit: AP J 787 < 1,165, community 13,578; conflict stated as finding (S8.1, Discussion). Not resolvable without route data; PPC omits the prison-stock term"),
 "DAT-02": (P, "P3", "u20_6/revised use 6/102; other numerators not rebuilt. output/prison_2015_counts.csv gives <20 positive 15 / screened 122 (admission-age grouping?), close to stored 12.7%: the age definition, not extract vintage, may explain the gap -> V2-06"),
 "DAT-03": (P, "P2", "D+F 1,675 and X 84% reported (Table S7); D+F=11,000 mapping not rerun (justified as retired design, S3.4); capacity thresholds (5,000) still scale with this unverified estimand; survey authors not contacted"),
 "DAT-04": (S, "P3", "262 vs 108 reported as a finding (MS Methods para 'The negative binomial term...', Discussion, Abstract limitation). Structural cause (STR-05) open"),
 "IDN-02": (S, "-", "disp refit: community 11,092, contrasts within 1 pt, attainment within 2 pp (refit_summary)"),
 "STR-03": (P, "P2", "as DAT-03"),
 "SCN-04": (S, "P3", "hospital care 50%/yr from 2018 now in the reference case (bgcare/p050_j2019 reproduces abstract 5.2/3.2 and is bit-identical to the hashed rerun audit/bgcare_p050_j2019); courses counted (345, S$11.0 m). Rate is assumed; attainment 77-100% across 25-75%"),
 "STR-05": (U, "P2", "deferred; disclosed in Methods/Discussion with direction uncertain"),
 "MAT-08": (P, "P2", "liver refit (16.5 vs 41.1 liver deaths 2015) reported; main fit kept. Abstract still quotes main-fit absolute liver deaths (3.7, 39, 400->361) that the authors' own refit implies are ~2.5x too high -> V2-02"),
 "IDN-01": (S, "-", "cprior refit: c 3.23, SD(log c) 1.012, Gamma 14.5 (verified from mcmc_draws); SI states c prior-determined"),
 "UNC-01": (S, "P3", "PSA over fixed inputs, 1,000 draws x 2 histories, all valid; 25.9% / 88% / Spearman -0.91, -0.62 verified (run_summary, psa_input_rank_correlation). Residuals: pi drawn without conditional lambda3 (stated); uncalibrated combinations; stress configuration only (V2-01); one-sided uniform ranges at the main value shift the centre"),
 "XA-04": (S, "-", "Table S13 populated"),
 "REP-01": (S, "-", ".dockerignore allow-list committed; only aggregate rds/csv left in output/ (Stan fits hold summaries and draws only)"),
 "DAT-06": (U, "P3", "deferred; disclosed; pi range brackets"),
 "MS-06": (S, "-", "Conclusions quantify"),
 "SCN-05": (S, "P3", "50/90% runs in Table S13 and Results; uptake still [VERIFY]"),
 "CAL-04": (S, "-", "disp refit"),
 "CAL-05": (S, "-", "disclosed; share variants bracket"),
 "IDN-03": (S, "-", "contact ratio <20/30-39: 136 main, 67 u20_6, 87 revised (verified)"),
 "DAT-05": (P, "P3", "disclosed; share variants refitted; no route data"),
 "MAT-06": (P, "P3", "hazards in liver/revised refits only; SI states probabilities in main"),
 "MS-05": (P, "P2", "psidc1 run done (71.0%, 6.0 pt verified). 13 [VERIFY] markers (ethics, funding, Park 2025 overlap, uptake) remain: submission blockers, author-only"),
 "PAR-02": (S, "-", "dropped in liver/revised; PSA 1-1.93; Methods states 0.119 is above cohort estimates"),
 "STR-06": (S, "-", "onset-equivalent rate in liver refit; stated"),
 "CAL-08": (S, "P3", "c prior tested; contact-prior centre not (PAR-07)"),
 "ECO-04": (S, "-", "S7: tie within MCSE, not a recommendation"),
 "UNC-03": (S, "-", "contrast_cumulative.csv, distance_to_threshold.csv; cumulative deaths in Results/Abstract"),
 "UNC-04": (P, "P3", "tornado kept, labelled; superseded by PSA/refits"),
 "SCN-01": (S, "-", "text corrected (12.2 -> 8.1)"),
 "SCN-06": (S, "-", "attend070: 4.2 pt, 95%, S$50.8 vs 54.5 m verified (run_summary)"),
 "STR-07": (S, "-", "screened run: starts <1%, contrasts <=0.1 pt (run_summary)"),
 "ECO-01": (P, "P3", "PSA price 25-100% of list; 'illustrative'; no net price"),
 "ECO-02": (S, "-", "budget impact labelling"),
 "ECO-03": (S, "-", "independent recomputation agrees in 77/80 history x horizon x benefit groups; 3 quaye3470 groups differ only through the relative vs absolute tie tolerance (r3_frontier.log)"),
 "ECO-05": (P, "P3", "frontier reported in S7 and justified; main text silent; S7 sentence 'static allocations dominated in every pool' is false for infections averted (S2000_F75, S5000_F75 on the frontier) -> V2-04"),
 "SCN-03": (S, "-", "39% vs 37%, ratio of ratios 0.94 in Abstract/S8.3"),
 "SCN-10": (S, "-", "Table S13 and R rows exist"),
 "XA-01": (S, "-", "MS Results: identical in >95% (max 1.7 pt); F25-without vs F75-with described correctly"),
 "XA-02": (S, "P3", "note corrected; SI says 'unchanged at 600-2,000' then 'changes <1% at 1,000' (wording clash) -> V2-07"),
 "XA-03": (S, "-", "Abstract names reference case and 2026 stress test"),
 "REP-02": (P, "P3", "ci.yml fixed locally, but fc9e8cf is not pushed; last CI run (acb4c0c, 30 Dec) failed; fix unverified on CI"),
 "REP-03": (P, "P3", "R 4.5.1 aligned, versions printed; no lockfile (deferred)"),
 "REP-04": (S, "-", "logs/*.sh tracked; run configs record code_md5 + command_args (tracked). Frozen MANIFESTs are local (logs/ ignored) but code_md5 suffices"),
 "XA-07": (S, "P3", "refit code_md5 match fc9e8cf except preprocess.R, rearrest_rate.stan (not used by refits) and calibration_targets.json (only pi-variant edits, both rerun) (r3_provenance.log). git_dirty_files is [] for frozen runs -> V2-05"),
 "MAT-01": (S, "-", "equations.tex superseded banner listing differences"),
 "MAT-02": (S, "-", "as MAT-01"),
 "MAT-03": (S, "-", "docs/AGENTS.md states D+F+X = 11,000, D+F retired"),
 "PAR-06": (P, "P3", "75+ mortality in revised only"),
 "STR-04": (P, "P3", "band ageing in revised only; effects not separable from cessation/liver in that refit (stated)"),
 "STR-08": (U, "P3", "deferred; stated"),
}
p3 = {r["ID"]: r for r in csv.DictReader(open(A + "r3_p3_status.csv"))}
p3_override = {"CAL-09": (P, "P3", "R-hat up to 1.015 disclosed (SI S3.3); S8 refits use 15k+15k evals vs main 20k+40k, correctly stated in SI; the letter's 'same chain length' is wrong. Chain-to-chain medians agree to <0.1 posterior SD (checked)")}
out = []
for r in reg:
    i = r["ID"]
    if i in lead: st, res, ev = lead[i]
    elif i in p3_override: st, res, ev = p3_override[i]
    elif i in p3: st = p3[i]["status"]; res = "-" if st == "RESOLVED" else "P3"; ev = p3[i]["evidence"]
    else: raise SystemExit("missing " + i)
    out.append({"issue_id": iid.get(i, ""), "r1_id": i, "r1_severity": r["Severity (lead)"], "status_r3": st,
                "residual_severity": res, "evidence": ev})
w = csv.DictWriter(open(ROOT + "/review/rounds/round_003/reviewer2_issue_status.csv", "w", newline=""), fieldnames=list(out[0]))
w.writeheader(); w.writerows(out)
from collections import Counter
print(len(out), Counter(o["status_r3"] for o in out), Counter(o["residual_severity"] for o in out))
print("P0-P2 by status:", Counter(o["status_r3"] for o in out if not o["r1_severity"].startswith("P3")))
