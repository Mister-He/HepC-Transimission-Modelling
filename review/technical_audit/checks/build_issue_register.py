"""Merge the reviewer issue lists (checks/issues_*.psv) into ../issue_register.csv.

Adds the root-cause group, the lead reviewer's severity (where it differs from the pass that
raised the issue) and the issue each duplicate was folded into. Run from anywhere:
    python3 -I review/technical_audit/checks/build_issue_register.py
"""
import csv
import glob
import os

HERE = os.path.dirname(os.path.abspath(__file__))

GROUPS = {
    "G01": ("Exit from injecting runs only through prison; X defined from a re-arrest proxy",
            "STR-02 STR-01 UNC-02 PAR-04 DAT-06 STR-12 SCN-05 MS-06 PAR-05"),
    "G02": ("Calibration data do not measure the model quantities they are fitted to (prison)",
            "DAT-01 CAL-01 DAT-02 IDN-03 DAT-07 CAL-04 CAL-05"),
    "G03": ("Population scale: survey estimand, target mapping and first-arrest proxy conflict",
            "STR-03 DAT-03 CAL-02 DAT-04 IDN-02 IDN-05 DAT-05 MS-12"),
    "G04": ("Baseline: 150-year constant-entry untreated equilibrium and a no-care comparator",
            "STR-05 CAL-03 DAT-11 SCN-04 ECO-08 MAT-12"),
    "G05": ("Liver natural history and post-cure effects mis-parameterised",
            "MAT-08 PAR-01 PAR-02 PAR-03 MAT-06 MAT-07 STR-06 SI-04 MS-05 PAR-09 PAR-08 MS-08"),
    "G06": ("Uncertainty limited to 13 calibrated parameters; prior-determined parameters move results",
            "UNC-01 CAL-07 UNC-04 UNC-03 IDN-01 CAL-08 ECO-04 UNC-05 MS-11 CAL-12 IDN-04"),
    "G07": ("Optimistic intervention mechanics (pooled caps, attendance, identifiable X)",
            "STR-07 MS-07 SCN-06 SCN-07 SCN-01 XA-05 SCN-12 SCN-08"),
    "G08": ("Pre-specified analyses unreported; decision analysis and costing defects",
            "ECO-05 XA-10 ECO-03 ECO-02 ECO-06 ECO-01 DAT-08 MS-18 ECO-07 COD-07 SI-05"),
    "G09": ("Labelling, attribution and presentation of contrasts",
            "XA-01 SCN-02 XA-03 XA-02 SCN-03 SCN-11 UNC-06 MS-09 MS-10 MS-13 MS-14 MS-15 MS-16 MS-17 MS-19 XA-04 XA-06 SCN-10"),
    "G10": ("Provenance, confidentiality and reproducibility",
            "REP-01 REP-02 REP-03 REP-04 REP-05 REP-06 REP-07 XA-07 XA-08 XA-12"),
    "G11": ("Stale or inconsistent reference documents and notation",
            "MAT-01 MAT-02 MAT-03 MAT-04 MAT-05 MAT-09 MAT-15 XA-09 XA-13 SCN-09 DAT-10 CAL-11 SI-02 SI-03 SI-13 SI-16"),
    "G12": ("Age structure and background mortality",
            "STR-04 PAR-06 COD-05 DAT-09"),
    "G13": ("Mixing structure and contact prior",
            "STR-08 STR-09 PAR-07 STR-10 STR-11"),
    "G14": ("Convergence and model-checking diagnostics",
            "CAL-09 XA-11 CAL-10 CAL-06"),
    "G15": ("Numerics and code hygiene (no effect on reported numbers)",
            "NUM-01 NUM-02 NUM-03 COD-01 COD-02 COD-03 COD-04 COD-06 MAT-10 MAT-11 MAT-13 MAT-14"),
}

# Duplicates folded into the issue named on the right (same finding raised by two passes).
DUPLICATE_OF = {
    "PAR-01": "MAT-08", "SCN-02": "XA-01", "XA-05": "SCN-01", "CAL-07": "UNC-01",
    "XA-11": "CAL-09", "DAT-07": "CAL-04", "DAT-08": "ECO-01", "MS-07": "STR-07",
    "COD-05": "STR-04", "COD-07": "ECO-07", "MS-11": "UNC-05", "XA-10": "ECO-05",
    "CAL-01": "DAT-01", "DAT-11": "STR-05", "CAL-03": "STR-05", "CAL-02": "STR-03",
    "PAR-03": "MAT-06", "SI-04": "MAT-07", "SI-13": "MAT-05", "PAR-04": "UNC-02",
}

# Lead severity where it differs from the raising pass (reason in 00_executive_technical_verdict.md).
LEAD_SEVERITY = {
    "STR-02": "P0 (conditional)",   # with STR-01/UNC-02 the prison-history finding is built in
    "PAR-03": "P2", "MAT-06": "P2",  # two passes disagree on size; -23% hazard on HCC death is not negligible
    "REP-01": "P1",                  # confidentiality, regardless of results
    "MS-05": "P2",
}

rows = []
for path in sorted(glob.glob(os.path.join(HERE, "issues_*.psv"))):
    with open(path, encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="|")
        rows.extend(reader)

group_of = {}
for gid, (_, ids) in GROUPS.items():
    for i in ids.split():
        group_of[i] = gid

seen = set()
out = []
for r in rows:
    iid = r["ID"].strip()
    if iid in seen:
        continue
    seen.add(iid)
    gid = group_of.get(iid, "")
    if not gid:
        raise SystemExit(f"unassigned issue {iid}")
    out.append({
        "ID": iid,
        "Group": gid,
        "Group root cause": GROUPS[gid][0],
        "Severity (raised)": r["Severity"],
        "Severity (lead)": LEAD_SEVERITY.get(iid, r["Severity"]),
        "Duplicate of": DUPLICATE_OF.get(iid, ""),
        "Evidence status": r["Evidence status"],
        "Category": r["Category"],
        "Location": r["Location"],
        "Problem": r["Problem"],
        "Scientific consequence": r["Scientific consequence"],
        "Direction of bias": r["Direction of bias"],
        "Minimal correction": r["Minimal correction"],
        "Evidence (check or source)": r["Verification"],
        "Recalibration required": r["Recalibration required"],
        "Reanalysis required": r["Reanalysis required"],
        "Effort": r["Effort"],
    })

missing = sorted(set(group_of) - seen)
if missing:
    raise SystemExit(f"grouped but not raised: {missing}")

order = {"P0": 0, "P1": 1, "P2": 2, "P3": 3}
out.sort(key=lambda d: (order.get(d["Severity (lead)"][:2], 9), d["Group"], d["ID"]))
dest = os.path.join(HERE, "..", "issue_register.csv")
with open(dest, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

from collections import Counter
print(len(out), "issues;", sum(1 for d in out if not d["Duplicate of"]), "after folding duplicates")
print(Counter(d["Severity (lead)"][:2] for d in out if not d["Duplicate of"]))
