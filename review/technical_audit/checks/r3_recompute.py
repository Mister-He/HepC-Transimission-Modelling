"""r3_recompute.py -- round-3 reviewer 2. Independent recomputation (pure Python, no data.table) of the
refit headline numbers in output/scenarios_2026_audit/refit_summary.csv from the saved per-draw scenario
endpoints: prison-only reductions, S1000 F25-F75 contrasts, S8000_F25 joint attainment, and Gamma (2019
minus 2026 history, paired by seed+draw). Also reports pairing coverage and draw validity.
Run from the repository root:  python3 -I review/technical_audit/checks/r3_recompute.py
"""
import csv, os, statistics as st

ROOT = "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
O = os.path.join(ROOT, "output")


def q(v):
    v = sorted(v)
    n = len(v)
    def qt(p):  # R type 7
        h = (n - 1) * p
        lo = int(h)
        return v[lo] + (h - lo) * (v[min(lo + 1, n - 1)] - v[lo])
    return (st.median(v), qt(0.025), qt(0.975))


def load(s):
    f = os.path.join(O, "scenarios_2026" + s, "scenario_2030_draws.csv")
    if not os.path.exists(f):
        return None
    d = {}
    for r in csv.DictReader(open(f)):
        d.setdefault((r["seed"], r["draw"]), {})[r["scenario_id"]] = r
    return d


def contrast(d, col, a="S1000_F25", b="S1000_F75"):
    return {k: 100 * (float(v[a][col]) - float(v[b][col])) for k, v in d.items() if a in v and b in v}


summ = {r["variant"]: r for r in csv.DictReader(open(os.path.join(O, "scenarios_2026_audit", "refit_summary.csv")))}
fmt = lambda t: "%.1f (%.1f to %.1f)" % t
print("%-9s %5s %5s %6s | %-22s %-22s | %-22s | %-22s | %s" % ("variant", "n26", "n19", "paired", "acq 2026", "acq 2019", "Gamma acq (recomp)", "Gamma acq (file)", "S8000F25 2026/2019 recomputed vs file"))
for v in ["main", "pi060", "pi085", "cess10", "cess20", "liver", "cprior", "revised", "jcount", "disp"]:
    s = "" if v == "main" else "_" + v
    d26 = load(s)
    d19 = load(s + "_j2019")
    if d26 is None or d19 is None:
        print(v, "missing")
        continue
    c26 = contrast(d26, "incidence_reduction")
    c19 = contrast(d19, "incidence_reduction")
    keys = sorted(set(c26) & set(c19))
    g = [c19[k] - c26[k] for k in keys]
    att = lambda d: 100 * sum(x["S8000_F25"]["who_joint_pass"] == "TRUE" for x in d.values()) / len(d)
    S = summ.get(v, {})
    print("%-9s %5d %5d %6d | %-22s %-22s | %-22s | %-22s | %.1f/%.1f vs %s/%s" % (
        v, len(d26), len(d19), len(keys), fmt(q(list(c26.values()))), fmt(q(list(c19.values()))), fmt(q(g)),
        S.get("gamma_S1000_acq_pp"), att(d26), att(d19), S.get("S8000_F25_both_pct_2026"), S.get("S8000_F25_both_pct_2019")))

# draw validity files
print()
for v in ["cess10", "cess10_j2019", "cess20", "revised", "revised_j2019", "cprior", "pi060", "pi060_j2019", "pi085", "liver", "jcount", "disp"]:
    f = os.path.join(O, "scenarios_2026_" + v, "draw_validity.txt")
    if os.path.exists(f):
        txt = open(f).read().strip().splitlines()
        print(v, "|", " / ".join(l for l in txt if any(w in l.lower() for w in ("valid", "draws", "dropped", "fail")))[:220])
