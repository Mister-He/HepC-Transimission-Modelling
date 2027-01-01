"""r4_recompute.py -- round-4 reviewer 2. Independent recomputation (pure Python) of
output/scenarios_2026_audit/reference_case_summary.csv and reference_case_attainment.csv from the saved
per-draw endpoints of the reference-case runs (V2-01), plus the claims made about them in the round-3
rebuttal (acquisition pass >= 96% from 2,000; attainment identical across allocations at 5,000; 8,000 minimum).
READ-ONLY. Run from the repository root:  python3 -I review/technical_audit/checks/r4_recompute.py
"""
import csv, os, statistics as st

O = "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling/output"
DIRS = {"main": ("scenarios_2026_bgcare/p050_j2019", "scenarios_2026_bgcare/p050"),
        "psa": ("scenarios_2026_audit/psa_ref", "scenarios_2026_audit/psa_bg")}
VARS = ["main", "relapse032", "relapse10", "pi060", "pi085", "cess10", "cess20", "liver", "cprior",
        "revised", "jcount", "disp", "psa"]
ATT = [f"S{n}_F{p}_sp" for n in (2000, 5000, 8000) for p in (25, 50, 75)]


def q(v):
    v = sorted(v); n = len(v)
    def qt(p):  # R type 7
        h = (n - 1) * p; lo = int(h)
        return v[lo] + (h - lo) * (v[min(lo + 1, n - 1)] - v[lo])
    return (st.median(v), qt(0.025), qt(0.975))


def f1(t, d=1):
    return ("%.{0}f (%.{0}f to %.{0}f)".format(d)) % t


def load(rel, fn="scenario_2030_draws.csv"):
    d = {}
    for r in csv.DictReader(open(os.path.join(O, rel, fn))):
        d.setdefault((r["seed"], r["draw"]), {})[r["scenario_id"]] = r
    return d


summ = {r["variant"]: r for r in csv.DictReader(open(os.path.join(O, "scenarios_2026_audit/reference_case_summary.csv")))}
attf = {}
for r in csv.DictReader(open(os.path.join(O, "scenarios_2026_audit/reference_case_attainment.csv"))):
    attf[(r["variant"], r["scenario_id"])] = r
mism = 0


def chk(v, name, mine, theirs):
    global mism
    ok = mine.replace("-0.0", "0.0") == theirs.replace("-0.0", "0.0")
    if not ok:
        mism += 1
        print(f"  MISMATCH {v} {name}: recomputed {mine} | file {theirs}")


for v in VARS:
    ref, bg = DIRS.get(v, (f"scenarios_2026_{v}_ref", f"scenarios_2026_{v}_bg"))
    R, B = load(ref), load(bg)
    C = load(ref, "scenario_cumulative_draws.csv")
    f = lambda k, s, c: float(R[k][s][c])
    K = list(R)
    ct = lambda c, a, b: f1(q([100 * (f(k, a, c) - f(k, b, c)) for k in K]))
    s = summ[v]
    chk(v, "n", str(len(K)), s["draws"])
    for n in (1000, 5000, 8000):
        a, b = (f"S{n}_F25_sp", f"S{n}_F75_sp")
        tag = "S1000_contrast" if n == 1000 else f"S{n}_sp_contrast"
        chk(v, f"{tag}_acq", ct("incidence_reduction", a, b), s[f"{tag}_acq_pp"])
        chk(v, f"{tag}_ld", ct("mortality_reduction", a, b), s[f"{tag}_ld_pp"])
    cu = lambda col, a, b, d: f1(q([float(C[k][a][col]) - float(C[k][b][col]) for k in K]), d)
    chk(v, "ld30", cu("liver_deaths_2026_2030", "S1000_F75_sp", "S1000_F25_sp", 1), s["S1000_ld_fewer_2026_2030"])
    chk(v, "ld50", cu("liver_deaths_2026_2050", "S1000_F75_sp", "S1000_F25_sp", 1), s["S1000_ld_fewer_2026_2050"])
    chk(v, "acq30", cu("new_infections_2026_2030", "S1000_F25_sp", "S1000_F75_sp", 0), s["S1000_acq_more_2026_2030"])
    chk(v, "acq50", cu("new_infections_2026_2050", "S1000_F25_sp", "S1000_F75_sp", 0), s["S1000_acq_more_2026_2050"])
    # Gamma and ratio of ratios: 2019 (ref) minus 2026 (bg) history, paired by (seed, draw)
    P = [k for k in K if k in B]
    g = lambda D, k, c: float(D[k]["S1000_F25_sp"][c]) - float(D[k]["S1000_F75_sp"][c])
    gam = f1(q([100 * (g(R, k, "incidence_reduction") - g(B, k, "incidence_reduction")) for k in P]))
    rr = lambda D, k: (1 - float(D[k]["S1000_F25_sp"]["incidence_reduction"])) / (1 - float(D[k]["S1000_F75_sp"]["incidence_reduction"]))
    ror = f1(q([rr(R, k) / rr(B, k) for k in P]), 2)
    chk(v, "gamma", gam, s["gamma_S1000_acq_pp_ref"]); chk(v, "ror", ror, s["ratio_of_ratios_S1000_acq_ref"])
    # attainment
    rows = {}
    for sc in ATT:
        j = [R[k][sc]["who_joint_pass"] == "TRUE" for k in K]
        i = [R[k][sc]["who_incidence_pass"] == "TRUE" for k in K]
        m = [R[k][sc]["who_mortality_pass"] == "TRUE" for k in K]
        rows[sc] = (sum(j), 100 * sum(i) / len(K), 100 * sum(m) / len(K))
        ff = attf[(v, sc)]
        if int(ff["joint_k"]) != sum(j):
            mism += 1; print(f"  MISMATCH {v} {sc} joint_k {sum(j)} vs {ff['joint_k']}")
    big = {sc: rows[sc][0] for sc in ATT if not sc.startswith("S2000")}
    m5 = {sc: rows[sc][0] for sc in ATT if sc.startswith("S5000")}
    m8 = min(rows[sc][0] for sc in ATT if sc.startswith("S8000"))
    acq2k = min(rows[sc][1] for sc in ATT)
    print(f"{v:10s} n={len(K):4d} paired={len(P):4d}  Gamma {gam:20s} RoR {ror:18s} min5000+ {min(big.values())}/{len(K)} "
          f"S5000 joint by F25/50/75 {list(m5.values())} identical={len(set(m5.values())) == 1}  min8000 {m8}/{len(K)} "
          f"({100 * m8 / len(K):.1f}%)  min acq-pass >=2000 {acq2k:.1f}%  min ld-pass S5000 {min(rows[s][2] for s in m5):.1f}%")
print(f"\nmismatches against the two files: {mism}")
