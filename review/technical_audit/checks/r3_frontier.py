"""r3_frontier.py -- round-3 reviewer 2. Recompute every frontier in output/decision_analysis/efficiency_frontier.csv
independently (ties merged at |dcost|<S$1 and |deffect|<1e-6; strong then extended dominance) per
(history, horizon, benefit) over all strategies, as decision_analysis.R:397 does, and compare with the repository's 'frontier' rows.
Run: python3 -I review/technical_audit/checks/r3_frontier.py"""
import csv, collections
R = '/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling/output/decision_analysis/efficiency_frontier.csv'
rows = list(csv.DictReader(open(R)))
def frontier(pts):
    pts = sorted(pts, key=lambda p: (p[1], -p[2])); m = []
    for p in pts:
        if m and abs(p[1] - m[-1][1]) < 1 and abs(p[2] - m[-1][2]) < 1e-6: m[-1][3].append(p[0]); continue
        m.append([p[0], p[1], p[2], [p[0]]])
    nd = [p for p in m if not any(q[1] <= p[1] and q[2] >= p[2] and (q[1] < p[1] or q[2] > p[2]) for q in m)]
    nd = sorted(nd, key=lambda p: p[1])
    while True:
        ic = [(nd[i+1][1]-nd[i][1])/(nd[i+1][2]-nd[i][2]) for i in range(len(nd)-1)]
        bad = [i for i in range(len(ic)-1) if ic[i] > ic[i+1]]
        if not bad: return nd
        del nd[bad[0]+1]
g = collections.defaultdict(list)
for x in rows: g[(x['history'], x['horizon'], x['benefit'])].append(x)  # frontier is over all strategies (decision_analysis.R:397); pool is a label
agree = disagree = 0; bad = []
for k, xs in g.items():
    nd = frontier([(x['strategy'], float(x['cost']), float(x['effect'])) for x in xs])
    mine = set(s for p in nd for s in p[3])  # tie members all count
    repo = set(x['strategy'] for x in xs if x['status'] == 'frontier')
    repo_t = repo | set(x['strategy'] for x in xs if x['status'] == 'tied' and any(abs(float(x['cost'])-float(y['cost']))<1 and abs(float(x['effect'])-float(y['effect']))<1e-6 for y in xs if y['strategy'] in repo))
    if repo <= mine and mine <= repo_t: agree += 1
    else: disagree += 1; bad.append((k, sorted(repo), sorted(mine)))
print("groups", len(g), "agree", agree, "disagree", disagree)
for b in bad[:8]: print(b)
fam = collections.Counter((x['history'], x['horizon'], x['family']) for x in rows if x['status'] == 'frontier' and x['history'] in ('main', 'j2019') and x['horizon'] == '2026-2050')
print("frontier rows by family, 2026-2050:", dict(fam))
