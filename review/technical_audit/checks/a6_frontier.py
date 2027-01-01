# a6: recompute a cost-effectiveness frontier with ties merged, from output/decision_analysis/efficiency_frontier.csv (cost/effect means)
import csv
R='/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling/output/decision_analysis/efficiency_frontier.csv'
r=list(csv.DictReader(open(R)))
def frontier(pts):
    # merge ties (cost within S$1, effect within 1e-6)
    pts=sorted(pts,key=lambda p:(p[1],-p[2]))
    m=[]
    for p in pts:
        if m and abs(p[1]-m[-1][1])<1 and abs(p[2]-m[-1][2])<1e-6: m[-1][0]+='='+p[0]; continue
        m.append(list(p))
    nd=[p for p in m if not any((q[1]<=p[1] and q[2]>=p[2]) and (q[1]<p[1] or q[2]>p[2]) for q in m)]
    nd=sorted(nd,key=lambda p:p[1])
    while True:
        ic=[(nd[i+1][1]-nd[i][1])/(nd[i+1][2]-nd[i][2]) for i in range(len(nd)-1)]
        bad=[i for i in range(len(ic)-1) if ic[i]>ic[i+1]]
        if not bad: return nd,ic
        del nd[bad[0]+1]
for h in ('main','j2019'):
  for b in ('liver_deaths_averted_disc','infections_averted_disc'):
    s=[(x['strategy'],float(x['cost']),float(x['effect'])) for x in r if x['history']==h and x['horizon']=='2026-2050' and x['benefit']==b]
    nd,ic=frontier(s)
    orig=[x for x in r if x['history']==h and x['horizon']=='2026-2050' and x['benefit']==b and x['status']=='frontier']
    print(f"{h} {b}: repo frontier rows {len(orig)}; corrected frontier {len(nd)}")
    for i,p in enumerate(nd): print('   ',p[0][:60], round(p[1]/1e6,2), round(p[2],1), '' if i==0 else round(ic[i-1]))
