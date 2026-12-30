"""Read-only transcription and paired contrasts for the two study populations."""
import csv, gzip, hashlib, io, json, math, os, statistics as st
from pathlib import Path
here=Path(__file__).resolve().parent
os.chdir(here.parents[1])
legacy=['J_only']+[f'S{n}_F{f}' for f in (25,50,75) for n in (600,1000,2000,5000,8000)]+['SInf']
variant_runs=['_quaye3470','_share_cambodia','_share_kajang','_total_unfitted','_burden','_relapse032','_relapse10']
sources={}
def read(path):
    b=Path(path).read_bytes()
    sources[path]=hashlib.sha256(b).hexdigest()
    if path.endswith('.gz'): b=gzip.decompress(b)
    return list(csv.DictReader(io.StringIO(b.decode())))
L={}
def add(id,path,scenario,ref,pop,year,measure,x,unit='people',places=0,dest='S3',kind='median and central 95%',pre=False):
    assert id not in L
    if pre: m,l,u=x
    else:
        q=st.quantiles(x,n=40,method='inclusive')
        m,l,u=st.median(x),q[0],q[-1]
    L[id]=[path,scenario,ref,pop,year,measure,unit,m,l,u,kind,places,dest]
def fmt(id,p=None):
    x=L[id]
    if p is None:p=x[-2]
    m,l,u=[format(round(v,p)+0.0,',.'+str(p)+'f').replace('-','−') for v in x[7:10]]
    return f'{m} ({l} to {u})' if '−' in l else f'{m} ({l}–{u})'
def collect():
    fits=['main','quaye3470','share_cambodia','share_kajang','total_unfitted','burden','relapse032','relapse10']
    for fit in fits:
        root='output/calibration/'+('mcmc_reference/' if fit=='main' else 'sens_'+fit+'/mcmc/')
        path=root+'model_prediction_2015_draws.csv'
        if fit!='main' and not Path(path).exists():
            print('missing',path);continue
        data=read(path)
        assert len(data)==(4000 if fit=='main' else 2000)
        for row in data:
            for k in row:row[k]=float(row[k])
            row['DFX']=row['population_X']+row['population_current_PWID']
            row['Xshare']=100*row['active_hcv_X']/(row['active_hcv_X']+row['active_hcv_F'])
            row['FXshare']=100*row['active_hcv_X']/(row['active_hcv_X']+row['active_hcv_current_PWID'])
            for s in 'FX':row['prev'+s]=100*row['active_hcv_'+s]/row['population_'+s]
        for col in data[0]:
            pct=col.startswith('prev') or 'share' in col
            add(fit+'.'+col,path,fit,'untreated','as specified by column','2015',col,[r[col] for r in data],'%' if pct else 'events/year' if 'year' in col or 'arrest' in col else 'people',1 if pct or 'year' in col else 0,'Results / Fig 2 / S3')
        d=[r for r in read(root+'mcmc_diagnostics.csv') if r['subset']=='all_retained']
        assert len(d)==13 and d[0]['draws_per_chain']==('39999' if fit=='main' else '14999')
        print(fit,len(data),max(float(r['rhat']) for r in d),min(float(r['ess_bulk']) for r in d),min(float(r['ess_tail']) for r in d))
        if fit in ('main','quaye3470'):
            path=root+'mcmc_parameter_summary.csv'
            for r in read(path):
                add(fit+'.'+r['parameter'],path,fit,'prior','by age or common','2015','exp(log parameter)',[math.exp(float(r[k])) for k in ('median','q025','q975')],'factor',3,'S3',pre=True)
    for r in read('figures/calibration_interval_overlap.csv')[:12]:
        assert r['variant']=='main'
        add(r['measure']+r['age_group'],'figures/calibration_interval_overlap.csv','main',r['target'],r['age_group'],'2015',r['measure'],[float(r['MCMC'+x])*100 for x in ['_median','_lower','_upper']],'%',1,'S3',pre=True)
    for suffix in ['','_j2019','_jcov/j000','_jcov/j050','_jcov/j090','_linkage/l060','_linkage/l080','_stages/early','_regimen/norbv','_regimen/rbv','_inflow','_gt3/rho010','_gt3/rho050']+variant_runs:
        root='output/scenarios_2026'+suffix+'/'
        path=root+'scenario_2030_draws.csv'
        label=suffix or '2026'
        rows=[r for r in read(path) if r['scenario_id'] in legacy]
        ids=list(dict.fromkeys(r['scenario_id'] for r in rows))
        keys=sorted(set((r['seed'],r['draw']) for r in rows))
        by={(r['scenario_id'],(r['seed'],r['draw'])):r for r in rows}
        assert ids==legacy and len(by)==len(rows)==len(keys)*len(ids) and len(keys)==(500 if suffix in variant_runs else 2000)
        diff={}
        for col,code,unit,factor in [('incidence_reduction','I','%',100),('mortality_reduction','M','%',100),('total_discounted_cost_2026_2030_sgd','C','S$ million',1e-6)]:
            v={s:[float(by[s,k][col])*factor for k in keys] for s in ids}
            yr='2026–30' if code=='C' else '2030'
            for s in ids:
                add(label+'.'+s+code,path,s,'none' if code=='C' else '2015','all',yr,col,v[s],unit,1,'Results / S5–6')
            for n in (600,1000,2000,5000,8000):
                a,b=f'S{n}_F25',f'S{n}_F75'
                z=str(n)+code
                diff[z]=[x-y for x,y in zip(v[a],v[b])]
                add(label+'.'+z,path,a,b,'all',yr,col+' paired difference',diff[z],'pp' if code!='C' else unit,2,'Fig 3 / S6')
                if suffix=='_j2019':
                    assert firstkeys==keys
                    add('interaction.'+z,base+' and '+path,a,b,'all',yr,col+' 2019 minus 2026 contrast',[x-y for x,y in zip(diff[z],first[z])],'pp' if code!='C' else unit,2,'Results / S5')
        for s in ids:
            rr=[by[s,k] for k in keys]
            assert all((r['who_joint_pass']=='TRUE')==(float(r['incidence_reduction'])>=.8 and float(r['mortality_reduction'])>=.65) for r in rr)
            for k in ['joint','incidence','mortality']:
                col='who_'+k+'_pass'
                p=100*sum(r[col]=='TRUE' for r in rr)/len(rr)
                add(label+'.'+s+k,path,s,'2015','all','2030',col,[p,None,None],'%',2,'S5–6','fraction of '+str(len(rr)),True)
        if not suffix:first,firstkeys,base=diff,keys,path
        if suffix in ('','_j2019'):
            path=root+'scenario_annual_services_costs.csv'
            for r in read(path):
                if r['year']=='2030' and r['stratum'] in 'FXJ':
                    k='cumulative_treatment_starts'
                    add('.'.join([label,r['scenario_id'],r['stratum'],k]),path,r['scenario_id'],'none',r['stratum'],'2026–30',k,[float(r[k+x]) for x in ('','_lo','_hi')],'starts',0,'S4',pre=True)
                if r['year']!='2026' or r['stratum'] not in ('F','X'):continue
                for k in ('screening_eligible','actual_screened','chronic_stock_start','treatment_starts'):
                    add('.'.join([label,r['scenario_id'],r['stratum'],k]),path,r['scenario_id'],'none',r['stratum'],'2026',k,[float(r[k+x]) for x in ('','_lo','_hi')],'people or starts',0,'Results / S4',pre=True)
    path='docs/result/paired-outcomes.csv.gz'
    data=read(path)
    by={(r['scenario_id'],(r['seed'],r['draw'])):r for r in data}
    assert len(by)==len(data)==34000 and {k for _,k in by}==set(firstkeys)
    for col in list(data[0])[3:]:
        cost=col.startswith('programme')
        for n,tag in ((8000,'cum.'),(1000,'cum1000.')):
            a,b=f'S{n}_F25',f'S{n}_F75'
            add(tag+col,path,a,b,'all',col[-9:],col+' paired difference',[(float(by[a,k][col])-float(by[b,k][col]))/(1e6 if cost else 1) for k in firstkeys],'S$ million' if cost else 'events',1 if cost else 0,'Results / S5')
    with (here/'results-ledger.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow('claim path scenario comparator population time measure unit point lower upper summary decimals destination'.split())
        w.writerows([k]+v for k,v in L.items())
    (here/'provenance.json').write_text(json.dumps(sources,indent=2)+'\n')
if __name__=='__main__':collect()
