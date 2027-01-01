"""Read-only transcription and paired contrasts for the two study populations."""
import csv, gzip, hashlib, io, json, math, os, statistics as st
from pathlib import Path
here=Path(__file__).resolve().parent
os.chdir(here.parents[1])
legacy=['J_only']+[f'S{n}_F{f}' for f in (25,50,75) for n in (600,1000,2000,5000,8000)]+['SInf']
spill=[f'S{n}_F{f}_sp' for f in (25,50,75) for n in (600,1000,2000,5000,8000)]  # static_spill: unused slots reassigned
# Critical review (30 Dec 2026): prison coverage under the 2019 history and post-SVR HCC inputs. Each
# (2026 history, 2019 history) pair gives an interaction, as '' and '_j2019' do for the main runs.
review_pairs=[('_jcov/j050','_jcov/j2019_j050'),('_jcov/j090','_jcov/j2019_j090')]+[('_postsvr/'+r,'_postsvr/'+r+'_j2019') for r in ('psi088','psi100','phi050','hcc037')]+[('_bgcare/p050','_bgcare/p050_j2019')]
# Technical audit (31 Dec 2026, logs/audit_refits_20261231.sh): structural refits under both histories and
# main-posterior runs (PSA over fixed inputs, screened-share starts, counted background care, psi_DC 1,
# attendance 0.7). Skipped until they exist; draw counts come from each run's draw_validity.txt.
audit_fits=['cess10','cess20','liver','cprior','revised','jcount','disp']
audit_pairs=[('_'+v,'_'+v+'_j2019') for v in audit_fits]+[('_audit/psa','_audit/psa_j2019'),('_audit/screened','_audit/screened_j2019'),('_audit/bgcare_p050','_audit/bgcare_p050_j2019')]
audit_single=['_audit/psidc1','_audit/attend070']
review_pairs+=audit_pairs
review_runs=[x for pair in review_pairs for x in pair if x not in ('_jcov/j050','_jcov/j090')]
variant_runs=['_quaye3470','_share_cambodia','_share_kajang','_total_unfitted','_burden','_relapse032','_relapse10','_pi060','_pi085','_u20_6']
# Runs of the 30 Dec 2026 overnight batch (logs/adv_refits_20261230.sh); skipped until they exist.
optional_runs={'_pi060','_pi085','_u20_6','_postsvr/hcc037','_postsvr/hcc037_j2019','_bgcare/p050','_bgcare/p050_j2019'}|{x for pr in audit_pairs for x in pr}|set(audit_single)
# Second-round review (31 Dec 2026, logs/second_round_20261231.sh): hospital care 0.25 / 0.75 (R2-2) and the
# pi refits with conditional lambda3 under the 2019 history (R2-5). Skipped until they exist.
second_pairs=[('_bgcare/p025','_bgcare/p025_j2019'),('_bgcare/p075','_bgcare/p075_j2019'),('_pi060','_pi060_j2019'),('_pi085','_pi085_j2019')]
review_pairs+=second_pairs
review_runs+=[x for pr in second_pairs for x in pr if x not in variant_runs]
optional_runs|={x for pr in second_pairs for x in pr}
# Reference-case batch (1 Jan 2027, logs/ref_case_20270101.sh): 2019 history for the return-to-injecting refits
# (STR-01), so Table S12 gets their ratio of ratios. Skipped until they exist.
relapse_pairs=[('_relapse032','_relapse032_j2019'),('_relapse10','_relapse10_j2019')]
review_pairs+=relapse_pairs
review_runs+=[x for pr in relapse_pairs for x in pr if x not in variant_runs]
optional_runs|={x for pr in relapse_pairs for x in pr if x not in variant_runs}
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
    fits=['main','quaye3470','share_cambodia','share_kajang','total_unfitted','burden','relapse032','relapse10','pi060','pi085','u20_6']+audit_fits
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
        assert len(d)==13 and d[0]['draws_per_chain']==('39999' if fit in ('main','pi060','pi085') else '14999')  # pi refits rerun at main-fit length (second round R2-5)
        print(fit,len(data),max(float(r['rhat']) for r in d),min(float(r['ess_bulk']) for r in d),min(float(r['ess_tail']) for r in d))
        if fit in ('main','quaye3470'):
            path=root+'mcmc_parameter_summary.csv'
            for r in read(path):
                add(fit+'.'+r['parameter'],path,fit,'prior','by age or common','2015','exp(log parameter)',[math.exp(float(r[k])) for k in ('median','q025','q975')],'factor',3,'S3',pre=True)
    for r in read('figures/calibration_interval_overlap.csv')[:12]:
        assert r['variant']=='main'
        add(r['measure']+r['age_group'],'figures/calibration_interval_overlap.csv','main',r['target'],r['age_group'],'2015',r['measure'],[float(r['MCMC'+x])*100 for x in ['_median','_lower','_upper']],'%',1,'S3',pre=True)
    diffs,keysets={},{}
    for suffix in ['','_j2019','_jcov/j000','_jcov/j050','_jcov/j090','_linkage/l060','_linkage/l080','_stages/early','_regimen/norbv','_regimen/rbv','_inflow','_gt3/rho010','_gt3/rho050']+variant_runs+review_runs+audit_single:
        root='output/scenarios_2026'+suffix+'/'
        path=root+'scenario_2030_draws.csv'
        label=suffix or '2026'
        if suffix in optional_runs and not Path(path).exists():
            print('missing',path);continue
        rows=[r for r in read(path) if r['scenario_id'] in legacy+spill]
        ids=list(dict.fromkeys(r['scenario_id'] for r in rows))
        keys=sorted(set((r['seed'],r['draw']) for r in rows))
        by={(r['scenario_id'],(r['seed'],r['draw'])):r for r in rows}
        has_spill=spill[0] in ids
        assert ids[:len(legacy)]==legacy and sorted(ids[len(legacy):])==(sorted(spill) if has_spill else [])
        dv=dict(l.split()[:2] for l in Path(root+'draw_validity.txt').read_text().splitlines() if len(l.split())>=2) if Path(root+'draw_validity.txt').exists() else {}
        expected=int(dv['draws_valid']) if suffix in optional_runs and 'draws_valid' in dv else (500 if suffix in variant_runs else 2000)
        assert len(by)==len(rows)==len(keys)*len(ids) and len(keys)==expected
        assert suffix not in ('','_j2019')+tuple(review_runs) or has_spill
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
                if code=='I':
                    # Ratio scale (adversarial review P1-1): acquisitions remaining in 2030 under F25 over F75.
                    diff['ratio'+str(n)]=[(100-x)/(100-y) for x,y in zip(v[a],v[b])]
                add(label+'.'+z,path,a,b,'all',yr,col+' paired difference',diff[z],'pp' if code!='C' else unit,2,'Fig 3 / S6')
                if suffix=='_j2019':
                    assert firstkeys==keys
                    add('interaction.'+z,base+' and '+path,a,b,'all',yr,col+' 2019 minus 2026 contrast',[x-y for x,y in zip(diff[z],first[z])],'pp' if code!='C' else unit,2,'Results / S5')
                    if code=='I':
                        add('ratio.'+str(n),base+' and '+path,a,b,'all',yr,'remaining acquisitions F25/F75, 2019 over 2026',[x/y for x,y in zip(diff['ratio'+str(n)],first['ratio'+str(n)])],'ratio',2,'Results / S5')
                for other,this in review_pairs:
                    if suffix==this and other in diffs:
                        # Pair by (seed, draw); PSA runs can drop different draws in the two histories.
                        ko={k:j for j,k in enumerate(keysets[other])}; common=[j for j,k in enumerate(keys) if k in ko]
                        assert other.startswith('_audit/psa') or keysets[other]==keys
                        add('interaction'+this+'.'+z,'output/scenarios_2026'+other+' and '+path,a,b,'all',yr,col+' 2019 minus 2026 contrast',[diff[z][j]-diffs[other][z][ko[keys[j]]] for j in common],'pp' if code!='C' else unit,2,'S6')
                        if code=='I':
                            # Ratio of ratios for each pair (round-3 review R3-3), as 'ratio.' for the main runs.
                            rn='ratio'+str(n)
                            add('ratio'+this+'.'+str(n),'output/scenarios_2026'+other+' and '+path,a,b,'all',yr,'remaining acquisitions F25/F75, 2019 over 2026',[diff[rn][j]/diffs[other][rn][ko[keys[j]]] for j in common],'ratio',2,'S6')
                if has_spill and n>=2000:
                    # Contrast with unused appointments reassigned (critical review M1): F25 against F75_sp.
                    add(label+'.sp'+z,path,a,b+'_sp','all',yr,col+' paired difference, unused slots reassigned',[x-y for x,y in zip(v[a],v[b+'_sp'])],'pp' if code!='C' else unit,2,'Results / S5')
        for s in ids:
            rr=[by[s,k] for k in keys]
            assert all((r['who_joint_pass']=='TRUE')==(float(r['incidence_reduction'])>=.8 and float(r['mortality_reduction'])>=.65) for r in rr)
            for k in ['joint','incidence','mortality']:
                col='who_'+k+'_pass'
                p=100*sum(r[col]=='TRUE' for r in rr)/len(rr)
                add(label+'.'+s+k,path,s,'2015','all','2030',col,[p,None,None],'%',2,'S5–6','fraction of '+str(len(rr)),True)
        diffs[suffix],keysets[suffix]=diff,keys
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
