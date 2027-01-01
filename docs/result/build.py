"""Build the two author drafts with Pandoc, XeLaTeX and Arial."""
from pathlib import Path
import csv, re, subprocess, tempfile, zipfile, os
from review import L, fmt, here, collect, review_pairs
from xml.etree import ElementTree as ET
os.chdir(here.parents[1])
names=['Manuscript','Supplementary Information']
fits={'main':'Main fit','quaye3470':'Community 3,470','share_cambodia':'Cambodian shares','share_kajang':'Malaysian share','total_unfitted':'Age shares only','burden':'Chronic burden','relapse032':'Return 0.032','relapse10':'Return 0.10','pi060':'Resuming 0.60','pi085':'Resuming 0.85','u20_6':'Under-20 6/102','cess10':'Cessation 0.10/yr','cess20':'Cessation 0.05/yr','liver':'Liver hazards','cprior':'Wide c prior','revised':'Revised structure','jcount':'Prison stock term','disp':'Weaker observation model'}
variants={'2026':'Reference','_jcov/j000':'Prison 0%','_jcov/j050':'Prison 50%','_jcov/j090':'Prison 90%','_linkage/l060':'Capacity 60%','_linkage/l080':'Capacity 80%','_stages/early':'NC and CC only','_regimen/norbv':'Neither with RBV','_regimen/rbv':'Both with RBV','_inflow':'Varying entry','_gt3/rho010':'Genotype 3 at 10%','_gt3/rho050':'Genotype 3 at 50%','_quaye3470':'Community 3,470','_share_cambodia':'Cambodian shares','_share_kajang':'Malaysian share','_total_unfitted':'Age shares only','_burden':'Chronic burden','_relapse032':'Return 0.032','_relapse10':'Return 0.10','_pi060':'Resuming 0.60','_pi085':'Resuming 0.85','_u20_6':'Under-20 6/102','_cess10':'Cessation 0.10/yr','_cess20':'Cessation 0.05/yr','_liver':'Liver hazards','_cprior':'Wide c prior','_revised':'Revised structure','_jcount':'Prison stock term','_disp':'Weaker observation model','_audit/psa':'PSA, fixed inputs','_audit/psidc1':'ψ DC 1.0','_audit/screened':'Screened-share starts','_audit/attend070':'Attendance 70% + outreach','_audit/bgcare_p050':'Hospital care, counted'}
sizes=(600,1000,2000,5000,8000)
def pct(x):
    # Share of draws, to whole percentages: the Monte Carlo standard error with 2,000 draws is up to
    # about 1 point, so decimals are not meaningful (critical review M4).
    return '<1' if 0<x<0.5 else '>99' if 99.5<=x<100 else format(x,'.0f')
def table(head,rows,widths):
    def line(row):return '| '+' | '.join(map(str,row))+' |'
    return '\n'.join([line(head.split('/')),line([':'+'-'*n for n in widths])]+[line(r) for r in rows])
def fill():
    T={}
    ages=['<20','20–29','30–39','40–49','50–59','60+']
    T[5]=table('Parameter/Age (years)/Main fit/Community 3,470',[
        [['Contact','Entry','Hazard ratio'][(i-1)//6],ages[(i-1)%6] if i<13 else 'All']+
        [fmt(f+'.theta'+str(i)) for f in ['main','quaye3470']] for i in range(1,14)],[16,13,30,30])
    T[6]=table('Age/Antibody input/Fitted antibody/Arrest share input/Fitted arrest share',[
        [a,round(L['seroprevalence'+a.replace('–','-')][2] and float(L['seroprevalence'+a.replace('–','-')][2])*100,1),fmt('seroprevalence'+a.replace('–','-')),round(float(L['first_arrest_share'+a.replace('–','-')][2])*100,1),fmt('first_arrest_share'+a.replace('–','-'))] for a in ages],[10,14,26,15,26])
    T[7]=table('Fit/Community total/Injecting after release/Stopped after release/Share (%)',[[name]+[fmt(k+'.'+v) for v in ['DFX','population_F','population_X','Xshare']] for k,name in fits.items() if k+'.DFX' in L],[16,22,20,22,16])
    T[8]=table('Prison start/Group/Eligible/Chronic/Starts at 75%/Starts at 25%',[[year,s]+[fmt(k+'.S8000_F'+f+'.'+s+'.'+col) for f,col in [('75','screening_eligible'),('75','chronic_stock_start'),('75','treatment_starts'),('25','treatment_starts')]] for k,year in [('2026','2026'),('_j2019','2019')] for s in 'FX'],[11,8,20,20,18,18])
    for i,h in enumerate(['2026','_j2019']):
        ids=[('Prison only','J_only')]+[(f'{n:,} · {f}%',f'S{n}_F{f}') for n in sizes for f in [25,50,75]]+[('All eligible','SInf')]
        ids+=[(f'{n:,} · {f}% R',f'S{n}_F{f}_sp') for n in (2000,5000,8000) for f in [50,75]]
        T[9+i]=table('Ceiling · F share/Acquisitions (%)/Liver deaths (%)/Cost (S$ m)/Both (%)',[[label]+[fmt(h+'.'+s+c) for c in 'IMC']+[pct(L[h+'.'+s+'joint'][7])] for label,s in ids],[17,22,22,24,10])
    T[11]=table('Ceiling/Acquisitions (pp)/Liver deaths (pp)/Cost (S$ m)/Acquisitions, ratio of ratios',[[format(n,',')]+[fmt('interaction.'+str(n)+c,2) for c in 'IMC']+[fmt('ratio.'+str(n),2)] for n in sizes],[10,22,24,25,22])
    # Ratio of ratios for fits run under both histories (round-3 review R3-3); blank where no 2019 run exists.
    partner={a:b for a,b in review_pairs}
    def rr(k):
        key='ratio.1000' if k=='2026' else 'ratio'+partner.get(k,'')+'.1000'
        return fmt(key,2) if k in partner or k=='2026' else ''
    T[12]=table('Assumption/Acquisitions (pp)/Liver deaths (pp)/Cost (S$ m)/All eligible, both (%)/Ratio of ratios',[[name]+[fmt(k+'.1000'+v,1) for v in 'IMC']+[pct(L[k+'.SInfjoint'][7]),rr(k) if (k=='2026' or 'ratio'+partner.get(k,'')+'.1000' in L) else ''] for k,name in variants.items() if k+'.1000I' in L],[16,22,17,19,9,17])
    # Critical review M5 and M7: prison coverage under both histories and post-SVR HCC inputs.
    rows=[]
    for name,a,b in [('Reference','2026','_j2019'),('Prison 90%','_jcov/j090','_jcov/j2019_j090'),('Prison 50%','_jcov/j050','_jcov/j2019_j050'),
                     ('ψ HCC 0.88','_postsvr/psi088','_postsvr/psi088_j2019'),('ψ HCC 1.0','_postsvr/psi100','_postsvr/psi100_j2019'),('φ CC→HCC 0.5','_postsvr/phi050','_postsvr/phi050_j2019'),
                     ('HCC rate 0.037','_postsvr/hcc037','_postsvr/hcc037_j2019'),('Hospital care 25%','_bgcare/p025','_bgcare/p025_j2019'),('Hospital care 50%','_bgcare/p050','_bgcare/p050_j2019'),('Hospital care 75%','_bgcare/p075','_bgcare/p075_j2019'),('Resuming 0.60','_pi060','_pi060_j2019'),('Resuming 0.85','_pi085','_pi085_j2019'),
                     ('Cessation 0.10/yr','_cess10','_cess10_j2019'),('Cessation 0.05/yr','_cess20','_cess20_j2019'),('Liver hazards','_liver','_liver_j2019'),('Revised structure','_revised','_revised_j2019'),
                     ('Wide c prior','_cprior','_cprior_j2019'),('Prison stock term','_jcount','_jcount_j2019'),('Weaker observation model','_disp','_disp_j2019'),
                     ('PSA, fixed inputs','_audit/psa','_audit/psa_j2019'),('Screened-share starts','_audit/screened','_audit/screened_j2019')]:
        if b+'.1000I' not in L: continue
        g='interaction' if a=='2026' else 'interaction'+b
        for year,h in (('2026',a),('2019',b)):
            rows.append([name if year=='2026' else '',year]+[fmt(h+'.1000'+c,1) for c in 'IM']+[fmt(g+'.1000I',1) if year=='2019' else '']+[pct(L[h+'.'+s+'joint'][7]) if h+'.'+s+'joint' in L else '' for s in ('S8000_F25_sp','S8000_F75_sp','SInf')])
    T[13]=table('Assumption/Prison start/Acquisitions (pp)/Liver deaths (pp)/Γ, acquisitions (pp)/8,000 · 25% R, both (%)/8,000 · 75% R, both (%)/All eligible, both (%)',rows,[14,8,20,18,18,9,9,9])
    path=here/(names[1]+'.md')
    s=path.read_text()
    for k,v in T.items():
        tag='<!-- S'+str(k)+' -->'
        end='<!-- end S'+str(k)+' -->'
        assert tag in s
        s=re.sub(tag+'.*?'+end,lambda _:tag+'\n\n'+v+'\n\n'+end,s,flags=re.S)
    path.write_text(s)
def diagram(tmp,kind):
    d=[r'\documentclass[tikz,border=3pt]{standalone}',r'\usepackage{fontspec}\setmainfont{Arial}',r'\definecolor{a}{HTML}{006C70}\definecolor{b}{HTML}{A94722}\definecolor{ink}{HTML}{193E4C}',r'\begin{document}\begin{tikzpicture}[x=1cm,y=-1cm,text=ink,font=\small]']
    def label(x,y,t,anchor='west',style=''):
        d.append(fr'\node[anchor={anchor},inner sep=0pt,{style}] at ({x},{y}) {{{t}}};')
    def line(x,y,u,v,opt):
        d.append(fr'\draw[{opt}] ({x},{y}) -- ({u},{v});')
    def mark(x,y,col):
        if col=='a':d.append(fr'\fill[a] ({x},{y}) circle (2.3pt);')
        else:d.append(fr'\fill[b] ({x},{y-.105}) -- ({x+.105},{y}) -- ({x},{y+.105}) -- ({x-.105},{y}) -- cycle;')
    burden=kind=='burden'
    groups=[k for k in fits if k+'.DFX' in L] if burden else list(sizes)
    for j,desc in enumerate(['Injecting after release','Stopped after release'] if burden else ['Prison treatment from 2026','Prison treatment from 2019']):
        x=2.92+6.6*j
        mark(x,.05,'ab'[j])
        label(x+.24,.05,desc)
    label(0,.86,'Calibration' if burden else 'Appointments',style=r'font=\bfseries')
    for i,g in enumerate(groups):
        label(0,1.6+i*.82,fits[g] if burden else format(g,','))
    for j in [0,1]:
        x=3.05+6.75*j
        label(x,.86,([r'A   Viraemic within each group (\%)',r'B   Share in people who stopped (\%)'] if burden else ['A   Acquisitions (percentage points)','B   Liver deaths (percentage points)'])[j],style=r'font=\bfseries')
        lo,hi,tick=([(0,50,10),(20,90,10)] if burden else [(-30,0,5),(0,18,3)])[j]
        def xx(v):return x+5.95*(v-lo)/(hi-lo)
        bottom=1.24+.82*len(groups)
        for v in range(lo,hi+1,tick):
            opt='ink!18'
            if burden and j==1 and v==50:opt='ink,dashed'
            if not burden and v==0:opt='ink'
            line(xx(v),1.24,xx(v),bottom,opt)
            label(xx(v),bottom+.27,str(v),'center')
        for i,g in enumerate(groups):
            for z in ([1] if burden and j else [0,1]):
                col='ab'[z]
                y=1.6+i*.82+(0 if burden and j else [-.14,.14][z])
                key=(g+'.'+('Xshare' if j else 'prev'+'FX'[z])) if burden else ['2026.','_j2019.'][z]+str(g)+'IM'[j]
                m,l,u=L[key][7:10]
                assert lo-1e-9<=l<=u<=hi+1e-9,(key,l,u)
                line(xx(l),y,xx(u),y,col+',line width=1.1pt')
                mark(xx(m),y,col)
    d.append(r'\end{tikzpicture}\end{document}')
    path=tmp/(kind+'.tex')
    path.write_text('\n'.join(d))
    return path
header=r"""
\usepackage{xurl,needspace,fancyhdr,etoolbox,titlesec}
\definecolor{ink}{HTML}{193E4C}
\titleformat*{\section}{\large\bfseries\sffamily\color{ink}}
\titleformat*{\subsection}{\normalsize\bfseries\sffamily\color{ink}}
\setlength{\headheight}{15pt}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\small\color{ink} Prison treatment and post-release HCV screening in Singapore}
\fancyhead[R]{\small Author review}
\fancyfoot[C]{\small\thepage}
\setlength{\tabcolsep}{3pt}
\AtBeginEnvironment{longtable}{\small\renewcommand{\arraystretch}{1.16}}
\setlength{\emergencystretch}{3em}
\widowpenalty=7000
\clubpenalty=7000
\AtBeginEnvironment{CSLReferences}{\small}
\raggedbottom
"""
def word(path):
    with zipfile.ZipFile(path) as z: files={k:z.read(k) for k in z.namelist()}
    w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    def node(x,n):
        a=x.find(w+n)
        return a if a is not None else ET.SubElement(x,w+n)
    def val(x,n,v):node(x,n).set(w+'val',v)
    def setup(r,size):
        font=node(r,'rFonts')
        font.attrib.clear()
        for k in ('ascii','hAnsi','cs','eastAsia'):font.set(w+k,'Arial')
        for k in ('sz','szCs'):val(r,k,str(size))
    name='word/styles.xml'
    st=ET.fromstring(files[name])
    setup(node(node(node(st,'docDefaults'),'rPrDefault'),'rPr'),20)
    for s in st.findall(w+'style'):
        id=s.get(w+'styleId')
        if s.get(w+'type')!='paragraph':continue
        size={'Title':34,'Subtitle':24,'Heading1':26,'Heading2':22,'Heading3':21,'Bibliography':18,'TableCaption':18,'ImageCaption':18}.get(id,20)
        r=node(s,'rPr')
        setup(r,size)
        if id.startswith('Heading') or id in ['Title','Subtitle']:
            val(r,'color','193E4C')
            node(node(s,'pPr'),'keepNext')
        if id in ('Normal','BodyText','FirstParagraph'):
            sp=node(node(s,'pPr'),'spacing')
            sp.set(w+'after','110');sp.set(w+'line','266')
    files[name]=ET.tostring(st,encoding='utf-8',xml_declaration=True)
    name='word/document.xml'
    # Preserve namespace declarations for Office extensions.
    doc=files[name].decode()
    def tstyle(m):
        t=re.sub(r'(<w:gridCol w:w=")(\d+)',lambda a:a[1]+str(round(int(a[2])*9600/7920)),m[0])
        t=t.replace('<w:trPr>','<w:trPr><w:cantSplit/>')
        t=re.sub(r'<w:r>(<w:rPr>)?',lambda u:'<w:r><w:rPr><w:sz w:val="17"/>'+('' if u[1] else '</w:rPr>'),t)
        return t
    doc=re.sub(r'<w:tbl>.*?</w:tbl>',tstyle,doc,flags=re.S)
    def pstyle(m):
        s=m[0]
        if '<w:drawing>' in s or re.search(r'>Table S\d+\.',s):
            s=s.replace('<w:pPr>','<w:pPr><w:keepNext/><w:keepLines/>',1)
        elif re.search(r'>Fig \d+\.',s):s=s.replace('<w:pPr>','<w:pPr><w:keepLines/>',1)
        return s
    doc=re.sub(r'<w:p(?: [^>]*)?>.*?</w:p>',pstyle,doc,flags=re.S)
    doc=re.sub(r'<w:pgSz [^>]*/>','<w:pgSz w:w="11906" w:h="16838"/>',doc)
    doc=re.sub(r'<w:pgMar [^>]*/>','<w:pgMar w:top="1134" w:right="1134" w:bottom="1134" w:left="1134" w:header="550" w:footer="550" w:gutter="0"/>',doc)
    ET.fromstring(doc)
    files[name]=doc.encode()
    with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in files.items():z.writestr(k,v)
def render():
    with tempfile.TemporaryDirectory(dir=here) as td:
        tmp=Path(td)
        h=tmp/'header.tex'
        h.write_text(header)
        bib=tmp/'paper.bib'
        bib.write_text(Path('docs/references.bib').read_text().replace('‐','-'))
        for k in ('model','burden','allocation'):
            if k=='model':
                path=tmp/'model.tex'
                path.write_text((here/path.name).read_text().replace(r'\usetikzlibrary',r'\usepackage{fontspec}\setsansfont{Arial}\usetikzlibrary'))
            else:path=diagram(tmp,k)
            subprocess.run(['xelatex','-interaction=batchmode','-halt-on-error','-output-directory='+td,str(path)],check=True)
            subprocess.run(['pdftocairo','-png','-r','360','-singlefile',str(tmp/(k+'.pdf')),str(here/k)],check=True)
        for i,name in enumerate(names):
            body=(here/(name+'.md')).read_text().replace('S$',r'S\$')
            for ext in ['docx','pdf']:
                dest=tmp/(name+'.'+ext)
                cmd=['pandoc','--from=markdown-implicit_figures','--citeproc','--bibliography='+str(bib),'--csl=docs/plos.csl','-M','lang=en-GB','-o',str(dest)]
                content=body
                if ext=='pdf':
                    cmd+=['--pdf-engine=xelatex','-H',str(h),'-V','geometry:margin=20mm','-V','papersize:a4','-V','fontsize:10pt','-V','mainfont=Arial','-V','sansfont=Arial','-V','linestretch=1.06']
                    for k in ['model','burden','allocation']:content=content.replace('docs/result/'+k+'.png',str(tmp/(k+'.pdf')))
                    content=re.sub(r'(^!\[.*?\n\n\*\*Fig .+?$)',lambda m:"°°°{=latex}\n\\begin{minipage}{\\linewidth}\n°°°\n\n"+m[1]+"\n\n°°°{=latex}\n\\end{minipage}\n°°°\n",content,flags=re.M).replace('°',chr(96))
                    content=re.sub(r'^\*\*Table S(\d+)\.',lambda m:'\\Needspace{'+str([0,13,22,9,10,20,14,19,16,30,30,13,32,22][int(m[1])])+r'\baselineskip}'+'\n\n'+m[0],content,flags=re.M)
                    content=content.replace('# S4. Screening', '\\clearpage\n\n# S4. Screening')
                    content=content.replace('# S6. What', '\\clearpage\n\n# S6. What')
                    content=content.replace('# References','\\Needspace{9\\baselineskip}\n\n# References')
                subprocess.run(cmd,input=content,text=True,check=True)
                if ext=='docx':word(dest)
                dest.replace(here/dest.name)
if __name__=='__main__':
    collect()
    fill()
    render()
