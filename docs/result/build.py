"""Render author drafts from aggregate tables and existing plots. No model execution."""
import csv
import sys
sys.dont_write_bytecode = True
import review
import hashlib
import html
import json
import math
import os
import re
import subprocess
import tempfile
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
os.chdir(ROOT)
OUT = Path("output/scenarios_2026")
FIT = Path("output/calibration/mcmc_reference")
SOURCES = {}
TABLES = {}
NAMES = ["Manuscript", "Supplementary Information"]


def track(path):
    path = Path(path).resolve()
    relative = str(path.relative_to(ROOT))
    SOURCES[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
    return relative


def rows(path):
    with open(track(path), encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def scenarios(path):
    return {d["scenario_id"]: d for d in rows(path / "scenario_2030_summary.csv")}


def table(name, headers, widths, data):
    def line(values):
        return "| " + " | ".join(map(str, values)) + " |"
    div = ["-" * w for w in widths]
    div[0] = ":" + div[0]
    TABLES[name] = "\n".join([line(headers), line(div)] + [line(r) for r in data])


def fmt(x, factor=1, digits=0):
    value = round(float(x)*factor, digits) or 0.0
    return f"{value:,.{digits}f}".replace("-", "−")


def bounds(d, key, factor=1, digits=0):
    values = [fmt(d[key + tail], factor, digits) for tail in ("", "_lo", "_hi")]
    sep = " to " if "−" in "".join(values) else "–"
    return f"{values[0]} ({values[1]}{sep}{values[2]})"


def label(key):
    if key == "J_only":
        return "Prison only"
    if key == "SInf":
        return "Everyone"
    n, f = key[1:].split("_F")
    return f"{int(n):,} / {f}%"


def make_tables():
    data = scenarios(OUT)
    defs = rows(OUT / "scenario_definitions.csv")
    finite = sorted((float(d["screening_total"]), float(d["f_share"]), d["scenario_id"])
                    for d in defs if d["scenario_type"] == "finite")
    ids = ["J_only"] + [i for _, _, i in finite] + ["SInf"]
    def reductions(d):
        return [bounds(d, k+"_reduction", 100, 1) for k in ("incidence", "mortality")]

    review.checks()
    annual, totals, caps = review.report()
    if [r[-1] for r in annual]!=[review.N_SEEDS]*4 or totals[0][2:]!=["828 (621–1,090)","43 (24–61)","74.5 (44.5–144.9)"]:
        raise ValueError("Paired comparison changed, check the abstract and results")
    table("paired", ["Annual slots","Through","More acquisitions","Fewer liver deaths","Extra cost (S$ million)"],
          [15,14,23,23,25],totals)
    table("histories", ["Prison start","Annual slots","Loss in acquisition reduction","Gain in mortality reduction","Extra cost (S$ million)"],
          [14,14,23,23,26],[r[:5] for r in annual])
    table("budgets", ["Cap (S$ million)","Slots / F share","Above cap (%)","Below 80% (%)","Either (%)"],
          [20,22,19,20,19],[[cap,label(arm),fmt(over,1,0),fmt(fail,1,0),fmt(either,1,0)]
          for cap,deaths,arm,over,fail,either in caps])
    service=[]
    for year,folder in [(2026,OUT),(2019,review.ALT)]:
        for r in rows(folder/"scenario_annual_services_costs.csv"):
            if r["year"]=="2026" and r["scenario_id"] in ("S8000_F25","S8000_F75"):
                service.append([year,r["scenario_id"][-2:]+"%",r["stratum"],fmt(r["actual_screened"]),
                                fmt(r["rna_tests"]),fmt(r["treatment_starts"]),fmt(r["discounted_cost_total_sgd"],1e-6,1)])
    table("services",["Prison start","F share","Setting","Screens","RNA tests","Starts","Cost (S$ million)"],
          [15,12,13,14,14,12,20],sorted(service))
    table("endpoints", ["Screens / F share", "Reduction in new infections (%)", "Reduction in liver deaths (%)", "Seeds meeting infection benchmark (%)", "Cost (S$ million)"],
          [18, 24, 23, 21, 14],
          [[label(i), *reductions(data[i]), fmt(data[i]["who_incidence_pass_prob"], 100, 0),
            fmt(data[i]["total_discounted_cost_2026_2030_sgd"], 1e-6, 1)] for i in ids])
    table("cascade", ["Screens / F share", "Screened", "RNA tests", "Chronic detections", "Starts", "Completions", "Cures"],
          [18, 13, 12, 16, 11, 18, 12],
          [[label(i)] + [fmt(data[i]["fx_"+k]) for k in ("actual_screened", "rna_tests",
            "chronic_identified", "treatment_starts", "treatment_completions", "treatment_cures")]
           for i in ids[1:]])
    cum = {d["scenario_id"]: d for d in rows(OUT / "scenario_cumulative_summary.csv")}
    table("long", ["Screens / F share", "Infections averted", "Deaths averted", "Extra cost (S$ million)"],
          [19, 27, 24, 30],
          [[label(i), bounds(cum[i], "infections_averted_vs_j_only_2026_2050"),
            bounds(cum[i], "liver_deaths_averted_vs_j_only_2026_2050"),
            bounds(cum[i], "incremental_programme_cost_vs_j_only_sgd_2026_2050", 1e-6, 1)]
           for i in ids[1:]])
    diag = {d["parameter"]: d for d in rows(FIT / "mcmc_diagnostics.csv") if d["subset"]=="all_retained"}
    params = []
    for row in rows(FIT / "mcmc_parameter_summary.csv"):
        j = int(row["parameter"][5:])-1
        age = ["under 20", "20–29", "30–39", "40–49", "50–59", "60+"][j%6]
        name = ("Contact, " if j<6 else "Entry, ") + age if j<12 else "First arrest ratio"
        d = diag[row["parameter"]]
        mid, lo, hi = [math.exp(float(row[k])) for k in ("median", "q025", "q975")]
        params.append([name, f"{mid:.3f} ({lo:.3f}–{hi:.3f})", fmt(d["rhat"],1,4),
                       fmt(d["ess_bulk"]), fmt(d["ess_tail"]), fmt(.0057*4*mid*[2.59,243.23,397.48,80.85,5.54,5.54][j],1,3) if j<6 else "—"])
    table("parameters", ["Multiplier", "Median (95% UI)", "R-hat", "Bulk ESS", "Tail ESS","Intensity"],
          [21, 28, 13, 12, 12, 14], params)
    table("population", ["Population", "People", "Viraemic HCV"], [31, 36, 33],
          [[re.sub(r"[0-9]{4,}",lambda m:fmt(m[0]),x) for x in d.values()] for d in rows(FIT / "model_prediction_2015_strata_pretty.csv")])
    ranks = [r for r in rows("output/decision_analysis/decision_criteria_summary.csv")
             if r["set"]=="main" and r["horizon"]=="2026-2050" and r["pareto_efficient"]=="TRUE"]
    weights = [r for r in rows("output/decision_analysis/topsis_weight_sensitivity.csv")
               if r["set"]=="main" and r["horizon"]=="2026-2050"]
    table("ranking", ["Screens / F share", "Rank", "Score (SD)", "Courses", "Seeds ranked first (%)", "Weight sets ranked first"],
          [23, 10, 15, 14, 18, 20],
          [[label(r["strategy"]), r["topsis_rank"], fmt(r["topsis_closeness"],1,3)+" ("+fmt(r["topsis_closeness_sd"],1,3)+")",
            fmt(r["treatment_courses"]), fmt(r["p_topsis_top"],100,0),
            f'{sum(w["top_strategy"]==r["strategy"] for w in weights)} of {len(weights)}']
           for r in sorted(ranks,key=lambda r:int(r["topsis_rank"]))])
    sens, extra = [], []
    for title, path in [("Main", ""), ("Prison from 2019", "_j2019"), ("Prison 0%", "_jcov/j000"),
                        ("Prison 50%", "_jcov/j050"), ("Prison 90%", "_jcov/j090"),
                        ("Capacity 60%", "_linkage/l060"), ("Capacity 80%", "_linkage/l080"),
                        ("NC and CC only", "_stages/early"), ("No ribavirin", "_regimen/norbv"),
                        ("With ribavirin", "_regimen/rbv"), ("Varying entry", "_inflow"),
                        ("Genotype 3 at 10%", "_gt3/rho010"), ("Genotype 3 at 50%", "_gt3/rho050")]:
        folder = Path(str(OUT)+path)
        s = scenarios(folder)
        with open(track(folder/"scenario_2030_draws.csv")) as f:
            pairs=review.by_draw(csv.DictReader(f))
        losses=review.contrast(pairs,8000,"incidence_reduction",100,True)
        gains=review.contrast(pairs,8000,"mortality_reduction",100)
        costs=review.contrast(pairs,8000,"total_discounted_cost_2026_2030_sgd",1e-6)
        extra.append([title,review.interval(losses),review.interval(gains),review.interval(costs),
                      fmt(sum(x>0 and y>0 for x,y in zip(losses,gains)))])
        pairs = [" / ".join(fmt(s[i][k+"_reduction"],100,1) for k in ("incidence", "mortality"))
                 for i in ["J_only","S8000_F25","S8000_F75","SInf"]]
        sens.append([title,*pairs,sum(float(s[i]["incidence_reduction"])>=0.8 for i in ids[1:-1])])
    table("sensitivity", ["Assumption", "Prison only", "F 25%", "F 75%", "Everyone", "Capped strategies meeting infection benchmark"],
          [20, 16, 16, 16, 16, 16], sens)
    table("contrast_check",["Assumption","Acquisition loss (points)","Mortality gain (points)","Extra spending (S$ million)","Both signs"],[22,22,22,23,11],extra)
    def value(r,k):
        if r["input"] in ("lambda2","lambda3"):
            return "Table A"
        return r[k].split(";")[0]
    source = ["boelen2014","micallef2006","grebely2014","zhao2019","lim2018","lim2018","lim2018",
              "kanwal2014","kanwal2014","vandermeer2012","morgan2013","pageaux2022","lim2018","lim2018",
              "pageaux2022","dang2020","vansanten2014","lee2012","pawlotsky2020","pawlotsky2020",
              "xiao2025","pawlotsky2020","xiao2025","pawlotsky2020"]
    inputs=[]
    for i,r in enumerate(rows("output/tornado/ranges.csv")):
        name = "Combined multiplier, viraemia" if r["input"]=="hr_extrahepatic" else r["label"]
        cols=[value(r,k) for k in ("base","low","high")]
        if r["input"] in ("q","smr"):
            cols[1]+=" (failed)"
        src = "[@"+source[i]+"]" if i<len(source) else "S1.1"
        if r["input"].startswith(("a3","ao","r3")):
            src+=" / S2.3"
        inputs.append([name,*cols,src])
    table("ranges", ["Fixed input","Base","Low","High","Basis"], [36,14,20,14,16],inputs)
    PSA_LABEL = {"kappa":"Spontaneous clearance","iota1":"Acute duration (years)","rho":"Genotype 3 share",
        "a3NC":"Response GT3, NC/CC","aoNC":"Response other GT, NC/CC","a3DCm":"Response GT3, DC (no RBV)",
        "aoDCm":"Response other GT, DC (no RBV)","a3DCp":"Response GT3, DC/HCC (RBV)","aoDCp":"Response other GT, DC/HCC (RBV)",
        "p_NC_CC":"NC to CC","p_CC_DC":"CC to DC","p_HCC":"CC/DC to HCC","r3_cirr":"GT3 ratio, cirrhosis",
        "r3_hcc":"GT3 ratio, HCC","phi_CC_DC":"Ratio after cure, CC to DC","phi_CC_HCC":"Ratio after cure, CC to HCC",
        "phi_DC_HCC":"Ratio after cure, DC to HCC","mu_DC":"Liver mortality, DC","mu_HCC":"Liver mortality, HCC",
        "psi_DC":"Mortality ratio after cure, DC","psi_HCC":"Mortality ratio after cure, HCC",
        "smr":"Non-viraemic mortality multiplier","hr_extrahepatic":"Extrahepatic ratio, viraemia"}
    def sig(x):
        return f"{float(x):.4g}"
    table("psa", ["Fixed input","Distribution","Base","2.5%","97.5%"], [24,26,16,17,17],
          [[PSA_LABEL[r["input"]], r["distribution"], sig(r["base"]), sig(r["lo95"]), sig(r["hi95"])]
           for r in rows("output/psa/psa_distributions.csv")])


QUERIES = [
    {
        "Research article": "Please confirm the full byline, author order, affiliations, corresponding author and guarantor. The existing authorship record is incomplete.",
        "Chaillon and colleagues": "Chaillon et al. support the qualitative statement about injecting history. Please add a national surveillance source with a year, definition and denominator if you have a measured Singapore percentage. The global 8.5% refers to recent injecting.",
        "A subsequent preprint": "Confirm the relationship of this manuscript to Park et al. and update the citation if a journal version is available. Identify reused data or methods for the editor.",
        "reflects a one-year screening goal": "Please confirm the dates and reach of Educate, Test, Treat! and provide annual programme totals if available. The 600 screens represent a programme goal.",
        "Starting prison treatment in 2019": "Please add a national series for prison treatment uptake and timing if available. The 2019 hospital study supports the timing of access, not the assumed annual initiation probability.",
        "Ethics and data access": "Supply the reviewing body, approval or exemption number and date, consent or waiver, data custodian permission and approved request procedure.",
        "permanent repository": "Please add the public code and aggregate data URL or DOI, software versions and any protocol registration. Keep individual records restricted.",
        "Authorship and disclosures": "Insert CRediT roles, acknowledgements, funding identifiers and funder role, conflicts and author approvals.",
        "OpenAI Codex": "Confirm tool use in earlier drafts and analyses, journal policy and human checks of the data, model, writing and citations before submission."
    },
    {
        "Singapore Prison Service records": "Confirm the record extraction period, approved data citation and analysis cohort counts against the restricted study record.",
        "late dates represent": "Confirm observed versus scheduled release dates, the last date of ascertainment and the convention for adjacent days. The reported counts come from the aggregate referee audit.",
        "These are implied counts": "Please confirm the original age definition and positive counts for the stored calibration targets. The aggregate file reports positives by admission age and the denominators for both age definitions.",
        "Reconstruction of the contact matrix": "Please supply the original matrix, table number and transformation. Smith et al. and Park et al. give related methods. I could not verify the exact six rows, the factor of four or the split of ages 50 and above.",
        "annual inputs directly": "Please confirm the exact source estimands, competing risks, background deaths and whether genotype adjustment was already included. Check numerical weights and covariance for the geometric comparator.",
        "other response assumptions": "Please provide source tables for 0.976, 0.988, 0.90 and 0.92, and justify timing and regimen in advanced disease. The mixed assumptions do not represent a clinical recommendation.",
        "0.8810": "Please reconcile the weighted value 0.8810 with 0.8818 in the archived run, and confirm the evidence for extrapolating response to HCC. The projections and model files are unchanged.",
        "published abstract": "Confirm the intended price basis, reconcile the weekly and course prices, and replace retail proxies with a local procurement source if one is available.",
        "The archived reference fit": "Confirm software versions and the model release identifier. The archived run uses 13 parameters, fixed priors, a 10-year equilibrium comparison and a 2026 main start. Some older repository notes describe a different design."
    }
]


def word_comments(file, queries):
    with zipfile.ZipFile(file) as z:
        files = {key:z.read(key) for key in z.namelist()}
    ns = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
    doc = files["word/document.xml"].decode()
    comments = []
    pending = dict(queries)

    def annotate(match):
        p = match.group()
        visible = html.unescape(re.sub("<[^>]+>", "", p))
        if "<w:drawing>" in p or visible.startswith("Table "):
            p = re.sub(r"(<w:pPr>(?:<w:pStyle [^>]*/>)?)", r"\1<w:keepNext/>",p,count=1)
        for phrase in list(pending):
            if phrase not in visible:
                continue
            n = len(comments)
            note = html.escape(pending.pop(phrase))
            comments.append(f'<w:comment w:id="{n}" w:author="Author query" w:initials="AQ"><w:p><w:r><w:t>{note}</w:t></w:r></w:p></w:comment>')
            start = p.find("</w:pPr>")+8 if "</w:pPr>" in p else p.index(">")+1
            p = (p[:start] + f'<w:commentRangeStart w:id="{n}"/>' + p[start:-6] +
                 f'<w:commentRangeEnd w:id="{n}"/><w:r><w:commentReference w:id="{n}"/></w:r></w:p>')
        return p

    doc = re.sub(r"<w:p(?: [^>]*)?>.*?</w:p>", annotate, doc, flags=re.S)
    if "<w:sdtContent>" in doc:
        # Populate the table of contents for readers without Word field updates.
        headings = re.findall(r'<w:p><w:pPr><w:pStyle w:val="Heading1" ?/></w:pPr>(.*?)</w:p>',doc)
        toc = ''.join('<w:r><w:t>'+re.sub('<[^>]+>','',h)+'</w:t><w:br/></w:r>' for h in headings)
        doc = doc.replace('<w:fldChar w:fldCharType="separate" /><w:fldChar w:fldCharType="end" />',
                          '<w:fldChar w:fldCharType="separate" /></w:r>'+toc+'<w:r><w:fldChar w:fldCharType="end" />',1)
    if pending:
        raise ValueError(pending)
    def style_table(m):
        t = m.group()
        t = re.sub(r'<w:r>(?!<w:rPr>)','<w:r><w:rPr><w:sz w:val="18"/></w:rPr>',t)
        t = t.replace('<w:trPr>', '<w:trPr><w:cantSplit/>')
        return t
    doc = re.sub(r"<w:tbl>.*?</w:tbl>",style_table,doc,flags=re.S)
    doc = re.sub(r'<w:pgSz [^>]*/>', '<w:pgSz w:w="11906" w:h="16838"/>', doc)
    doc = re.sub(r'<w:pgMar [^>]*/>', '<w:pgMar w:top="1200" w:bottom="1200" w:left="1200" w:right="1200" w:header="600" w:footer="600" w:gutter="0"/>',doc)
    if '<w:pgSz ' not in doc:
        doc = doc.replace('</w:sectPr>', '<w:pgSz w:w="11906" w:h="16838"/><w:pgMar w:top="1200" w:bottom="1200" w:left="1200" w:right="1200" w:header="600" w:footer="600" w:gutter="0"/></w:sectPr>')
    doc = doc.replace('<w:sectPr>', '<w:sectPr><w:footerReference w:type="default" r:id="rPageNumbers"/>')
    files["word/document.xml"] = doc.encode()
    files["word/comments.xml"] = (f'<w:comments xmlns:w="{ns}">'+''.join(comments)+'</w:comments>').encode()
    files["word/footer1.xml"] = (f'<w:ftr xmlns:w="{ns}"><w:p><w:pPr><w:jc w:val="right"/></w:pPr>'
        '<w:r><w:t xml:space="preserve">Hepatitis C screening after release in Singapore     •     </w:t></w:r>'
        '<w:fldSimple w:instr="PAGE"/></w:p></w:ftr>').encode()
    for key, kind, rid in [("comments","comments","rQueries"), ("footer1","footer","rPageNumbers")]:
        rel = "word/_rels/document.xml.rels"
        typ = "[Content_Types].xml"
        if f'Target="{key}.xml"' not in files[rel].decode():
            files[rel] = files[rel].replace(b'</Relationships>',(f'<Relationship Id="{rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/{kind}" Target="{key}.xml"/></Relationships>').encode())
        if f'/word/{key}.xml' not in files[typ].decode():
            files[typ] = files[typ].replace(b'</Types>',(f'<Override PartName="/word/{key}.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.{kind}+xml"/></Types>').encode())
    with zipfile.ZipFile(file,"w",zipfile.ZIP_DEFLATED) as z:
        for key, value in files.items():
            if key.endswith((".xml",".rels")):
                ET.fromstring(value)
            z.writestr(key,value)


HEADER = r"""
\usepackage{xurl,needspace,fancyhdr,etoolbox}
\definecolor{ink}{HTML}{174F5B}
\usepackage{titlesec}
\titleformat*{\section}{\large\bfseries\sffamily\color{ink}}
\titleformat*{\subsection}{\normalsize\bfseries\sffamily\color{ink}}
\setlength{\headheight}{15pt}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\small\sffamily\color{ink} Hepatitis C screening after release in Singapore}
\fancyhead[R]{\small\sffamily Draft for author review}
\fancyfoot[C]{\small\thepage}
\setlength{\tabcolsep}{3pt}
\AtBeginEnvironment{longtable}{\small\renewcommand{\arraystretch}{1.15}}
\setlength{\emergencystretch}{3em}
\widowpenalty=6000
\clubpenalty=6000
\raggedbottom
"""


def prepare(path):
    track(path)
    text = path.read_text()
    for key, value in TABLES.items():
        start, end = "<!-- "+key+" -->", "<!-- /"+key+" -->"
        block = start+"\n\n"+value+"\n\n"+end
        text = text.replace("{{"+key+"}}",block)
        text = re.sub(start+".*?"+end, lambda _: block, text, flags=re.S)
    if text != path.read_text():
        path.write_text(text)
        track(path)
    for img in re.findall(r"!\[.*?\]\((.*?)\)",text):
        track(img)
    return text.replace("S$",r"S\$")


def pdf_text(text):
    text = re.sub(r'(^!\[.*?\n\n\*\*Fig .+?$)',lambda m:
                  "```{=latex}\n\\begin{minipage}{\\linewidth}\n```\n\n"+m[1]+"\n\n```{=latex}\n\\end{minipage}\n```\n",text,flags=re.M)
    text = re.sub(r"^\*\*Table ",lambda _: "\\Needspace{8\\baselineskip}\n\n**Table ",text,flags=re.M)
    for key, lines in {"1":13,"2":14,"F1":14,"F2":21,"A":13,"B":13,"C":10,"D":11,"E":20,"F":13,"G":22,"H":22,"I":22,"J":13,"K":19,"L":32}.items():
        text = text.replace("\\Needspace{8\\baselineskip}\n\n**Table "+key+".", "\\Needspace{"+str(lines)+"\\baselineskip}\n\n**Table "+key+".")
    text = re.sub(r"^# (S[0-9]+\. )", lambda m: "\\Needspace{7\\baselineskip}\n\n"+m[0],text,flags=re.M)
    text = text.replace("## S1.2. Calibration", "\\Needspace{17\\baselineskip}\n\n## S1.2. Calibration")
    text = text.replace("# S8. Sensitivity analyses", "\\clearpage\n\n# S8. Sensitivity analyses")
    text = text.replace("**Table K1.", "\\Needspace{24\\baselineskip}\n\n**Table K1.")
    text = text.replace("## S3.4. Baseline", "\\Needspace{16\\baselineskip}\n\n## S3.4. Baseline")
    text = text.replace("\n# References", "\n\\Needspace{10\\baselineskip}\n\n# References")
    return text.replace("\n# Author summary", "\n\\clearpage\n\n# Author summary")


def render():
    make_tables()
    diagnostics=review.predictive()
    if not diagnostics.strip().startswith("0.2145"):
        raise ValueError("Review predictive results in S3.5")
    bib, style = track("docs/references.bib"), track("docs/plos.csl")
    track(__file__)
    track(HERE/"Response.md")
    for source in ["scripts/model/setup.R","scripts/model/sim.cpp","scripts/model/genotype.R",
                   "scripts/model/release_rate.stan","scripts/model/rearrest_rate.stan",
                   "scripts/model/preprocess.R","scripts/calibration/likelihood.R",
                   "scripts/calibration/equilibrium.R","scripts/calibration/mcmc.R",
                   "scripts/decision_analysis.R","scripts/scenarios_2026.R","output/calibration/r_20261103_agepop/targets.json",
                   "scripts/calibration/model_metrics.R","scripts/check_calibration.R",
                   "scripts/run_mcmc_reference.R","scripts/run_calibration.R","scripts/tornado.R",
                   HERE/"review.py",HERE/"paired-outcomes.csv.gz",FIT/"model_prediction_2015_age_draws.csv",
                   OUT/"scenario_2030_draws.csv", review.ALT/"scenario_2030_draws.csv",
                   "output/tornado/failed_runs.csv","output/tornado/tornado_results.csv",
                   "output/decision_analysis/topsis_weight_sensitivity.csv",
                   "data/scenario_policy_config.json","output/prison_2015_counts.csv",
                   OUT / "scenario_annual_services_costs.csv",OUT / "cost_evidence.csv",
                   OUT / "scenario_trajectories_long.csv", FIT / "mcmc_run_config.json",
                   FIT / "mcmc_chain_summary.csv",FIT / "covariance_drift.csv","output/tornado/pass_flips.csv",
                   "output/decision_analysis/single_criterion_optimum.csv","output/decision_analysis/subset_stability.csv","output/psa/psa_distributions.csv","docs/summary_results.md","MANUAL.md"]:
        track(source)
    for local in [HERE/"rebuttal.md",review.CAL/"r_20261215_prisonpwid/predictions.csv",
                  review.CAL/"r_20261215_prisonpwid/solutions.csv",review.CAL/"r_20261215_prisonpwid/targets.json"]:
        if local.exists():
            track(local)
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        tmp = Path(tmp)
        # Embed the vector diagram in the PDF and a print-resolution copy in Word.
        track("Model schematic.pptx")
        diagram = track(HERE/"model.tex")
        subprocess.run(["xelatex","-halt-on-error","-interaction=batchmode",
                        "-output-directory="+str(tmp),diagram],check=True)
        subprocess.run(["pdftocairo","-png","-singlefile","-r","400",
                        str(tmp/"model.pdf"),str(tmp/"model")],check=True)
        (tmp/"model.png").replace(HERE/"model.png")
        # Preserve access dates for online price and surveillance records.
        local_style = tmp/"study.csl"
        local_style.write_text(Path(style).read_text().replace(
            '<if type="article-newspaper article-magazine" match="any">\n              <group delimiter=" " suffix=".">',
            '<if variable="accessed">\n              <group delimiter=" " suffix=".">'))
        style = str(local_style)
        header = tmp/"head.tex"
        header.write_text(HEADER)
        for i, name in enumerate(NAMES):
            body = prepare(HERE/(name+".md"))
            for ext in ["docx","pdf"]:
                out = tmp/(name+"."+ext)
                cmd = ["pandoc","--from=markdown-implicit_figures","--citeproc",
                       "--bibliography="+bib,"--csl="+style,"-M","lang=en-GB","-o",str(out)]
                if i:
                    cmd += ["--toc","--toc-depth=1"]
                content = body
                if ext=="pdf":
                    cmd += ["--pdf-engine=xelatex","-H",str(header),"-V","geometry:margin=22mm",
                            "-V","papersize:a4","-V","fontsize:11pt"]
                    content = pdf_text(body.replace("docs/result/model.png",str(tmp/"model.pdf")))
                subprocess.run(cmd, input=content,text=True,check=True)
                if ext=="docx":
                    word_comments(out, QUERIES[i])
                out.replace(HERE/out.name)
    claims = {}
    for name in NAMES:
        section = "Front matter"
        for no, line in enumerate((HERE/(name+".md")).read_text().splitlines(), 1):
            if line.startswith("#"):
                section = line.lstrip("# ")
            if not line or not (re.search(r"\d|@[a-z]", line)) or line.startswith(("#","!")):
                continue
            digest = hashlib.sha256(line.encode()).hexdigest()
            claims[f"{name[0]}{no:04}"] = {"section":section, "line":no, "sha256":digest,
                "references":re.findall(r"@([a-zA-Z0-9_]+)",line)}
    report = {"status":"Draft. Author verification and approval pending.",
              "sha256":SOURCES, "numeric_or_cited_lines":claims, "human_verified":False, "queries":dict(zip(NAMES,QUERIES)),
              "evidence":{"S1":"Prison aggregates, survival models and target JSON",
                          "S2–S4":"Model, calibration source and posterior diagnostics",
                          "S5–S6":"Main scenario summaries, trajectories and cost evidence",
                          "S7":"Decision criteria and budget tables","S8":"Scenario variants and tornado outputs"},
              "predictive_check":diagnostics, "coverage":"Modelling study with programme spending. No utility analysis. Ethics, author roles, data access, source queries and journal checks outstanding."}
    (HERE/"provenance.json").write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n")


def checklist():
    source=(HERE/"Response.md").read_text()
    title="Reporting checklist for the revised article"
    body="# "+title+"\\n"+source.split("## "+title,1)[1]
    subprocess.run(["pandoc","-f","markdown","-o","docs/S1_Checklist.docx"],
                   input=body,text=True,check=True)


if __name__ == "__main__":
    if sys.argv[1:]==["--checklist"]:
        checklist()
    else:
        render()
