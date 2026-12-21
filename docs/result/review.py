"""Reproduce the referee contrasts from saved aggregate outputs, with no patient data."""
import csv
import gzip
import io
import json
import math
from pathlib import Path
from statistics import median, quantiles
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "output/scenarios_2026"
ALT = ROOT / "output/scenarios_2026_j2019"
CAL = ROOT / "output/calibration"
TOR = ROOT / "output/tornado"


def interval(values, digits=1):
    q = quantiles(values, n=40, method="inclusive")
    return ("{:,.%df} ({:,.%df}–{:,.%df})" % (digits, digits, digits)).format(
        median(values),q[0],q[-1])


def by_draw(reader, expected=2000):
    result = {}
    for r in reader:
        arm = result.setdefault(r["scenario_id"], {})
        key = r["seed"], r["draw"]
        if key in arm:
            raise ValueError("Repeated strategy, seed and draw")
        arm[key] = r
    keys = result["J_only"].keys()
    if len(result)!=17 or len(keys)!=expected or any(d.keys()!=keys for d in result.values()):
        raise ValueError("Incomplete scenario pairs")
    return result


def cumulative():
    # Keep the minimum numeric series needed to reproduce the reported comparisons.
    small = HERE / "paired-outcomes.csv.gz"
    local = OUT / "scenario_cumulative_draws.csv"
    if not small.exists():
        fields = ["seed","draw","scenario_id"] + [
            k+"_2026_"+str(y) for y in [2030,2050] for k in
            ["new_infections","liver_deaths","programme_cost_sgd"]]
        with local.open() as f:
            tab = io.StringIO()
            writer = csv.DictWriter(tab, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(csv.DictReader(f))
        small.write_bytes(gzip.compress(tab.getvalue().encode(),mtime=0))
    with gzip.open(small,"rt") as f:
        return by_draw(csv.DictReader(f))


def contrast(data,n,field,factor=1,reverse=False):
    a,b = (data[f"S{n}_F{z}"] for z in (25,75))
    return [(float(a[k][field])-float(b[k][field]))*factor*(-1 if reverse else 1) for k in a]


def report():
    cum = cumulative()
    annual, totals, caps = [], [], []
    for year, folder in [(2026,OUT),(2019,ALT)]:
        with (folder/"scenario_2030_draws.csv").open() as f:
            e = by_draw(csv.DictReader(f))
        for n in (8000,600):
            infections = contrast(e,n,"incidence_reduction",100,True)
            deaths = contrast(e,n,"mortality_reduction",100)
            costs = contrast(e,n,"total_discounted_cost_2026_2030_sgd",1e-6)
            annual.append([year,f"{n:,}",interval(infections),interval(deaths),interval(costs),
                           sum(a>0 and b>0 for a,b in zip(infections,deaths))])
        if year==2019:
            continue
        for n in (8000,600):
            for h in [2030,2050]:
                col = "_2026_"+str(h)
                inf = contrast(cum,n,"new_infections"+col)
                death = contrast(cum,n,"liver_deaths"+col,reverse=True)
                cost = contrast(cum,n,"programme_cost_sgd"+col,1e-6)
                if h==2030 and max(abs(a-b) for a,b in zip(cost,contrast(e,n,"total_discounted_cost_2026_2030_sgd",1e-6)))>1e-5:
                    raise ValueError("Cost comparisons differ between archives")
                totals.append([f"{n:,}",h,interval(inf,0),interval(death,0),interval(cost)])
        for cap in (500,550):
            candidates=[]
            for arm,d in cum.items():
                cost = [float(r["programme_cost_sgd_2026_2050"])/1e6 for r in d.values()]
                fails = {k for k in d if float(e[arm][k]["incidence_reduction"])<0.8}
                over = {k for k in d if float(d[k]["programme_cost_sgd_2026_2050"])>cap*1e6}
                if len(fails)<=200 and len(over)<=400:
                    candidates.append((median(float(r["liver_deaths_2026_2050"]) for r in d.values()),
                                       arm,len(over)/20,len(fails)/20,len(over|fails)/20))
            caps.append([cap,*min(candidates)])
    if [r[2] for r in caps] != ["S8000_F75","S8000_F75"]:
        raise ValueError("Revisit the spending comparisons in S7")
    return annual, totals, caps


def checks():
    with (TOR/"failed_runs.csv").open() as f:
        if {r["run"] for r in csv.DictReader(f)}!={"q_low","smr_low"}:
            raise ValueError("Review one-way endpoint failures and Table L")
    with (TOR/"tornado_results.csv").open() as f:
        if len(list(csv.DictReader(f)))!=901:
            raise ValueError("Incomplete one-way results")
    target = json.loads((CAL/"r_20261103_agepop/targets.json").read_text())
    with (ROOT/"output/prison_2015_counts.csv").open() as f:
        records = list(csv.DictReader(f))
    num = [p*int(r["n_in_prison"]) for p,r in zip(target["seroprevalence"],records)]
    if any(abs(i-j)>1e-6 for i,j in zip(num,[13,192,242,364,296,63])) or sum(int(r["positive"]) for r in records)!=1165:
        raise ValueError("Revisit age and numerator audit")
    if round(-math.log1p(-0.43),4)!=0.5621 or round(1-math.exp(-0.43),4)!=0.3495:
        raise ValueError("Annual mortality conversions")
    if "prison_pwid" in target:
        raise ValueError("Wrong target version for scenario comparisons")


if __name__ == "__main__":
    checks()
    for rows in report():
        for r in rows:
            print(*r)


def predictive():
    """Replicate the fitted observation distribution using base R and the frozen age cache."""
    code = r'''
    d=read.csv("output/calibration/mcmc_reference/model_prediction_2015_age_draws.csv")
    stopifnot(nrow(d)==2000,all(d$equilibrium_pass==1))
    y=scan(file("stdin"),quiet=TRUE)
    stopifnot(length(y)==13)
    set.seed(20261215)
    p=as.matrix(d[paste0("p",1:6)])
    phi=PHI; sdl=SDL; N=sum(y[7:12])
    # First arrests are fitted as an age composition: model shares q scaled to the target total N.
    q=as.matrix(d[paste0("fa",1:6)]); q=q/rowSums(q); m=N*q
    b=matrix(rbeta(length(p),phi*p,phi*(1-p)),ncol=6)
    n=t(apply(q,1,function(r) rmultinom(1,N,r)))
    a=rlnorm(nrow(d),log(d$community),sdl)
    sims=cbind(b,n,a)
    fit=cbind(p,m,d$community)
    discrepancy=function(x) {
      rowSums((x[,1:6]-p)^2/(p*(1-p)/(phi+1)))+
      rowSums((x[,7:12]-m)^2/m)+
      (log(x[,13]/d$community)/sdl)^2
    }
    cat(mean(discrepancy(sims)>=discrepancy(matrix(y,nrow(d),13,byrow=TRUE))),"\n")
    print(round(apply(fit,2,median)-y,4))
    print(round(colMeans(sweep(sims,2,y,"-")<=0),4))
    ages=c("<20","20–29","30–39","40–49","50–59","60+")
    png("docs/result/calibration-check.png",width=2400,height=1040,res=205)
    layout(matrix(1:3,nrow=1), widths=c(1,1,.8))
    par(mar=c(3.1,4.2,3.3,1),oma=c(2.1,0,0,0),mgp=c(2.4,.6,0),tcl=-.25,las=1,cex.axis=.96)
    for(i in 1:3) {
      ix=list(1:6,7:12,13)[[i]]
      mul=c(100,1,1)[i]
      limits=function(v) t(apply(v[,ix,drop=FALSE]*mul,2,quantile,c(.025,.5,.975)))
      r=limits(sims); f=limits(fit); o=y[ix]*mul; z=seq_along(ix)
      plot(z,o,ylim=c(0,max(o,r,f)*1.05),xlim=c(.5,length(z)+.5),type="n",xaxt="n",
           bty="l",xlab="",ylab=c("Per cent",paste0("Arrests (composition of ",N,")"),"People")[i])
      abline(h=axTicks(2),col="#eeeeee")
      axis(1,z,if(i==3)"D + F" else ages,cex.axis=.83)
      title(main=c("A   Prison antibody target","B   First imprisonment proxy","C   Community PWID")[i],adj=0,cex.main=1.05)
      segments(z-.07,r[,1],z-.07,r[,3],col="#89B8BF",lwd=5)
      segments(z+.07,f[,1],z+.07,f[,3],col="#104B57",lwd=2)
      points(z+.07,f[,2],pch=16,col="#104B57")
      points(z-.07,o,pch=18,cex=1.3,col="#AD4213")
    }
    par(fig=c(0,1,0,1),mar=rep(0,4),oma=rep(0,4),new=TRUE)
    plot.new()
    legend("bottom",legend=c("Calibration target","Replicated observation (95%)","Fitted median and 95% interval"),
      col=c("#AD4213","#89B8BF","#104B57"),lwd=c(NA,5,2),pch=c(18,NA,16),horiz=TRUE,bty="n",cex=1.08)
    invisible(dev.off())
    '''
    target=json.loads((CAL/"r_20261103_agepop/targets.json").read_text())
    y=target["seroprevalence"]+target["first_arrests"]+[target["community_pwid"]]
    code=code.replace("PHI",str(target["beta_precision"])).replace("SDL",str(target["community_pwid_log_sd"]))
    return subprocess.check_output(["Rscript","--vanilla","-e",code],cwd=ROOT,
                                   input=" ".join(map(str,y))+"\n",text=True)
