# =============================================================================
# si_text.py — S1 Text (technical appendix) for the PLOS Medicine article. Numbers come from
# Facts; parameter values are read from setup.R.
# =============================================================================
from fmt import F, pct, ui, col, red, money, n0, interval, cap_word, scen_label, WORDS, lc

AGES = ["<20", "20–29", "30–39", "40–49", "50–59", "60+"]


def build(reg, f):
    from registry import Doc
    d = Doc(reg, "si")
    s = f.summ; caps = f.cfg["annual_screening_totals"]; shares = [round(100 * x) for x in f.cfg["f_allocation_fractions"]]
    st = f.setup
    d.raw("---\ntitle: \"S1 Text. Technical appendix\"\nsubtitle: \"Whom to test, where and how intensively: prison treatment and post-release screening to eliminate hepatitis C among people who inject drugs in Singapore. A modelling study with multi-criteria decision analysis\"\n---")
    d.raw("Tables and figures in this appendix are numbered Table A, Table B and so on, and Fig A, Fig B and so on.")

    # ---------------- 1 model ----------------
    d.h(1, "1. Model")
    d.h(2, "1.1 Compartments")
    d.p("The state $y_{s,k,h,i}$ counts people in group $s$ (D, J, F or X), liver stage $k$ (1 non-cirrhotic, 2 compensated cirrhosis, 3 decompensated cirrhosis, 4 hepatocellular carcinoma), HCV state $h$ (u susceptible, a acute, c chronic, t on treatment, r recovered) and age group $i$ (1–6). There are 480 compartments.", ("sim",), kind="method")
    d.p("Recovered people (r), after spontaneous clearance or treatment, remain antibody positive and can be reinfected. Susceptible people are in stage 1 only. Recovered people keep the liver stage they had when they cleared.", ("sim",), kind="method")
    d.h(2, "1.2 Transmission")
    d.p("The force of infection in age group $i$ is $\\gamma_i = q \\sum_j \\tilde C_{ij} \\, \\dfrac{a_j + c_j}{N_j}$, where $a_j$ and $c_j$ are the acute and chronic people and $N_j$ is everyone in D and F in age group $j$, and $\\tilde C_{ij} = C_{ij} e^{\\theta_i}$ is the base contact matrix with row $i$ multiplied by the calibrated factor $e^{\\theta_i}$. Susceptible and recovered people in D and F become acute at rate $\\gamma_i$. People in J and X are not infected.",
        ("sim", "likelihood"), kind="method")
    d.h(2, "1.3 Movement between groups")
    d.p("New injectors enter D (state u, stage 1) at rate $s_i \\beta_i$ per year, where $\\beta_i$ is the 2015 Central Narcotics Bureau count of new drug abusers in age group $i$ and $s_i \\ge 1$ is a calibrated entry scale. Entry is the same in every year.", ("sim", "setup", "likelihood"), kind="method")
    d.p("People leave D for J at the first-arrest rate $\\lambda^{(1)}_i = c\\,\\lambda^{(3)}_i$ and leave F for J at the re-arrest rate $\\lambda^{(3)}_i$. People leave J at the release rate $\\lambda^{(2)}_i$; a share $\\pi$ goes to F and $1-\\pi$ to X. People in X do not return to J. Every group ages from age group $i$ to $i+1$ at rate 1/10 per year.",
        ("sim", "setup"), kind="method")
    d.h(2, "1.4 Natural history and treatment")
    d.p("Acute infection lasts on average $\\iota_1$; a share $\\kappa$ clears to r and the rest become chronic. Chronic people progress from stage 1 to 2 and from stage 2 to 3 or 4, and from 3 to 4, at rates $p^{*} = (\\rho\\, r_3 + 1 - \\rho)\\,p$ that weight the genotype 3 relative risk $r_3$ by the genotype 3 share $\\rho$. Recovered people in stages 2 and 3 progress at $\\phi\\, p^{*}$.",
        ("sim", "setup"), kind="method")
    d.p("Chronic people start treatment at rate $\\tau_{s,k}$ (zero in D, and zero before prison treatment starts: 2026 in the main analysis, 2019 in the sensitivity analysis). Treatment lasts on average $\\iota_2$; a share $\\alpha_k$ (sustained virological response) moves to r and the rest return to c.", ("sim",), kind="method")
    d.h(2, "1.5 Mortality")
    d.p("Each cause of death has one route. Everyone dies of causes other than liver disease at $\\mu_i\\,\\sigma_h$, where $\\mu_i$ is the 2015 Singapore death rate in age group $i$ and $\\sigma_n$ is the standardised mortality ratio of people who use drugs without HCV or HIV infection, which contains almost no liver deaths; viraemic people (a, c, t) have $\\sigma_v = \\sigma_n$ times the hazard ratio of extrahepatic death for viraemic infection. Liver deaths occur only in stages 3 and 4, at $\\mu_{DC}$ or $\\mu_{HCC}$, multiplied by $\\psi_{DC}$ or $\\psi_{HCC}$ after cure (state r only; people on treatment keep the untreated rate). $\\psi$ are adjusted hazard ratios of liver-related death for sustained virological response against none.",
        ("sim", "setup"), kind="method")
    d.h(2, "1.6 Numerical solution and equilibrium")
    d.p("The equations were integrated with a fourth-order Runge–Kutta method and a step of one day. Negative values were set to zero after each step, and ageing was applied after each step. Each run started from a seed population in D and ran for 150 model years; model year 150 is 2015.", ("sim", "setup", "targets"), kind="method")
    d.p("A run was accepted as being at equilibrium in 2015 if, between model years 140 and 150, the prison population of every age group changed by at most 1% on the log scale, prison seroprevalence by at most 0.5 percentage points, total HCV, decompensated cirrhosis and carcinoma counts by at most 1%, and every compartment by at most 2%. Runs that failed had zero posterior density.",
        ("equilibrium", "likelihood"), kind="method")

    # ---------------- 2 parameters ----------------
    d.h(1, "2. Fixed parameters")
    d.p("Table A lists the fixed parameters. They are the values used by the model code.", ("setup",), kind="method")
    d.raw("**Table A. Fixed parameters.**")
    mu = st("mu"); lam2 = st("lambda2"); lam3 = st("lambda3")
    rows = [  # (parameter, value, citation keys, note)
        ["Transmission probability per sharing event, $q$", f"{st('q')}", ["boelen2014"], ""],
        ["Spontaneous clearance, $\\kappa$", f"{st('kappa')}", ["micallef2006"], ""],
        ["Mean acute duration, $\\iota_1$", "180 days", ["fasano2024"], ""],
        ["Mean treatment duration, $\\iota_2$", "84 days (12 weeks)", [], "Regimen length"],
        ["Genotype 3 share, $\\rho$", f"{st('rho')}", ["zhao2019"], ""],
        ["Sustained response, stages 1–2", f"{st('alpha_NC')}", ["pawlotsky2020"], ""],
        ["Sustained response, stage 3, without ribavirin (scenarios)", f"{st('alpha_DC_neg')}", ["xiao2025"], ""],
        ["Sustained response, stage 4", f"{st('alpha_HCC')}", [], "Assumed equal to stage 3 with ribavirin"],
        ["Progression, stage 1 to 2 (per year)", f"{st('p_NC_CC')}", ["thein2008"], ""],
        ["Progression, stage 2 to 3; 2 to 4; 3 to 4 (per year)", f"{st('p_CC_DC')}; {st('p_CC_HCC')}; {st('p_DC_HCC')}", ["lim2018"], ""],
        ["Genotype 3 relative risk, to cirrhosis; to carcinoma", f"{st('r3_NC_CC')}; {st('r3_CC_HCC')}", ["kanwal2014"],
         "Derived from the genotype-specific hazard ratios: genotype 3 against a prevalence-weighted geometric mean of genotypes 1, 2 and 4"],
        ["Relative progression after cure, 2 to 3; 2 to 4; 3 to 4", f"{st('phi_CC_DC')}; {st('phi_CC_HCC')}; {st('phi_DC_HCC')}", ["vandermeer2012", "morgan2013"], "last value assumed"],
        ["Liver mortality, stage 3; stage 4 (per year)", f"{st('mu_DC')}; {st('mu_HCC')}", ["lim2018"], ""],
        ["Relative liver mortality after cure, stage 3; stage 4", f"{st('psi_DC')}; {st('psi_HCC')}", ["pageaux2022", "dang2020"], "liver-related death"],
        ["Mortality ratio of people who use drugs, $\\sigma_n$ (HCV and HIV uninfected)", f"{st('smr_nonviraemic')}", ["vansanten2014"], "All-cause; applied to everyone"],
        ["Extrahepatic mortality hazard ratio, viraemic", f"{st('smr_viraemic') / st('smr_nonviraemic'):.2f}", ["lee2012"],
         "HCV RNA positive against antibody negative, adjusted; $\\sigma_v = \\sigma_n \\times$ this ratio"],
        ["Background death rate by age (per 1,000 per year)", "; ".join(f"{1000 * m:.2f}" for m in mu), ["singstat_m810141", "singstat_m810011"],
         "Singapore residents, 2015; 60+ is the population-weighted rate for ages 60–74"],
        ["Release rate by age (per year)", "; ".join(f"{x:.3f}" for x in lam2), [], "Prison records (Section 3)"],
        ["Re-arrest rate by age (per year)", "; ".join(f"{x:.3f}" for x in lam3), [], "Prison records (Section 3)"],
        ["Probability of eventual re-arrest, $\\pi$", f"{st('pi_recid')}", [], "Prison records (Section 3)"],
        ["Entry into D by age, $\\beta_i$ (per year)", "; ".join(f"{x:.1f}" for x in f.beta), ["singstat_drug", "singstat_m891521"],
         f"2015 new drug abusers × {f.pwid_share:.4f}, the share mainly using heroin or methamphetamine"],
    ]
    d.raw("| Parameter | Value | Source |")
    d.raw("|---|---|---|")
    for name, val, keys, note in rows:
        src = "; ".join(x for x in ([f"[{'; '.join('@' + k for k in keys)}]"] if keys else []) + ([note] if note else []))
        d.p(f"| {name} | {val} | {src} |", ("setup",) + tuple(keys), kind="method")
    d.raw("The base contact matrix $C$ is given in the model code; its source is to be documented by the authors.")

    # ---------------- 3 prison rates ----------------
    d.h(1, "3. Prison rate estimation")
    d.p(f"Singapore Prison Service records were restricted to people ever held for drug consumption. Consecutive stays with no gap were merged. This gave {n0(f.sps_people)} people and {n0(f.sps_stays)} stays with admissions from {f.sps_first} to {f.sps_last}; follow-up ended on 31 December 2017.",
        ("sps", "preprocess"), kind="method")
    d.p("Release: each stay was split at the boundaries of the 10-year age groups, and a constant release hazard per age group was estimated, with a random-walk prior on the log hazards across ages.", ("stan_release", "preprocess"), kind="method")
    d.p("Re-arrest: each interval from release to the next admission, or to the end of follow-up, was split by age in the same way. A cure-type survival model estimated the probability $\\pi$ of ever being re-arrested and, for people who would be re-arrested, an age-specific hazard.", ("stan_rearrest", "preprocess"), kind="method")
    d.p(f"Both models were fitted in Stan with four chains of 4,000 sampling iterations; the largest R-hat was {max(f.rate_rhat):.3f}. Table B gives the posterior means used in the model and their 95% credible intervals.", ("rates", "release", "preprocess"), kind="method")
    d.p("**Table B. Prison rates by age (per year; posterior mean and 95% credible interval).**", ("rates",), kind="result")
    d.p("| Age group | Release, $\\lambda^{(2)}$ | Re-arrest, $\\lambda^{(3)}$ |", ("rates",), kind="result")
    d.raw("|---|---|---|")
    for i in range(1, 7):
        a, b = f.rate_ci[("lambda2", i)], f.rate_ci[("lambda3", i)]
        d.p(f"| {AGES[i - 1]} | {a[0]:.3f} ({a[1]:.3f}–{a[2]:.3f}) | {b[0]:.3f} ({b[1]:.3f}–{b[2]:.3f}) |", ("rates", "release"))
    pv = f.rate_ci[("pi", 1)]
    d.p(f"The probability of eventual re-arrest was {pv[0]:.3f} (95% credible interval {pv[1]:.3f}–{pv[2]:.3f}). In the model, people who will be re-arrested are assumed to return to injecting (F).", ("rates", "setup"))
    d.p("These rates come from everyone held for drug consumption, not only people who inject.", ("preprocess",), kind="method")

    # ---------------- 4 calibration ----------------
    d.h(1, "4. Calibration")
    d.h(2, "4.1 Targets")
    d.p("**Table C. Calibration targets, 2015.**", ("targets",), kind="result")
    d.p("| Target | <20 | 20–29 | 30–39 | 40–49 | 50–59 | 60+ |", ("targets",), kind="result")
    d.raw("|---|---|---|---|---|---|---|")
    d.p("| HCV antibody prevalence in prison | " + " | ".join(f"{100 * x:.1f}%" for x in f.tg["seroprevalence"]) + " |", ("targets",))
    d.p("| People screened in prison, end of 2015 (seroprevalence denominator) | " + " | ".join(x["screened"] for x in f.prison) + " |", ("prison",))
    d.p("| New drug abusers (Central Narcotics Bureau) | " + " | ".join(str(x) for x in f.cnb_counts) + " |", ("cnb",))
    d.p(f"| First arrests (new drug abusers × {f.pwid_share:.4f}, rounded) | " + " | ".join(str(x) for x in f.tg["first_arrests"]) + " |", ("cnb", "drug", "targets"))
    d.p(f"Community PWID (D + F + X, all ages): {f.tg['community_pwid']:,} (95% interval 1,540–7,830), network scale-up, 2019 [@quaye2023]; sensitivity analysis 11,000 (6,500–17,000) [@teo2019].", ("targets",))
    d.p(f"The share {f.pwid_share:.4f} = ({f.new_heroin} + {f.new_meth:,}) / {f.new_total:,} is the share of the 2015 new drug abusers whose main drug was heroin or methamphetamine [@singstat_m891521]. The drug table has no age breakdown, so the same share was used at every age. It scales both the entry into D (unrounded) and the first-arrest target (rounded).",
        ("drug", "setup", "targets"), kind="method")
    d.p(f"The seroprevalence targets are stored in the targets file. Recomputing them from the current processing of the prison records (positive divided by screened, Table C) gives values that differ by up to {100 * f.sero_max_diff:.1f} percentage points; the reason is not recorded and should be resolved by the authors.",
        ("targets", "prison"), kind="result", unc="moderate")
    d.p(f"The community estimate refers to {f.tg['community_pwid_year']}; because entry is constant and nobody is treated before 2019 in any analysis, the modelled 2015 value is used for that year.", ("targets", "sim"), kind="method")
    d.h(2, "4.2 Parameters and prior")
    d.raw("**Table D. Calibrated parameters and prior.**")
    d.p("| Parameter | Meaning | Prior on $\\theta$ | Bounds of the scale |", ("likelihood",), kind="result")
    d.raw("|---|---|---|---|")
    d.p("| $\\theta_1$–$\\theta_6$ | Log contact multiplier, one per age group | Normal(0, 1.5) | 0.01–1,000 |", ("likelihood",), kind="method")
    d.p("| $\\theta_7$–$\\theta_{12}$ | Log entry scale $s_i$, one per age group | Half-normal(0, 1) | 1–100 |", ("likelihood",), kind="method")
    d.p("| $\\theta_{13}$ | Log first-arrest factor $c$ | Normal(0, 0.5) | 0.5–100 |", ("likelihood",), kind="method")
    d.p("The prior was fixed before fitting and did not use the data. The same prior was used for the mode search and the MCMC.", ("likelihood",), kind="method")
    d.h(2, "4.3 Likelihood")
    d.p(f"Seroprevalence: each observed value $y_i$ follows Beta($p_i\\phi$, $(1-p_i)\\phi$) around the modelled value $p_i$, with $\\phi$ = {f.tg['beta_precision']}. "
        f"First arrests: the age composition follows a multinomial distribution, conditional on the observed total, with the age shares of the modelled flow $c\\,\\lambda^{{(3)}}_i D_i$; the total ({sum(f.tg['first_arrests'])}) follows a negative binomial distribution with mean equal to the modelled total and size {f.tg['first_arrests_nb_size']} (an assumption). "
        f"Community PWID: the log estimate follows Normal(log($D + F + X$), {f.tg['community_pwid_log_sd']}).", ("likelihood", "targets", "sim"), kind="method")
    d.h(2, "4.4 Posterior mode")
    best = f.nm_best; same = f.nm_same
    d.p(f"A Nelder–Mead search started from $\\theta$ = 0 and {len(f.nm) - 1} random perturbations of it (standard deviation {f.nm_cfg['sd_perturb']} on the log scale), each with up to {f.nm_cfg['maxit']:,} iterations and up to {f.nm_cfg['nm_restarts']} restarts. "
        + (f"{cap_word(len(same))} of the {len(f.nm)} starts reached the same mode (negative log posterior {min(F(x['objective']) for x in same):.2f} to {max(F(x['objective']) for x in same):.2f}); the other stopped at {F(f.nm_other[0]['objective']):.1f}." if f.nm_other else
         f"All {len(f.nm)} starts reached negative log posteriors within 1 of each other ({min(F(x['objective']) for x in same):.2f} to {max(F(x['objective']) for x in same):.2f})."),
        ("nm", "nm_cfg"), unc="low")
    d.p(f"At the mode, the largest absolute seroprevalence error was {100 * F(best['prevalence_max_abs_err']):.1f} percentage points, the first-arrest factor was {F(best['c_first']):.2f} and the community population was {n0(best['community_pwid'])}.", ("nm",), unc="low")
    d.h(2, "4.5 MCMC")
    acc = f.acc
    d.p(f"We used adaptive random-walk Metropolis [@haario2001] with {f.mcfg['n_chains']} chains started from independent prior draws. The initial proposal covariance was {f.mcfg['init_scale'] ** 2:g} times the prior variance. Adaptation began after {f.mcfg['adapt_start']:,} proposals, used the recent half of the warm-up, was refreshed every {f.mcfg['adapt_every']} proposals and was frozen after {f.mcfg['n_warmup']:,} warm-up proposals; {pct(f.mcfg['safety_p'], 0)} of proposals always used the initial covariance.",
        ("mcmc_cfg",), kind="method")
    d.p(f"Each chain ran {f.mcfg['max_evals_per_chain']:,} model evaluations, and every {f.mcfg['thin_storage']}th retained iteration was stored. The run took {F(f.mcfg['method_sec']) / 3600:.1f} hours. Acceptance rates were {min(acc):.2f} to {max(acc):.2f}, below the 0.15 lower limit used to flag chains, so the chains mixed slowly but converged.",
        ("mcmc_cfg", "mcmc_chain"), unc="low")
    d.p(f"All diagnostics used every retained iteration: rank-normalised split R-hat was at most {f.rhat_max:.3f}, bulk effective sample size at least {n0(f.ess_bulk_min)}, tail effective sample size at least {n0(f.ess_tail_min)}, and the Monte Carlo standard error of each mean at most {f.mcse_max:.3f} posterior standard deviations [@vehtari2021] (Table E; Fig A).",
        ("mcmc_diag",), unc="low")
    d.raw("**Table E. Posterior summaries and convergence diagnostics.**")
    d.p("| Parameter | Median (95% credible interval), natural scale | Posterior SD / prior SD | R-hat | Bulk ESS | Tail ESS |", ("mcmc_par",), kind="result")
    d.raw("|---|---|---|---|---|---|")
    diag = {x["parameter"]: x for x in f.mdiag}
    names = [f"Contact, {a}" for a in AGES] + [f"Entry scale, {a}" for a in AGES] + ["First-arrest factor $c$"]
    for i in range(1, 14):
        p = f.mpar[f"theta{i}"]; g = diag[f"theta{i}"]
        import math
        m, lo, hi = (math.exp(F(p[k])) for k in ("median", "q025", "q975"))
        g3 = lambda v: f"{v:.3g}" if v < 0.1 else f"{v:.2f}"
        d.p(f"| {names[i - 1]} | {g3(m)} ({g3(lo)}–{g3(hi)}) | {f.sd_ratio[i - 1]:.2f} | {F(g['rhat']):.3f} | {n0(g['ess_bulk'])} | {n0(g['ess_tail'])} |", ("mcmc_par", "mcmc_diag", "mcmc_cfg"), unc="low")
    d.p("SD, standard deviation; ESS, effective sample size. The prior SD is that of the truncated prior.", ("mcmc_cfg",), kind="method")
    pdm = ", ".join(f"$\\theta_{{{i}}}$" for i in f.prior_dominated)
    pdn = [lc(names[i - 1]) for i in f.prior_dominated]
    d.p(f"For {pdm} the posterior standard deviation was more than 0.7 times the prior's, so these parameters were mainly informed by the prior ({'; '.join(pdn)}). The posterior median of c ({f.c_post[0]:.2f}) was nevertheless well above the prior median of 1.",
        ("mcmc_par", "mcmc_cfg"), unc="moderate")
    d.p(f"The entry scales were close to their lower bound of 1 for ages under 60 (medians {min(v[0] for k, v in f.entry_post.items() if k < 12):.2f} to {max(v[0] for k, v in f.entry_post.items() if k < 12):.2f}); for ages 60 and over the median was {f.entry_post[12][0]:.2f} (95% credible interval {f.entry_post[12][1]:.2f}–{f.entry_post[12][2]:.2f}).", ("mcmc_par",), unc="moderate")
    d.h(2, "4.6 Fit to the targets")
    d.p(f"For each of {F(f.strata['population_D']['n_draws_used']):,.0f} posterior draws we computed the modelled 2015 targets. The 95% posterior intervals of the model values (without observation noise) overlapped the target ranges for all {f.n_ovl} targets (main text Fig 2).", ("strata", "overlap"), unc="moderate")
    d.p("**Table F. Targets against the 95% posterior interval of each modelled value.**", ("overlap",), kind="result")
    d.p("| Target | Age group | Target (95% range) | Model, 95% posterior interval |", ("overlap",), kind="result")
    d.raw("|---|---|---|---|")
    for o in f.ovl:
        sc = 100 if o["measure"] in ("seroprevalence", "first_arrest_share") else 1
        dd = 1 if sc == 100 else 0
        u = "%" if sc == 100 else ""
        # chronic_viraemic and hcc_deaths are external checks (UNVERIFIED), not likelihood targets
        meas = {"seroprevalence": "Seroprevalence", "first_arrests": "First arrests", "first_arrest_share": "Age share of first arrests",
                "first_arrests_total": "First arrests, total", "community_pwid": "Community PWID (D + F + X)",
                "chronic_viraemic": "Chronic viraemic, D + J + F + X (check)", "hcc_deaths": "HCC deaths a year (check)"}[o["measure"]]
        d.p(f"| {meas} | {o['age_group'].replace('-', '–')} | {F(o['target']) * sc:,.{dd}f}{u} ({F(o['target_lower']) * sc:,.{dd}f}–{F(o['target_upper']) * sc:,.{dd}f}) | {F(o['MCMC_lower']) * sc:,.{dd}f}–{F(o['MCMC_upper']) * sc:,.{dd}f} |", ("overlap",), unc="moderate")
    d.h(2, "4.7 Checks of the posterior")
    m = f.msbc["all"]
    d.p(f"Direct simulation-based calibration [@talts2018]: we reran the MCMC (one chain of 45,000 evaluations, 15,000 warm-up) on {m['n_datasets']} data sets simulated from prior draws. Pooled over {13 * int(m['n_datasets'])} ranks, 95% interval coverage was {F(m['coverage_95']):.2f}, 90% coverage {F(m['coverage_90']):.2f} and the mean rank {F(m['mean_rank']):.2f}. With {m['n_datasets']} data sets this guards only against gross miscalibration.",
        ("mcmc_sbc",), unc="moderate")

    # ---------------- 5 population ----------------
    d.h(1, "5. Model population in 2015")
    d.p("**Table G. Modelled population in 2015 (median and 95% credible interval across posterior draws).**", ("strata",), kind="result")
    d.raw("| Group | All people | Viraemic (a, c, t) |")
    d.raw("|---|---|---|")
    lab = {"D": "D, never imprisoned", "J": "J, in prison", "F": "F, released, injecting", "X": "X, released, stopped",
           "current_PWID": "D + F (active injectors outside prison)", "ever_PWID": "All groups"}
    for g in ["D", "J", "F", "X", "current_PWID", "ever_PWID"]:
        a, v = f.strata[f"population_{g}"], f.strata[f"active_hcv_{g}"]
        d.p(f"| {lab[g]} | {interval(a['median'], a['lower_95'], a['upper_95'])} | {interval(v['median'], v['lower_95'], v['upper_95'])} |", ("strata",), unc="moderate")
    d.p(f"The modelled prison population was not a calibration target. In the prison records, {f.j_held_2015:,} people held for drug consumption were in prison at the end of 2015, the population whose release and re-arrest rates the model uses (Section 3); {f.j_obs_2015:,} of them had a screening result and gave the seroprevalence targets.", ("strata", "prison"), unc="moderate")

    # ---------------- 6 scenarios ----------------
    d.h(1, "6. Scenario implementation")
    d.p(f"Treatment in J started on 1 January {f.j_start} in the main analysis (2019 in the sensitivity analysis) at the rate $\\tau_J = -\\ln(1 - {f.cfg['j_annual_start_probability']}) = {f.tau_j:.2f}$ per year for people with chronic infection in every stage and age. "
        f"In the coverage analysis the annual probability $p$ was {', '.join(str(p) for p in sorted(f.jcov))}, with $\\tau_J = -\\ln(1 - p)$. From 2026, people in F and X started at $\\tau_{{FX}} = -\\ln(1 - {f.cfg['fx_annual_start_probability']}) = {f.tau_fx:.2f}$ per year, but only until that year's capacity was used.",
        ("config", "scen_code", "jcov", "j2019"), kind="method")
    d.p("At the start of each year, for each of F and X, $N = u + a + c + r$ people were eligible. The number screened was the smaller of the quota and $N$. Antibody tests equalled the number screened; RNA tests equalled screened times $(a + c + r)/N$; chronic infections found, and so the year's treatment capacity, equalled screened times $c/N$.",
        ("scen_code",), kind="method")
    d.p("The solver located the moment in each year at which a group used its capacity and then stopped new starts in that group for the rest of the year. Unused capacity was not moved between F and X or carried over. The same person can be counted as screened in more than one year, and the model counts treatment courses, not people.", ("sim", "scen_code"), kind="method")
    d.p("In J, every entrant not on treatment (u, a, c, r) was counted as having an antibody test and every antibody-positive entrant (a, c, r) an RNA test; each treatment start was costed as one course and one consultation.", ("scen_code",), kind="method")
    d.p(f"New infections in a year were the infections (u and r to a, in D and F) during that calendar year, and HCV deaths the liver deaths in stages 3 and 4 (deaths from HCV-related decompensated cirrhosis and liver cancer, the deaths counted by the WHO target), summed over the year (trapezoid rule over the daily solver output). The 2015 values were one year at the calibrated equilibrium; in the main analysis the 2016–2025 values, still without treatment, differed from them by at most {100 * f.history_dev:.2f}%. Both were compared with their 2015 values.", ("scen_code", "sim", "traj"), kind="method")
    d.p(f"For each of {f.ndraw:,} posterior draws (sampling seed fixed), we ran the 2015 equilibrium, the shared 2016–2025 history and all {len(s)} scenarios to {f.end_year}, and no treatment to {f.end_year}; {int(f.valid['draws_valid']):,} of {int(f.valid['draws_requested']):,} draws were valid. The WHO targets were assessed in 2030 and the 2030 results do not depend on the end year.", ("summary", "draws_valid", "scen_code", "long"))
    d.p("In the linkage sensitivity analysis (Section 17), the year's treatment capacity in F or X was the number of chronic infections found times the linkage share $\\ell$ (1 in the main analysis, 0.8 or 0.6); people not linked stay in state c and can be found again in a later year.", ("scen_code", "linkage"), kind="method")

    # ---------------- 7 costs ----------------
    d.h(1, "7. Costs")
    d.p("**Table H. Unit costs (2026 Singapore dollars).**", ("costev",), kind="result")
    d.raw("| Item | Base | Range in sensitivity analysis | Basis |")
    d.raw("|---|---|---|---|")
    basis = {"SOF/VEL 400/100 mg": "Published price of US$2,577 per week for 12 weeks [@wong2019], converted at S$1.3066 per US$ [@sgd_rate]; not a procurement price",
             "Anti-HCV antibody": "Published clinic charge [@nhg_dsc]", "HCV RNA PCR": "Published laboratory charge [@parkway_rna]",
             "Doctor consultation": "Published clinic charge [@nhg_dsc]",
             "Ribavirin 200 mg (RBV-containing regimen sensitivity only)": "Online retail price of S$5.26 per 200 mg tablet [@sgmeds_ribavirin], 1,000 mg a day for 12 weeks with SOF/VEL in DC [@pawlotsky2020]; used only in the regimen sensitivity analysis (Section 18); no public-sector price was found"}
    for x in f.costev:
        d.p(f"| {x['item']} | S${F(x['base_cost_sgd']):,.2f} | S${F(x['low_sgd']):,.2f}–S${F(x['high_sgd']):,.2f} | {basis[x['item']]} |", ("costev",), kind="method")
    d.p("The source abstract for the drug price gives US$32,325 per 12 weeks, which differs from US$2,577 times 12 (US$30,924); we used the weekly figure. Prices were not inflated to 2026. Follow-up visits, tests of cure, care navigation and genotyping were not costed.", ("costev",), kind="method")
    d.p(f"Costs were counted in the year they occurred and discounted at {pct(f.cfg['discount_rate'], 0)} a year to 2026; numbers of tests and courses were not discounted. Costs before 2026 were not included. All costs are the programme budget (testing, consultations and drugs): they exclude the care of people with decompensated cirrhosis or liver cancer and any savings from disease averted.", ("config", "scen_code"), kind="method")

    # ---------------- 8 additional results ----------------
    d.h(1, "8. Additional results")
    d.p(f"Table I gives every scenario. Fig C shows which policies met each target at the median, Fig D the costs and treatment starts by group, and Fig E the yearly screening cascade in F and X.", ("summary",))
    d.p("**Table I. All scenarios, 2030 and 2026–2030 totals (median and 95% uncertainty interval).**", ("summary",), kind="result")
    d.p("| Policy | Draws meeting incidence target | Draws meeting mortality target | Treatment starts in F and X, 2026–2030 | Extra cost over J only, S$ million |", ("summary",), kind="result")
    d.raw("|---|---|---|---|---|")
    for k in ["J_only"] + [f"S{c}_F{x}" for c in caps for x in shares] + ["SInf"]:
        r = s[k]
        d.p(f"| {scen_label(r)} | {pct(r['who_incidence_pass_prob'], 1)} | {pct(r['who_mortality_pass_prob'], 1)} | {interval(r['fx_treatment_starts'], r['fx_treatment_starts_lo'], r['fx_treatment_starts_hi'])} | "
            f"{interval(r['incremental_discounted_cost_vs_j_only_sgd'], r['incremental_discounted_cost_vs_j_only_sgd_lo'], r['incremental_discounted_cost_vs_j_only_sgd_hi'], d=1, scale=1e-6)} |", ("summary",), unc="moderate")
    p5 = s["S5000_F25"]
    d.p(f"Cost sensitivity: with all unit prices halved or increased by half, the discounted cost of 5,000 tests a year with 25% to F was S${F(p5['cost_x0_5_sgd']) / 1e6:.1f} million or S${F(p5['cost_x1_5_sgd']) / 1e6:.1f} million; epidemiological results do not change.", ("summary", "config"), unc="moderate")

    # ---------------- 9 sensitivity: prison treatment from 2019 ----------------
    d.h(1, "9. Sensitivity analysis: prison treatment from 2019")
    sens = f.j2019
    d.p(f"This analysis repeats the main analysis with treatment in J from 1 January 2019 at the same coverage; community screening of F and X still starts in 2026. It uses the same {int(F(sens['J_only']['n_posterior_draws'])):,} posterior draws (Table J; Fig F).", ("j2019", "scen_code"), kind="method")
    d.p("**Table J. Sensitivity analysis with prison treatment from 2019: reductions in 2030 compared with 2015 and probability of meeting both targets.**", ("j2019",), kind="result")
    d.p("| Policy | Fall in new infections, % (95% UI) | Fall in HCV deaths, % (95% UI) | Draws meeting both targets |", ("j2019",), kind="result")
    d.raw("|---|---|---|---|")
    for k in ["J_only"] + [f"S{c}_F{x}" for c in caps for x in shares] + ["SInf"]:
        r = sens[k]
        d.p(f"| {scen_label(r)} | {col(r, 'incidence_reduction', scale=100, d=1, suf='%').replace(' (95% UI ', ' (')} | {col(r, 'mortality_reduction', scale=100, d=1, suf='%').replace(' (95% UI ', ' (')} | {pct(r['joint_pass_probability'], 1)} |", ("j2019",), unc="moderate")
    jt = lambda y: f.tr("J_only", y, f.j2019_traj)
    d.p(f"With prison treatment from 2019, new infections under J only were {pct(jt(2025)['incidence_ratio_2015'], 0)} of the 2015 level by 2025, against {pct(f.tr('J_only', 2025)['incidence_ratio_2015'], 0)} in the main analysis.", ("j2019_traj", "traj"), unc="moderate")

    # ---------------- 10 secondary outcome: liver and extrahepatic deaths ----------------
    order = ["J_only"] + [f"S{c}_F{x}" for c in caps for x in shares] + ["SInf"]
    d.h(1, "10. Secondary outcome: liver and extrahepatic HCV deaths")
    d.p("The WHO mortality target counts deaths from HCV-related cirrhosis and liver cancer, so the primary outcome counts liver deaths only. As a secondary outcome we added the extrahepatic excess deaths of viraemic people, $(\\sigma_v - \\sigma_n)\\mu_i$ times the number of viraemic people, summed over each year (Table K).",
        ("scen_code", "sim", "setup"), kind="method")
    sec_pass = [k for k in f.finite if F(s[k]["hcv_mortality_reduction"]) >= 0.65]
    d.p(f"With extrahepatic deaths included, {WORDS[len(sec_pass)] if len(sec_pass) < len(WORDS) else len(sec_pass)} of the {len(f.finite)} finite policies reduced HCV deaths by 65% or more at the median"
        + (f" ({', '.join(scen_label(s[k]) for k in sec_pass)})" if sec_pass else "") + f"; prison treatment only reduced them by {red(s['J_only'], 'hcv_mortality_reduction')}.",
        ("summary",), unc="moderate")
    d.p("**Table K. Fall in HCV deaths in 2030 compared with 2015 by death definition (main analysis).**", ("summary",), kind="result")
    d.p("| Policy | Liver deaths (primary), % (95% UI) | Liver and extrahepatic deaths, % (95% UI) |", ("summary",), kind="result")
    d.raw("|---|---|---|")
    for k in order:
        r = s[k]
        d.p(f"| {scen_label(r)} | {red(r, 'mortality_reduction').replace(' (95% UI ', ' (')} | {red(r, 'hcv_mortality_reduction').replace(' (95% UI ', ' (')} |", ("summary",), unc="moderate")

    # ---------------- 11 sensitivity: observed inflow ----------------
    inf = f.inflow
    d.h(1, "11. Sensitivity analysis: observed entry of new drug abusers, 2016–2025")
    d.p("The main analysis holds entry into D at its 2015 level in every year. Here entry in each age group from 2016 to 2025 followed the Central Narcotics Bureau count of new drug abusers in that year relative to 2015 [@singstat_drug], and the 2025 level was held to 2030; the 2015 equilibrium, the calibration and the posterior draws are unchanged (Table L; Fig H).",
        ("cnb", "inflow", "scen_code"), kind="method")
    inc_p = [k for k in f.finite if inf[k]["who_incidence_pass"] == "TRUE"]; mort_p = [k for k in f.finite if inf[k]["who_mortality_pass"] == "TRUE"]
    d.p(f"Prison treatment only reduced new infections by {red(inf['J_only'], 'incidence_reduction')} and liver deaths by {red(inf['J_only'], 'mortality_reduction')} (main analysis {pct(s['J_only']['incidence_reduction'])} and {pct(s['J_only']['mortality_reduction'])}). "
        f"{cap_word(len(inc_p))} finite policies met the incidence target (main analysis {len(f.inc_pass)}) and {WORDS[len(mort_p)] if len(mort_p) < len(WORDS) else len(mort_p)} met the mortality target (main analysis {len(f.mort_pass)}).",
        ("inflow", "summary"), unc="moderate")
    d.p("**Table L. Sensitivity analysis with observed entry, 2016–2025: reductions in 2030 compared with 2015 and probability of meeting both targets.**", ("inflow",), kind="result")
    d.p("| Policy | Fall in new infections, % (95% UI) | Fall in liver deaths, % (95% UI) | Draws meeting both targets |", ("inflow",), kind="result")
    d.raw("|---|---|---|---|")
    for k in order:
        r = inf[k]
        d.p(f"| {scen_label(r)} | {red(r, 'incidence_reduction').replace(' (95% UI ', ' (')} | {red(r, 'mortality_reduction').replace(' (95% UI ', ' (')} | {pct(r['joint_pass_probability'], 1)} |", ("inflow",), unc="moderate")

    # ---------------- 12 sensitivity: genotype 3 share ----------------
    g1, g5 = f.gt3[0.1], f.gt3[0.5]
    d.h(1, "12. Sensitivity analysis: share of genotype 3")
    d.p(f"The main analysis assumes that {pct(st('rho'), 0)} of infections are genotype 3 [@zhao2019]. Here the share was {pct(0.1, 0)} or {pct(0.5, 0)}. The share moves the genotype-weighted progression rates and the cure rates (Section 1.4): with RBV-free treatment, cure in decompensated cirrhosis was {pct(f.gt3_par[0.1]['alpha_DC_neg'], 1)} at {pct(0.1, 0)} and {pct(f.gt3_par[0.5]['alpha_DC_neg'], 1)} at {pct(0.5, 0)}, against {pct(st('alpha_DC_neg'), 1)} in the main analysis. "
        "The calibrated parameters and the posterior draws were not refitted (Table M).", ("gt3", "setup", "zhao2019"), kind="method")
    inc_same = all([k for k in g if g[k]["who_incidence_pass"] == "TRUE"] == [k for k in s if s[k]["who_incidence_pass"] == "TRUE"] for g in (g1, g5))
    d.p(f"Prison treatment only reduced liver deaths by {red(g1['J_only'], 'mortality_reduction')} at {pct(0.1, 0)} and {red(g5['J_only'], 'mortality_reduction')} at {pct(0.5, 0)} (main analysis {pct(s['J_only']['mortality_reduction'])}); uncapped screening reduced them by {pct(g1['SInf']['mortality_reduction'])} and {pct(g5['SInf']['mortality_reduction'])}. "
        + ("The same policies met each target as in the main analysis." if inc_same else "The policies meeting the incidence target differed from the main analysis."),
        ("gt3", "summary"), unc="moderate")
    d.p("**Table M. Sensitivity analysis with a genotype 3 share of 10% and 50%: falls in 2030 compared with 2015 (median, 95% UI).**", ("gt3",), kind="result")
    d.p("| Policy | New infections, 10% | Liver deaths, 10% | New infections, 50% | Liver deaths, 50% |", ("gt3",), kind="result")
    d.raw("|---|---|---|---|---|")
    for k in order:
        cells = [red(g[k], c).replace(' (95% UI ', ' (') for g in (g1, g5) for c in ("incidence_reduction", "mortality_reduction")]
        d.p(f"| {scen_label(s[k])} | " + " | ".join(cells) + " |", ("gt3",), unc="moderate")

    # ---------------- 13 one-way sensitivity of the fixed inputs ----------------
    d.h(1, "13. One-way sensitivity analysis of the fixed inputs")
    d.p("The uncertainty intervals cover the 13 calibrated parameters only. To show how much the fixed inputs matter, we held the calibrated parameters at the posterior mode (Section 4.4) and set each fixed input in turn to the low and the high end of its range, without refitting, running all 17 policies each time (Table N; Fig G). "
        "Ranges are the intervals of the technical parameter table where given, and otherwise from the literature; prison rates use the 95% credible intervals of the rate models (Table B). Inputs from one estimate were moved together (the two genotype 3 relative risks for cirrhosis, the two for carcinoma, and progression to carcinoma from stages 2 and 3). Treatment duration and background death rates were not varied.",
        ("tornado_code", "tornado_ranges", "grebely2014", "pageaux2022"), kind="method")
    d.p("**Table N. Fixed inputs varied in the one-way sensitivity analysis.**", ("tornado_ranges",), kind="result")
    d.p("| Input | Base | Low | High | Source of range |", ("tornado_ranges",), kind="result")
    d.raw("|---|---|---|---|---|")
    for x in f.tor_ranges:
        d.p(f"| {x['label']} | {x['base']} | {x['low']} | {x['high']} | {x['source']} |", ("tornado_ranges",), kind="method")
    tb = {x["scenario_id"]: x for x in f.tor if x["run"] == "base"}
    lab = {x["input"]: x["label"] for x in f.tor_ranges}
    L = lambda i: lc(lab[i]).replace(" (years)", "")
    best = max(f.finite, key=lambda k: F(tb[k]["mortality_reduction"]))
    for sid in ("J_only", best):
        rr = [x for x in f.tor if x["scenario_id"] == sid and x["run"] != "base"]
        lo_i = min(rr, key=lambda x: F(x["incidence_reduction"])); hi_i = max(rr, key=lambda x: F(x["incidence_reduction"]))
        lo_m = min(rr, key=lambda x: F(x["mortality_reduction"])); hi_m = max(rr, key=lambda x: F(x["mortality_reduction"]))
        d.p(f"For {scen_label(s[sid]).lower() if sid == 'J_only' else scen_label(s[sid])}, the fall in new infections at the mode was {pct(tb[sid]['incidence_reduction'])} and ranged from {pct(lo_i['incidence_reduction'])} ({L(lo_i['input'])}, {lo_i['side']}) to {pct(hi_i['incidence_reduction'])} ({L(hi_i['input'])}, {hi_i['side']}); "
            f"the fall in liver deaths was {pct(tb[sid]['mortality_reduction'])} and ranged from {pct(lo_m['mortality_reduction'])} ({L(lo_m['input'])}, {lo_m['side']}) to {pct(hi_m['mortality_reduction'])} ({L(hi_m['input'])}, {hi_m['side']}).",
            ("tornado",), unc="moderate")
    flips = {}
    for x in f.tor_flips:
        flips.setdefault(x["input"], set()).add(x["side"])
    end = lambda sd: "both ends" if len(sd) == 2 else f"{next(iter(sd))} end"
    d.p((f"Pass or fail at the mode changed for at least one policy when one of these inputs was moved: {'; '.join(f'{L(i)} ({end(sd)})' for i, sd in sorted(flips.items()))} (output/tornado/pass_flips.csv)." if flips else
         "No input changed whether any policy met a target at the mode.")
        + (f" With {' or '.join(f'{L(x["run"].rsplit("_", 1)[0])} at its {x["run"].rsplit("_", 1)[1]} end' for x in f.tor_failed)}, the 2015 snapshot was not at equilibrium after 150 years and the run was excluded." if f.tor_failed else ""),
        ("tornado_flips", "tornado"), unc="moderate")

    # ---------------- 14 assumptions and limitations ----------------
    d.h(1, "14. Assumptions and limitations")
    d.p("Table O lists the main assumptions of the model and analysis, the basis for each and its likely effect on the results. Where the direction of an effect is not clear, the table says so.", kind="method")
    d.raw("**Table O. Main assumptions, their basis and likely effect on the results.**")
    d.raw("| Area | Assumption | Basis | Likely effect |")
    d.raw("|---|---|---|---|")
    jpm = F(f.strata["population_J"]["median"])
    rows = [
        (f"| Who injects | New drug abusers whose main drug was heroin or methamphetamine ({pct(f.pwid_share)}) are the people who start injecting | {f.new_heroin} heroin and {f.new_meth:,} methamphetamine of {f.new_total:,} new abusers in 2015 [@singstat_m891521]; the table records the main drug, not the route of use | Non-injecting users of these drugs raise entry; injectors of other drugs are missed. Net direction unknown |", ("drug",)),
        ("| Who injects | The same share at every age | The drug table has no age breakdown | Direction unknown; the entry scales can raise entry in any age group |", ("drug", "likelihood")),
        ("| Entry | Entry into D is at least the scaled 2015 count and is the same in every year, before and after 2015 | Only 2015 counts were used; entry scales are bounded below by 1 | A fall in new injectors after 2015 would make the reductions larger than modelled; a rise would make them smaller |", ("setup", "sim", "likelihood")),
        ("| Steady state | The epidemic was at equilibrium in 2015 after 150 model years with constant parameters | Needed to start the model without historical data (Section 1.6) | Past trends are ignored; the 2016–2025 history without treatment stays at the 2015 level |", ("sim", "equilibrium")),
        (f"| First arrest | The first-arrest rate is $c$ times the re-arrest rate, with the same age pattern | The records contain only people who were arrested; $c$ is calibrated | $c$ is mainly informed by its prior (posterior SD {pct(f.sd_ratio[12], 0)} of the prior's) |", ("setup", "mcmc_par")),
        (f"| Release | Released people who will be re-arrested ({pct(f.rate_ci[('pi', 1)][0])}) return to injecting (F); the others stop permanently (X) and are never re-arrested | Cure-type survival model of re-arrest (Section 3) | Relapse after a long gap would put more infections into F; people in X can be reached only by community screening |", ("rates", "setup")),
        (f"| Prison rates | Release and re-arrest rates are constant over time and the same in every HCV state | Estimated from records of people held for drug consumption, admissions {f.sps_first}–{f.sps_last} | Direction unknown |", ("rates", "sps", "setup")),
        (f"| Prison population | J represents everyone held for drug consumption, and its seroprevalence is that of the screened subset | Modelled {n0(jpm)} against {f.j_held_2015:,} people held for drug consumption at the end of 2015, of whom {f.j_obs_2015:,} were screened | If people screened differ from the other people held, the prison seroprevalence targets, and so transmission, are biased; direction unknown |", ("strata", "prison")),
        ("| Transmission | Only people in D and F transmit and are infected; there is no transmission in prison or after people stop injecting | Model structure (Section 1.2) | Any transmission in prison would add infections that prison treatment could prevent |", ("sim",)),
        ("| Mixing | Contact depends only on age, through a base matrix with a calibrated multiplier per age group, and is the same for D and F; reinfection occurs at the same rate as first infection | Model structure (Section 1.2) | High-risk networks are not represented; direction unknown |", ("sim", "setup")),
        ("| Natural history | Progression, clearance and treatment efficacy come from the literature, with a fixed genotype mix | Table A | Not included in the uncertainty intervals; Section 13 varies each value one at a time, and Section 12 the genotype mix |", ("setup", "tornado")),
        (f"| Mortality | All PWID, including those who stopped injecting, die of causes other than liver disease at the 2015 Singapore rate (ages 60–74 for the oldest group) times {st('smr_nonviraemic')}, and viraemic people times {st('smr_viraemic') / st('smr_nonviraemic'):.2f} more; liver deaths occur only in decompensated cirrhosis and liver cancer | Mortality ratio of people who use drugs without HCV [@vansanten2014]; extrahepatic hazard ratio of viraemic infection from a general-population cohort [@lee2012] | The extrahepatic excess is not found in every cohort [@piselli2021]; it does not enter the WHO outcome (Section 10) |", ("setup", "sim")),
        ("| Seroprevalence targets | Antibody prevalence among people in prison with a screening result represents people in J by age | Prison records, December 2014 to February 2016 (Section 4.1) | Targets differ from the current processing of the records by up to " + f"{100 * f.sero_max_diff:.1f} percentage points |", ("targets", "prison")),
        (f"| Community target | The {f.tg['community_pwid_year']} network scale-up estimate applies to 2015 | Entry is constant and there is no treatment before 2019 in any analysis | Small if the injecting population changed little between 2015 and {f.tg['community_pwid_year']} |", ("targets",)),
        ("| Treatment history | Nobody was treated before 2026 in the main analysis | Start and coverage of treatment in prison are not recorded in the project data [@prison2021; @tan2023] | Understates past treatment; the sensitivity analysis (Section 9) gives the other bound |", ("config", "j2019")),
        (f"| Prison treatment | People with chronic infection in J start treatment with annual probability {f.cfg['j_annual_start_probability']} in the main analysis | Policy assumption; varied from 0 in the coverage analysis | Close to the most that prison treatment can achieve in the model |", ("config", "jcov")),
        ("| Screening | Tests are spread over each group in proportion to its HCV states, with perfect linkage within capacity, no loss to follow-up and repeat screening allowed; D is never screened or treated | Aggregate model (Section 6) | Real programmes will find and treat fewer people for the same number of tests; Section 17 lowers linkage to 80% and 60% |", ("scen_code", "linkage")),
        ("| Treatment completion | Everyone who starts treatment completes it, and cure follows at trial efficacy | Not varied | Overstates cures, more so in the community than in prison |", ("scen_code", "setup")),
        ("| Stages and regimen | Every liver stage is treated with a 12-week sofosbuvir–velpatasvir course; cure in decompensated cirrhosis uses the rate without ribavirin and in liver cancer the rate with ribavirin, and only the drug without ribavirin is costed | Policy assumption; EASL recommendations [@pawlotsky2020] | Section 18: treating only early stages lowers every fall in liver deaths; one consistent regimen in both advanced stages changes little |", ("scen_code", "setup", "stages", "regimen")),
        (f"| Time horizon | Entry of new injectors, prison rates, prices and treatment efficacy stay at their current values to {f.end_year} | Needed for a long horizon; liver deaths lag infection by decades [@thein2008] | Long-horizon results are scenarios, not forecasts; a fall in new injectors would lower the infections averted by every strategy |", ("config", "long")),
        ("| Comparators | J only (prison treatment at the main coverage from 2026, no community screening) is the status quo; no treatment is the counterfactual for outcomes averted | Policy design | Incremental results depend on the status quo; past prison treatment is not modelled (Section 9) |", ("config", "cum")),
        ("| Programme budget | Costs include testing, consultations and drugs only; care for advanced liver disease and savings from disease averted are excluded | Section 7 | Understates the value of strategies that avert liver disease |", ("scen_code", "config")),
        ("| Decision analysis | Five criteria with equal weights in the main analysis; benefits undiscounted; min–max normalisation within each strategy set; TOPSIS among Pareto-efficient strategies | Section 16 | Ranks depend on the weights, on the criteria (infections averted and treatment courses are correlated) and on the set of strategies compared |", ("da_code", "da_weights")),
        ("| Targets | Reductions are measured against the modelled 2015 yearly numbers, and a target is met if the median reduction reaches it | WHO 2030 targets for incidence and mortality | Results depend on the modelled 2015 level, not on observed counts |", ("scen_code", "config")),
        ("| Costs | Published charges and a published drug price, not inflated and not payer costs; follow-up visits, tests of cure and care navigation are excluded | Section 7 | Totals scale almost directly with the drug price |", ("costev", "config")),
        ("| Uncertainty | Intervals reflect posterior uncertainty in the 13 calibrated parameters only, given the fixed inputs; the model is deterministic | Section 4 | Fixed inputs, structural, price, uptake, linkage and completion uncertainty are not included, so intervals are likely too narrow; Section 13 shows the effect of each fixed input and Section 17 of linkage |", ("summary", "mcmc_cfg", "tornado", "linkage")),
    ]
    for text, ev in rows:
        d.p(text, ev, kind="method", unc="high")


    # ---------------- 15 long horizon and cost per outcome averted ----------------
    E, hz = f.end_year, f.hz; H = f"2026–{E}"; C = f.cum
    d.h(1, f"15. Cumulative outcomes and cost per outcome averted, 2026–2030 and {H}")
    d.p(f"For each posterior draw, new infections and liver deaths were summed over 2026–2030 and {H} and subtracted from the totals without treatment or with J only. Outcomes averted are not discounted. The cost per outcome averted against J only is the incremental programme budget (discounted at {pct(f.cfg['discount_rate'], 0)} to 2026) divided by the outcomes averted discounted at the same rate; it is not computed in a draw with fewer than one outcome averted. Entry of new injectors is held at its 2015 level to {E} (Table P, Table Q).",
        ("scen_code", "cum", "config"), kind="method")
    d.p(f"**Table P. New infections and liver deaths averted against no treatment (median, 95% UI).**", ("cum",), kind="result")
    d.p(f"| Policy | Infections averted, 2026–2030 | Liver deaths averted, 2026–2030 | Infections averted, {H} | Liver deaths averted, {H} |", ("cum",), kind="result")
    d.raw("|---|---|---|---|---|")
    for k in order:
        r = C[k]; c = lambda n: interval(r[n], r[n + "_lo"], r[n + "_hi"])
        d.p(f"| {scen_label(s[k])} | {c('infections_averted_vs_no_treatment_2026_2030')} | {c('liver_deaths_averted_vs_no_treatment_2026_2030')} | {c(f'infections_averted_vs_no_treatment_2026_{E}')} | {c(f'liver_deaths_averted_vs_no_treatment_2026_{E}')} |", ("cum",), unc="moderate")
    d.p(f"**Table Q. Outcomes averted, incremental programme budget and cost per outcome averted against prison treatment only, {H} (median, 95% UI).**", ("cum",), kind="result")
    d.p("| Policy | Infections averted | Liver deaths averted | Incremental budget, S$ million | S$ per infection averted | S$ per liver death averted |", ("cum",), kind="result")
    d.raw("|---|---|---|---|---|---|")
    for k in order[1:]:
        r = C[k]; c = lambda n, d=0, sc=1.0: interval(r[n], r[n + "_lo"], r[n + "_hi"], d=d, scale=sc)
        d.p(f"| {scen_label(s[k])} | {c(f'infections_averted_vs_j_only_2026_{E}')} | {c(f'liver_deaths_averted_vs_j_only_2026_{E}')} | {c(f'incremental_programme_cost_vs_j_only_sgd_2026_{E}', 1, 1e-6)} | "
            f"{c(f'cost_per_infection_averted_vs_j_only_sgd_2026_{E}')} | {c(f'cost_per_liver_death_averted_vs_j_only_sgd_2026_{E}')} |", ("cum",), unc="moderate")
    d.p(f"Negative costs per outcome averted mean that the policy needed a smaller programme budget than J only while averting more outcomes, because the infections it prevented did not need treatment later. A ratio of medians differs from the median ratio shown. Yearly trajectories to {E} are in output/scenarios_2026/scenario_trajectories_long.csv.", ("cum", "long"), kind="method")

    # ---------------- 16 strategy selection ----------------
    d.h(1, "16. Strategy selection")
    d.p("Criteria (per strategy and horizon): infections averted and liver deaths averted against no treatment (benefits), the probability of meeting both WHO targets in 2030 (benefit; in each draw 0 or 1), and the discounted programme budget and the number of treatment courses (costs). "
        "Each criterion was rescaled by min–max normalisation across the strategy set, with costs reverse-coded ($1 - $ normalised value). A strategy was Pareto-efficient if no other was at least as good on every criterion and better on one. "
        "TOPSIS [@hwang1981] was applied to the Pareto-efficient strategies of the normalised matrix: with weights $w_j$ summing to 1, $D^+ = \\sqrt{\\sum_j w_j^2 (1 - n_j)^2}$, $D^- = \\sqrt{\\sum_j w_j^2 n_j^2}$ and closeness $D^-/(D^+ + D^-)$.", ("da_code",), kind="method")
    d.p("The efficiency frontier [@cantor1994] used the programme budget and one benefit at a time: strategies that cost no less and gained no more than another (one strictly) were dominated; among the rest, ordered by cost, a strategy whose ratio of incremental cost to incremental benefit against the previous one exceeded that of the next was extendedly dominated, repeatedly until the ratios rose along the frontier.", ("da_code",), kind="method")
    d.p(f"Uncertainty: Pareto efficiency, TOPSIS and the budget rule were repeated in each of the {f.ndraw:,} posterior draws. Weight sensitivity: equal weights; each criterion's weight doubled or set to zero in turn; benefits only; costs only; and 1,000 weight vectors drawn uniformly from the simplex (normalised exponential variates, seed fixed). Budget caps were round numbers spanning the range of programme budgets in the set.", ("da_code", "da_weights"), kind="method")
    d17_30 = {x["strategy"]: x for x in f.da if x["set"] == "s17" and x["horizon"] == "2026-2030"}
    par30 = [k for k, x in d17_30.items() if x["pareto_efficient"] == "TRUE"]
    top30 = next(k for k, x in d17_30.items() if x["topsis_rank"] == "1")
    cpa30 = {c: next(k for k, x in d17_30.items() if x[f"rank_{c}"] == "1") for c in ("cpa_infection", "cpa_liver_death")}
    d.p(f"Over 2026–2030, {len(par30)} of the {len(s)} policies were Pareto-efficient, TOPSIS with equal weights ranked {scen_label(s[top30])} first (in {pct(d17_30[top30]['p_topsis_top'], 0)} of draws), and the lowest cost per outcome averted against no treatment was with {scen_label(s[cpa30['cpa_infection']])} for infections and {scen_label(s[cpa30['cpa_liver_death']])} for liver deaths. Tables R–T give the results over {H}.",
        ("da",), unc="moderate")
    d.p(f"**Table R. Cost-effectiveness frontier, {H} (posterior medians).**", ("da_frontier",), kind="result")
    d.p("| Benefit | Policy | Programme budget, S$ million | Benefit averted | Status | S$ per extra outcome averted against the previous frontier strategy |", ("da_frontier",), kind="result")
    d.raw("|---|---|---|---|---|---|")
    bl = {"infections_averted": "Infections", "liver_deaths_averted": "Liver deaths"}
    for x in sorted((x for x in f.da_frontier if x["set"] == "s17" and x["horizon"] == hz), key=lambda x: (x["benefit"], F(x["cost"]))):
        ic = f"{F(x['icer_vs_previous']):,.0f}" if x["icer_vs_previous"] not in ("NA", "") else "–"
        d.p(f"| {bl[x['benefit']]} | {scen_label(s[x['strategy']])} | {F(x['cost']) / 1e6:,.1f} | {F(x['effect']):,.0f} | {x['status']} | {ic} |", ("da_frontier",), unc="moderate")
    d.p(f"**Table S. Budget rule (a): the policy with the most benefit whose programme budget over {H} is within the cap.**", ("da_budget",), kind="result")
    d.p("| Benefit | Budget cap, S$ million | Best policy (medians) | Draws in which it is best |", ("da_budget",), kind="result")
    d.raw("|---|---|---|---|")
    for x in (x for x in f.da_budget if x["set"] == "s17" and x["horizon"] == hz):
        d.p(f"| {bl[x['benefit']]} | {F(x['budget_cap_sgd']) / 1e6:,.0f} | {scen_label(s[x['best_strategy']])} | {pct(x['p_best_strategy'], 1)} |", ("da_budget",), unc="moderate")
    d.p(f"**Table T. TOPSIS weight sensitivity, {H}: the first-ranked strategy for each weight set.**", ("da_weights",), kind="result")
    d.p("| Weight set | Weights (infections, liver deaths, both targets, budget, courses) | 17 policies | 68 combinations with prison coverage |", ("da_weights",), kind="result")
    d.raw("|---|---|---|---|")
    w68 = {x["weights"]: x["top_strategy"] for x in f.da_weights if x["set"] == "s68" and x["horizon"] == hz}
    def lab68(v):
        pol, cov = (x.strip() for x in v.split(" @ J "))
        return "J only with prison coverage 0% (prison testing, no treatment)" if (pol, cov) == ("J_only", "0%") else f"{scen_label(s[pol])}, prison coverage {cov}"
    crit = {"infections_averted": "infections averted", "liver_deaths_averted": "liver deaths averted", "who_joint_pass": "both 2030 targets",
            "programme_cost": "programme budget", "treatment_courses": "treatment courses"}
    def wname(w):
        for k, v in crit.items(): w = w.replace(k, v)
        return w.replace("_", " ").replace("double ", "Double weight: ").replace("zero ", "No weight: ").replace("equal", "Equal weights") \
                .replace("benefits only", "Benefits only").replace("costs only", "Costs only")
    for x in (x for x in f.da_weights if x["set"] == "s17" and x["horizon"] == hz):
        d.p(f"| {wname(x['weights'])} | {x['weight_vector'].replace('/', ', ')} | {scen_label(s[x['top_strategy']])} | {lab68(w68[x['weights']])} |", ("da_weights",), unc="moderate")
    d.p("Among the 68 combinations, J only with prison coverage 0% has the smallest programme budget (testing of prison entrants, no treatment courses), so it ranks first whenever the costs carry more weight than the benefits.", ("da_weights", "da"), kind="interpretive", unc="moderate")

    # ---------------- 17 sensitivity: linkage ----------------
    L8, L6 = f.link[0.8], f.link[0.6]; LC8, LC6 = f.link_cum[0.8], f.link_cum[0.6]
    d.h(1, "17. Sensitivity analysis: linkage to treatment after community screening")
    d.p(f"The main analysis assumes that every chronic infection found by community screening is linked to treatment within the year's capacity. Here only 80% or 60% were linked (Section 6). Prison treatment, the posterior draws and all other inputs are unchanged, so J only is the same as in the main analysis (Table U).",
        ("linkage", "scen_code"), kind="method")
    mp = lambda L: [k for k in f.finite if L[k]["who_incidence_pass"] == "TRUE"]
    d.p(f"{cap_word(len(mp(L8)))} finite policies met the incidence target with 80% linkage and {WORDS[len(mp(L6))]} with 60% ({WORDS[len(f.inc_pass)]} in the main analysis); none met the mortality target, and uncapped screening met both at either level.", ("linkage", "summary"), unc="moderate")
    d.p(f"**Table U. Linkage sensitivity: falls in 2030 compared with 2015 and liver deaths averted against J only over {H} (median, 95% UI).**", ("linkage",), kind="result")
    d.p("| Policy | Infections, 80% | Liver deaths, 80% | Liver deaths averted, 80% | Infections, 60% | Liver deaths, 60% | Liver deaths averted, 60% |", ("linkage",), kind="result")
    d.raw("|---|---|---|---|---|---|---|")
    for k in order[1:]:
        cells = []
        for L, LC in ((L8, LC8), (L6, LC6)):
            r = LC[k]; n = f"liver_deaths_averted_vs_j_only_2026_{E}"
            cells += [red(L[k], "incidence_reduction").replace(" (95% UI ", " ("), red(L[k], "mortality_reduction").replace(" (95% UI ", " ("), interval(r[n], r[n + "_lo"], r[n + "_hi"])]
        d.p(f"| {scen_label(s[k])} | " + " | ".join(cells) + " |", ("linkage",), unc="moderate")

    # ---------------- 18 sensitivity: liver stages treated and regimen ----------------
    ea, nr, rb = f.sens["early"], f.sens["norbv"], f.sens["rbv"]
    EC, NC_, RC = f.sens_cum["early"], f.sens_cum["norbv"], f.sens_cum["rbv"]
    SR = ("stages", "regimen")
    d.h(1, "18. Sensitivity analyses: liver stages treated and treatment regimen (SOF/VEL vs SOF/VEL + RBV)")
    d.p("**Stages treated.** The main analysis treats every liver stage. Here only people without cirrhosis or with compensated cirrhosis (stages 1–2) started treatment, in J, F and X (`--stages early`). Screening and prison testing were unchanged, so people with decompensated cirrhosis or liver cancer were still found, but the year's treatment capacity in F or X was the number of stage 1–2 chronic infections found.", ("stages", "scen_code"), kind="method")
    d.p(f"**Regimen.** The main analysis gives decompensated cirrhosis the cure rate of sofosbuvir–velpatasvir without ribavirin ({st('alpha_DC_neg')}) and liver cancer the rate with ribavirin ({st('alpha_HCC')}), and costs the drug without ribavirin. Here both advanced stages had the cure rate of SOF/VEL alone, the status quo regimen ({st('alpha_DC_neg')}; `--regimen norbv`), or of SOF/VEL + RBV ({st('alpha_DC_pos')}; `--regimen rbv`), 12 weeks in both [@pawlotsky2020]. The SOF/VEL + RBV arm added S${F(f.cfg['ribavirin_course_sgd']):,.0f} per treatment start in these stages (Table H). Stages 1–2 were unchanged ({st('alpha_NC')}).", ("regimen", "setup", "config"), kind="method")
    d.p(f"Treating only early stages lowered the 2030 fall in liver deaths under every strategy, and uncapped screening no longer met the mortality target ({red(ea['SInf'], 'mortality_reduction')}). New infections changed little and the same {WORDS[len(f.inc_pass)]} finite policies met the incidence target, because people with advanced disease are a small share of those who transmit. "
        f"The regimen changed the 2030 fall in liver deaths by at most a few percentage points, and the policies meeting each target were the same in both arms. With uncapped screening the fall was slightly smaller with SOF/VEL + RBV ({red(rb['SInf'], 'mortality_reduction')}) than with SOF/VEL alone ({red(nr['SInf'], 'mortality_reduction')}): adding ribavirin averted more deaths in 2026 and 2027, and some of the people it kept alive died later, so the 2030 count was higher, although more liver deaths were averted over {H} ({col(RC['SInf'], f'liver_deaths_averted_vs_no_treatment_2026_{E}', d=0)} against {col(NC_['SInf'], f'liver_deaths_averted_vs_no_treatment_2026_{E}', d=0)}, against no treatment). "
        f"The SOF/VEL + RBV arm had a smaller programme budget, because fewer people needed a second course.", SR + ("summary",), unc="moderate")
    d.p(f"**Table V. Liver stages treated and regimen: fall in liver deaths in 2030 compared with 2015, liver deaths averted against no treatment over {H}, and programme budget over {H} (median, 95% UI).**", SR, kind="result")
    d.p("| Policy | Main: deaths 2030 | Early stages only: deaths 2030 | Early stages only: averted | SOF/VEL: deaths 2030 | SOF/VEL + RBV: deaths 2030 | SOF/VEL + RBV: averted | SOF/VEL + RBV: budget (S$M) |", SR, kind="result")
    d.raw("|---|---|---|---|---|---|---|---|")
    av = f"liver_deaths_averted_vs_no_treatment_2026_{E}"; bu = f"programme_cost_sgd_2026_{E}"
    for k in order:
        cells = [red(s[k], "mortality_reduction"), red(ea[k], "mortality_reduction"), interval(EC[k][av], EC[k][av + "_lo"], EC[k][av + "_hi"]),
                 red(nr[k], "mortality_reduction"), red(rb[k], "mortality_reduction"), interval(RC[k][av], RC[k][av + "_lo"], RC[k][av + "_hi"]),
                 interval(F(RC[k][bu]) / 1e6, F(RC[k][bu + "_lo"]) / 1e6, F(RC[k][bu + "_hi"]) / 1e6, d=1)]
        d.p(f"| {scen_label(s[k])} | " + " | ".join(c.replace(" (95% UI ", " (") for c in cells) + " |", SR, unc="moderate")

    # ---------------- 19 software ----------------
    d.h(1, "19. Software and reproducibility")
    d.p("The model is in C++ (scripts/model/sim.cpp), called from R through Rcpp [@rcpp2011]. Rate models used Stan and convergence diagnostics the R package posterior. Figures were drawn with matplotlib from the saved outputs.", ("sim", "figures"), kind="method")
    d.p("Analysis commands, run times and expected outputs are listed in MANUAL.md in the repository. This appendix and the main text were generated from the saved outputs by scripts/build_paper.py; drafting followed the procedures of Scientific Agent Skills [@kassis2026].", ("figures",), kind="declaration")

    # ---------------- figures ----------------
    d.h(1, "Figures")
    d.p(f"**Fig A. MCMC trace plots.** Stored draws of the 13 parameters for each of the {f.mcfg['n_chains']} chains after warm-up.", ("mcmc_cfg",), kind="result")
    d.raw(f"![]({dict(SI_FIGURES)['Fig A']}){{width=95%}}")
    d.p("**Fig B. Marginal posterior densities of the 13 parameters from the MCMC.**", ("mcmc_cfg",), kind="result")
    d.raw(f"![]({dict(SI_FIGURES)['Fig B']}){{width=95%}}")
    d.p("**Fig C. Target attainment in 2030 by policy.** Median reductions in new infections and HCV deaths, and whether both targets were met.", ("summary",), kind="result")
    d.raw(f"![]({dict(SI_FIGURES)['Fig C']}){{width=95%}}")
    d.p("**Fig D. Costs and treatment starts, 2026–2030.** (A) Discounted costs by group. (B) Undiscounted treatment courses by group. Bars are medians of each group; whiskers are 95% uncertainty intervals of the total.", ("stratum_tot","summary"), kind="result")
    d.raw(f"![]({dict(SI_FIGURES)['Fig D']}){{width=95%}}")
    d.raw("**Fig E. Screening cascade in F and X by year.** Number screened, RNA tests, RNA-positive people, chronic infections found and treatment starts, by capacity (columns) and share of tests given to F (rows).")
    d.raw(f"![]({dict(SI_FIGURES)['Fig E']}){{width=95%}}")
    d.p("**Fig F. Sensitivity analysis with prison treatment from 2019.** (A) New infections and HCV deaths relative to 2015 (medians), 2015–2030; the dotted line marks the start of prison treatment (2019) and the dashed line the start of community screening (2026). (B) Reductions in 2030 by policy, with 95% uncertainty intervals.", ("j2019", "j2019_traj"), kind="result")
    d.raw(f"![]({dict(SI_FIGURES)['Fig F']}){{width=95%}}")
    d.p("**Fig G. One-way sensitivity of the 2030 reductions to the fixed inputs.** Prison treatment only (A, B) and the finite policy with the largest fall in liver deaths (C, D). Bars show the result with each input at the low (blue) or high (orange) end of its range; the solid line is the result at the posterior mode and the dashed line the WHO target.", ("tornado",), kind="result")
    d.raw(f"![]({dict(SI_FIGURES)['Fig G']}){{width=95%}}")
    d.p("**Fig H. Sensitivity analysis with observed entry of new drug abusers, 2016–2025.** (A) New infections and HCV deaths relative to 2015 (medians), 2015–2030; the dashed line marks the start of prison treatment and community screening (2026). (B) Reductions in 2030 by policy, with 95% uncertainty intervals.", ("inflow", "inflow_traj"), kind="result")
    d.raw(f"![]({dict(SI_FIGURES)['Fig H']}){{width=95%}}")

    d.h(1, "References")
    d.raw("::: {#refs}\n:::")
    return d


SI_FIGURES = [  # (label, repository path)
    ("Fig A", "output/calibration/mcmc_reference/mcmc_traceplots.png"),
    ("Fig B", "output/calibration/mcmc_reference/figures/marginals.png"),
    ("Fig C", "output/scenarios_2026/scenario_target_heatmap.png"),
    ("Fig D", "output/scenarios_2026/scenario_cumulative_costs.png"),
    ("Fig E", "output/scenarios_2026/scenario_care_cascade.png"),
    ("Fig F", "output/scenarios_2026_j2019/scenario_target_trajectories.png"),
    ("Fig G", "output/tornado/tornado.png"),
    ("Fig H", "output/scenarios_2026_inflow/scenario_target_trajectories.png"),
]
