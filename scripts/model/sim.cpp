// =============================================================================
// sim.cpp — daily RK4 solver for the HCV transmission model (D/J/F/X x
// NC/CC/DC/HCC x u/a/c/t/r x six ages); r is antibody-reactive, reinfectable
// and non-infectious. Optional: X -> F relapse at params$relapse_rate (default
// 0 = no relapse, the main model) and annual treatment quotas per stratum
// (data$treatment_capacity, length 4) and/or per stratum x age cell
// (data$cell_capacity, length 24, index s * 6 + age; Inf = uncapped). Optional
// params$tau_background (length 16, stratum x stage): an uncapped treatment hazard
// outside the programmes (hospital care), not counted in the quota or start events.
// Optional params$cessation_rate (default 0): injecting cessation outside prison,
// D and F -> X at that rate per year, every HCV state and liver stage kept (technical
// audit STR-02; 0 = the main model, where injecting stops only through J -> X).
// Optional params$age_rate (length 5, default 0.1 each): rate of moving from age band i
// to i + 1 (band-specific ageing, audit STR-04; 0.1 = 10-year bands).
// The output matrix carries attribute "clipped_mass": total mass of negative states
// set to zero after each step, "max_clipped_share": its largest share of the
// population in one step, and "background_starts" (length 4, D/J/F/X): courses
// started through tau_background (left Riemann sum per step; not programme starts).
// The ageing step is split from the RK4 step (first order in dt; error <= 8e-5
// relative at dt = 1 day, audit NUM-01). A non-finite state stops the run, and a
// capped run must not exceed one year (one run = one quota period, audit MAT-13).
// =============================================================================

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>

using namespace Rcpp;

constexpr int N_STRATA = 4;
constexpr int N_STAGES = 4;
constexpr int N_STATES = 5;
constexpr int N_AGES = 6;
constexpr int N_COMP = N_STRATA * N_STAGES * N_STATES * N_AGES;
constexpr double AGE_RATE =
    0.1; // default: 10-year bands, 1/10 per year moves up one band

inline int idx(int s, int k, int h, int i) {
  return s * N_STAGES * N_STATES * N_AGES + (k - 1) * N_STATES * N_AGES +
         h * N_AGES + i;
}

struct Params {
  double q, kappa, iota1, iota2, rho;
  double alpha_NC, alpha_DC, alpha_DC_pos, alpha_DC_neg, alpha_HCC;
  std::vector<double> tau, tau_stratum, tau_by_stratum, tau_background;
  int tau_min_age, tau_max_age;
  double p_NC_CC, p_CC_DC, p_CC_HCC, p_DC_HCC;
  double r3_NC_CC, r3_CC_DC, r3_CC_HCC, r3_DC_HCC;
  double ptc_NC_CC, ptc_CC_DC, ptc_CC_HCC, ptc_DC_HCC;
  double phi_CC_DC, phi_CC_HCC, phi_DC_HCC;
  double ptu_CC_DC, ptu_CC_HCC, ptu_DC_HCC;
  std::vector<double> mu;
  double smr_viraemic, smr_nonviraemic, mu_DC, mu_HCC, psi_DC, psi_HCC;
  double c_first; // first-arrest multiplier: lambda1 = c_first * lambda3
  std::vector<double> lambda2, lambda3;
  double pi_recid;
  double relapse_rate; // X -> F (former injectors resume injecting), per year
  double cessation_rate; // D, F -> X (injecting cessation outside prison), per year
  std::vector<double> age_rate; // ageing rate out of bands 1-5 (length 5)
  std::vector<double> cell_mask; // stratum x age switch on treatment starts (24); 0 once a cell's quota is used
  arma::mat C_contact;
  std::vector<double> beta; // entry into D per year, held at the 2015 counts
};

// Share infectious (a, c) among active injectors (D, F) in each age group; computed once
// per right-hand-side call and shared by every target age.
std::vector<double> infectious_share(const std::vector<double> &y) {
  std::vector<double> share(N_AGES, 0.0);
  for (int j = 0; j < N_AGES; ++j) {
    double infectious = 0.0, active = 0.0;
    for (int s : {0, 2}) { // D and F inject; J and X do not.
      for (int k = 1; k <= N_STAGES; ++k) {
        infectious += y[idx(s, k, 1, j)] + y[idx(s, k, 2, j)];
        for (int h = 0; h < N_STATES; ++h)
          active += y[idx(s, k, h, j)];
      }
    }
    if (active > 0.0)
      share[j] = infectious / active;
  }
  return share;
}

std::vector<double> rhs(double time, const std::vector<double> &y,
                        const Params &p) {
  std::vector<double> dydt(N_COMP, 0.0);
  auto svr = [&](int k) {
    if (k <= 2)
      return p.alpha_NC;
    if (k == 3)
      return p.alpha_DC;
    return p.alpha_HCC;
  };
  auto mortality = [&](int k, int h, int age) {
    // General-population rate times the PWID SMR of the state: viraemic (a, c,
    // t) or non-viraemic (u, r). Liver deaths in DC/HCC are added on top; the
    // post-SVR modifiers psi scale only the liver deaths of cured people (r),
    // not the background rate and not people still on treatment (t).
    double base =
        p.mu[age] * ((h >= 1 && h <= 3) ? p.smr_viraemic : p.smr_nonviraemic);
    if (k == 3)
      return (h == 4 ? p.psi_DC : 1.0) * p.mu_DC + base;
    if (k == 4)
      return (h == 4 ? p.psi_HCC : 1.0) * p.mu_HCC + base;
    return base;
  };
  auto progression = [&](int from, int to) {
    if (from == 1 && to == 2)
      return p.ptc_NC_CC;
    if (from == 2 && to == 3)
      return p.ptc_CC_DC;
    if (from == 2 && to == 4)
      return p.ptc_CC_HCC;
    if (from == 3 && to == 4)
      return p.ptc_DC_HCC;
    return 0.0;
  };
  auto recovered_progression = [&](int from, int to) {
    if (from == 2 && to == 3)
      return p.ptu_CC_DC;
    if (from == 2 && to == 4)
      return p.ptu_CC_HCC;
    if (from == 3 && to == 4)
      return p.ptu_DC_HCC;
    return 0.0;
  };

  const std::vector<double> share = infectious_share(y);
  for (int age = 0; age < N_AGES; ++age) {
    double gam = 0.0;
    for (int j = 0; j < N_AGES; ++j)
      gam += p.C_contact(age, j) * share[j];
    gam *= p.q;
    const double l1 = p.c_first * p.lambda3[age];
    const double l2 = p.lambda2[age];
    const double l3 = p.lambda3[age], pi = p.pi_recid;
    auto treatment_rate = [&](int s, int k) {
      // Background care applies at every age and is never capped (+ 0.0 is exact).
      const double bg = p.tau_background[s * N_STAGES + k - 1];
      if (age + 1 < p.tau_min_age || age + 1 > p.tau_max_age)
        return bg;
      // cell_mask is 1 unless the cell's annual quota is used (x 1.0 is exact).
      return p.tau_by_stratum[s * N_STAGES + k - 1] * p.cell_mask[s * N_AGES + age] + bg;
    };

    // Active strata.  r can be reinfected; it remains antibody-reactive.
    for (int s : {0, 2}) {
      const double exit = (s == 0 ? l1 : l3);
      for (int k = 1; k <= N_STAGES; ++k) {
        const double alpha = svr(k);
        const double u = y[idx(s, k, 0, age)], a = y[idx(s, k, 1, age)];
        const double c = y[idx(s, k, 2, age)], t = y[idx(s, k, 3, age)];
        const double r = y[idx(s, k, 4, age)];
        const double mu_u = mortality(k, 0, age), mu_a = mortality(k, 1, age);
        const double mu_c = mortality(k, 2, age), mu_t = mortality(k, 3, age);
        const double mu_r = mortality(k, 4, age);
        const double tau = treatment_rate(s, k);
        double c_out = tau, c_in = 0.0, r_out = 0.0, r_in = 0.0;
        if (k == 1)
          c_out += progression(1, 2);
        if (k == 2)
          c_out += progression(2, 3) + progression(2, 4);
        if (k == 3)
          c_out += progression(3, 4);
        if (k == 2) {
          c_in += progression(1, 2) * y[idx(s, 1, 2, age)];
          r_out = recovered_progression(2, 3) + recovered_progression(2, 4);
        }
        if (k == 3) {
          c_in += progression(2, 3) * y[idx(s, 2, 2, age)];
          r_in += recovered_progression(2, 3) * y[idx(s, 2, 4, age)];
          r_out = recovered_progression(3, 4);
        }
        if (k == 4) {
          c_in += progression(2, 4) * y[idx(s, 2, 2, age)] +
                  progression(3, 4) * y[idx(s, 3, 2, age)];
          r_in += recovered_progression(2, 4) * y[idx(s, 2, 4, age)] +
                  recovered_progression(3, 4) * y[idx(s, 3, 4, age)];
        }
        const double j_in = (s == 2 ? pi * l2 : 0.0);
        dydt[idx(s, k, 0, age)] +=
            (s == 0 && k == 1 ? p.beta[age] : 0.0) +
            j_in * y[idx(1, k, 0, age)] - (gam + exit + mu_u) * u;
        dydt[idx(s, k, 1, age)] += j_in * y[idx(1, k, 1, age)] + gam * (u + r) -
                                   (1.0 / p.iota1 + exit + mu_a) * a;
        dydt[idx(s, k, 2, age)] +=
            j_in * y[idx(1, k, 2, age)] + (1.0 - p.kappa) / p.iota1 * a +
            (1.0 - alpha) / p.iota2 * t + c_in - (c_out + exit + mu_c) * c;
        dydt[idx(s, k, 3, age)] += j_in * y[idx(1, k, 3, age)] + tau * c -
                                   (1.0 / p.iota2 + exit + mu_t) * t;
        dydt[idx(s, k, 4, age)] += j_in * y[idx(1, k, 4, age)] +
                                   p.kappa / p.iota1 * a + alpha / p.iota2 * t +
                                   r_in - (gam + exit + mu_r + r_out) * r;
      }
    }

    // J: no infection while incarcerated, but all other state transitions
    // continue.
    for (int k = 1; k <= N_STAGES; ++k) {
      const double alpha = svr(k);
      for (int h = 0; h < N_STATES; ++h) {
        double in = l1 * y[idx(0, k, h, age)] + l3 * y[idx(2, k, h, age)];
        dydt[idx(1, k, h, age)] +=
            in - (l2 + mortality(k, h, age)) * y[idx(1, k, h, age)];
      }
      const double a = y[idx(1, k, 1, age)], c = y[idx(1, k, 2, age)];
      const double t = y[idx(1, k, 3, age)], r = y[idx(1, k, 4, age)];
      double c_out = treatment_rate(1, k), c_in = 0.0;
      double r_out = 0.0, r_in = 0.0;
      if (k == 1)
        c_out += progression(1, 2);
      if (k == 2) {
        c_out += progression(2, 3) + progression(2, 4);
        c_in += progression(1, 2) * y[idx(1, 1, 2, age)];
        r_out = recovered_progression(2, 3) + recovered_progression(2, 4);
      }
      if (k == 3) {
        c_out += progression(3, 4);
        c_in += progression(2, 3) * y[idx(1, 2, 2, age)];
        r_in += recovered_progression(2, 3) * y[idx(1, 2, 4, age)];
        r_out = recovered_progression(3, 4);
      }
      if (k == 4) {
        c_in += progression(2, 4) * y[idx(1, 2, 2, age)] +
                progression(3, 4) * y[idx(1, 3, 2, age)];
        r_in += recovered_progression(2, 4) * y[idx(1, 2, 4, age)] +
                recovered_progression(3, 4) * y[idx(1, 3, 4, age)];
      }
      dydt[idx(1, k, 1, age)] += -a / p.iota1;
      dydt[idx(1, k, 2, age)] += (1.0 - p.kappa) / p.iota1 * a +
                                 (1.0 - alpha) / p.iota2 * t + c_in - c_out * c;
      dydt[idx(1, k, 3, age)] += treatment_rate(1, k) * c - t / p.iota2;
      dydt[idx(1, k, 4, age)] +=
          p.kappa / p.iota1 * a + alpha / p.iota2 * t + r_in - r_out * r;
    }

    // X: no infection and no re-arrest.
    for (int k = 1; k <= N_STAGES; ++k) {
      const double alpha = svr(k);
      for (int h = 0; h < N_STATES; ++h) {
        double in = (1.0 - pi) * l2 * y[idx(1, k, h, age)];
        dydt[idx(3, k, h, age)] +=
            in - mortality(k, h, age) * y[idx(3, k, h, age)];
      }
      const double a = y[idx(3, k, 1, age)], c = y[idx(3, k, 2, age)];
      const double t = y[idx(3, k, 3, age)], r = y[idx(3, k, 4, age)];
      double c_out = treatment_rate(3, k), c_in = 0.0;
      double r_out = 0.0, r_in = 0.0;
      if (k == 1)
        c_out += progression(1, 2);
      if (k == 2) {
        c_out += progression(2, 3) + progression(2, 4);
        c_in += progression(1, 2) * y[idx(3, 1, 2, age)];
        r_out = recovered_progression(2, 3) + recovered_progression(2, 4);
      }
      if (k == 3) {
        c_out += progression(3, 4);
        c_in += progression(2, 3) * y[idx(3, 2, 2, age)];
        r_in += recovered_progression(2, 3) * y[idx(3, 2, 4, age)];
        r_out = recovered_progression(3, 4);
      }
      if (k == 4) {
        c_in += progression(2, 4) * y[idx(3, 2, 2, age)] +
                progression(3, 4) * y[idx(3, 3, 2, age)];
        r_in += recovered_progression(2, 4) * y[idx(3, 2, 4, age)] +
                recovered_progression(3, 4) * y[idx(3, 3, 4, age)];
      }
      dydt[idx(3, k, 1, age)] += -a / p.iota1;
      dydt[idx(3, k, 2, age)] += (1.0 - p.kappa) / p.iota1 * a +
                                 (1.0 - alpha) / p.iota2 * t + c_in - c_out * c;
      dydt[idx(3, k, 3, age)] += treatment_rate(3, k) * c - t / p.iota2;
      dydt[idx(3, k, 4, age)] +=
          p.kappa / p.iota1 * a + alpha / p.iota2 * t + r_in - r_out * r;
      // Relapse X -> F: people keep their HCV state and liver stage (t keeps
      // treating, now in F). Skipped at 0 so the main model is bit-identical.
      if (p.relapse_rate > 0.0)
        for (int h = 0; h < N_STATES; ++h) {
          const double m = p.relapse_rate * y[idx(3, k, h, age)];
          dydt[idx(3, k, h, age)] -= m;
          dydt[idx(2, k, h, age)] += m;
        }
    }
    // Cessation D, F -> X outside prison: HCV state and liver stage kept.
    // Skipped at 0 so the main model is bit-identical.
    if (p.cessation_rate > 0.0)
      for (int s : {0, 2})
        for (int k = 1; k <= N_STAGES; ++k)
          for (int h = 0; h < N_STATES; ++h) {
            const double m = p.cessation_rate * y[idx(s, k, h, age)];
            dydt[idx(s, k, h, age)] -= m;
            dydt[idx(3, k, h, age)] += m;
          }
  }
  return dydt;
}

std::vector<double> rk4_step(double time, double dt,
                             const std::vector<double> &y, const Params &p) {
  auto k1 = rhs(time, y, p);
  std::vector<double> y2(N_COMP), y3(N_COMP), y4(N_COMP);
  for (int i = 0; i < N_COMP; ++i)
    y2[i] = y[i] + 0.5 * dt * k1[i];
  auto k2 = rhs(time + 0.5 * dt, y2, p);
  for (int i = 0; i < N_COMP; ++i)
    y3[i] = y[i] + 0.5 * dt * k2[i];
  auto k3 = rhs(time + 0.5 * dt, y3, p);
  for (int i = 0; i < N_COMP; ++i)
    y4[i] = y[i] + dt * k3[i];
  auto k4 = rhs(time + dt, y4, p);
  std::vector<double> out(N_COMP);
  for (int i = 0; i < N_COMP; ++i)
    out[i] = y[i] + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
  return out;
}

// Integrate treatment events with the same RK4 stages as the disease states.
// Event order per stratum: starts, completions, cures, then starts in DC/HCC (stages 3-4),
// then starts per stratum x age cell (16 + s * 6 + age). Counts are courses. run_sim appends
// the first N_STRATUM_EVENTS columns when capped by stratum only, all N_EVENTS with cell_capacity.
const int N_STRATUM_EVENTS = 16;
const int N_CELLS = N_STRATA * N_AGES;
const int N_EVENTS = N_STRATUM_EVENTS + N_CELLS;

struct PolicyStep {
  std::vector<double> y;
  std::vector<double> events;
};

std::vector<double> treatment_events(const std::vector<double> &y,
                                     const Params &p) {
  std::vector<double> e(N_EVENTS, 0.0);
  for (int s = 0; s < N_STRATA; ++s)
    for (int k = 1; k <= N_STAGES; ++k)
      for (int age = 0; age < N_AGES; ++age) {
        if (age + 1 >= p.tau_min_age && age + 1 <= p.tau_max_age) {
          const double starts = p.tau_by_stratum[s * N_STAGES + k - 1] *
                                p.cell_mask[s * N_AGES + age] * y[idx(s, k, 2, age)];
          e[s] += starts;
          if (k >= 3)
            e[12 + s] += starts;
          e[N_STRATUM_EVENTS + s * N_AGES + age] += starts;
        }
        const double finishing = y[idx(s, k, 3, age)] / p.iota2;
        e[4 + s] += finishing;
        e[8 + s] += finishing *
                    (k <= 2 ? p.alpha_NC : (k == 3 ? p.alpha_DC : p.alpha_HCC));
      }
  return e;
}

PolicyStep rk4_policy_step(double time, double dt, const std::vector<double> &y,
                           const Params &p) {
  auto k1 = rhs(time, y, p), e1 = treatment_events(y, p);
  std::vector<double> y2(N_COMP), y3(N_COMP), y4(N_COMP);
  for (int i = 0; i < N_COMP; ++i)
    y2[i] = y[i] + 0.5 * dt * k1[i];
  auto k2 = rhs(time + 0.5 * dt, y2, p), e2 = treatment_events(y2, p);
  for (int i = 0; i < N_COMP; ++i)
    y3[i] = y[i] + 0.5 * dt * k2[i];
  auto k3 = rhs(time + 0.5 * dt, y3, p), e3 = treatment_events(y3, p);
  for (int i = 0; i < N_COMP; ++i)
    y4[i] = y[i] + dt * k3[i];
  auto k4 = rhs(time + dt, y4, p), e4 = treatment_events(y4, p);
  PolicyStep out{std::vector<double>(N_COMP), std::vector<double>(N_EVENTS)};
  for (int i = 0; i < N_COMP; ++i)
    out.y[i] = y[i] + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
  for (int i = 0; i < N_EVENTS; ++i)
    out.events[i] = (dt / 6.0) * (e1[i] + 2 * e2[i] + 2 * e3[i] + e4[i]);
  return out;
}

// [[Rcpp::export]]
NumericMatrix run_sim(List params_r, List data_r) {
  Params p;
  p.q = as<double>(params_r["q"]);
  p.kappa = as<double>(params_r["kappa"]);
  p.iota1 = as<double>(params_r["iota1"]);
  p.iota2 = as<double>(params_r["iota2"]);
  p.rho = as<double>(params_r["rho"]);
  p.alpha_NC = as<double>(params_r["alpha_NC"]);
  p.alpha_DC_pos = as<double>(params_r["alpha_DC_pos"]);
  p.alpha_DC_neg = as<double>(params_r["alpha_DC_neg"]);
  // alpha_DC (DC response) must be given whenever DC can be treated; the old silent
  // fallback to alpha_DC_pos is kept only for untreated runs, where it is never used.
  const bool has_alpha_DC = params_r.containsElementNamed("alpha_DC");
  p.alpha_DC = has_alpha_DC ? as<double>(params_r["alpha_DC"]) : p.alpha_DC_pos;
  p.alpha_HCC = as<double>(params_r["alpha_HCC"]);
  NumericVector tau = as<NumericVector>(params_r["tau"]);
  p.tau.assign(tau.begin(), tau.end());
  if (params_r.containsElementNamed("tau_stratum")) {
    NumericVector x = as<NumericVector>(params_r["tau_stratum"]);
    p.tau_stratum.assign(x.begin(), x.end());
  } else
    p.tau_stratum.assign(N_STRATA, 1.0);
  p.tau_min_age = params_r.containsElementNamed("tau_min_age")
                      ? as<int>(params_r["tau_min_age"])
                      : 1;
  p.tau_max_age = params_r.containsElementNamed("tau_max_age")
                      ? as<int>(params_r["tau_max_age"])
                      : N_AGES;
  if (params_r.containsElementNamed("tau_by_stratum")) {
    NumericVector x = as<NumericVector>(params_r["tau_by_stratum"]);
    if (x.size() != N_STRATA * N_STAGES)
      stop("tau_by_stratum must have length 16");
    p.tau_by_stratum.assign(x.begin(), x.end());
  } else {
    p.tau_by_stratum.resize(N_STRATA * N_STAGES);
    for (int s = 0; s < N_STRATA; ++s)
      for (int k = 0; k < N_STAGES; ++k)
        p.tau_by_stratum[s * N_STAGES + k] = p.tau[k] * p.tau_stratum[s];
  }
  p.tau_background.assign(N_STRATA * N_STAGES, 0.0);
  if (params_r.containsElementNamed("tau_background")) {
    NumericVector x = as<NumericVector>(params_r["tau_background"]);
    if (x.size() != N_STRATA * N_STAGES)
      stop("tau_background must have length 16");
    for (int i = 0; i < N_STRATA * N_STAGES; ++i) {
      if (!std::isfinite(x[i]) || x[i] < 0.0)
        stop("tau_background must be finite and non-negative");
      p.tau_background[i] = x[i];
    }
  }
  if (!has_alpha_DC)
    for (int s = 0; s < N_STRATA; ++s)
      if (p.tau_by_stratum[s * N_STAGES + 2] > 0.0 || p.tau_background[s * N_STAGES + 2] > 0.0)
        stop("alpha_DC must be given when DC can be treated");
  p.p_NC_CC = as<double>(params_r["p_NC_CC"]);
  p.p_CC_DC = as<double>(params_r["p_CC_DC"]);
  p.p_CC_HCC = as<double>(params_r["p_CC_HCC"]);
  p.p_DC_HCC = as<double>(params_r["p_DC_HCC"]);
  p.r3_NC_CC = as<double>(params_r["r3_NC_CC"]);
  p.r3_CC_DC = as<double>(params_r["r3_CC_DC"]);
  p.r3_CC_HCC = as<double>(params_r["r3_CC_HCC"]);
  p.r3_DC_HCC = as<double>(params_r["r3_DC_HCC"]);
  p.ptc_NC_CC = (p.rho * p.r3_NC_CC + 1 - p.rho) * p.p_NC_CC;
  p.ptc_CC_DC = (p.rho * p.r3_CC_DC + 1 - p.rho) * p.p_CC_DC;
  p.ptc_CC_HCC = (p.rho * p.r3_CC_HCC + 1 - p.rho) * p.p_CC_HCC;
  p.ptc_DC_HCC = (p.rho * p.r3_DC_HCC + 1 - p.rho) * p.p_DC_HCC;
  p.phi_CC_DC = as<double>(params_r["phi_CC_DC"]);
  p.phi_CC_HCC = as<double>(params_r["phi_CC_HCC"]);
  p.phi_DC_HCC = as<double>(params_r["phi_DC_HCC"]);
  p.ptu_CC_DC = p.phi_CC_DC * p.ptc_CC_DC;
  p.ptu_CC_HCC = p.phi_CC_HCC * p.ptc_CC_HCC;
  p.ptu_DC_HCC = p.phi_DC_HCC * p.ptc_DC_HCC;
  NumericVector mu = as<NumericVector>(params_r["mu"]);
  if (mu.size() != N_AGES)
    stop("mu must have length 6");
  p.mu.assign(mu.begin(), mu.end());
  p.mu_DC = as<double>(params_r["mu_DC"]);
  p.mu_HCC = as<double>(params_r["mu_HCC"]);
  p.psi_DC = as<double>(params_r["psi_DC"]);
  p.psi_HCC = as<double>(params_r["psi_HCC"]);
  NumericVector l2 = as<NumericVector>(params_r["lambda2"]),
                l3 = as<NumericVector>(params_r["lambda3"]);
  if (l2.size() != N_AGES || l3.size() != N_AGES)
    stop("lambda2 and lambda3 must have length 6");
  p.lambda2.assign(l2.begin(), l2.end());
  p.lambda3.assign(l3.begin(), l3.end());
  p.c_first = as<double>(params_r["c_first"]);
  if (!std::isfinite(p.c_first) || p.c_first < 0.0)
    stop("c_first must be finite and non-negative");
  p.smr_viraemic = as<double>(params_r["smr_viraemic"]);
  p.smr_nonviraemic = as<double>(params_r["smr_nonviraemic"]);
  if (!std::isfinite(p.smr_viraemic) || p.smr_viraemic <= 0.0 ||
      !std::isfinite(p.smr_nonviraemic) || p.smr_nonviraemic <= 0.0)
    stop("smr_viraemic and smr_nonviraemic must be positive");
  p.pi_recid = as<double>(params_r["pi_recid"]);
  // Absent in fits made before the relapse option: 0 is the main model.
  p.relapse_rate = params_r.containsElementNamed("relapse_rate")
                       ? as<double>(params_r["relapse_rate"])
                       : 0.0;
  if (!std::isfinite(p.relapse_rate) || p.relapse_rate < 0.0)
    stop("relapse_rate must be finite and non-negative");
  p.cessation_rate = params_r.containsElementNamed("cessation_rate")
                         ? as<double>(params_r["cessation_rate"])
                         : 0.0;
  if (!std::isfinite(p.cessation_rate) || p.cessation_rate < 0.0)
    stop("cessation_rate must be finite and non-negative");
  p.age_rate.assign(N_AGES - 1, AGE_RATE);
  if (params_r.containsElementNamed("age_rate")) {
    NumericVector x = as<NumericVector>(params_r["age_rate"]);
    if (x.size() != N_AGES - 1)
      stop("age_rate must have length 5");
    for (int i = 0; i < N_AGES - 1; ++i) {
      if (!std::isfinite(x[i]) || x[i] < 0.0)
        stop("age_rate must be finite and non-negative");
      p.age_rate[i] = x[i];
    }
  }
  p.cell_mask.assign(N_CELLS, 1.0);
  NumericMatrix C = as<NumericMatrix>(params_r["C_contact"]);
  if (C.nrow() != N_AGES || C.ncol() != N_AGES)
    stop("C_contact must be 6 x 6");
  p.C_contact = arma::mat(C.begin(), N_AGES, N_AGES, false);
  NumericVector beta = as<NumericVector>(params_r["beta"]);
  if (beta.size() != N_AGES)
    stop("beta must have length 6");
  p.beta.assign(beta.begin(), beta.end());
  double t_start = as<double>(data_r["t_start"]),
         t_end = as<double>(data_r["t_end"]), dt = as<double>(data_r["dt"]);
  // Whole steps in [t_start, t_end]; the 1e-9 guard stops a ratio such as 364.9999999 (floating
  // point) from losing the last step. A genuinely fractional ratio still truncates.
  int n_steps = static_cast<int>(std::floor((t_end - t_start) / dt + 1e-9)) + 1;
  // Optional thinning: store every save_every-th step (and the last); default 1 = every step.
  const int save_every = data_r.containsElementNamed("save_every")
                             ? as<int>(data_r["save_every"])
                             : 1;
  if (save_every < 1)
    stop("save_every must be at least 1");
  const int last = n_steps - 1;
  const int n_out = 1 + last / save_every + (last % save_every != 0);
  NumericVector y0 = as<NumericVector>(data_r["y0"]);
  if (y0.size() != N_COMP)
    stop("y0 must have length 480 (five HCV states)");
  const bool cell_capped = data_r.containsElementNamed("cell_capacity");
  const bool capped = cell_capped || data_r.containsElementNamed("treatment_capacity");
  const int n_event_cols = cell_capped ? N_EVENTS : (capped ? N_STRATUM_EVENTS : 0);
  // RK4 stability guard (audit MAT-10, round-3 V2-15, round-4 V3-06): stop if a bound on the total per-capita
  // exit rate of any compartment times dt exceeds 2.5, a screen against steps far outside RK4's real-axis
  // stability limit (2.785), where the step diverges and clipping would mask it. It is a heuristic, not a
  // sufficient condition: the flow Jacobian's columns sum to zero, so Gershgorin gives |lambda| <= 2 x the
  // exit rate, and a sufficient real-axis condition is 2 x total x dt < 2.785. Checked main-posterior draws
  // meet the stricter condition too (total x dt 0.047-0.055 at the daily step, with cessation, hospital care
  // and relapse on; review/technical_audit/checks/r4_bit_identity.log). The bound sums the largest rate of each process that can act
  // on one compartment (HCV state, treatment, movement, mortality, infection, liver progression,
  // ageing, cessation, relapse). The force of infection is bounded by q x the largest row sum of
  // C_contact (share <= 1).
  {
    double tau_max = 0.0, tau_bg_max = 0.0, move = 0.0, mort_bg = 0.0, foi = 0.0, age = 0.0;
    for (double v : p.tau_by_stratum) tau_max = std::max(tau_max, v);
    for (double v : p.tau_background) tau_bg_max = std::max(tau_bg_max, v);
    for (int i = 0; i < N_AGES; ++i) {
      move = std::max(move, p.lambda2[i] + p.c_first * p.lambda3[i] + p.lambda3[i]);
      mort_bg = std::max(mort_bg, p.mu[i] * std::max(p.smr_viraemic, p.smr_nonviraemic));
      foi = std::max(foi, p.q * arma::accu(p.C_contact.row(i)));
    }
    for (double v : p.age_rate) age = std::max(age, v);
    const double liver = std::max(p.ptc_NC_CC, std::max(p.ptc_CC_DC + p.ptc_CC_HCC, p.ptc_DC_HCC));
    const double total = std::max(1.0 / p.iota1, 1.0 / p.iota2) + tau_max + tau_bg_max + move + mort_bg +
                         std::max(p.mu_DC, p.mu_HCC) + foi + liver + age + p.cessation_rate + p.relapse_rate;
    if (total * dt > 2.5)
      stop("RK4 step unstable: summed exit-rate bound %f per year x dt %f > 2.5", total, dt);
  }
  if (capped && t_end - t_start > 1.0 + 1e-9)
    stop("a capped run is one quota period: t_end - t_start must be at most one year");
  std::vector<double> capacity(N_STRATA, R_PosInf), cumulative(N_EVENTS, 0.0);
  std::vector<double> cellcap(N_CELLS, R_PosInf);
  if (data_r.containsElementNamed("treatment_capacity")) {
    NumericVector v = as<NumericVector>(data_r["treatment_capacity"]);
    if (v.size() != N_STRATA)
      stop("treatment_capacity must have length 4");
    for (int s = 0; s < N_STRATA; ++s) {
      if (NumericVector::is_na(v[s]) || v[s] < 0)
        stop("Invalid treatment capacity");
      capacity[s] = v[s];
    }
  }
  if (cell_capped) {
    NumericVector v = as<NumericVector>(data_r["cell_capacity"]);
    if (v.size() != N_CELLS)
      stop("cell_capacity must have length 24");
    for (int c = 0; c < N_CELLS; ++c) {
      if (NumericVector::is_na(v[c]) || v[c] < 0)
        stop("Invalid cell capacity");
      cellcap[c] = v[c];
    }
  }
  // Quotas whose remainder a 1e-12-year step cannot resolve are closed rather
  // than stepped to (the scratch per-cell version stopped with "did not
  // advance" when a tiny positive quota met a fast start rate). One run is one
  // quota period, so closures last to t_end.
  std::vector<char> closed(N_STRATA + N_CELLS, 0);
  std::vector<double> y(y0.begin(), y0.end());
  NumericMatrix out(n_out, N_COMP + 1 + n_event_cols);
  int row = 0;
  out(0, 0) = t_start;
  for (int c = 0; c < N_COMP; ++c)
    out(0, c + 1) = y[c];
  double time = t_start, clipped_mass = 0.0, max_clipped_share = 0.0;
  std::vector<double> background_starts(N_STRATA, 0.0);
  // Background-care starts over a (sub)step of length h from state x (left Riemann sum).
  auto add_background = [&](const std::vector<double> &x, double h) {
    for (int s = 0; s < N_STRATA; ++s)
      for (int k = 1; k <= N_STAGES; ++k) {
        const double bg = p.tau_background[s * N_STAGES + k - 1];
        if (bg > 0.0)
          for (int age = 0; age < N_AGES; ++age)
            background_starts[s] += h * bg * x[idx(s, k, 2, age)];
      }
  };
  for (int step = 1; step < n_steps; ++step) {
    if (capped) {
      double left = dt;
      while (left > 1e-12) {
        // An event splits the daily step exactly when the first
        // stratum exhausts its own remaining annual quota.
        Params active = p;
        for (int s = 0; s < N_STRATA; ++s)
          if (closed[s] || cumulative[s] >= capacity[s] - 1e-9)
            for (int k = 0; k < N_STAGES; ++k)
              active.tau_by_stratum[s * N_STAGES + k] = 0.0;
        for (int c = 0; c < N_CELLS; ++c)
          if (closed[N_STRATA + c] ||
              cumulative[N_STRATUM_EVENTS + c] >= cellcap[c] - 1e-9)
            active.cell_mask[c] = 0.0;
        PolicyStep full = rk4_policy_step(time, left, y, active);
        double duration = left;
        bool event = false, reclosed = false;
        // Quota q of event column col with running total cumulative[col]; the
        // event time is located by bisection on the RK4 step length.
        auto locate = [&](int col, double q, int slot) {
          if (!std::isfinite(q) || cumulative[col] + full.events[col] <= q + 1e-9)
            return;
          double lo = 0.0, hi = left;
          for (int j = 0; j < 42; ++j) {
            const double mid = (lo + hi) / 2.0;
            if (cumulative[col] + rk4_policy_step(time, mid, y, active).events[col] < q)
              lo = mid;
            else
              hi = mid;
          }
          if (lo < 1e-12) {
            closed[slot] = 1;
            reclosed = true;
            return;
          }
          duration = std::min(duration, lo);
          event = true;
        };
        for (int s = 0; s < N_STRATA; ++s)
          locate(s, capacity[s], s);
        for (int c = 0; c < N_CELLS; ++c)
          if (active.cell_mask[c] > 0.0)
            locate(N_STRATUM_EVENTS + c, cellcap[c], N_STRATA + c);
        if (reclosed)
          continue; // redo the step with the exhausted quota switched off
        if (event && duration < left)
          full = rk4_policy_step(time, duration, y, active);
        for (int i = 0; i < N_EVENTS; ++i)
          cumulative[i] += full.events[i];
        add_background(y, duration);
        y.swap(full.y);
        time += duration;
        left -= duration;
      }
    } else {
      add_background(y, dt);
      y = rk4_step(time, dt, y, p);
      time += dt;
    }
    double clipped = 0.0, total = 0.0;
    for (double &value : y) {
      if (!std::isfinite(value))
        stop("non-finite state at t = %f: step too large for the rates (RK4 instability)", time);
      if (value < 0.0) {
        clipped -= value;
        value = 0.0;
      }
      total += value;
    }
    clipped_mass += clipped;
    if (clipped > 0.0 && total > 0.0)
      max_clipped_share = std::max(max_clipped_share, clipped / total);
    std::vector<double> aged = y;
    for (int s = 0; s < N_STRATA; ++s)
      for (int k = 1; k <= N_STAGES; ++k)
        for (int h = 0; h < N_STATES; ++h)
          for (int age = 0; age < N_AGES - 1; ++age) {
            double moved = y[idx(s, k, h, age)] * p.age_rate[age] * dt;
            aged[idx(s, k, h, age)] -= moved;
            aged[idx(s, k, h, age + 1)] += moved;
          }
    y.swap(aged);
    if (step % save_every != 0 && step != last)
      continue;
    ++row;
    out(row, 0) = time;
    for (int c = 0; c < N_COMP; ++c)
      out(row, c + 1) = y[c];
    for (int c = 0; c < n_event_cols; ++c)
      out(row, N_COMP + 1 + c) = cumulative[c];
  }
  out.attr("clipped_mass") = clipped_mass;
  out.attr("max_clipped_share") = max_clipped_share;
  out.attr("background_starts") = NumericVector(background_starts.begin(), background_starts.end());
  return out;
}
