// Final Cox kernels: physical X is stored; mu conditions on unchanged X.
// Telegraph path and count-rejection routines adapted from local
// zigzagCox/src/exp_engine.cpp; model-specific likelihoods and Cauchy extension
// below.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;
// [[Rcpp::plugins(cpp11)]]

namespace appendixzz {
// Inference prior only; latent dynamics and generating laws are unchanged.
bool valid_cauchy_parameters(double gamma, double sigma) {
  return std::isfinite(gamma) && std::isfinite(sigma) && gamma > -3 &&
         gamma < 0 && sigma > .1 && sigma < 1;
}
struct Path {
  double x0, T;
  int v0;
  std::vector<double> switches;
};
struct State {
  double x;
  int v;
};
double positive(double x) { return std::max(x, 0.0); }

Path from_list(List p) {
  return Path{as<double>(p["x0"]), as<double>(p["T"]), as<int>(p["v0"]),
              as<std::vector<double>>(p["switches"])};
}
List to_list(const Path& p) {
  return List::create(_["x0"] = p.x0, _["v0"] = p.v0, _["T"] = p.T,
                      _["switches"] = p.switches);
}
State at(const Path& p, double t) {
  State s{p.x0, p.v0};
  double previous = 0;
  for (double u : p.switches) {
    if (u > t) break;
    s.x += s.v * (u - previous);
    s.v = -s.v;
    previous = u;
  }
  s.x += s.v * (t - previous);
  return s;
}
std::vector<State> states_at(const Path& p, const std::vector<double>& times) {
  std::vector<State> out;
  out.reserve(times.size());
  State s{p.x0, p.v0};
  double previous = 0;
  size_t k = 0;
  for (double t : times) {
    while (k < p.switches.size() && p.switches[k] <= t) {
      s.x += s.v * (p.switches[k] - previous);
      previous = p.switches[k++];
      s.v = -s.v;
    }
    out.push_back(State{s.x + s.v * (t - previous), s.v});
  }
  return out;
}
Path forward_telegraph(State start, double T, double rho) {
  Path p{start.x, T, start.v, {}};
  int n = R::rpois(rho * T);
  for (int i = 0; i < n; ++i) p.switches.push_back(R::runif(0, T));
  std::sort(p.switches.begin(), p.switches.end());
  return p;
}
Path backward_telegraph(State end, double T, double rho) {
  Path backwards = forward_telegraph(State{end.x, -end.v}, T, rho);
  State start = at(backwards, T);
  Path p{start.x, T, -start.v, {}};
  for (auto it = backwards.switches.rbegin(); it != backwards.switches.rend();
       ++it)
    p.switches.push_back(T - *it);
  return p;
}

// Group consecutive Poisson counts exactly as in the paper's K sampler.
// The log ratio omits a constant independent of k.
double grouped_log_ratio(int k, double A, int b) {
  double n = 2.0 * k + b;
  return std::lgamma(n + 1) - std::lgamma(k + 1.0) -
         std::lgamma(k + b + 1.0) - n * std::log(2.0) -
         std::log1p(2.0 * A / (n + 1.0));
}
int grouped_poisson_count(double A, int b) {
  int M = std::max(0, static_cast<int>(std::ceil(A - 1.5 + b / 2.0)));
  double log_envelope = grouped_log_ratio(M, A, b);
  unsigned long long attempts = 0;
  for (;;) {
    if (++attempts % 1000000 == 0) checkUserInterrupt();
    int R = static_cast<int>(R::rpois(2.0 * A));
    if (R < b) continue;
    int k = (R - b) / 2;
    if (std::log(R::runif(0, 1)) <=
        grouped_log_ratio(k, A, b) - log_envelope) return k;
  }
}

Path telegraph_bridge(State start, State end, double T, double rho) {
  double C = (T + start.v * (end.x - start.x)) / 2;
  double D = T - C;
  const double tol = 64 * std::numeric_limits<double>::epsilon() *
                     (1 + T + std::abs(start.x) + std::abs(end.x));
  if (C < -tol || D < -tol) stop("Unreachable bridge endpoint.");
  if (std::abs(D) <= tol && end.v == start.v)
    return Path{start.x, T, start.v, {}};
  if (C <= 0 || D <= 0) stop("Incompatible ballistic bridge endpoint.");
  bool same = start.v == end.v;
  double z = rho * std::sqrt(C * D);
  int shift = same ? 1 : 0;
  int k = grouped_poisson_count(z, shift);
  int nC = k + 1 + shift, nD = k + 1, nK = nC + nD - 1;
  std::vector<double> c(nC), d(nD);
  double sc = 0, sd = 0;
  for (double& u : c) {
    u = R::rexp(1);
    sc += u;
  }
  for (double& u : d) {
    u = R::rexp(1);
    sd += u;
  }
  for (double& u : c) u *= C / sc;
  for (double& u : d) u *= D / sd;
  Path p{start.x, T, start.v, {}};
  double t = 0;
  for (int j = 0; j < nK; ++j) {
    t += j % 2 == 0 ? c[j / 2] : d[j / 2];
    p.switches.push_back(t);
  }
  return p;
}

struct Theta {
  double mu, rho, sigma, gamma, refresh;
  bool ou;
};
struct Stats {
  double H = 0, logE = R_NegInf, event_sum = 0, ls = 0, lc = 0;
  int K = 0;
  std::vector<double> restoring;
};
double logadd(double a, double b) {
  if (a == R_NegInf) return b;
  if (b == R_NegInf) return a;
  return std::max(a, b) + std::log1p(std::exp(-std::abs(a - b)));
}
double log_segment_exposure(double x, int v, double d, double sigma) {
  if (d <= 0) return R_NegInf;
  double q = sigma * v * d, factor;
  if (std::abs(q) < 1e-7)
    factor = std::log1p(q / 2 + q * q / 6 + q * q * q / 24);
  else if (q > 50)
    factor = q + std::log1p(-std::exp(-q)) - std::log(q);
  else if (q < -50)
    factor = std::log1p(-std::exp(q)) - std::log(-q);
  else
    factor = std::log(std::expm1(q) / q);
  return sigma * x + std::log(d) + factor;
}
double restore(double x, int v, const Theta& th) {
  return th.ou ? 2 * th.rho * positive(v * (x - th.mu))
               : positive(2 * v * x / (1 + x * x));
}
double initial_log_density(double x, const Theta& th) {
  // Constants common to the proposals are omitted. The OU rho normalization
  // is included in the Gamma parameter conditional below.
  return th.ou ? -th.rho * (x - th.mu) * (x - th.mu)
               : -.5 * x * x - .5 * std::log1p(x * x);
}
Stats stats(const Path& p, const std::vector<double>& events, const Theta& th) {
  Stats s;
  s.K = p.switches.size();
  double left = 0, x = p.x0;
  int v = p.v0;
  size_t e = 0;
  for (size_t j = 0; j <= p.switches.size(); ++j) {
    double right = j < p.switches.size() ? p.switches[j] : p.T,
           d = right - left;
    double centered = th.ou ? x - th.mu : x;
    double z0 = positive(v * centered), z1 = positive(v * centered + d);
    // H integrates [v*(X-mu)]+ for Gaussian, or [2*v*X/(1+X*X)]+ for Cauchy.
    s.H += th.ou ? (z1 * z1 - z0 * z0) / 2
                 : std::log1p(z1 * z1) - std::log1p(z0 * z0);
    s.logE = logadd(s.logE, log_segment_exposure(x, v, d, th.sigma));
    while (e < events.size() && events[e] < right) {
      s.event_sum += x + v * (events[e] - left);
      ++e;
    }
    x += v * d;
    if (j < p.switches.size()) {
      double r = restore(x, v, th);
      s.restoring.push_back(r);
      s.ls += std::log(th.refresh + r);
      v = -v;
    }
    left = right;
  }
  s.ls -= th.refresh * p.T + (th.ou ? 2 * th.rho : 1) * s.H;
  double offset = th.ou ? 0 : th.gamma;
  s.lc = events.size() * offset + th.sigma * s.event_sum -
         std::exp(offset + s.logE);
  return s;
}
Path simulate_path(double T, const Theta& th, State start) {
  Path p{start.x, T, start.v, {}};
  double x = start.x, t = 0;
  int v = start.v;
  while (t < T) {
    double dt;
    if (th.ou) {
      double E = R::rexp(1), z = v * (x - th.mu);
      if (z < 0 && E < th.refresh * (-z))
        dt = E / th.refresh;
      else {
        double delay = z < 0 ? -z : 0, residual = E - th.refresh * delay;
        double linear = th.refresh + 2 * th.rho * positive(z);
        dt = delay +
             2 * residual /
                 (linear + std::sqrt(linear * linear + 4 * th.rho * residual));
      }
      if (t + dt >= T) break;
      t += dt;
      x += v * dt;
      v = -v;
      p.switches.push_back(t);
    } else {
      // |2*x/(1+x*x)| <= 1 is a global exact thinning envelope.
      dt = R::rexp(1 / (th.refresh + 1));
      if (t + dt >= T) break;
      t += dt;
      x += v * dt;
      if (R::runif(0, 1) <
          (th.refresh + restore(x, v, th)) / (th.refresh + 1)) {
        v = -v;
        p.switches.push_back(t);
      }
    }
  }
  return p;
}
double draw_initial(const Theta& th) {
  if (th.ou) return R::rnorm(th.mu, 1 / std::sqrt(2 * th.rho));
  double x;
  do {
    x = R::rnorm(0, 1);
  } while (R::runif(0, 1) > 1 / std::sqrt(1 + x * x));
  return x;
}

double truncated_gamma(double shape, double rate, double lower, double upper) {
  double lflo = R::pgamma(lower, shape, 1 / rate, true, true);
  double lfhi = R::pgamma(upper, shape, 1 / rate, true, true);
  double lslo = R::pgamma(lower, shape, 1 / rate, false, true);
  double lshi = R::pgamma(upper, shape, 1 / rate, false, true);
  double u = R::runif(0, 1);
  if (lfhi < -0.6931471805599453)
    return R::qgamma(logadd(std::log1p(-u) + lflo, std::log(u) + lfhi), shape,
                     1 / rate, true, true);
  return R::qgamma(logadd(std::log1p(-u) + lshi, std::log(u) + lslo), shape,
                   1 / rate, false, true);
}
struct Acc {
  double attempts = 0, accepted = 0, changed = 0, ballistic = 0,
         shift_attempts = 0, shift_accepted = 0, parameter_attempts = 0,
         parameter_accepted = 0, mu_attempts = 0, mu_accepted = 0,
         mu_warmup_attempts = 0, mu_warmup_accepted = 0,
         mu_sampling_attempts = 0, mu_sampling_accepted = 0,
         rho_gibbs_draws = 0, parameter_warmup_attempts = 0,
         parameter_warmup_accepted = 0, parameter_sampling_attempts = 0,
         parameter_sampling_accepted = 0, shift_warmup_attempts = 0,
         shift_warmup_accepted = 0, shift_sampling_attempts = 0,
         shift_sampling_accepted = 0;
};
bool changed(const Path& a, const Path& b) {
  if (a.v0 != b.v0 || std::abs(a.x0 - b.x0) > 1e-9 ||
      a.switches.size() != b.switches.size())
    return true;
  for (size_t i = 0; i < a.switches.size(); ++i)
    if (std::abs(a.switches[i] - b.switches[i]) > 1e-9) return true;
  return false;
}
double weight(const Path& p, const std::vector<double>& e, const Theta& th,
              double q, bool initial) {
  Stats s = stats(p, e, th);
  return s.ls + s.lc - s.K * std::log(q) +
         (initial ? initial_log_density(p.x0, th) : 0);
}
void sweep(Path& p, const std::vector<double>& events, const Theta& th,
           double spacing, int parity, int repeats, Acc& acc) {
  if (repeats == 0) return;
  int intervals = std::max(2, static_cast<int>(std::round(p.T / spacing)));
  double step = p.T / intervals,
         q = th.refresh + (th.ou ? std::sqrt(th.rho / M_PI) : 1 / M_PI);
  std::vector<double> anchors;
  for (int j = parity; j <= intervals; j += 2) anchors.push_back(j * step);
  std::vector<double> cuts = anchors;
  if (cuts.front() > 0) cuts.insert(cuts.begin(), 0);
  if (cuts.back() < p.T) cuts.push_back(p.T);
  auto boundary = states_at(p, cuts);
  Path output{p.x0, p.T, p.v0, {}};
  for (size_t k = 0; k + 1 < cuts.size(); ++k) {
    double left = cuts[k], right = cuts[k + 1], d = right - left;
    bool initial = k == 0 && anchors.front() > 0;
    bool terminal = k + 2 == cuts.size() && anchors.back() < p.T;
    Path current{boundary[k].x, d, boundary[k].v, {}};
    auto sw0 = std::upper_bound(p.switches.begin(), p.switches.end(), left);
    auto sw1 = std::lower_bound(p.switches.begin(), p.switches.end(), right);
    for (auto it = sw0; it != sw1; ++it) current.switches.push_back(*it - left);
    std::vector<double> obs;
    auto e0 = std::lower_bound(events.begin(), events.end(), left);
    auto e1 = std::lower_bound(events.begin(), events.end(), right);
    for (auto it = e0; it != e1; ++it) obs.push_back(*it - left);
    double old = weight(current, obs, th, q, initial);
    if (!initial && !terminal && current.switches.empty())
      acc.ballistic += repeats;
    for (int h = 0; h < repeats; ++h) {
      Path candidate =
          initial
              ? backward_telegraph(boundary[k + 1], d, q)
              : (terminal
                     ? forward_telegraph(boundary[k], d, q)
                     : telegraph_bridge(boundary[k], boundary[k + 1], d, q));
      double nw = weight(candidate, obs, th, q, initial);
      ++acc.attempts;
      if (std::log(R::runif(0, 1)) < nw - old) {
        ++acc.accepted;
        if (changed(candidate, current)) ++acc.changed;
        current = candidate;
        old = nw;
      }
    }
    if (k == 0) {
      output.x0 = current.x0;
      output.v0 = current.v0;
    }
    for (double t : current.switches) output.switches.push_back(left + t);
  }
  p = output;
}
Theta theta(bool ou, NumericVector theta, double refresh) {
  return Theta{ou ? theta[0] : 0,
               ou ? theta[1] : .05,
               ou ? theta[2] : theta[1],
               ou ? 0 : theta[0],
               refresh,
               ou};
}
NumericVector theta_out(const Theta& th) {
  if (th.ou)
    return NumericVector::create(_["mu"] = th.mu, _["rho"] = th.rho,
                                 _["sigma"] = th.sigma);
  return NumericVector::create(_["gamma"] = th.gamma, _["sigma"] = th.sigma);
}
}  // namespace appendixzz

// A chunk is the same chain continued at its global iteration. No seed is set
// here: the R runner owns .Random.seed and persists it atomically with this
// state.
// [[Rcpp::export]]
List SampleCoxZigZag(NumericVector event_times, double T, bool ou,
                     NumericVector parameters, NumericVector grid, int n_steps,
                     int mesh_blocks, Nullable<List> checkpoint = R_NilValue,
                     bool fixed_parameters = false, int intensity_interval = 5) {
  const int warmup = fixed_parameters ? 2000 : 10000, thin = 5, param_every = 5, proposals = 1;
  const int parameter_adapt_until = fixed_parameters ? 0 : warmup;
  const double spacing = T / (2 * mesh_blocks), refresh = 1,
               shift_sd = ou ? 0 : .5;
  NumericVector rho_bounds = NumericVector::create(.002, std::sqrt(.5));
  NumericVector proposal_sd =
      ou ? NumericVector::create(.4, .025) : NumericVector::create(.05, .025);
  if (n_steps < 1 || warmup < 0 || thin < 1 || param_every < 1 || intensity_interval < 1 ||
      parameter_adapt_until < 0 || parameter_adapt_until > warmup)
    stop("Invalid chunk schedule or parameter adaptation cutoff.");
  if (ou && shift_sd != 0)
    stop("OU path translation is disabled: shift_sd must be zero.");
  auto th = appendixzz::theta(ou, parameters, refresh);
  if (!ou && !appendixzz::valid_cauchy_parameters(th.gamma, th.sigma))
    stop("Initial Cauchy parameters outside prior");
  appendixzz::Path p;
  appendixzz::Acc acc;
  int start_iteration = 0, adapt_n = 0, mu_adapt_n = 0;
  double mean0 = 0, mean1 = 0, m00 = 0, m01 = 0, m11 = 0, log_scale = 0;
  int shift_adapt_n = 0, mu_scale_bound_hits = 0, joint_scale_bound_hits = 0,
      shift_scale_bound_hits = 0;
  double current_shift_sd = shift_sd;
  double mu_sd = proposal_sd[0], l00 = proposal_sd[0], l10 = 0,
         l11 = proposal_sd[1];
  double frozen_mu_sd = parameter_adapt_until == 0 ? mu_sd : NA_REAL;
  double frozen_shift_sd =
      parameter_adapt_until == 0 ? current_shift_sd : NA_REAL;
  double frozen_l00 = parameter_adapt_until == 0 ? (ou ? mu_sd : l00) : NA_REAL;
  double frozen_l10 = parameter_adapt_until == 0 ? l10 : NA_REAL,
         frozen_l11 = parameter_adapt_until == 0 ? l11 : NA_REAL;
  if (checkpoint.isNotNull()) {
    List cp(checkpoint);
    if (as<int>(cp["version"]) != 1 || as<bool>(cp["ou"]) != ou)
      stop("Incompatible Zig-Zag checkpoint.");
    start_iteration = as<int>(cp["iteration"]);
    if (cp.containsElementNamed("parameter_adapt_until") &&
        as<int>(cp["parameter_adapt_until"]) != parameter_adapt_until)
      stop("Parameter adaptation cutoff differs from checkpoint.");
    p = appendixzz::from_list(as<List>(cp["path"]));
    th = appendixzz::theta(ou, as<NumericVector>(cp["theta"]), refresh);
    if (!ou && !appendixzz::valid_cauchy_parameters(th.gamma, th.sigma))
      stop("Checkpoint Cauchy parameters outside prior");
    List a = as<List>(cp["adaptation"]), counters = as<List>(cp["counters"]);
    adapt_n = as<int>(a["adapt_n"]);
    mu_adapt_n = as<int>(a["mu_adapt_n"]);
    log_scale = as<double>(a["log_scale"]);
    shift_adapt_n = as<int>(a["shift_adapt_n"]);
    current_shift_sd = as<double>(a["shift_sd"]);
    frozen_shift_sd = as<double>(a["frozen_shift_sd"]);
    mu_scale_bound_hits = as<int>(a["mu_scale_bound_hits"]);
    joint_scale_bound_hits = as<int>(a["joint_scale_bound_hits"]);
    shift_scale_bound_hits = as<int>(a["shift_scale_bound_hits"]);
    mean0 = as<double>(a["mean0"]);
    mean1 = as<double>(a["mean1"]);
    m00 = as<double>(a["m00"]);
    m01 = as<double>(a["m01"]);
    m11 = as<double>(a["m11"]);
    mu_sd = as<double>(a["mu_sd"]);
    l00 = as<double>(a["l00"]);
    l10 = as<double>(a["l10"]);
    l11 = as<double>(a["l11"]);
    frozen_mu_sd = as<double>(a["frozen_mu_sd"]);
    frozen_l00 = as<double>(a["frozen_l00"]);
    frozen_l10 = as<double>(a["frozen_l10"]);
    frozen_l11 = as<double>(a["frozen_l11"]);
    acc.attempts = as<double>(counters["attempts"]);
    acc.accepted = as<double>(counters["accepted"]);
    acc.changed = as<double>(counters["changed"]);
    acc.ballistic = as<double>(counters["ballistic"]);
    acc.shift_attempts = as<double>(counters["shift_attempts"]);
    acc.shift_accepted = as<double>(counters["shift_accepted"]);
    acc.parameter_attempts = as<double>(counters["parameter_attempts"]);
    acc.parameter_accepted = as<double>(counters["parameter_accepted"]);
    acc.mu_attempts = as<double>(counters["mu_attempts"]);
    acc.mu_accepted = as<double>(counters["mu_accepted"]);
    acc.mu_warmup_attempts = as<double>(counters["mu_warmup_attempts"]);
    acc.mu_warmup_accepted = as<double>(counters["mu_warmup_accepted"]);
    acc.mu_sampling_attempts = as<double>(counters["mu_sampling_attempts"]);
    acc.mu_sampling_accepted = as<double>(counters["mu_sampling_accepted"]);
    acc.rho_gibbs_draws = as<double>(counters["rho_gibbs_draws"]);
    acc.parameter_warmup_attempts =
        as<double>(counters["parameter_warmup_attempts"]);
    acc.parameter_warmup_accepted =
        as<double>(counters["parameter_warmup_accepted"]);
    acc.parameter_sampling_attempts =
        as<double>(counters["parameter_sampling_attempts"]);
    acc.parameter_sampling_accepted =
        as<double>(counters["parameter_sampling_accepted"]);
    acc.shift_warmup_attempts = as<double>(counters["shift_warmup_attempts"]);
    acc.shift_warmup_accepted = as<double>(counters["shift_warmup_accepted"]);
    acc.shift_sampling_attempts =
        as<double>(counters["shift_sampling_attempts"]);
    acc.shift_sampling_accepted =
        as<double>(counters["shift_sampling_accepted"]);

  } else {
    p = appendixzz::simulate_path(
        T, th,
        appendixzz::State{appendixzz::draw_initial(th),
                          R::runif(0, 1) < .5 ? -1 : 1});
  }
  if (p.T != T || start_iteration < 0 ||
      n_steps > std::numeric_limits<int>::max() - start_iteration)
    stop("Invalid checkpoint horizon or iteration count.");
  int end_iteration = start_iteration + n_steps;
  auto recorded_before = [&](int it, int interval) {
    return std::max(0, it - warmup) / interval;
  };
  int nsave = recorded_before(end_iteration, thin) - recorded_before(start_iteration, thin);
  int ncurves = recorded_before(end_iteration, intensity_interval) -
                recorded_before(start_iteration, intensity_interval);
  auto events = as<std::vector<double>>(event_times);
  auto gt = as<std::vector<double>>(grid);
  NumericMatrix draws(nsave, 2), intensity(ncurves, grid.size()),
      latent(ncurves, grid.size());
  LogicalVector saved_is_warmup(nsave);
  NumericVector switch_count(nsave);
  IntegerVector saved_iterations(nsave), intensity_iterations(ncurves);
  int row = 0, curve = 0;
  for (int iter = start_iteration + 1; iter <= end_iteration; ++iter) {
    appendixzz::sweep(p, events, th, spacing, 0, proposals, acc);
    appendixzz::sweep(p, events, th, spacing, 1, proposals, acc);
    if (!fixed_parameters && iter % param_every == 0) {
      auto s = appendixzz::stats(p, events, th);
      ++acc.parameter_attempts;
      if (iter <= warmup)
        ++acc.parameter_warmup_attempts;
      else
        ++acc.parameter_sampling_attempts;
      bool parameter_moved = false;
      if (ou) {
        // Scalar MH for physical latent mean mu, CONDITIONAL on the same X
        // path. The Cox likelihood exp(sigma*X) is independent of mu.
        auto candidate = th;
        candidate.mu += R::rnorm(0, mu_sd);
        auto cs = appendixzz::stats(p, events, candidate);
        double lr = cs.ls - s.ls +
                    appendixzz::initial_log_density(p.x0, candidate) -
                    appendixzz::initial_log_density(p.x0, th);
        bool accepted = std::log(R::runif(0, 1)) < lr;
        ++acc.mu_attempts;
        if (iter <= warmup)
          ++acc.mu_warmup_attempts;
        else
          ++acc.mu_sampling_attempts;
        if (accepted) {
          th = candidate;
          parameter_moved = true;
          ++acc.mu_accepted;
          ++acc.parameter_accepted;
          if (iter <= warmup)
            ++acc.mu_warmup_accepted;
          else
            ++acc.mu_sampling_accepted;
        }
        if (iter <= parameter_adapt_until) {
          ++mu_adapt_n;
          double eta = std::pow(mu_adapt_n + 10.0, -.6);
          double log_sd =
              std::log(mu_sd) + eta * ((accepted ? 1.0 : 0.0) - .44);
          if (log_sd < std::log(1e-6) || log_sd > std::log(1e3))
            ++mu_scale_bound_hits;
          mu_sd = std::exp(
              std::max(std::log(1e-6), std::min(std::log(1e3), log_sd)));
        }
        // The restoring rates and H MUST use the newly accepted mu. Labels
        // are then redrawn, followed by rho conditional on physical X and mu.
        s = appendixzz::stats(p, events, th);
        int M1 = 0;
        for (double r : s.restoring)
          if (R::runif(0, 1) < r / (refresh + r)) ++M1;
        double centered0 = p.x0 - th.mu;
        th.rho = appendixzz::truncated_gamma(M1 + 1.5,
                                             2 * s.H + centered0 * centered0,
                                             rho_bounds[0], rho_bounds[1]);
        ++acc.rho_gibbs_draws;
      } else {
        auto candidate = th;
        double z0 = R::rnorm(0, 1), z1 = R::rnorm(0, 1);
        candidate.gamma += l00 * z0;
        candidate.sigma += l10 * z0 + l11 * z1;
        if (appendixzz::valid_cauchy_parameters(candidate.gamma,
                                                candidate.sigma)) {
          auto cs = appendixzz::stats(p, events, candidate);
          if (std::log(R::runif(0, 1)) < cs.lc - s.lc) {
            th = candidate;
            parameter_moved = true;
            ++acc.parameter_accepted;
          }
        }
      }
      if (parameter_moved) {
        if (iter <= warmup)
          ++acc.parameter_warmup_accepted;
        else
          ++acc.parameter_sampling_accepted;
      }
      // Joint compensation changes the path and gamma while retaining
      // intensity.
      if (!ou && shift_sd > 0) {
        ++acc.shift_attempts;
        if (iter <= warmup)
          ++acc.shift_warmup_attempts;
        else
          ++acc.shift_sampling_attempts;
        bool shift_moved = false;
        double delta = R::rnorm(0, current_shift_sd);
        auto candidate = p;
        candidate.x0 += delta;
        auto tc = th;
        tc.gamma -= th.sigma * delta;
        if (appendixzz::valid_cauchy_parameters(tc.gamma, tc.sigma)) {
          auto old = appendixzz::stats(p, events, th),
               nw = appendixzz::stats(candidate, events, tc);
          double lr = nw.ls - old.ls +
                      appendixzz::initial_log_density(candidate.x0, tc) -
                      appendixzz::initial_log_density(p.x0, th);
          if (std::log(R::runif(0, 1)) < lr) {
            p = candidate;
            th = tc;
            shift_moved = true;
            ++acc.shift_accepted;
          }
        }
        if (shift_moved) {
          if (iter <= warmup)
            ++acc.shift_warmup_accepted;
          else
            ++acc.shift_sampling_accepted;
        }
        if (iter <= parameter_adapt_until) {
          ++shift_adapt_n;
          double eta = std::pow(shift_adapt_n + 10.0, -.6);
          double log_sd = std::log(current_shift_sd) +
                          eta * ((shift_moved ? 1. : 0.) - .44);
          if (log_sd < std::log(1e-6) || log_sd > std::log(1e3))
            ++shift_scale_bound_hits;
          current_shift_sd = std::exp(
              std::max(std::log(1e-6), std::min(std::log(1e3), log_sd)));
        }
      }
      // Global acceptance feedback and covariance shape learn only in warmup.
      if (!ou && iter <= parameter_adapt_until) {
        ++adapt_n;
        double gain = std::min(.01, 1 / std::sqrt(double(adapt_n)));
        double increment = gain * ((parameter_moved ? 1. : 0.) - .44);
        if (log_scale + increment < -20. || log_scale + increment > 20.)
          ++joint_scale_bound_hits;
        double next_log_scale =
            std::max(-20., std::min(20., log_scale + increment));
        double stretch = std::exp((next_log_scale - log_scale) / 2);
        l00 *= stretch;
        l10 *= stretch;
        l11 *= stretch;
        log_scale = next_log_scale;
        double d0 = th.gamma - mean0, d1 = th.sigma - mean1;
        mean0 += d0 / adapt_n;
        mean1 += d1 / adapt_n;
        m00 += d0 * (th.gamma - mean0);
        m01 += d0 * (th.sigma - mean1);
        m11 += d1 * (th.sigma - mean1);
        if (adapt_n >= 100 && adapt_n % 50 == 0) {
          double scale = std::exp(log_scale) * 2.38 * 2.38 / 2;
          l00 = std::sqrt(scale * (m00 / (adapt_n - 1) + 1e-6));
          l10 = scale * m01 / (adapt_n - 1) / l00;
          l11 = std::sqrt(
              std::max(1e-8, scale * (m11 / (adapt_n - 1) + 1e-6) - l10 * l10));
        }
      }
    }
    if (iter > warmup && (iter - warmup) % thin == 0) {
      saved_iterations[row] = iter;
      saved_is_warmup[row] = iter <= warmup;
      draws(row, 0) = ou ? th.mu : th.gamma;
      draws(row, 1) = ou ? th.rho : th.sigma;
      switch_count[row] = p.switches.size();
      ++row;
    }
    if (iter > warmup && (iter - warmup) % intensity_interval == 0) {
      auto s = appendixzz::states_at(p, gt);
      double offset = ou ? 0 : th.gamma;
      for (int j = 0; j < grid.size(); ++j) {
        latent(curve, j) = s[j].x;
        intensity(curve, j) = std::exp(offset + th.sigma * s[j].x);
      }
      intensity_iterations[curve++] = iter;
    }
    if (iter == parameter_adapt_until) {
      frozen_mu_sd = mu_sd;
      frozen_shift_sd = current_shift_sd;
      frozen_l00 = ou ? mu_sd : l00;
      frozen_l10 = l10;
      frozen_l11 = l11;
    }
    if (iter % 1000 == 0) checkUserInterrupt();
  }
  colnames(draws) = ou ? CharacterVector::create("mu", "rho")
                       : CharacterVector::create("gamma", "sigma");
  List counters = List::create(
      _["attempts"] = acc.attempts, _["accepted"] = acc.accepted,
      _["changed"] = acc.changed, _["ballistic"] = acc.ballistic,
      _["shift_attempts"] = acc.shift_attempts,
      _["shift_accepted"] = acc.shift_accepted,
      _["parameter_attempts"] = acc.parameter_attempts,
      _["parameter_accepted"] = acc.parameter_accepted,
      _["mu_attempts"] = acc.mu_attempts, _["mu_accepted"] = acc.mu_accepted,
      _["mu_warmup_attempts"] = acc.mu_warmup_attempts,
      _["mu_warmup_accepted"] = acc.mu_warmup_accepted,
      _["mu_sampling_attempts"] = acc.mu_sampling_attempts,
      _["mu_sampling_accepted"] = acc.mu_sampling_accepted,
      _["rho_gibbs_draws"] = acc.rho_gibbs_draws,
      _["parameter_warmup_attempts"] = acc.parameter_warmup_attempts,
      _["parameter_warmup_accepted"] = acc.parameter_warmup_accepted,
      _["parameter_sampling_attempts"] = acc.parameter_sampling_attempts,
      _["parameter_sampling_accepted"] = acc.parameter_sampling_accepted,
      _["shift_warmup_attempts"] = acc.shift_warmup_attempts,
      _["shift_warmup_accepted"] = acc.shift_warmup_accepted,
      _["shift_sampling_attempts"] = acc.shift_sampling_attempts,
      _["shift_sampling_accepted"] = acc.shift_sampling_accepted);
  List adaptation = List::create(
      _["adapt_n"] = adapt_n, _["mu_adapt_n"] = mu_adapt_n, _["mean0"] = mean0,
      _["mean1"] = mean1, _["m00"] = m00, _["m01"] = m01, _["m11"] = m11,
      _["mu_sd"] = mu_sd, _["l00"] = l00, _["l10"] = l10, _["l11"] = l11,
      _["frozen_mu_sd"] = frozen_mu_sd, _["frozen_l00"] = frozen_l00,
      _["frozen_l10"] = frozen_l10, _["frozen_l11"] = frozen_l11);
  adaptation["log_scale"] = log_scale;
  adaptation["shift_adapt_n"] = shift_adapt_n;
  adaptation["shift_sd"] = current_shift_sd;
  adaptation["frozen_shift_sd"] = frozen_shift_sd;
  adaptation["mu_scale_bound_hits"] = mu_scale_bound_hits;
  adaptation["joint_scale_bound_hits"] = joint_scale_bound_hits;
  adaptation["shift_scale_bound_hits"] = shift_scale_bound_hits;
  adaptation["parameter_target"] = .44;
  adaptation["translation_target"] = .44;
  List cp = List::create(
      _["version"] = 1, _["ou"] = ou, _["iteration"] = end_iteration,
      _["path"] = appendixzz::to_list(p),
      _["theta"] = appendixzz::theta_out(th), _["adaptation"] = adaptation,
      _["counters"] = counters,
      _["adaptation_frozen"] = end_iteration >= parameter_adapt_until);
  cp["parameter_adapt_until"] = parameter_adapt_until;
  cp["save_warmup"] = false;
  NumericMatrix proposal_covariance(2, 2);
  proposal_covariance(0, 0) = ou ? mu_sd * mu_sd : l00 * l00;
  proposal_covariance(0, 1) = proposal_covariance(1, 0) =
      ou ? NA_REAL : l00 * l10;
  proposal_covariance(1, 1) = ou ? NA_REAL : l10 * l10 + l11 * l11;
  NumericVector final_sd = NumericVector::create(
      ou ? mu_sd : l00, ou ? NA_REAL : std::sqrt(l10 * l10 + l11 * l11));
  final_sd.names() = ou ? CharacterVector::create("mu", "rho")
                        : CharacterVector::create("gamma", "sigma");
  List diagnostics = clone(counters);
  CharacterVector parameter_names =
      ou ? CharacterVector::create("mu", "rho")
         : CharacterVector::create("gamma", "sigma");
  NumericVector parameter_accepted_by_parameter =
      NumericVector::create(ou ? acc.mu_accepted : acc.parameter_accepted,
                            ou ? NA_REAL : acc.parameter_accepted);
  NumericVector parameter_attempts_by_parameter =
      NumericVector::create(ou ? acc.mu_attempts : acc.parameter_attempts,
                            ou ? NA_REAL : acc.parameter_attempts);
  NumericVector warmup_parameter_accepted_by_parameter = NumericVector::create(
      ou ? acc.mu_warmup_accepted : acc.parameter_warmup_accepted,
      ou ? NA_REAL : acc.parameter_warmup_accepted);
  NumericVector sampling_parameter_accepted_by_parameter =
      NumericVector::create(
          ou ? acc.mu_sampling_accepted : acc.parameter_sampling_accepted,
          ou ? NA_REAL : acc.parameter_sampling_accepted);
  parameter_accepted_by_parameter.names() =
      parameter_attempts_by_parameter.names() =
          warmup_parameter_accepted_by_parameter.names() =
              sampling_parameter_accepted_by_parameter.names() =
                  parameter_names;
  diagnostics["parameter_accepted_by_parameter"] =
      parameter_accepted_by_parameter;
  diagnostics["parameter_attempts_by_parameter"] =
      parameter_attempts_by_parameter;
  diagnostics["parameter_warmup_accepted_by_parameter"] =
      warmup_parameter_accepted_by_parameter;
  diagnostics["parameter_sampling_accepted_by_parameter"] =
      sampling_parameter_accepted_by_parameter;

  diagnostics["iterations"] = end_iteration;
  diagnostics["saved_draws"] = std::max(0, end_iteration - warmup) / thin;
  diagnostics["saved_warmup_draws"] = 0;
  diagnostics["recorded_draws"] = recorded_before(end_iteration, thin);
  return List::create(
      _["draws"] = draws, _["intensity_draws"] = intensity,
      _["switch_count"] = switch_count, _["latent_draws"] = latent,
      _["saved_iterations"] = saved_iterations,
      _["intensity_iterations"] = intensity_iterations,
      _["saved_is_warmup"] = saved_is_warmup, _["checkpoint"] = cp,
      _["diagnostics"] = diagnostics, _["acceptance"] = counters,
      _["final_path"] = appendixzz::to_list(p),
      _["final_theta"] = appendixzz::theta_out(th),
      _["final_proposal_sd"] = final_sd,
      _["proposal_covariance"] = proposal_covariance,
      _["proposal_correlation"] =
          ou ? NA_REAL : l10 / std::sqrt(l10 * l10 + l11 * l11),
      _["final_mu_proposal_sd"] = mu_sd,
      _["final_shift_proposal_sd"] = current_shift_sd,
      _["parameter_target"] = .44, _["translation_target"] = .44,
      _["final_proposal_cholesky"] =
          NumericVector::create(ou ? mu_sd : l00, l10, l11));
}

// Legacy one-shot API delegates to exactly the same chunk engine. Its explicit
// seed is retained for compatibility; zigzag_chunk() never calls this wrapper.

// [[Rcpp::export]]
IntegerVector ValidateGroupedCounts(double A, int b, int draws) {
  if (!std::isfinite(A) || A <= 0 || (b != 0 && b != 1) || draws < 1)
    stop("Invalid grouped count validation arguments.");
  IntegerVector values(draws);
  for (int i = 0; i < draws; ++i) {
    values[i] = appendixzz::grouped_poisson_count(A, b);
  }
  return values;
}
