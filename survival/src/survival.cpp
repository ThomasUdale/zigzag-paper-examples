// Gaussian-invariant Zig-Zag survival model with exact path likelihoods.
// Fixed final-paper kernel: two local path partitions and basic parameter
// updates.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;
// [[Rcpp::plugins(cpp11)]]

namespace survival {
struct Path {
  double x0, T;
  int v0;
  std::vector<double> switches;
};
struct State {
  double x;
  int v;
};
struct Theta {
  double mu, rho, gamma;
};
struct Data {
  std::vector<double> exits, failures;
  double T;
};
struct Stats {
  double A = 0, logE = R_NegInf, event_sum = 0, ls = 0, ll = 0;
  int K = 0;
  std::vector<double> a;
};
struct Acc {
  double attempts = 0, accepted = 0, changed = 0, mu_n = 0, mu_yes = 0,
         parameter_n = 0;
};
double positive(double x) { return std::max(x, 0.0); }
Theta theta(NumericVector z) {
  if (z.size() != 3 || !R_finite(z[0]) || !R_finite(z[1]) || !R_finite(z[2]) ||
      z[1] <= 0 || z[2] <= 0)
    stop(
        "Invalid parameter vector; use c(mu, rho, gamma) with rho,gamma "
        "positive.");
  return Theta{z[0], z[1], z[2]};
}
NumericVector theta_out(const Theta& th) {
  return NumericVector::create(_["mu"] = th.mu, _["rho"] = th.rho,
                               _["gamma"] = th.gamma);
}
void validate_path(const Path& p) {
  if (!R_finite(p.x0) || !R_finite(p.T) || p.T <= 0 ||
      (p.v0 != 1 && p.v0 != -1))
    stop("Invalid path initial state or horizon.");
  double old = 0;
  for (double u : p.switches) {
    if (!R_finite(u) || u <= old || u >= p.T)
      stop("Switches must be strictly increasing inside (0,T).");
    old = u;
  }
}
Path from_list(List p) {
  Path out{as<double>(p["x0"]), as<double>(p["T"]), as<int>(p["v0"]),
           as<std::vector<double>>(p["switches"])};
  validate_path(out);
  return out;
}
List to_list(const Path& p) {
  return List::create(_["x0"] = p.x0, _["v0"] = p.v0, _["T"] = p.T,
                      _["switches"] = p.switches);
}
Data data(NumericVector y, IntegerVector delta, double T) {
  if (y.size() != delta.size() || y.size() < 1 || !R_finite(T) || T <= 0)
    stop("Invalid survival observations or horizon.");
  Data out{{}, {}, T};
  out.exits.reserve(y.size());
  for (int i = 0; i < y.size(); ++i) {
    if (!R_finite(y[i]) || y[i] < 0 || y[i] > T ||
        (delta[i] != 0 && delta[i] != 1))
      stop(
          "Observed times must lie in [0,T] and event indicators must be 0 or "
          "1.");
    out.exits.push_back(y[i]);
    if (delta[i]) out.failures.push_back(y[i]);
  }
  std::sort(out.exits.begin(), out.exits.end());
  std::sort(out.failures.begin(), out.failures.end());
  return out;
}
void validate_grid(const std::vector<double>& times, double T) {
  double previous = -1;
  for (double t : times) {
    if (!R_finite(t) || t < 0 || t > T || t < previous)
      stop("Evaluation times must be sorted and lie in [0,T].");
    previous = t;
  }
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
Path forward_telegraph(State start, double T, double q) {
  Path p{start.x, T, start.v, {}};
  int n = R::rpois(q * T);
  for (int i = 0; i < n; ++i) p.switches.push_back(R::runif(0, T));
  std::sort(p.switches.begin(), p.switches.end());
  return p;
}
Path backward_telegraph(State end, double T, double q) {
  Path backwards = forward_telegraph(State{end.x, -end.v}, T, q);
  State start = at(backwards, T);
  Path p{start.x, T, -start.v, {}};
  for (auto it = backwards.switches.rbegin(); it != backwards.switches.rend();
       ++it)
    p.switches.push_back(T - *it);
  return p;
}
// Exact Bessel count law via product-of-Poisson rejection. Dirichlet
// directional occupation times then give the bridge without a time mesh.
Path telegraph_bridge(State start, State end, double T, double q) {
  if (!R_finite(T) || T <= 0 || !R_finite(q) || q <= 0 ||
      (start.v != 1 && start.v != -1) || (end.v != 1 && end.v != -1))
    stop("Invalid bridge inputs.");
  double C = (T + start.v * (end.x - start.x)) / 2, D = T - C;
  double tol = 64 * std::numeric_limits<double>::epsilon() *
               (1 + T + std::abs(start.x) + std::abs(end.x));
  if (C < -tol || D < -tol) stop("Unreachable bridge endpoint.");
  if (std::abs(D) <= tol && end.v == start.v)
    return Path{start.x, T, start.v, {}};
  if (C <= 0 || D <= 0) stop("Incompatible ballistic bridge endpoint.");
  int shift = start.v == end.v ? 1 : 0;
  double z = q * std::sqrt(C * D);
  int mode = std::max(shift, static_cast<int>(std::floor(z)));
  double logmax = R::dpois(mode, z, true);
  int k;
  do {
    k = R::rpois(z);
  } while (std::log(R::runif(0, 1)) > R::dpois(k + shift, z, true) - logmax);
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
double coefficient(double x, int v, const Theta& th) {
  return positive(v * (x - th.mu));
}
double integrated_a(double x, int v, double d, const Theta& th) {
  double z = v * (x - th.mu), a = positive(z), b = positive(z + d);
  return .5 * (b * b - a * a);
}
double initial_log(double x, const Theta& th) {
  const double pi = 3.14159265358979323846;
  return .5 * (std::log(th.rho) - std::log(2 * pi)) -
         .5 * th.rho * (x - th.mu) * (x - th.mu);
}
double draw_initial(const Theta& th) {
  return R::rnorm(th.mu, 1 / std::sqrt(th.rho));
}
double logadd(double a, double b) {
  if (a == R_NegInf) return b;
  if (b == R_NegInf) return a;
  if (a == R_PosInf || b == R_PosInf) return R_PosInf;
  return std::max(a, b) + std::log1p(std::exp(-std::abs(a - b)));
}
double log_segment_exposure(double x, int v, double d) {
  if (d <= 0) return R_NegInf;
  double q = v * d, factor;
  if (std::abs(q) < 1e-7)
    factor = std::log1p(q / 2 + q * q / 6 + q * q * q / 24);
  else if (q > 50)
    factor = q + std::log1p(-std::exp(-q)) - std::log(q);
  else if (q < -50)
    factor = std::log1p(-std::exp(q)) - std::log(-q);
  else
    factor = std::log(std::expm1(q) / q);
  return x + std::log(d) + factor;
}
// A local path is evaluated against the GLOBAL risk set. Its time offset is
// essential: subjects whose exits follow the local block still contribute.
Stats path_stats(const Path& p, const Data& obs, const Theta& th,
                 double offset = 0, bool likelihood = true) {
  Stats s;
  s.K = p.switches.size();
  double left = 0, x = p.x0;
  int v = p.v0;
  size_t exit = std::upper_bound(obs.exits.begin(), obs.exits.end(), offset) -
                obs.exits.begin();
  size_t event =
      std::lower_bound(obs.failures.begin(), obs.failures.end(), offset) -
      obs.failures.begin();
  for (size_t j = 0; j <= p.switches.size(); ++j) {
    double right = j < p.switches.size() ? p.switches[j] : p.T,
           d = right - left;
    s.A += integrated_a(x, v, d, th);
    if (likelihood) {
      // Traverse absolute exit times. Subtracting an offset and adding it
      // back can round below an exit, leaving a relative-time loop stuck.
      double segment_left = offset + left, segment_right = offset + right,
             piece = segment_left;
      while (piece < segment_right) {
        // Exits at a left endpoint have zero subsequent exposure.
        while (exit < obs.exits.size() && obs.exits[exit] <= piece) ++exit;
        double next = exit < obs.exits.size()
                          ? std::min(segment_right, obs.exits[exit])
                          : segment_right;
        if (next > piece && exit < obs.exits.size())
          s.logE = logadd(
              s.logE, std::log(static_cast<double>(obs.exits.size() - exit)) +
                          log_segment_exposure(x + v * (piece - segment_left),
                                               v, next - piece));
        piece = next;
      }
      bool last_global = j == p.switches.size() && offset + p.T >= obs.T;
      while (event < obs.failures.size() &&
             (obs.failures[event] < offset + right ||
              (last_global && obs.failures[event] <= offset + right))) {
        s.event_sum += x + v * (obs.failures[event] - offset - left);
        ++event;
      }
    }
    x += v * d;
    if (j < p.switches.size()) {
      double a = coefficient(x, v, th);
      s.a.push_back(a);
      s.ls += std::log(th.gamma + th.rho * a);
      v = -v;
    }
    left = right;
  }
  s.ls -= th.gamma * p.T + th.rho * s.A;
  if (likelihood) s.ll = s.event_sum - std::exp(s.logE);
  return s;
}
Path simulate_path(double T, const Theta& th, State start) {
  if (!R_finite(T) || T <= 0) stop("T must be finite and positive.");
  Path p{start.x, T, start.v, {}};
  double x = start.x, t = 0;
  int v = start.v;
  while (t < T) {
    double z = v * (x - th.mu), zr = positive(z);
    double restore = std::sqrt(zr * zr + 2 * R::rexp(1) / th.rho) - z;
    double dt = std::min(R::rexp(1 / th.gamma), restore);
    if (t + dt >= T) break;
    if (dt <= 0 || !R_finite(dt)) stop("Invalid exact switch time.");
    t += dt;
    x += v * dt;
    v = -v;
    p.switches.push_back(t);
  }
  return p;
}
bool changed(const Path& a, const Path& b) {
  if (a.v0 != b.v0 || std::abs(a.x0 - b.x0) > 1e-9 ||
      a.switches.size() != b.switches.size())
    return true;
  for (size_t i = 0; i < a.switches.size(); ++i)
    if (std::abs(a.switches[i] - b.switches[i]) > 1e-9) return true;
  return false;
}
double weight(const Path& p, const Data& obs, const Theta& th, double offset,
              double q, bool initial) {
  auto s = path_stats(p, obs, th, offset);
  return s.ls + s.ll - s.K * std::log(q) +
         (initial ? initial_log(p.x0, th) : 0);
}
void sweep(Path& p, const Data& obs, const Theta& th, double spacing,
           int parity, Acc& acc) {
  const double pi = 3.14159265358979323846;
  int intervals = std::max(2, static_cast<int>(std::round(p.T / spacing)));
  double step = p.T / intervals, q = th.gamma + std::sqrt(th.rho / (2 * pi));
  std::vector<double> anchors;
  for (int j = parity; j <= intervals; j += 2) anchors.push_back(j * step);
  std::vector<double> cuts = anchors;
  if (cuts.front() > 0) cuts.insert(cuts.begin(), 0);
  if (cuts.back() < p.T) cuts.push_back(p.T);
  auto boundary = states_at(p, cuts);
  Path output{p.x0, p.T, p.v0, {}};
  for (size_t k = 0; k + 1 < cuts.size(); ++k) {
    double left = cuts[k], right = cuts[k + 1], d = right - left;
    bool initial = k == 0 && anchors.front() > 0,
         terminal = k + 2 == cuts.size() && anchors.back() < p.T;
    Path current{boundary[k].x, d, boundary[k].v, {}};
    auto sw0 = std::upper_bound(p.switches.begin(), p.switches.end(), left),
         sw1 = std::lower_bound(p.switches.begin(), p.switches.end(), right);
    for (auto it = sw0; it != sw1; ++it) current.switches.push_back(*it - left);
    double old = weight(current, obs, th, left, q, initial);
    {
      Path candidate =
          initial
              ? backward_telegraph(boundary[k + 1], d, q)
              : (terminal
                     ? forward_telegraph(boundary[k], d, q)
                     : telegraph_bridge(boundary[k], boundary[k + 1], d, q));
      double nw = weight(candidate, obs, th, left, q, initial);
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
void gibbs(Theta& th, const Path& p, const Stats& s) {
  int restoring = 0;
  for (double a : s.a)
    if (R::runif(0, 1) < th.rho * a / (th.gamma + th.rho * a)) ++restoring;
  double deviation = p.x0 - th.mu;
  th.rho = R::rgamma(2. + restoring + .5,
                     1. / (2. + s.A + .5 * deviation * deviation));
  th.gamma = R::rgamma(2. + s.K - restoring, 1. / (2. + p.T));
}
// Real-data model: mu ~ Normal(-1, 2^2), with time measured in 100 days.
double mu_prior(double mu) { return -.5 * (mu + 1) * (mu + 1) / 4; }
List counters(const Acc& a) {
  return List::create(_["path_n"] = a.attempts, _["path_yes"] = a.accepted,
                      _["path_changed"] = a.changed, _["mu_n"] = a.mu_n,
                      _["mu_yes"] = a.mu_yes, _["parameter_n"] = a.parameter_n);
}
Acc read_acc(List a) {
  Acc z;
  z.attempts = as<double>(a["path_n"]);
  z.accepted = as<double>(a["path_yes"]);
  z.changed = as<double>(a["path_changed"]);
  z.mu_n = as<double>(a["mu_n"]);
  z.mu_yes = as<double>(a["mu_yes"]);
  z.parameter_n = as<double>(a["parameter_n"]);
  return z;
}
}  // namespace survival

// [[Rcpp::export]]
List SampleSurvivalChunk(NumericVector y, IntegerVector delta,
                         NumericVector parameters, NumericVector grid,
                         int steps, Nullable<List> checkpoint = R_NilValue) {
  const double T = 17.99;
  const int warmup = 10000, thin = 1, intensity_thin = 50, initial_M = 36;
  using namespace survival;
  auto th = theta(parameters);
  auto obs = data(y, delta, T);
  auto gt = as<std::vector<double>>(grid);
  validate_grid(gt, T);
  Path p;
  Acc acc;
  int begin = 0, adapt_n = 0, M = initial_M;
  double mu_sd = .35;
  double M_batch_n = 0, M_batch_yes = 0;
  const std::string engine = "survival_paper_core_v2";
  if (checkpoint.isNotNull()) {
    List cp(checkpoint);
    if (as<std::string>(cp["engine"]) != engine ||
        as<int>(cp["warmup"]) != warmup ||
        as<int>(cp["initial_M"]) != initial_M)
      stop("Incompatible checkpoint kernel/configuration");
    M = as<int>(cp["M"]);
    M_batch_n = as<double>(cp["M_batch_n"]);
    M_batch_yes = as<double>(cp["M_batch_yes"]);
    begin = as<int>(cp["iteration"]);
    p = from_list(as<List>(cp["path"]));
    th = theta(as<NumericVector>(cp["theta"]));
    acc = read_acc(as<List>(cp["counters"]));
    mu_sd = as<double>(cp["mu_sd"]);
    adapt_n = as<int>(cp["adapt_n"]);
  } else
    p = simulate_path(T, th, {draw_initial(th), R::runif(0, 1) < .5 ? -1 : 1});
  if (steps < 1 || p.T != T || begin < 0 || M < 2 || begin + steps > 30000)
    stop("Invalid chunk configuration.");
  int end = begin + steps;
  int ns =
      std::max(0, end - warmup) / thin - std::max(0, begin - warmup) / thin;
  int ni = std::max(0, end - warmup) / intensity_thin -
           std::max(0, begin - warmup) / intensity_thin;
  NumericMatrix draws(ns, 3), intensity(ni, grid.size()),
      cumulative(ni, grid.size());
  IntegerVector counts(ns), iters(ns), iiters(ni);
  int row = 0, ir = 0;
  for (int iter = begin + 1; iter <= end; ++iter) {
    double prev_n = acc.attempts, prev_yes = acc.accepted;
    sweep(p, obs, th, T / M, 0, acc);
    sweep(p, obs, th, T / M, 1, acc);
    if (iter > 2000 && iter <= std::min(8000, warmup)) {
      M_batch_n += acc.attempts - prev_n;
      M_batch_yes += acc.accepted - prev_yes;
      if (iter % 25 == 0) {
        double rate = M_batch_yes / M_batch_n;
        if (rate > .46)
          M = std::max(2, M - 1);
        else if (rate < .42)
          M = std::min(512, M + 1);
        M_batch_n = 0;
        M_batch_yes = 0;
      }
    }
    {
      ++acc.parameter_n;
      auto s = path_stats(p, obs, th, 0, false);
      auto ct = th;
      ct.mu += R::rnorm(0, mu_sd);
      auto cs = path_stats(p, obs, ct, 0, false);
      bool yes = std::log(R::runif(0, 1)) <
                 cs.ls - s.ls + initial_log(p.x0, ct) - initial_log(p.x0, th) +
                     mu_prior(ct.mu) - mu_prior(th.mu);
      ++acc.mu_n;
      if (yes) {
        th = ct;
        ++acc.mu_yes;
      }
      if (iter <= warmup) {
        ++adapt_n;
        double eta = std::pow(adapt_n + 10., -.6);
        mu_sd = std::exp(std::max(
            -12.,
            std::min(5., std::log(mu_sd) + eta * ((yes ? 1. : 0.) - .44))));
      }
      s = path_stats(p, obs, th, 0, false);
      gibbs(th, p, s);
    }
    if (iter > warmup && (iter - warmup) % thin == 0) {
      draws(row, 0) = th.mu;
      draws(row, 1) = th.rho;
      draws(row, 2) = th.gamma;
      counts[row] = p.switches.size();
      iters[row] = iter;
      ++row;
    }
    if (iter > warmup && (iter - warmup) % intensity_thin == 0) {
      auto ss = states_at(p, gt);
      for (int j = 0; j < grid.size(); ++j)
        intensity(ir, j) = std::exp(ss[j].x);
      // Exact cumulative survival hazard at display times; the grid never
      // enters the likelihood and no quadrature approximation is used here.
      double left = 0, x = p.x0, G = 0;
      int v = p.v0;
      size_t k = 0;
      for (int j = 0; j < grid.size(); ++j) {
        double t = grid[j];
        while (k < p.switches.size() && p.switches[k] <= t) {
          double d = p.switches[k] - left;
          G += std::exp(log_segment_exposure(x, v, d));
          x += v * d;
          left = p.switches[k++];
          v = -v;
        }
        double d = t - left;
        G += std::exp(log_segment_exposure(x, v, d));
        x += v * d;
        left = t;
        cumulative(ir, j) = G;
      }
      iiters[ir] = iter;
      ++ir;
    }
    if (iter % 1000 == 0) checkUserInterrupt();
  }
  colnames(draws) = CharacterVector::create("mu", "rho", "gamma");
  auto cp = List::create(
      _["iteration"] = end, _["path"] = to_list(p), _["theta"] = theta_out(th),
      _["counters"] = counters(acc), _["mu_sd"] = mu_sd, _["adapt_n"] = adapt_n,
      _["adaptation_frozen"] = end >= warmup, _["engine"] = engine,
      _["warmup"] = warmup, _["M"] = M, _["initial_M"] = initial_M,
      _["M_batch_n"] = M_batch_n, _["M_batch_yes"] = M_batch_yes);
  return List::create(_["draws"] = draws, _["intensity_draws"] = intensity,
                      _["cumulative_draws"] = cumulative,
                      _["switch_count"] = counts, _["saved_iterations"] = iters,
                      _["intensity_iterations"] = iiters, _["checkpoint"] = cp);
}
// Evaluate exact exposure for the numerical regression tests.
// [[Rcpp::export]]
List EvaluateSurvivalExposure(List path, NumericVector y, IntegerVector delta,
                              NumericVector parameters, double offset,
                              double horizon) {
  using namespace survival;
  auto p = from_list(path);
  auto th = theta(parameters);
  auto obs = data(y, delta, horizon);
  if (offset < 0 || offset + p.T > horizon + 1e-12)
    stop("Invalid local path offset");
  auto s = path_stats(p, obs, th, offset);
  return List::create(_["log.likelihood"] = s.ll, _["log.exposure"] = s.logE,
                      _["event.sum"] = s.event_sum);
}
