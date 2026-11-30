// Five independent exponential-power log-variance paths and four stocks.
// Shape p = 3/2 is fixed; sigma = rho^(-1/2) is the invariant scale.
// Only the local bridge and random-walk moves used in the paper are present.
// Observation likelihoods and exp(path) integrals stay in compiled hot loops.
#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;
// [[Rcpp::plugins(cpp11)]]
namespace stocks {
struct Path {
  double x0, T;
  int v0;
  std::vector<double> switches;
  double speed;
  Path(double x = 0, double horizon = 0, int v = 1,
       std::vector<double> events = {}, double c = 10)
      : x0(x), T(horizon), v0(v), switches(events), speed(c) {}
};
struct State {
  double x;
  int v;
};
struct Theta {
  double mu, rho, gamma;
};
struct Data {
  std::vector<double> times, y;
  double T, asset_drift;
};
struct Contribution {
  int first;
  std::vector<double> values;
};
const double POWER = 1.5;
const char* MODEL_ID = "stocks-exponential-power-p1.5-v1";
const double LOG_NORMALIZER = std::log(POWER / 2.) - std::lgamma(1. / POWER);
const double MEAN_RATE_FACTOR = POWER / (2. * std::tgamma(1. / POWER));
Theta theta(NumericVector z) {
  if (z.size() != 3 || !R_finite(z[0]) || !R_finite(z[1]) || !R_finite(z[2]) ||
      z[1] <= 0 || z[2] <= 0)
    stop("Parameters must be c(mu,rho,gamma), with positive rho and gamma.");
  return Theta{z[0], z[1], z[2]};
}
double checked_speed(double c) {
  if (!R_finite(c) || c <= 0) stop("Speed must be finite and positive.");
  return c;
}
void validate_path(const Path& p) {
  checked_speed(p.speed);
  if (!R_finite(p.x0) || !R_finite(p.T) || p.T <= 0 ||
      (p.v0 != 1 && p.v0 != -1))
    stop("Invalid path.");
  double old = 0;
  for (double t : p.switches) {
    if (!R_finite(t) || t <= old || t >= p.T)
      stop("Invalid ordered switching times.");
    old = t;
  }
}
Path from_list(List p) {
  Path z{as<double>(p["x0"]), as<double>(p["T"]), as<int>(p["v0"]),
         as<std::vector<double>>(p["switches"]),
         p.containsElementNamed("speed") ? as<double>(p["speed"]) : 1.};
  validate_path(z);
  return z;
}
List to_list(const Path& p) {
  return List::create(_["x0"] = p.x0, _["v0"] = p.v0, _["T"] = p.T,
                      _["switches"] = p.switches, _["speed"] = p.speed);
}
void validate_grid(const std::vector<double>& z, double T) {
  double old = -1;
  for (double t : z) {
    if (!R_finite(t) || t < 0 || t > T || t < old)
      stop("Times must be sorted in [0,T].");
    old = t;
  }
}
Data data(NumericVector y, NumericVector times, double asset_drift) {
  if (times.size() != y.size() + 1 || y.size() < 1 || times[0] != 0 ||
      !R_finite(asset_drift))
    stop(
        "Require n returns, n+1 increasing endpoints starting at 0, and finite "
        "asset_drift.");
  double old = -1;
  for (double t : times) {
    if (!R_finite(t) || t <= old)
      stop("Observation endpoints must strictly increase.");
    old = t;
  }
  for (double z : y)
    if (!R_finite(z)) stop("Returns must be finite.");
  return Data{as<std::vector<double>>(times), as<std::vector<double>>(y),
              times[times.size() - 1], asset_drift};
}
State at(const Path& p, double t) {
  State z{p.x0, p.v0};
  double old = 0;
  for (double s : p.switches) {
    if (s > t) break;
    z.x += p.speed * z.v * (s - old);
    z.v = -z.v;
    old = s;
  }
  z.x += p.speed * z.v * (t - old);
  return z;
}
bool flip_at(const Path& p, double t) {
  return std::binary_search(p.switches.begin(), p.switches.end(), t);
}
State before_at(const Path& p, double t) {
  State z = at(p, t);
  if (flip_at(p, t)) z.v = -z.v;
  return z;
}
std::vector<State> states_at(const Path& p, const std::vector<double>& times) {
  std::vector<State> out;
  State z{p.x0, p.v0};
  double old = 0;
  size_t k = 0;
  for (double t : times) {
    while (k < p.switches.size() && p.switches[k] <= t) {
      z.x += p.speed * z.v * (p.switches[k] - old);
      old = p.switches[k++];
      z.v = -z.v;
    }
    out.push_back(State{z.x + p.speed * z.v * (t - old), z.v});
  }
  return out;
}
Contribution contribution(const Path& p, const Data& obs, double offset) {
  int n = obs.y.size();
  int first = std::max(
      0, int(std::upper_bound(obs.times.begin(), obs.times.end(), offset) -
             obs.times.begin()) -
             1);
  int last = std::min(
      n - 1,
      int(std::lower_bound(obs.times.begin(), obs.times.end(), offset + p.T) -
          obs.times.begin()) -
          1);
  if (first > last) return Contribution{first, {}};
  Contribution out{first, std::vector<double>(last - first + 1, 0)};
  double left = 0, x = p.x0;
  int v = p.v0, i = first;
  for (size_t k = 0; k <= p.switches.size(); ++k) {
    double right = k < p.switches.size() ? p.switches[k] : p.T;
    double a = offset + left, b = offset + right;
    while (i <= last && obs.times[i + 1] <= a) ++i;
    while (i <= last && a < b) {
      double end = std::min(b, obs.times[i + 1]);
      if (end > a) {
        double d = end - a, xx = x + p.speed * v * (a - offset - left);
        out.values[i - first] +=
            std::exp(xx) * std::expm1(p.speed * v * d) / (p.speed * v);
      }
      a = end;
      if (a >= obs.times[i + 1]) ++i;
    }
    x += p.speed * v * (right - left);
    left = right;
    v = -v;
  }
  return out;
}
std::vector<double> integrals(const Path& p, const Data& obs) {
  if (p.T != obs.T) stop("Full path and data horizons differ.");
  return contribution(p, obs, 0).values;
}
double replaced_integral(double whole, double old, double nw) {
  long double rest = (long double)whole - (long double)old;
  double tol = 1e-11 * (std::abs(whole) + std::abs(old));
  if (rest < 0 && rest >= -tol) rest = 0;
  return (double)(rest + (long double)nw);
}
Path forward_telegraph(State start, double T, double q, double speed = 1) {
  Path p{start.x, T, start.v, {}, speed};
  int n = R::rpois(q * T);
  for (int i = 0; i < n; ++i) p.switches.push_back(R::runif(0, T));
  std::sort(p.switches.begin(), p.switches.end());
  return p;
}
Path backward_telegraph(State end, double T, double q, double speed = 1) {
  Path b = forward_telegraph(State{end.x, -end.v}, T, q, speed);
  State z = at(b, T);
  Path p{z.x, T, -z.v, {}, speed};
  for (auto it = b.switches.rbegin(); it != b.switches.rend(); ++it)
    p.switches.push_back(T - *it);
  return p;
}
Path telegraph_bridge(State start, State end, double T, double q,
                      double speed = 1) {
  checked_speed(speed);
  if (!R_finite(T) || T <= 0 || !R_finite(q) || q <= 0 ||
      (start.v != 1 && start.v != -1) || (end.v != 1 && end.v != -1))
    stop("Invalid bridge inputs.");
  double C = (T + start.v * (end.x - start.x) / speed) / 2, D = T - C;
  double tol = 64 * std::numeric_limits<double>::epsilon() *
               (1 + T + std::abs(start.x) / speed + std::abs(end.x) / speed);
  if (C < -tol || D < -tol) stop("Unreachable bridge endpoint.");
  if (std::abs(D) <= tol && end.v == start.v)
    return Path{start.x, T, start.v, {}, speed};
  if (C <= 0 || D <= 0) stop("Incompatible ballistic bridge endpoint.");
  int shift = start.v == end.v ? 1 : 0;
  double z = q * std::sqrt(C * D);
  int mode = std::max(shift, int(std::floor(z)));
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
  Path p{start.x, T, start.v, {}, speed};
  double t = 0;
  for (int j = 0; j < nK; ++j) {
    t += j % 2 == 0 ? c[j / 2] : d[j / 2];
    p.switches.push_back(t);
  }
  return p;
}
// Integrate the positive directional derivative of U(x)=|(x-mu)/sigma|^p.
// Only the part of a segment moving away from mu contributes.
double integrated_a(double x, int v, double d, const Theta& th,
                    double speed = 1) {
  long double z = (long double)v * ((long double)x - th.mu);
  long double advance = (long double)speed * d;
  long double scale = std::sqrt((long double)th.rho);
  if (z < 0) {
    long double b = std::max(0.L, z + advance) * scale;
    return (double)(b * std::sqrt(b));
  }
  long double a = z * scale, increment = advance * scale;
  long double b = a + increment;
  if (b == 0) return 0;
  // b^(3/2)-a^(3/2), factored to avoid cancellation on short segments.
  long double sa = std::sqrt(a), sb = std::sqrt(b);
  return (double)(increment * (b + sa * sb + a) / (sb + sa));
}
double power_canonical(double x, int v, const Theta& th, double speed = 1) {
  long double z = (long double)v * ((long double)x - th.mu);
  if (z <= 0) return 0;
  long double scale = std::sqrt((long double)th.rho);
  return (double)((long double)speed * POWER * scale * std::sqrt(z * scale));
}
double initial_log(double x, const Theta& th) {
  long double r = std::abs((long double)x - th.mu) *
                  std::sqrt((long double)th.rho);
  return (double)(LOG_NORMALIZER + .5L * std::log((long double)th.rho) -
                  r * std::sqrt(r));
}
double proposal_rate(const Theta& th, double speed) {
  return th.gamma + speed * MEAN_RATE_FACTOR * std::sqrt(th.rho);
}
Path subpath(const Path& p, double left, double right) {
  State z = at(p, left);
  Path out{z.x, right - left, z.v, {}, p.speed};
  auto a = std::upper_bound(p.switches.begin(), p.switches.end(), left),
       b = std::lower_bound(p.switches.begin(), p.switches.end(), right);
  for (auto it = a; it != b; ++it) out.switches.push_back(*it - left);
  return out;
}
bool changed(const Path& a, const Path& b) {
  if (a.v0 != b.v0 || a.x0 != b.x0 || a.switches.size() != b.switches.size())
    return true;
  for (size_t i = 0; i < a.switches.size(); ++i)
    if (a.switches[i] != b.switches[i]) return true;
  return false;
}

// A common variance G and four independent variances D give
// C_i = G_i b b' + diag(D_i), with mean return -diag(C_i)/2.
struct MData {
  Data base;
  NumericMatrix y;
  NumericVector times, grid, pm, ps;
  std::vector<double> yy;
  int n, d, k;
  double shape, rate, speed, gamma;
  mutable std::vector<long double> r, inv;
};
struct MState {
  std::vector<Path> p;
  std::vector<Theta> th;
  std::vector<std::vector<double>> I;
  std::vector<double> b;
  std::vector<long double> ll, logD;
  long double total = 0;
};
struct Counters {
  std::vector<double> path_n, path_yes, path_changed, mu_n, mu_yes, rho_n,
      rho_yes;
  double loading_n = 0, loading_yes = 0;
  Counters()
      : path_n(5),
        path_yes(5),
        path_changed(5),
        mu_n(5),
        mu_yes(5),
        rho_n(5),
        rho_yes(5) {}
};
struct Scales {
  std::vector<double> mu = std::vector<double>(5, .15);
  std::vector<double> log_rho = std::vector<double>(5, .05);
  double loading = .08;
};
MData mdata(NumericMatrix y, NumericVector times, NumericVector grid,
            NumericVector pm, NumericVector ps, double shape, double rate,
            double speed, double gamma) {
  int n = y.nrow(), d = y.ncol(), k = d + 1;
  if (n < 2 || d < 2 || pm.size() != k || ps.size() != k || !R_finite(shape) ||
      !R_finite(rate) || shape <= 0 || rate <= 0 || !R_finite(gamma) ||
      gamma <= 0)
    stop("Invalid multistock data or prior.");
  checked_speed(speed);
  NumericVector dummy(n);
  auto base = data(dummy, times, 0);
  validate_grid(as<std::vector<double>>(grid), base.T);
  std::vector<double> yy(n * d);
  for (int j = 0; j < d; ++j)
    for (int i = 0; i < n; ++i) {
      double z = y(i, j);
      if (!R_finite(z)) stop("Nonfinite return.");
      yy[i * d + j] = z;
    }
  for (int j = 0; j < k; ++j)
    if (!R_finite(pm[j]) || !R_finite(ps[j]) || ps[j] <= 0)
      stop("Invalid mean prior.");
  return MData{base,
               y,
               times,
               grid,
               pm,
               ps,
               yy,
               n,
               d,
               k,
               shape,
               rate,
               speed,
               gamma,
               std::vector<long double>(d),
               std::vector<long double>(d)};
}
std::vector<double> loading(NumericVector z, int d, bool normalize = false) {
  if (z.size() != d) stop("Loading vector has wrong dimension.");
  std::vector<double> b = as<std::vector<double>>(z);
  long double norm = 0;
  for (double x : b) {
    if (!R_finite(x)) stop("Nonfinite loading.");
    norm += (long double)x * x;
  }
  if (!(norm > 0) || (!normalize && std::abs(norm - 1) > 1e-8L))
    stop("Loading vector must have unit norm.");
  if (normalize) {
    double factor = 1 / std::sqrt(norm);
    for (double& x : b) x *= factor;
  }
  if (b[0] < 0)
    for (double& x : b) x = -x;
  if (b[0] == 0)
    stop("First loading must be nonzero for hemisphere convention.");
  return b;
}
long double interval_ll(const MData& d, int i,
                        const std::vector<std::vector<double>>& I,
                        const std::vector<double>& b, long double base_logD,
                        int changed = -1, double replacement = 0) {
  long double g = changed == 0 ? replacement : I[0][i];
  if (!(g > 0) || !std::isfinite(g))
    return -std::numeric_limits<long double>::infinity();
  long double tau = 0, s = 0, ld = base_logD;
  if (changed > 0) {
    if (!(replacement > 0))
      return -std::numeric_limits<long double>::infinity();
    ld += std::log((long double)replacement / I[changed][i]);
  }
  for (int j = 0; j < d.d; ++j) {
    long double D = changed == j + 1 ? replacement : I[j + 1][i];
    if (!(D > 0) || !std::isfinite(D))
      return -std::numeric_limits<long double>::infinity();
    d.inv[j] = 1 / D;
    d.r[j] = (long double)d.yy[i * d.d + j] + .5L * (b[j] * b[j] * g + D);
    tau += (long double)b[j] * b[j] * d.inv[j];
    s += (long double)b[j] * d.r[j] * d.inv[j];
  }
  long double denom = 1 / g + tau, beta = s / denom,
              quadratic = beta * beta / g;
  for (int j = 0; j < d.d; ++j) {
    long double residual = d.r[j] - b[j] * beta;
    quadratic += residual * residual * d.inv[j];
  }
  ld += std::log1p(g * tau);
  long double value = -.5L * (ld + quadratic);
  return std::isfinite(value) ? value
                              : -std::numeric_limits<long double>::infinity();
}
long double total_ll(const MData& d, const MState& s,
                     const std::vector<double>& b,
                     std::vector<long double>* cache = nullptr) {
  if (cache) cache->resize(d.n);
  long double total = 0;
  for (int i = 0; i < d.n; ++i) {
    long double ll = interval_ll(d, i, s.I, b, s.logD[i], -1, 0);
    total += ll;
    if (cache) (*cache)[i] = ll;
  }
  return total;
}
void refresh(const MData& d, MState& s) {
  s.logD.assign(d.n, 0);
  for (int i = 0; i < d.n; ++i)
    for (int j = 1; j < d.k; ++j) s.logD[i] += std::log((long double)s.I[j][i]);
  s.total = total_ll(d, s, s.b, &s.ll);
  if (!std::isfinite(s.total)) stop("Nonfinite current likelihood.");
}
double mu_prior(double mu, int j, const MData& d) {
  double z = (mu - d.pm[j]) / d.ps[j];
  return -.5 * z * z;
}
bool accept(long double lr) { return std::log(R::runif(0, 1)) < lr; }

// Include the stationary initial density and every event in each coordinate.
// Independent exponential-power scales use rho_j = sigma_j^-2.
double path_density(const std::vector<Path>& paths,
                    const std::vector<Theta>& parameters,
                    double left = 0, double right = -1, bool initial = true) {
  if (right < 0) right = paths[0].T;
  long double value = -parameters[0].gamma * paths.size() * (right - left);
  for (size_t j = 0; j < paths.size(); ++j) {
    const Path& p = paths[j];
    const Theta& th = parameters[j];
    State state = at(p, left);
    double old = left;
    if (initial && left == 0) value += initial_log(state.x, th);
    auto first = std::upper_bound(p.switches.begin(), p.switches.end(), left);
    auto last = std::lower_bound(p.switches.begin(), p.switches.end(), right);
    for (auto it = first; it != last; ++it) {
      double duration = *it - old;
      value -= integrated_a(state.x, state.v, duration, th, p.speed);
      state.x += p.speed * state.v * duration;
      value +=
          std::log(th.gamma + power_canonical(state.x, state.v, th, p.speed));
      state.v = -state.v;
      old = *it;
    }
    value -= integrated_a(state.x, state.v, right - old, th, p.speed);
  }
  return (double)value;
}
double path_prior(const MState& s) {
  return path_density(s.p, s.th);
}
void update_local_paths(MState& s, const MData& d, int j, int N, int parity,
                        Counters& acc) {
  Path& p = s.p[j];
  double step = p.T / N, q = proposal_rate(s.th[j], p.speed);
  std::vector<double> anchors;
  for (int k = parity; k <= N; k += 2)
    anchors.push_back(k == N ? p.T : k * step);
  auto cuts = anchors;
  if (cuts.front() > 0) cuts.insert(cuts.begin(), 0);
  if (cuts.back() < p.T) cuts.push_back(p.T);
  auto boundary = states_at(p, cuts);
  Path output{p.x0, p.T, p.v0, {}, p.speed};
  for (size_t k = 0; k + 1 < cuts.size(); ++k) {
    double left = cuts[k], right = cuts[k + 1], duration = right - left;
    bool initial = k == 0 && anchors.front() > 0,
         terminal = k + 2 == cuts.size() && anchors.back() < p.T;
    State right_state = boundary[k + 1];
    if (flip_at(p, right)) right_state.v = -right_state.v;
    auto current = subpath(p, left, right);
    auto candidate =
        initial
            ? backward_telegraph(right_state, duration, q, p.speed)
            : (terminal ? forward_telegraph(boundary[k], duration, q, p.speed)
                        : telegraph_bridge(boundary[k], right_state, duration,
                                           q, p.speed));
    auto old = contribution(current, d.base, left),
         nw = contribution(candidate, d.base, left);
    long double total = s.total;
    std::vector<long double> ll(old.values.size());
    std::vector<double> next(old.values.size());
    for (size_t z = 0; z < old.values.size(); ++z) {
      int i = old.first + z;
      next[z] = replaced_integral(s.I[j][i], old.values[z], nw.values[z]);
      ll[z] = interval_ll(d, i, s.I, s.b, s.logD[i], j, next[z]);
      total += ll[z] - s.ll[i];
    }
    std::vector<Path> local(5);
    for (int h = 0; h < 5; ++h)
      local[h] = h == j ? current : subpath(s.p[h], left, right);
    double before = path_density(local, s.th, 0, duration, initial);
    local[j] = candidate;
    double after = path_density(local, s.th, 0, duration, initial);
    // The proposal is Telegraph(q); the exact path density supplies the
    // Metropolis correction. Unchanged coordinates cancel in the ratio.
    long double lr =
        total - s.total + after - before -
        (int(candidate.switches.size()) - int(current.switches.size())) *
            std::log(q);
    ++acc.path_n[j];
    if (accept(lr)) {
      ++acc.path_yes[j];
      if (changed(candidate, current)) ++acc.path_changed[j];
      current = candidate;
      s.total = total;
      for (size_t z = 0; z < next.size(); ++z) {
        int i = old.first + z;
        if (j > 0) s.logD[i] += std::log((long double)next[z] / s.I[j][i]);
        s.I[j][i] = next[z];
        s.ll[i] = ll[z];
      }
    }
    if (k == 0) {
      output.x0 = current.x0;
      output.v0 = current.v0;
    }
    for (double t : current.switches) output.switches.push_back(left + t);
    if (right < p.T && flip_at(p, right)) output.switches.push_back(right);
  }
  p = output;
}
std::vector<double> sphere_proposal(const std::vector<double>& b, double sd) {
  int d = b.size();
  std::vector<double> out(b);
  double angle = R::rnorm(0, sd), c = std::cos(angle), s = std::sin(angle);
  {
    std::vector<double> tangent(d);
    long double dot = 0, norm = 0;
    for (int j = 0; j < d; ++j) {
      tangent[j] = R::rnorm(0, 1);
      dot += (long double)b[j] * tangent[j];
    }
    for (int j = 0; j < d; ++j) {
      tangent[j] -= dot * b[j];
      norm += (long double)tangent[j] * tangent[j];
    }
    if (!(norm > 1e-30L)) return out;
    double scale = 1 / std::sqrt(norm);
    for (int j = 0; j < d; ++j) out[j] = c * b[j] + s * tangent[j] * scale;
  }
  long double norm = 0;
  for (double z : out) norm += (long double)z * z;
  double scale = 1 / std::sqrt(norm);
  for (double& z : out) z *= scale;
  if (out[0] < 0)
    for (double& z : out) z = -z;
  return out;
}

bool update_loading(MState& s, const MData& d, double sd) {
  auto proposal = sphere_proposal(s.b, sd);
  std::vector<long double> ll;
  long double total = total_ll(d, s, proposal, &ll);
  bool yes = accept(total - s.total);
  if (yes) {
    s.b = proposal;
    s.total = total;
    s.ll = ll;
  }
  return yes;
}
void tune(double& sd, bool yes, int iteration, int warmup, double count) {
  if (iteration <= warmup) {
    double gain = std::pow(count + 10., -.6);
    sd = std::exp(std::max(
        -12., std::min(2., std::log(sd) + gain * ((yes ? 1. : 0.) - .44))));
  }
}
void update_parameters(MState& s, const MData& d, Counters& a, Scales& scales,
                       int iter, int warmup) {
  double lp = path_prior(s);
  for (int j = 0; j < 5; ++j) {
    double old = s.th[j].mu;
    s.th[j].mu += R::rnorm(0, scales.mu[j]);
    double proposal = path_prior(s);
    bool yes = accept(proposal - lp + mu_prior(s.th[j].mu, j, d) -
                      mu_prior(old, j, d));
    ++a.mu_n[j];
    if (yes) {
      ++a.mu_yes[j];
      lp = proposal;
    } else
      s.th[j].mu = old;
    tune(scales.mu[j], yes, iter, warmup, a.mu_n[j]);

    double old_rho = s.th[j].rho;
    double value = std::exp(std::log(old_rho) + R::rnorm(0, scales.log_rho[j]));
    yes = false;
    ++a.rho_n[j];
    if (R_finite(value) && value > 0) {
      s.th[j].rho = value;
      proposal = path_prior(s);
      double lr = proposal - lp + R::dgamma(value, 2, .5, true) -
                  R::dgamma(old_rho, 2, .5, true) + std::log(value) -
                  std::log(old_rho);
      yes = accept(lr);
      if (yes) {
        ++a.rho_yes[j];
        lp = proposal;
      } else
        s.th[j].rho = old_rho;
    }
    tune(scales.log_rho[j], yes, iter, warmup, a.rho_n[j]);
  }
  bool yes = update_loading(s, d, scales.loading);
  ++a.loading_n;
  if (yes) ++a.loading_yes;
  tune(scales.loading, yes, iter, warmup, a.loading_n);
}
List counters_out(const Counters& a) {
  return List::create(_["path.n"] = a.path_n, _["path.yes"] = a.path_yes,
                      _["path.changed"] = a.path_changed, _["mu.n"] = a.mu_n,
                      _["mu.yes"] = a.mu_yes, _["rho.n"] = a.rho_n,
                      _["rho.yes"] = a.rho_yes, _["loading.n"] = a.loading_n,
                      _["loading.yes"] = a.loading_yes);
}
Counters read_counters(List a) {
  Counters out;
  out.path_n = as<std::vector<double>>(a["path.n"]);
  out.path_yes = as<std::vector<double>>(a["path.yes"]);
  out.path_changed = as<std::vector<double>>(a["path.changed"]);
  out.mu_n = as<std::vector<double>>(a["mu.n"]);
  out.mu_yes = as<std::vector<double>>(a["mu.yes"]);
  out.rho_n = as<std::vector<double>>(a["rho.n"]);
  out.rho_yes = as<std::vector<double>>(a["rho.yes"]);
  out.loading_n = as<double>(a["loading.n"]);
  out.loading_yes = as<double>(a["loading.yes"]);
  return out;
}
List scales_out(const Scales& s) {
  return List::create(_["mu.sd"] = s.mu, _["rho.sd"] = s.log_rho,
                      _["loading.sd"] = s.loading);
}
Scales read_scales(List s) {
  Scales out;
  out.mu = as<std::vector<double>>(s["mu.sd"]);
  out.log_rho = as<std::vector<double>>(s["rho.sd"]);
  out.loading = as<double>(s["loading.sd"]);
  return out;
}
List paths_out(const MState& s) {
  List out(s.p.size());
  for (size_t j = 0; j < s.p.size(); ++j) out[j] = to_list(s.p[j]);
  return out;
}
NumericVector mus_out(const MState& s) {
  NumericVector out(s.th.size());
  for (size_t j = 0; j < s.th.size(); ++j) out[j] = s.th[j].mu;
  return out;
}
NumericVector rhos_out(const MState& s) {
  NumericVector out(s.th.size());
  for (size_t j = 0; j < s.th.size(); ++j) out[j] = s.th[j].rho;
  return out;
}
MState from_paths(const MData& d, List paths, NumericVector mu,
                  NumericVector rho, NumericVector b) {
  if (paths.size() != d.k || mu.size() != d.k || rho.size() != d.k)
    stop("Invalid state dimensions.");
  MState s;
  s.p.resize(d.k);
  s.th.resize(d.k);
  s.I.resize(d.k);
  s.b = loading(b, d.d);
  for (int j = 0; j < d.k; ++j) {
    s.p[j] = from_list(as<List>(paths[j]));
    s.th[j] = theta(NumericVector::create(mu[j], rho[j], d.gamma));
    if (s.p[j].T != d.base.T || s.p[j].speed != d.speed)
      stop("Path horizon or speed changed.");
    s.I[j] = integrals(s.p[j], d.base);
  }
  refresh(d, s);
  return s;
}
MState from_integrals(const MData& d, NumericMatrix I, NumericVector b) {
  if (I.nrow() != d.n || I.ncol() != d.k) stop("Invalid integral dimensions.");
  MState s;
  s.I.resize(d.k);
  s.b = loading(b, d.d);
  for (int j = 0; j < d.k; ++j)
    for (int i = 0; i < d.n; ++i) {
      if (!R_finite(I(i, j)) || I(i, j) <= 0) stop("Invalid integral.");
      s.I[j].push_back(I(i, j));
    }
  refresh(d, s);
  return s;
}
bool identical_object(SEXP a, SEXP b) {
  Function identical("identical");
  return as<bool>(identical(a, b));
}
IntegerVector capture_rng() {
  PutRNGstate();
  Environment global = Environment::global_env();
  IntegerVector seed = clone(as<IntegerVector>(global[".Random.seed"]));
  GetRNGstate();
  return seed;
}
void restore_rng(IntegerVector seed) {
  Environment global = Environment::global_env();
  global[".Random.seed"] = clone(seed);
  GetRNGstate();
}

}  // namespace stocks

// [[Rcpp::export]]
NumericVector IntegrateStockPath(List path, NumericVector times) {
  NumericVector dummy(times.size() - 1);
  return wrap(stocks::integrals(stocks::from_list(path),
                                stocks::data(dummy, times, 0)));
}

// Evaluate the same fixed-path prior used in the parameter updates.
// [[Rcpp::export]]
double EvaluateStockPathPrior(List paths, NumericVector mu, NumericVector rho, double gamma) {
  using namespace stocks;
  if (paths.size() != 5 || mu.size() != 5 || rho.size() != 5)
    stop("Expected five paths and five location and precision parameters.");
  MState state;
  for (int j = 0; j < 5; ++j) {
    state.p.push_back(from_list(as<List>(paths[j])));
    if (state.p.back().T != state.p.front().T) stop("Path horizons must agree.");
    state.th.push_back(theta(NumericVector::create(mu[j], rho[j], gamma)));
  }
  return path_prior(state);
}

// Returns the Gaussian log likelihood without its constant -n*d*log(2pi)/2.
// [[Rcpp::export]]
double EvaluateStockLikelihood(NumericMatrix y, NumericMatrix integrals,
                               NumericVector b) {
  NumericVector times(y.nrow() + 1);
  for (int i = 0; i < times.size(); ++i) times[i] = i;
  auto d = stocks::mdata(y, times, NumericVector::create(0.), NumericVector(5),
                         NumericVector(5, 1.), 2, 2, 10, 25);
  auto s = stocks::from_integrals(d, integrals, b);
  return (double)s.total;
}

// Each invocation continues the same chain and restores its R random state.
// n_steps is only a checkpoint chunk size; R fixes the full production design.
// [[Rcpp::export]]
List RunStockChunk(NumericMatrix y, NumericVector times, NumericVector grid,
                   int n_steps, int warmup, int thin, int path_thin,
                   IntegerVector mesh_count, List initial,
                   Nullable<List> checkpoint = R_NilValue,
                   double speed = 10, double gamma = 25) {
  using namespace stocks;
  if (y.ncol() != 4 || n_steps < 1 || warmup < 0 || thin < 1 || path_thin < 1 ||
      thin % 5 || warmup % 5 || mesh_count.size() != 5)
    stop("Invalid stock chunk settings.");
  for (int n : mesh_count)
    if (n < 2 || n % 2) stop("Mesh counts must be twice M.");
  NumericVector pm = NumericVector::create(
      std::log(.4), std::log(.04), std::log(.04), std::log(.04), std::log(.04));
  auto d = mdata(y, times, grid, pm, NumericVector(5, 2.), 2, 2, speed, gamma);
  MState s;
  Counters counts;
  Scales scales;
  int begin = 0;
  if (checkpoint.isNotNull()) {
    List cp(checkpoint);
    if (!cp.containsElementNamed("model.id") ||
        as<std::string>(cp["model.id"]) != MODEL_ID)
      stop("Checkpoint is not from this exponential-power model.");
    if (!cp.containsElementNamed("refresh.rate") ||
        as<double>(cp["refresh.rate"]) != gamma)
      stop("Checkpoint refreshment differs from this fit.");
    // Earlier checkpoints scored every parameter move at rate 25.
    const double parameter_gamma = cp.containsElementNamed("parameter.refresh.rate")
      ? as<double>(cp["parameter.refresh.rate"]) : 25;
    if (parameter_gamma != gamma)
      stop("Refit this chain with its configured refreshment rate for parameter updates.");
    begin = as<int>(cp["iteration"]);
    s = from_paths(d, as<List>(cp["paths"]), as<NumericVector>(cp["mu"]),
                   as<NumericVector>(cp["rho"]), as<NumericVector>(cp["b"]));
    NumericMatrix cache = cp["obs.integrals"];
    for (int j = 0; j < 5; ++j)
      for (int i = 0; i < d.n; ++i) s.I[j][i] = cache(i, j);
    refresh(d, s);
    counts = read_counters(as<List>(cp["counters"]));
    scales = read_scales(as<List>(cp["scales"]));
    restore_rng(as<IntegerVector>(cp["rng"]));
  } else {
    s = from_paths(d, as<List>(initial["paths"]),
                   as<NumericVector>(initial["mu"]),
                   as<NumericVector>(initial["rho"]),
                   wrap(loading(as<NumericVector>(initial["b"]), 4, true)));
  }
  int end = begin + n_steps;
  int ns =
      std::max(0, end - warmup) / thin - std::max(0, begin - warmup) / thin;
  int np = std::max(0, end - warmup) / path_thin -
           std::max(0, begin - warmup) / path_thin;
  NumericMatrix draws(ns, 14), ii(np, 5 * d.n);
  IntegerVector iters(ns), piters(np);
  int row = 0, pr = 0;
  for (int iter = begin + 1; iter <= end; ++iter) {
    for (int j = 0; j < 5; ++j) {
      update_local_paths(s, d, j, mesh_count[j], 0, counts);
      update_local_paths(s, d, j, mesh_count[j], 1, counts);
    }
    if (iter % 5 == 0) update_parameters(s, d, counts, scales, iter, warmup);
    if (iter % 100 == 0)
      for (int j = 0; j < 5; ++j) {
        auto exact = integrals(s.p[j], d.base);
        for (int i = 0; i < d.n; ++i)
          if (std::abs(exact[i] - s.I[j][i]) > 1e-7 * (1 + std::abs(exact[i])))
            stop("Integral cache drift.");
        s.I[j] = exact;
      }
    refresh(d, s);
    if (iter % 100 == 0) checkUserInterrupt();
    if (iter > warmup && (iter - warmup) % thin == 0) {
      int col = 0;
      for (auto th : s.th) draws(row, col++) = th.mu;
      for (auto th : s.th) draws(row, col++) = th.rho;
      for (double b : s.b) draws(row, col++) = b;
      iters[row++] = iter;
    }
    if (iter > warmup && (iter - warmup) % path_thin == 0) {
      for (int j = 0; j < 5; ++j)
        for (int i = 0; i < d.n; ++i) ii(pr, j * d.n + i) = s.I[j][i];
      piters[pr++] = iter;
    }
  }
  CharacterVector names;
  for (auto prefix : {"mu_", "rho_"})
    for (int j = 0; j < 5; ++j)
      names.push_back(std::string(prefix) + std::to_string(j + 1));
  for (int j = 0; j < 4; ++j) names.push_back("b_" + std::to_string(j + 1));
  colnames(draws) = names;
  NumericMatrix cache(d.n, 5);
  for (int j = 0; j < 5; ++j)
    for (int i = 0; i < d.n; ++i) cache(i, j) = s.I[j][i];
  List cp = List::create(
      _["model.id"] = MODEL_ID, _["power"] = POWER, _["refresh.rate"] = gamma,
      _["parameter.refresh.rate"] = gamma,
      _["iteration"] = end, _["paths"] = paths_out(s), _["mu"] = mus_out(s),
      _["rho"] = rhos_out(s), _["b"] = s.b, _["obs.integrals"] = cache,
      _["scales"] = scales_out(scales), _["counters"] = counters_out(counts),
      _["mesh.count"] = mesh_count, _["rng"] = capture_rng());
  return List::create(_["draws"] = draws, _["integral.draws"] = ii,
                      _["saved.iterations"] = iters,
                      _["path.iterations"] = piters, _["checkpoint"] = cp);
}
