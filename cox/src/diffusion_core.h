#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <limits>
#include <vector>
using namespace Rcpp;
// [[Rcpp::plugins(cpp11)]]

// Continuous-time diffusion-driven Cox sampler. The MEA/MH decomposition is
// the one in Goncalves, Latuszynski & Roberts, equations (13)--(17), and the
// author's DDCP/MEA.ox and MH.ox. Production path updates are MH;
// these shared helpers contain no full rejection posterior sampler.
namespace ddcp {
struct Bounds {
  double lo, hi;
};
struct Param {
  int model;
  double a, b, sigma;
};
// Inference prior only; the Cauchy drift and initial physical-X law are
// unchanged.
bool valid_cauchy_parameters(double gamma, double sigma) {
  return std::isfinite(gamma) && std::isfinite(sigma) && gamma > -3 &&
         gamma < 0 && sigma > .1 && sigma < 1;
}
struct Segment {
  double t0, t1, x0, x1, L, U;
  std::vector<double> xp;
};
struct Counter {
  long long proposals = 0, layers = 0, skeletons = 0, poisson = 0;
};
double unif() { return R::runif(0.0, 1.0); }
double norm(double m, double v) {
  return R::rnorm(m, std::sqrt(std::max(0.0, v)));
}
double clip(double x) { return std::min(1.0, std::max(0.0, x)); }
// OU mu is the physical latent mean: dX=-rho*(X-mu)dt+dW.
// It is not the mean-log-intensity convention used by the SP500 Ox example.
double mean_x(const Param& p) { return p.a; }
double cauchy_center(const Param& p) { return p.a / p.b; }
double q(double x, const Param& p) {
  if (p.model == 0)
    return .5 * (p.b * p.b * (x - mean_x(p)) * (x - mean_x(p)) - p.b);
  x -= cauchy_center(p);
  double z = 1 + x * x;
  return (2 * x * x - 1) / (2 * z * z);
}
double link(double x, const Param& p) {
  return std::exp((p.model == 0 ? p.sigma : p.b) * x);
}
double slope(const Param& p) { return p.model == 0 ? p.sigma : p.b; }
double phi(double x, const Param& p, bool cox) {
  return q(x, p) + (cox ? link(x, p) : 0);
}
double A(double x, const Param& p) {
  double z = x - cauchy_center(p);
  return p.model == 0 ? -.5 * p.b * (x - mean_x(p)) * (x - mean_x(p))
                      : -.5 * std::log1p(z * z);
}
double logf0(double x, const Param& p) {
  if (p.model == 0)
    return .5 * std::log(p.b) - p.b * (x - mean_x(p)) * (x - mean_x(p));
  x -= cauchy_center(p);
  return -.5 * x * x - .5 * std::log1p(x * x);
}
double ou_min(const Param& p, bool cox) {
  if (!cox) return mean_x(p);
  double m = mean_x(p), hi = m, lo = m - 1;
  auto deriv = [&](double x) {
    return p.sigma * std::exp(p.sigma * x) + p.b * p.b * (x - m);
  };
  while (deriv(lo) > 0) {
    lo = m - 2 * (m - lo);
    if (!std::isfinite(lo)) stop("OU minimizer overflow");
  }
  for (int j = 0; j < 90; ++j) {
    double mid = (lo + hi) / 2;
    if (deriv(mid) > 0)
      hi = mid;
    else
      lo = mid;
  }
  return (lo + hi) / 2;
}
Bounds phi_bounds(double L, double U, const Param& p, bool cox, double xmin) {
  if (p.model == 0) {
    double xm = std::max(L, std::min(U, xmin));
    return {phi(xm, p, cox), std::max(phi(L, p, cox), phi(U, p, cox))};
  }
  double low = std::min(q(L, p), q(U, p)), high = std::max(q(L, p), q(U, p));
  for (double x :
       std::vector<double>{cauchy_center(p) - std::sqrt(2.), cauchy_center(p),
                           cauchy_center(p) + std::sqrt(2.)})
    if (x >= L && x <= U) {
      low = std::min(low, q(x, p));
      high = std::max(high, q(x, p));
    }
  return {low + (cox ? link(L, p) : 0), high + (cox ? link(U, p) : 0)};
}

// Bridge containment probability from the same image series as sigmabar.ox
// and taubar.ox. Absolute geometric bounds on the omitted positive and
// negative tails give decision brackets; there is no fixed series truncation.
double image_term(double j, double K, double u, double v, double t, bool tau) {
  double e = tau ? -2 * j * (4 * K * K * j + 2 * K * (u - v)) / t
                 : -2 * (2 * K * j - (K + u)) * (2 * K * j - (K + v)) / t;
  return std::exp(std::min(0.0, e));
}
double tail_bound(int n, double K, double u, double v, double t, bool tau) {
  double j = n + 1., first = image_term(j, K, u, v, t, tau);
  if (first == 0) return 0;
  double delta =
      tau ? -2 * (4 * K * K * (2 * j + 1) + 2 * K * (u - v)) / t
          : -2 * (4 * K * K * (2 * j + 1) - 2 * K * (2 * K + u + v)) / t;
  double ratio = std::exp(std::min(0., delta));
  if (ratio >= 1) return std::numeric_limits<double>::infinity();
  return first / (-std::expm1(delta));
}
Bounds survival(double t, double x, double y, double L, double U, int n) {
  if (x <= L || x >= U || y <= L || y >= U) return {0, 0};
  double K = (U - L) / 2, u = x - (L + U) / 2, v = y - (L + U) / 2, s = 1;
  for (int j = 1; j <= n; ++j)
    s -= image_term(j, K, u, v, t, false) + image_term(j, K, -u, -v, t, false) -
         image_term(j, K, u, v, t, true) - image_term(j, K, -u, -v, t, true);
  double ts =
      tail_bound(n, K, u, v, t, false) + tail_bound(n, K, -u, -v, t, false);
  double tt =
      tail_bound(n, K, u, v, t, true) + tail_bound(n, K, -u, -v, t, true);
  // Rounding, like all implementations of exact algorithms, is at double
  // precision.
  return {clip(s - ts), clip(s + tt)};
}
bool containment_coin(double u, double t, double x, double y, double L,
                      double U) {
  for (int n = 1; n <= 8192; n *= 2) {
    Bounds b = survival(t, x, y, L, U, n);
    if (u < b.lo) return true;
    if (u > b.hi) return false;
  }
  stop("Bridge series could not resolve a floating-point boundary");
  return false;
}
int layer(double t, double x, double y, double a, double dl, Counter& count) {
  double u = unif();
  for (int I = 1; I < 10000; ++I) {
    count.layers++;
    double w = a + (I - 1) * dl;
    if (containment_coin(u, t, x, y, std::min(x, y) - w, std::max(x, y) + w))
      return I;
  }
  stop("Brownian layer exceeded numerical safety limit");
  return 0;
}
std::vector<double> bb(const std::vector<double>& t, double t0, double x,
                       double t1, double y) {
  std::vector<double> out(t.size());
  double last = t0, z = x;
  for (size_t k = 0; k < t.size(); ++k) {
    double h = t[k] - last, D = t1 - last;
    out[k] = norm(z + (y - z) * h / D, h * (D - h) / D);
    last = t[k];
    z = out[k];
  }
  return out;
}
#include "bridge_layers.h"
std::vector<double> xlayer(double t0, double x, double t1, double y, int I,
                           double a, double dl,
                           const std::vector<double>& times, Counter& count) {
  return exact_xlayer(t0, x, t1, y, I, a, dl, times, count);
}
struct Query {
  double t;
  int kind, index;
};
bool query_less(const Query& a, const Query& b) { return a.t < b.t; }
double endpoint(double fixed, double h, const Param& p, bool first) {
  if (p.model == 0)
    return norm((fixed + p.b * mean_x(p) * h) / (1 + p.b * h),
                h / (1 + p.b * h));
  if (first) return norm((fixed + cauchy_center(p) * h) / (1 + h), h / (1 + h));
  for (int i = 0; i < 10000000; ++i) {
    double z = norm(fixed, h), d = z - cauchy_center(p);
    if (unif() < 1 / std::sqrt(1 + d * d)) return z;
  }
  stop("Cauchy endpoint rejection limit reached");
  return 0;
}
std::vector<double> partition(double T, const std::vector<double>& ev,
                              double h) {
  std::vector<double> out{0};
  double first = unif() * std::min(h, ev.empty() ? T : ev.front());
  if (first > 0 && first < T) out.push_back(first);
  double second = first + unif() * h;
  for (double x = second; x < T; x += h)
    if (x > out.back() + 1e-12) out.push_back(x);
  if (!ev.empty() && out.back() < ev.back()) {
    double x = ev.back() + unif() * (T - ev.back());
    if (x > out.back()) out.push_back(x);
  }
  if (T > out.back()) out.push_back(T);
  return out;
}
struct Sweep {
  std::vector<double> newx, gridx, eventx;
  std::vector<Segment> segments;
  double x0, xT;
};
double log_parameter(const Sweep& s, const Param& p) {
  double val = logf0(s.x0, p) + A(s.xT, p) - A(s.x0, p);
  for (double x : s.eventx) val += slope(p) * x;
  // Convexity puts the OU maximum at an endpoint; the conditional only uses
  // the upper bound, so no minimizer search is needed for parameter proposals.
  for (const auto& seg : s.segments) {
    double upper = p.model == 0
                       ? std::max(phi(seg.L, p, true), phi(seg.U, p, true))
                       : phi_bounds(seg.L, seg.U, p, true, 0).hi;
    val -= (seg.t1 - seg.t0) * upper;
    for (double x : seg.xp) {
      double f = upper - phi(x, p, true);
      if (f <= 0) return R_NegInf;
      val += std::log(f);
    }
  }
  return val;
}
struct ScalarMove {
  bool accepted;
  double log_ratio;
};
ScalarMove ou_scalar_move(const Sweep& state, Param& p, int coordinate,
                          double proposed, double log_uniform, double rho_lower,
                          double rho_upper, double& current_log_density) {
  // A scalar MH-within-Gibbs move on equation (17). The physical X values,
  // layers, partition, and auxiliary Poisson skeleton remain unchanged.
  if (!std::isfinite(current_log_density))
    stop("Nonfinite current OU augmented log density");
  Param candidate = p;
  if (coordinate == 0)
    candidate.a = proposed;
  else
    candidate.b = proposed;
  bool valid = std::isfinite(proposed) && candidate.b > rho_lower &&
               candidate.b < rho_upper;
  double proposed_log_density =
      valid ? log_parameter(state, candidate) : R_NegInf;
  if (!std::isfinite(proposed_log_density)) return {false, R_NegInf};
  double log_ratio = proposed_log_density - current_log_density;
  if (std::isnan(log_ratio)) return {false, R_NegInf};
  bool accepted = valid && log_uniform < std::min(0.0, log_ratio);
  if (accepted) {
    p = candidate;
    current_log_density = proposed_log_density;
  }
  return {accepted, log_ratio};
}
}  // namespace ddcp
