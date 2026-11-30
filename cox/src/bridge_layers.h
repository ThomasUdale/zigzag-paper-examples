#ifndef DDCP_BRIDGE_LAYERS_H
#define DDCP_BRIDGE_LAYERS_H
// Included inside namespace ddcp, after the image-series survival helpers.
// Port of DDCP xlayer.ox, condminim.ox, xminim.ox, deltaKmin.ox and
// deltaLmin.ox. Reflection supplies the max branch. The same extreme-band
// mixture and half-probability overlap correction as upstream are retained.
// The survival decisions use certified geometric series-tail brackets.

double layer_igauss(double mean, double shape) {
  double z = R::rnorm(0, 1), w = mean * z * z / (2 * shape);
  // Stable algebraic form of the Michael--Schucany--Haas inverse Gaussian.
  double v = mean / (1 + w + std::sqrt(w * (2 + w)));
  return unif() <= mean / (mean + v) ? v : mean * mean / v;
}
struct LayerMinimum {
  double time, minimum, left, right;
};
LayerMinimum layer_condmin(double t0, double x, double t1, double y, double low,
                           double high) {
  double h = t1 - t0;
  double lp = -2 * (x - low) * (y - low) / h,
         lh = -2 * (x - high) * (y - high) / h;
  double u = unif();
  while (u == 0) u = unif();
  double logu = lh + std::log(u + (1 - u) * std::exp(lp - lh));
  double d = y - x, radical = std::sqrt(d * d - 2 * h * logu);
  double r = (-h * logu) / (radical + std::abs(d)), m = std::min(x, y) - r;
  double dx = (x - std::min(x, y)) + r, dy = (y - std::min(x, y)) + r;
  double c1 = dy * dy / (2 * h), c2 = dx * dx / (2 * h);
  if (!(c1 > 0 && c2 > 0))
    Rcpp::stop(
        "Degenerate conditional Brownian minimum at floating-point precision");
  double ratio = std::sqrt(c1 / c2), v;
  if (unif() < 1 / (1 + ratio))
    v = layer_igauss(ratio, 2 * c1);
  else
    v = 1 / layer_igauss(1 / ratio, 2 * c2);
  // Keep both durations: subtracting a minimum time close to an endpoint
  // would erase a valid short Bessel bridge in floating-point arithmetic.
  double left = h / (1 + v), right = h / (1 + 1 / v);
  if (!(left > 0 && right > 0 && std::isfinite(left) && std::isfinite(right)))
    Rcpp::stop("Degenerate conditional Brownian minimum duration");
  return {t0 + left, m, left, right};
}
std::vector<double> layer_given_min(double t0, double x, double t1, double y,
                                    double tm, double m, double left_duration,
                                    double right_duration,
                                    const std::vector<double>& times) {
  std::vector<double> out(times.size(), m);
  size_t split =
      std::lower_bound(times.begin(), times.end(), tm) - times.begin();
  double w[3] = {0, 0, 0}, previous = 0, h = left_duration,
         delta = (x - m) / std::sqrt(h);
  for (size_t rev = split; rev > 0; --rev) {
    size_t k = rev - 1;
    if (k + 1 < split && times[k] == times[k + 1]) {
      out[k] = out[k + 1];
      continue;
    }
    double s = (tm - times[k]) / h;
    if (s < previous || s > 1)
      Rcpp::stop("Unordered conditional bridge query times");
    for (int d = 0; d < 3; ++d)
      w[d] = norm(w[d] * (1 - s) / (1 - previous),
                  (s - previous) * (1 - s) / (1 - previous));
    double a = delta * s + w[0];
    out[k] = m + std::sqrt(h) * std::sqrt(a * a + w[1] * w[1] + w[2] * w[2]);
    previous = s;
  }
  w[0] = w[1] = w[2] = 0;
  previous = 0;
  h = right_duration;
  delta = (y - m) / std::sqrt(h);
  for (size_t k = split; k < times.size(); ++k) {
    if (k > split && times[k] == times[k - 1]) {
      out[k] = out[k - 1];
      continue;
    }
    if (times[k] == tm) {
      out[k] = m;
      continue;
    }
    double s = (times[k] - tm) / h;
    if (s < previous || s > 1)
      Rcpp::stop("Unordered conditional bridge query times");
    for (int d = 0; d < 3; ++d)
      w[d] = norm(w[d] * (1 - s) / (1 - previous),
                  (s - previous) * (1 - s) / (1 - previous));
    double a = delta * s + w[0];
    out[k] = m + std::sqrt(h) * std::sqrt(a * a + w[1] * w[1] + w[2] * w[2]);
    previous = s;
  }
  return out;
}
double layer_bessel_term(double j, double K, double d, double h, bool plus) {
  double z = 2 * K * j + (plus ? d : -d);
  return z * std::exp(-2 * K * j * (K * j + (plus ? d : -d)) / h);
}
double layer_bessel_tail(int n, double K, double d, double h, bool plus) {
  double j = n + 1., z = 2 * K * j + (plus ? d : -d),
         first = layer_bessel_term(j, K, d, h, plus);
  if (first == 0) return 0;
  double logratio =
      std::log1p(2 * K / z) - 2 * K * (K * (2 * j + 1) + (plus ? d : -d)) / h;
  if (logratio >= 0) return std::numeric_limits<double>::infinity();
  return first / (-std::expm1(logratio));
}
Bounds layer_bessel_survival(double h, double x, double y, double K, int n) {
  if (K <= 0 || x >= K || y >= K || x < 0 || y < 0) return {0, 0};
  if (x > 0 && y > 0) {
    auto b = survival(h, x, y, 0, K, n);
    double den = -std::expm1(-2 * x * y / h);
    return {clip(b.lo / den), clip(b.hi / den)};
  }
  double d = x + y;
  if (!(d > 0)) Rcpp::stop("Both Bessel bridge endpoints are zero");
  double s = 1;
  for (int j = 1; j <= n; ++j)
    s -= (layer_bessel_term(j, K, d, h, false) -
          layer_bessel_term(j, K, d, h, true)) /
         d;
  return {clip(s - layer_bessel_tail(n, K, d, h, false) / d),
          clip(s + layer_bessel_tail(n, K, d, h, true) / d)};
}
bool layer_bessel_coin(const std::vector<double>& times,
                       const std::vector<double>& positions, double m,
                       double outer, double inner, bool ratio,
                       size_t minimum_index, double minimum_left,
                       double minimum_right) {
  double u = unif();
  for (int n = 1; n <= 8192; n *= 2) {
    double low = 1, high = 1;
    for (size_t k = 1; k < times.size(); ++k) {
      double h = times[k] - times[k - 1];
      if (k == minimum_index)
        h = k == 1 ? minimum_left : minimum_left - times[k - 1];
      else if (k - 1 == minimum_index)
        h = k + 1 == times.size() ? minimum_right
                                  : minimum_right - (1 - times[k]);
      if (h == 0 && positions[k] == positions[k - 1]) continue;
      if (!(h > 0)) Rcpp::stop("Degenerate conditional Bessel query interval");
      double x = positions[k - 1] - m, y = positions[k] - m;
      auto b = layer_bessel_survival(h, x, y, (ratio ? inner : outer) - m, n);
      if (ratio) {
        auto den = layer_bessel_survival(h, x, y, outer - m, n);
        b = {den.hi > 0 ? clip(b.lo / den.hi) : 0,
             den.lo > 0 ? clip(b.hi / den.lo) : 1};
      }
      low *= b.lo;
      high *= b.hi;
    }
    if (u < low) return true;
    if (u > high) return false;
  }
  Rcpp::stop("Bessel layer series unresolved at floating-point precision");
  return false;
}
std::vector<double> exact_xlayer(double t0, double x, double t1, double y,
                                 int I, double a1, double dl,
                                 const std::vector<double>& times,
                                 Counter& count) {
  if (times.empty()) return {};
  // Standardize each bridge in time and space. Large absolute times or
  // positions must not erase the distance of a minimum from an endpoint.
  double duration = t1 - t0, scale = std::sqrt(duration), base = std::min(x, y);
  double sx = (x - base) / scale, sy = (y - base) / scale;
  std::vector<double> local;
  local.reserve(times.size());
  for (double t : times) local.push_back((t - t0) / duration);
  double a = (a1 + (I - 1) * dl) / scale,
         previous = I == 1 ? 0 : a - dl / scale;
  for (long long attempt = 0; attempt < 10000000; ++attempt) {
    ++count.skeletons;
    if (attempt % 1000 == 0) Rcpp::checkUserInterrupt();
    double sign = unif() < .5 ? 1 : -1,
           branchbase = std::min(sign * sx, sign * sy);
    double xx = sign * sx - branchbase, yy = sign * sy - branchbase;
    auto mt = layer_condmin(0, xx, 1, yy, -a, -previous);
    double tm = mt.time, m = mt.minimum;
    auto out = layer_given_min(0, xx, 1, yy, tm, m, mt.left, mt.right, local);
    double outer = std::max(xx, yy) + a, inner = std::max(xx, yy) + previous;
    if (*std::max_element(out.begin(), out.end()) >= outer) continue;
    std::vector<double> tt{0}, zz{xx};
    bool inserted = false;
    size_t minimum_index = 0;
    for (size_t k = 0; k < local.size(); ++k) {
      if (!inserted && tm <= local[k]) {
        minimum_index = tt.size();
        tt.push_back(tm);
        zz.push_back(m);
        inserted = true;
      }
      tt.push_back(local[k]);
      zz.push_back(out[k]);
    }
    if (!inserted) {
      minimum_index = tt.size();
      tt.push_back(tm);
      zz.push_back(m);
    }
    tt.push_back(1);
    zz.push_back(yy);
    if (!layer_bessel_coin(tt, zz, m, outer, inner, false, minimum_index,
                           mt.left, mt.right))
      continue;
    bool below_inner = layer_bessel_coin(tt, zz, m, outer, inner, true,
                                         minimum_index, mt.left, mt.right);
    if (!below_inner && unif() >= .5) continue;
    for (double& z : out) z = base + scale * sign * (z + branchbase);
    return out;
  }
  Rcpp::stop(
      "Conditional Bessel layer proposal limit reached; no approximate "
      "fallback is used");
  return {};
}
#endif
