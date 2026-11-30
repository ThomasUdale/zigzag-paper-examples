#ifndef DDCP_CONDITIONAL_BRIDGE_H
#define DDCP_CONDITIONAL_BRIDGE_H
// Included in ddcp_mh after AugSegment and MHCounter. See
// docs/conditional_bridge.md for the factorisation and proposal proof.
namespace conditional_bridge {
using Real = long double;
struct Interval {
  Real lo, hi;
};
Real clamp(Real x) { return std::min(Real(1), std::max(Real(0), x)); }
struct Images {
  Real sum, sigma_tail, tau_tail;
};
Real term(int j, Real K, Real u, Real v, Real h, bool tau) {
  Real q = tau ? -2 * j * (4 * K * K * j + 2 * K * (u - v)) / h
               : -2 * (2 * K * j - (K + u)) * (2 * K * j - (K + v)) / h;
  return std::exp(std::min(Real(0), q));
}
Real tail(int n, Real K, Real u, Real v, Real h, bool tau) {
  Real j = n + 1, first = term(n + 1, K, u, v, h, tau);
  if (first == 0) return 0;
  Real d = tau ? -2 * (4 * K * K * (2 * j + 1) + 2 * K * (u - v)) / h
               : -2 * (4 * K * K * (2 * j + 1) - 2 * K * (2 * K + u + v)) / h;
  if (d >= 0) return std::numeric_limits<Real>::infinity();
  return first / (-std::expm1(d));
}
Images images(double h, double x, double y, double L, double U, int n) {
  Real K = (Real(U) - L) / 2, u = Real(x) - (Real(L) + U) / 2,
       v = Real(y) - (Real(L) + U) / 2, s = 0;
  for (int j = 1; j <= n; ++j)
    s += term(j, K, u, v, h, false) + term(j, K, -u, -v, h, false) -
         term(j, K, u, v, h, true) - term(j, K, -u, -v, h, true);
  return {s, tail(n, K, u, v, h, false) + tail(n, K, -u, -v, h, false),
          tail(n, K, u, v, h, true) + tail(n, K, -u, -v, h, true)};
}
Interval survival_bounds(double h, double x, double y, double L, double U,
                         int n) {
  if (x <= L || x >= U || y <= L || y >= U) return {0, 0};
  Real w = Real(U) - L;
  // The killed-heat-kernel series avoids cancellation for narrow intervals.
  if (Real(h) / (w * w) > .25L) {
    Real pi = acosl(-1.L), c = h * pi * pi / (2 * w * w), s = 0;
    for (int j = 1; j <= n; ++j)
      s += sinl(j * pi * (Real(x) - L) / w) * sinl(j * pi * (Real(y) - L) / w) *
           expl(-c * j * j);
    Real next = n + 1,
         err = expl(-c * next * next) / (-expm1l(-c * (2 * next + 1)));
    Real factor = 2 * sqrtl(2 * pi * h) / w *
                  expl((Real(y) - x) * (Real(y) - x) / (2 * h));
    return {clamp(factor * (s - err)), clamp(factor * (s + err))};
  }
  auto a = images(h, x, y, L, U, n);
  return {clamp(1 - a.sum - a.sigma_tail), clamp(1 - a.sum + a.tau_tail)};
}
Interval exit_bounds(double h, double x, double y, double L, double U, double l,
                     double u, int n) {
  auto a = survival_bounds(h, x, y, L, U, n);
  if (x <= l || x >= u || y <= l || y >= u) return a;
  auto b = survival_bounds(h, x, y, l, u, n);
  if (a.hi < .5L) return {clamp(a.lo - b.hi), clamp(a.hi - b.lo)};
  // Compute a-b as escape(inner)-escape(outer), never as 1-1.
  // This preserves extremely rare excursions after a dense retained skeleton.
  auto oi = images(h, x, y, L, U, n), ii = images(h, x, y, l, u, n);
  return {clamp(ii.sum - oi.sum - ii.tau_tail - oi.sigma_tail),
          clamp(ii.sum - oi.sum + ii.sigma_tail + oi.tau_tail)};
}
Real log_positive(Real x) {
  return x > 0 ? logl(x) : -std::numeric_limits<Real>::infinity();
}
int first_exit(const std::vector<double>& t, const std::vector<double>& x,
               double L, double U, double l, double u, MHCounter& mc) {
  ++mc.remainder_coins;
  Real uniform = unif();
  int gaps = t.size() - 1;
  for (int n = 1; n <= 8192; n *= 2) {
    std::vector<Interval> a(gaps), b(gaps), c(gaps);
    std::vector<Real> prelo(gaps + 1, 0), prehi(gaps + 1, 0),
        postlo(gaps + 1, 0), posthi(gaps + 1, 0);
    for (int j = 0; j < gaps; ++j) {
      double h = t[j + 1] - t[j];
      a[j] = survival_bounds(h, x[j], x[j + 1], L, U, n);
      b[j] = survival_bounds(h, x[j], x[j + 1], l, u, n);
      c[j] = exit_bounds(h, x[j], x[j + 1], L, U, l, u, n);
      prelo[j + 1] = prelo[j] + log_positive(b[j].lo);
      prehi[j + 1] = prehi[j] + log_positive(b[j].hi);
    }
    for (int j = gaps - 1; j >= 0; --j) {
      postlo[j] = postlo[j + 1] + log_positive(a[j].lo);
      posthi[j] = posthi[j + 1] + log_positive(a[j].hi);
    }
    std::vector<Real> lo(gaps), hi(gaps);
    Real scale = -std::numeric_limits<Real>::infinity();
    for (int j = 0; j < gaps; ++j) {
      lo[j] = prelo[j] + log_positive(c[j].lo) + postlo[j + 1];
      hi[j] = prehi[j] + log_positive(c[j].hi) + posthi[j + 1];
      scale = std::max(scale, hi[j]);
    }
    if (!std::isfinite(scale)) continue;
    Real total_lo = 0, total_hi = 0;
    for (int j = 0; j < gaps; ++j) {
      lo[j] = expl(lo[j] - scale);
      hi[j] = expl(hi[j] - scale);
      total_lo += lo[j];
      total_hi += hi[j];
    }
    Real cum_lo = 0, cum_hi = 0, prev_hi = 0;
    for (int j = 0; j < gaps; ++j) {
      cum_lo += lo[j];
      cum_hi += hi[j];
      Real cdf_lo = cum_lo / total_hi,
           cdf_hi = total_lo > 0 ? std::min(Real(1), cum_hi / total_lo) : 1;
      if (uniform >= prev_hi && uniform < cdf_lo) return j;
      prev_hi = cdf_hi;
    }
  }
  stop(
      "Conditional bridge first-exit categorical unresolved at floating-point "
      "precision");
  return -1;
}
// Stable conditional minimum inversion even when P(min > low) is tiny.
LayerMinimum minimum(double x, double y, double low, double high) {
  Real lp = -2 * (Real(x) - low) * (Real(y) - low),
       lh = -2 * (Real(x) - high) * (Real(y) - high);
  double u = unif();
  while (u == 0) u = unif();
  Real logu = lh + log1pl(-(1 - Real(u)) * (-expm1l(lp - lh)));
  Real d = Real(y) - x, r = (-logu) / (sqrtl(d * d - 2 * logu) + fabsl(d));
  double m = std::min(x, y) - double(r), dx = (x - std::min(x, y)) + double(r),
         dy = (y - std::min(x, y)) + double(r);
  double c1 = dy * dy / 2, c2 = dx * dx / 2;
  if (!(c1 > 0 && c2 > 0))
    stop(
        "Conditional minimum cannot be represented at floating-point "
        "precision");
  double ratio = std::sqrt(c1 / c2),
         v = unif() < 1 / (1 + ratio) ? layer_igauss(ratio, 2 * c1)
                                      : 1 / layer_igauss(1 / ratio, 2 * c2);
  double left = 1 / (1 + v), right = 1 / (1 + 1 / v);
  if (!(left > 0 && right > 0 && std::isfinite(left) && std::isfinite(right)))
    stop("Degenerate conditional minimum duration");
  return {left, m, left, right};
}
struct BesselProposal {
  std::vector<double> values, times, positions;
  LayerMinimum mt;
  size_t mi;
};
BesselProposal propose_minimum(double x, double y, double low, double high,
                               const std::vector<double>& times) {
  BesselProposal p;
  p.mt = minimum(x, y, low, high);
  p.values = layer_given_min(0, x, 1, y, p.mt.time, p.mt.minimum, p.mt.left,
                             p.mt.right, times);
  p.times = {0};
  p.positions = {x};
  bool inserted = false;
  p.mi = 0;
  for (size_t k = 0; k < times.size(); ++k) {
    if (!inserted && p.mt.time <= times[k]) {
      p.mi = p.times.size();
      p.times.push_back(p.mt.time);
      p.positions.push_back(p.mt.minimum);
      inserted = true;
    }
    p.times.push_back(times[k]);
    p.positions.push_back(p.values[k]);
  }
  if (!inserted) {
    p.mi = p.times.size();
    p.times.push_back(p.mt.time);
    p.positions.push_back(p.mt.minimum);
  }
  p.times.push_back(1);
  p.positions.push_back(y);
  return p;
}
bool bessel_coin(const BesselProposal& p, double outer, double inner,
                 bool ratio, MHCounter& mc) {
  ++mc.remainder_coins;
  return layer_bessel_coin(p.times, p.positions, p.mt.minimum, outer, inner,
                           ratio, p.mi, p.mt.left, p.mt.right);
}
Real log_band(double x, double y, double low, double high) {
  Real lp = -2 * (Real(x) - low) * (Real(y) - low),
       lh = -2 * (Real(x) - high) * (Real(y) - high);
  return lh + logl(-expm1l(lp - lh));
}
std::vector<double> gap(double t0, double x, double t1, double y, double L,
                        double U, double l, double u, bool must_exit,
                        const std::vector<double>& times, MHCounter& mc,
                        int depth = 0) {
  if (times.empty()) return {};
  double h = t1 - t0, scale = std::sqrt(h), base = std::min(x, y);
  double sx = (x - base) / scale, sy = (y - base) / scale,
         sl = (L - base) / scale, su = (U - base) / scale;
  double il = (l - base) / scale, iu = (u - base) / scale;
  std::vector<double> local;
  for (double t : times) local.push_back((t - t0) / h);
  bool excursion = must_exit && sx > il && sx < iu && sy > il && sy < iu;
  // A cheap local BB proposal is safe when a certified lower bound guarantees
  // acceptance above 1/2. This never retries the rare whole-layer event.
  if (!excursion && survival_bounds(1, sx, sy, sl, su, 1).lo > .5L) {
    for (long long attempt = 0; attempt < 10000000; ++attempt) {
      ++mc.remainder_trials;
      if (attempt % 1000 == 0) checkUserInterrupt();
      auto values = bb(local, 0, sx, 1, sy);
      bool ok = true;
      double last = 0, previous = sx;
      for (size_t k = 0; k <= values.size(); ++k) {
        double next = k == values.size() ? 1 : local[k],
               value = k == values.size() ? sy : values[k];
        ++mc.remainder_coins;
        if (!containment_coin(unif(), next - last, previous, value, sl, su)) {
          ok = false;
          break;
        }
        last = next;
        previous = value;
      }
      if (ok) {
        for (double& v : values) v = base + scale * v;
        return values;
      }
    }
    stop("Local contained bridge proposal budget exceeded");
  }
  Real lp = 0, lm = 0;
  if (excursion) {
    lp = log_band(sx, sy, sl, il);
    lm = log_band(-sx, -sy, -su, -iu);
  }
  // Conditioning on the less likely one-sided survival removes a nearly
  // impossible boundary-avoidance event before testing the opposite side.
  Real lower = -expm1l(-2 * (Real(sx) - sl) * (Real(sy) - sl));
  Real upper = -expm1l(-2 * (Real(su) - sx) * (Real(su) - sy));
  if (!excursion && lower < .1L && upper < .1L) {
    // Opposite near-boundary endpoints make BOTH one-sided survival events
    // rare. Reveal a midpoint using a scaled killed-kernel product, then
    // independently refine its contained halves. On a half-duration bridge,
    // survival <= 1-exp(-4*d_endpoint*d_midpoint) <= 4*d_endpoint*width.
    if (depth >= 100)
      stop("Conditional contained bridge recursion exceeded numerical depth");
    Real width = Real(su) - sl, dx = std::min(Real(sx) - sl, Real(su) - sx),
         dy = std::min(Real(sy) - sl, Real(su) - sy);
    Real envelope =
        std::min(Real(1), 4 * dx * width) * std::min(Real(1), 4 * dy * width);
    if (!(envelope > 0)) stop("Conditional midpoint envelope underflow");
    double middle = 0;
    bool accepted = false;
    for (long long attempt = 0; attempt < 10000000; ++attempt) {
      ++mc.remainder_trials;
      if (attempt % 1000 == 0) checkUserInterrupt();
      middle = norm((sx + sy) / 2, .25);
      if (middle <= sl || middle >= su) continue;
      ++mc.remainder_coins;
      Real uniform = unif();
      bool resolved = false;
      for (int n = 1; n <= 8192; n *= 2) {
        auto a = survival_bounds(.5, sx, middle, sl, su, n),
             b = survival_bounds(.5, middle, sy, sl, su, n);
        Real lo = clamp(a.lo * b.lo / envelope),
             hi = clamp(a.hi * b.hi / envelope);
        if (uniform < lo) {
          resolved = true;
          accepted = true;
          break;
        }
        if (uniform > hi) {
          resolved = true;
          break;
        }
      }
      if (!resolved)
        stop(
            "Conditional midpoint coin unresolved at floating-point precision");
      if (accepted) break;
    }
    if (!accepted)
      stop("Conditional midpoint proposal budget exceeded; no approximation");
    std::vector<double> left, right;
    size_t split = 0;
    while (split < local.size() && local[split] < .5)
      left.push_back(local[split++]);
    size_t first_right = split;
    if (first_right < local.size() && local[first_right] == .5) ++first_right;
    right.assign(local.begin() + first_right, local.end());
    auto lv =
        gap(0, sx, .5, middle, sl, su, il, iu, false, left, mc, depth + 1);
    auto rv =
        gap(.5, middle, 1, sy, sl, su, il, iu, false, right, mc, depth + 1);
    std::vector<double> values;
    values.insert(values.end(), lv.begin(), lv.end());
    if (first_right > split) values.push_back(middle);
    values.insert(values.end(), rv.begin(), rv.end());
    for (double& v : values) v = base + scale * v;
    return values;
  }
  for (long long attempt = 0; attempt < 10000000; ++attempt) {
    ++mc.remainder_trials;
    if (attempt % 1000 == 0) checkUserInterrupt();
    double sign;
    if (excursion) {
      Real mx = std::max(lp, lm),
           p = expl(lp - mx) / (expl(lp - mx) + expl(lm - mx));
      sign = unif() < p ? 1 : -1;
    } else
      sign = lower <= upper ? 1 : -1;
    double bb = std::min(sign * sx, sign * sy), xx = sign * sx - bb,
           yy = sign * sy - bb;
    double low = sign > 0 ? sl - bb : -su - bb,
           high = excursion ? (sign > 0 ? il - bb : -iu - bb) : 0;
    double outer = sign > 0 ? su - bb : -sl - bb,
           inner = sign > 0 ? iu - bb : -il - bb;
    auto p = propose_minimum(xx, yy, low, high, local);
    if (*std::max_element(p.values.begin(), p.values.end()) >= outer) continue;
    if (!bessel_coin(p, outer, inner, false, mc)) continue;
    if (excursion && !bessel_coin(p, outer, inner, true, mc) && unif() >= .5)
      continue;
    for (double& q : p.values) q = base + scale * sign * (q + bb);
    return p.values;
  }
  stop(
      "Conditional Bessel bridge proposal budget exceeded; no approximate "
      "fallback");
  return {};
}
}  // namespace conditional_bridge
std::vector<double> reveal(const AugSegment& z,
                           const std::vector<double>& queries, MHCounter& mc) {
  if (queries.empty()) return {};
  std::vector<double> t{z.s.t0}, x{z.s.x0};
  // A floating-time collision queries one path value; its Poisson factors keep
  // their full multiplicity in z.s.xp and the augmented target.
  for (size_t j = 0; j < z.pt.size(); ++j) {
    if (z.pt[j] == t.back()) {
      if (z.s.xp[j] != x.back())
        stop("Inconsistent repeated conditional bridge query");
    } else {
      t.push_back(z.pt[j]);
      x.push_back(z.s.xp[j]);
    }
  }
  t.push_back(z.s.t1);
  x.push_back(z.s.x1);
  if (t.size() != x.size()) stop("Conditional bridge skeleton length mismatch");
  for (size_t k = 0; k < t.size(); ++k) {
    if (!(x[k] > z.s.L && x[k] < z.s.U)) stop("Retained point outside layer");
    if (k && !(t[k] > t[k - 1])) stop("Unordered retained bridge times");
  }
  for (size_t k = 0; k < queries.size(); ++k)
    if (queries[k] < t.front() || queries[k] > t.back() ||
        (k && queries[k] <= queries[k - 1]))
      stop("Invalid conditional query times");
  int first = -1;
  if (z.layer_index > 1)
    first = conditional_bridge::first_exit(t, x, z.s.L, z.s.U, z.inner_L,
                                           z.inner_U, mc);
  std::vector<double> out(queries.size());
  size_t qi = 0;
  for (size_t k = 1; k < t.size(); ++k) {
    while (qi < queries.size() && queries[qi] == t[k - 1]) out[qi++] = x[k - 1];
    size_t start = qi;
    std::vector<double> local;
    while (qi < queries.size() && queries[qi] < t[k])
      local.push_back(queries[qi++]);
    bool before = first >= 0 && int(k) - 1 < first;
    auto q = conditional_bridge::gap(t[k - 1], x[k - 1], t[k], x[k],
                                     before ? z.inner_L : z.s.L,
                                     before ? z.inner_U : z.s.U, z.inner_L,
                                     z.inner_U, int(k) - 1 == first, local, mc);
    std::copy(q.begin(), q.end(), out.begin() + start);
  }
  while (qi < queries.size() && queries[qi] == t.back()) out[qi++] = x.back();
  if (qi != queries.size()) stop("Conditional queries outside segment");
  return out;
}
#endif
