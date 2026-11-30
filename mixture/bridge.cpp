#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <queue>
#include <utility>
#include <vector>

using namespace Rcpp;

namespace algorithm2 {

using Vec = std::array<double, 2>;

struct State {
  double x;
  int sign;
};

struct Piece {
  State start;
  std::vector<double> flips;
};

struct Path {
  double duration, speed;
  // At each key, cache the position and the velocity just after the event.
  std::array<std::map<double, State>, 2> coordinate;

  State at(int d, double t) const {
    auto e = std::prev(coordinate[d].upper_bound(t));
    return {e->second.x + speed * e->second.sign * (t - e->first), e->second.sign};
  }

  Piece restrict(int d, double a, double b) const {
    Piece out{at(d, a), {}};
    auto end = coordinate[d].lower_bound(b);
    for (auto e = coordinate[d].upper_bound(a); e != end; ++e) out.flips.push_back(e->first);
    return out;
  }

  void replace(int d, double a, double b, const Piece& piece) {
    auto& events = coordinate[d];
    auto right = events.lower_bound(b);
    events.erase(events.upper_bound(a), right);
    auto state = piece.start;
    if (a == 0) events[0] = state;
    double previous = a;
    for (double t : piece.flips) {
      state.x += speed * state.sign * (t - previous);
      state.sign = -state.sign;
      events.emplace_hint(right, t, state);
      previous = t;
    }
  }
};

void check(bool condition, const char* message) {
  if (!condition) stop(message);
}

std::vector<double> validate_data(const NumericMatrix& y, const NumericVector& times) {
  check(y.ncol() == 2 && y.nrow() >= 2 && times.size() == y.nrow() && times[0] == 0,
        "Supply two observation columns and matching times beginning at zero");
  for (int i = 0; i < times.size(); ++i) {
    check(std::isfinite(times[i]) && (i == 0 || times[i] > times[i - 1]) &&
            std::isfinite(y(i, 0)) && std::isfinite(y(i, 1)),
          "Observations must be finite and times strictly increasing");
  }
  return as<std::vector<double>>(times);
}

void positive(double value, const char* message) {
  check(std::isfinite(value) && value > 0, message);
}

double expit(double x) {
  if (x >= 0) return 1 / (1 + std::exp(-x));
  const double e = std::exp(x);
  return e / (1 + e);
}

Piece telegraph_bridge(State start, double a, double b, double C, double D,
                       int final_sign, double reference_rate) {
  const double h = b - a;
  check(C > 0 && D > 0 && std::abs(C + D - h) < 1e-10 * (1 + h),
        "Bridge occupations are incompatible with the duration");
  // Interior bridge count law. This is the conditional Poisson-pair
  // rejection sampler used in src/zigzag.cpp and src/earthquake.cpp.
  const int shift = start.sign == final_sign ? 1 : 0;
  const double z = reference_rate * std::sqrt(C) * std::sqrt(D);
  check(std::isfinite(z) && z > 0 && z < 100000, "Invalid bridge count parameter");
  const int mode = std::max(shift, static_cast<int>(std::floor(z)));
  const double envelope = R::dpois(mode, z, true);
  int k = 0, tries = 0;
  do {
    k = static_cast<int>(R::rpois(z));
    check(++tries <= 1000000, "Bridge count sampler failed");
  } while (std::log(R::runif(0, 1)) > R::dpois(k + shift, z, true) - envelope);
  const int nc = k + 1 + shift, nd = k + 1, n = nc + nd - 1;
  std::vector<double> c(nc), d(nd);
  double sc = 0, sd = 0;
  for (double& w : c) { w = R::rexp(1); sc += w; }
  for (double& w : d) { w = R::rexp(1); sd += w; }
  Piece out{start, {}};
  out.flips.reserve(n);
  double t = a;
  for (int j = 0; j < n; ++j) {
    const double u = t + (j % 2 ? D * d[j / 2] / sd : C * c[j / 2] / sc);
    check(u > t && u < b, "Bridge lost floating-point time resolution");
    out.flips.push_back(u);
    t = u;
  }
  return out;
}

Piece telegraph_forward(State start, double a, double b, double reference_rate) {
  Piece out{start, {}};
  double t = a;
  while (true) {
    const double next = t + R::rexp(1 / reference_rate);
    if (next >= b) break;
    check(next > t, "Homogeneous simulation lost floating-point time resolution");
    out.flips.push_back(next);
    t = next;
  }
  return out;
}

Piece free_left(State end, double b, double speed, double reference_rate) {
  // The homogeneous telegraph law is reversed by changing velocity sign.
  Piece reversed = telegraph_forward({end.x, -end.sign}, 0, b, reference_rate);
  State state = reversed.start;
  double previous = 0;
  for (double t : reversed.flips) {
    state.x += speed * state.sign * (t - previous);
    state.sign = -state.sign;
    previous = t;
  }
  state.x += speed * state.sign * (b - previous);
  state.sign = -state.sign;
  Piece out{state, {}};
  for (auto e = reversed.flips.rbegin(); e != reversed.flips.rend(); ++e)
    out.flips.push_back(b - *e);
  return out;
}

struct Component {
  Vec mean;
  double xx, xy, yy, log_mass;

  Vec multiply(Vec v) const { return {xx * v[0] + xy * v[1], xy * v[0] + yy * v[1]}; }
  Vec gradient(Vec x) const { return multiply({x[0] - mean[0], x[1] - mean[1]}); }
  double log_density(Vec x, Vec g) const {
    return log_mass - .5 * ((x[0] - mean[0]) * g[0] + (x[1] - mean[1]) * g[1]);
  }
};

struct Model {
  std::array<Component, 2> component;
  double refresh;

  Model(const NumericMatrix& means, const List& covariances, double left_weight, double gamma)
    : refresh(gamma) {
    positive(refresh, "The refresh rate must be positive");
    check(means.nrow() == 2 && means.ncol() == 2 && covariances.size() == 2 &&
            left_weight > 0 && left_weight < 1, "Invalid Gaussian mixture");
    for (int j = 0; j < 2; ++j) {
      const NumericMatrix S = covariances[j];
      check(S.nrow() == 2 && S.ncol() == 2, "Invalid covariance dimensions");
      const double xx = S(0, 0), yy = S(1, 1), xy = (S(0, 1) + S(1, 0)) / 2;
      const double determinant = xx * yy - xy * xy;
      check(xx > 0 && yy > 0 && determinant > 0 && std::isfinite(determinant) &&
              std::abs(S(0, 1) - S(1, 0)) < 1e-10 &&
              std::isfinite(means(j, 0)) && std::isfinite(means(j, 1)),
            "Mixture covariances must be symmetric positive definite");
      const double w = j == 0 ? left_weight : 1 - left_weight;
      component[j] = {{means(j, 0), means(j, 1)}, yy / determinant, -xy / determinant,
                       xx / determinant, std::log(w) - .5 * std::log(determinant)};
    }
  }

  double log_stationary(Vec x) const {
    const double a = component[0].log_density(x, component[0].gradient(x));
    const double b = component[1].log_density(x, component[1].gradient(x));
    return std::max(a, b) + std::log1p(std::exp(-std::abs(a - b))) -
      1.8378770664093455;
  }
};

// On a straight segment, each component's directional derivative is affine
// and the log responsibility odds are quadratic.
struct Line {
  Vec first, second, first_slope, second_slope;
  double odds0, odds1, odds2;

  Line(const Model& model, Vec x, Vec v) {
    const Component& a = model.component[0];
    const Component& b = model.component[1];
    const Vec ga = a.gradient(x), gb = b.gradient(x);
    const Vec ha = a.multiply(v), hb = b.multiply(v);
    for (int d = 0; d < 2; ++d) {
      first[d] = v[d] * ga[d];
      second[d] = v[d] * gb[d];
      first_slope[d] = v[d] * ha[d];
      second_slope[d] = v[d] * hb[d];
    }
    odds0 = a.log_density(x, ga) - b.log_density(x, gb);
    odds1 = second[0] - first[0] + second[1] - first[1];
    odds2 = second_slope[0] - first_slope[0] + second_slope[1] - first_slope[1];
  }

  double odds(double t) const { return odds0 + t * (odds1 + t * odds2 / 2); }

  Vec directional(double t) const {
    const double u = odds(t);
    const double r1 = expit(u), r2 = expit(-u);
    return {r1 * (first[0] + first_slope[0] * t) + r2 * (second[0] + second_slope[0] * t),
            r1 * (first[1] + first_slope[1] * t) + r2 * (second[1] + second_slope[1] * t)};
  }

  Vec hazard(double t) const {
    const Vec g = directional(t);
    return {std::max(0.0, g[0]), std::max(0.0, g[1])};
  }
};

struct Interval {
  const Line* line;
  double a, b, lower, upper;
  bool old;
  double span() const { return upper - lower; }
  bool operator<(const Interval& other) const { return span() < other.span(); }
};

double linear_positive_integral(double a, double b, double h) {
  if (a <= 0 && b <= 0) return 0;
  if (a >= 0 && b >= 0) return h * (a + b) / 2;
  const double high = std::max(a, b);
  return .5 * h * high * (high / std::abs(b - a));
}

Interval enclosure(const Line& line, double a, double b, bool old, Vec* coordinate_upper = nullptr) {
  const double h = b - a, oa = line.odds(a), ob = line.odds(b);
  double lo = std::min(oa, ob), hi = std::max(oa, ob);
  if (line.odds2 != 0) {
    const double t = -line.odds1 / line.odds2;
    if (a < t && t < b) {
      const double u = line.odds(t);
      lo = std::min(lo, u);
      hi = std::max(hi, u);
    }
  }
  const double nearest = lo > 0 ? lo : hi < 0 ? hi : 0;
  const double r_product = expit(nearest) * expit(-nearest);
  const double one_minus_2r = std::tanh(std::max(std::abs(lo), std::abs(hi)) / 2);
  const double odds_prime = std::max(std::abs(line.odds1 + a * line.odds2),
                                    std::abs(line.odds1 + b * line.odds2));
  const double r_prime = r_product * odds_prime;
  const double r_second = r_product *
    (std::abs(line.odds2) + one_minus_2r * odds_prime * odds_prime);
  const Vec ga = line.directional(a), gb = line.directional(b);
  double lower = 0, upper = 0;
  for (int d = 0; d < 2; ++d) {
    if (coordinate_upper) (*coordinate_upper)[d] = 0;
    const double diff = line.first[d] - line.second[d];
    const double slope = line.first_slope[d] - line.second_slope[d];
    const double difference = std::max(std::abs(diff + a * slope), std::abs(diff + b * slope));
    const double curvature = r_second * difference + 2 * r_prime * std::abs(slope);
    const double roundoff = 128 * std::numeric_limits<double>::epsilon() *
      (1 + std::abs(ga[d]) + std::abs(gb[d]));
    if (std::max(ga[d], gb[d]) + curvature * h * h / 8 + roundoff <= 0) continue;
    const double baseline = linear_positive_integral(ga[d], gb[d], h);
    // Integrate the secant error envelope K * (t-a) * (b-t) / 2.
    const double error = curvature * h * h * h / 12 + roundoff * h;
    lower += std::max(0.0, baseline - error);
    upper += baseline + error;
    if (coordinate_upper) (*coordinate_upper)[d] = baseline + error;
  }
  return {&line, a, b, lower, upper, old};
}

struct Segment {
  Line line;
  double duration;
};

struct QuadratureAudit {
  size_t path_decisions = 0;
  size_t parameter_decisions = 0;
  size_t path_fallbacks = 0;
  size_t parameter_fallbacks = 0;
  size_t integration_calls = 0;
};

// Each forked chain maintains its own counters.
QuadratureAudit quadrature_audit;

struct Score {
  double event_log = 0;
  std::vector<Segment> segments;
};

template <typename SegmentVisitor, typename EventVisitor>
void visit_marked_path(const std::array<Piece, 2>& pieces, const Model& model,
                       double speed, double a, double b,
                       SegmentVisitor visit_segment, EventVisitor visit_event) {
  Vec x{pieces[0].start.x, pieces[1].start.x};
  Vec v{speed * pieces[0].start.sign, speed * pieces[1].start.sign};
  std::array<size_t, 2> i{0, 0};
  double last = a;
  while (last < b) {
    const double t0 = i[0] < pieces[0].flips.size() ? pieces[0].flips[i[0]] : b;
    const double t1 = i[1] < pieces[1].flips.size() ? pieces[1].flips[i[1]] : b;
    const double next = std::min(t0, t1);
    const double h = next - last;
    check(h > 0, "Nonpositive path segment");
    const Line line(model, x, v);
    visit_segment(line, h);
    x[0] += v[0] * h;
    x[1] += v[1] * h;
    if (next < b) {
      const Vec endpoint = line.directional(h);
      for (int d = 0; d < 2; ++d) {
        if (d == 0 ? t0 == next : t1 == next) {
          visit_event(std::max(0.0, endpoint[d]));
          v[d] = -v[d];
          ++i[d];
        }
      }
    }
    last = next;
  }
}

Score path_score(const std::array<Piece, 2>& pieces, const Model& model,
                 double speed, double a, double b) {
  Score result;
  result.segments.reserve(pieces[0].flips.size() + pieces[1].flips.size() + 1);
  visit_marked_path(pieces, model, speed, a, b,
    [&](const Line& line, double duration) { result.segments.push_back({line, duration}); },
    [&](double canonical_rate) { result.event_log += std::log(model.refresh + canonical_rate); });
  return result;
}

bool decide(double nonintegral_ratio, const Score& old, const Score& proposed,
            double log_uniform, size_t& refinements, double fallback_tolerance,
            bool parameter_move);

Vec gauss(const Line& f, double a, double b, bool higher) {
  const double mid = (a + b) / 2, width = (b - a) / 2;
  const Vec center = f.hazard(mid);
  Vec out;
  if (!higher) {
    const double radius = .7745966692414834 * width;
    const Vec left = f.hazard(mid - radius), right = f.hazard(mid + radius);
    for (int d = 0; d < 2; ++d)
      out[d] = width * (.8888888888888889 * center[d] + .5555555555555556 * (left[d] + right[d]));
    return out;
  }
  const double r1 = .5384693101056831 * width, r2 = .9061798459386640 * width;
  const Vec l1 = f.hazard(mid - r1), r1v = f.hazard(mid + r1);
  const Vec l2 = f.hazard(mid - r2), r2v = f.hazard(mid + r2);
  for (int d = 0; d < 2; ++d)
    out[d] = width * (.5688888888888889 * center[d] + .4786286704993665 * (l1[d] + r1v[d]) +
                      .2369268850561891 * (l2[d] + r2v[d]));
  return out;
}

double integrate(const Line& line, double a, double b, double tolerance, int depth = 0) {
  if (line.first == line.second && line.first_slope == line.second_slope) {
    double total = 0;
    for (int d = 0; d < 2; ++d)
      total += linear_positive_integral(line.first[d] + line.first_slope[d] * a,
                                        line.first[d] + line.first_slope[d] * b, b - a);
    return total;
  }
  const Vec low_order = gauss(line, a, b, false);
  const Vec high_order = gauss(line, a, b, true);
  if (depth >= 28) return high_order[0] + high_order[1];
  if (std::abs(high_order[0] - low_order[0]) + std::abs(high_order[1] - low_order[1]) < tolerance) {
    if (high_order[0] > 0 && high_order[1] > 0) return high_order[0] + high_order[1];
    // Check each coordinate: a small positive tail can fall beyond both
    // sets of nodes even when the other coordinate's rate is positive.
    Vec upper;
    enclosure(line, a, b, false, &upper);
    if ((high_order[0] > 0 || upper[0] < tolerance / 2) &&
        (high_order[1] > 0 || upper[1] < tolerance / 2)) return high_order[0] + high_order[1];
  }
  const double mid = (a + b) / 2;
  return integrate(line, a, mid, tolerance / 2, depth + 1) +
    integrate(line, mid, b, tolerance / 2, depth + 1);
}

double integrated_score(const Score& score, double tolerance) {
  ++quadrature_audit.integration_calls;
  double result = 0;
  for (const auto& leg : score.segments)
    result += integrate(leg.line, 0, leg.duration, tolerance * std::max(1.0, leg.duration));
  return result;
}

bool decide(double nonintegral_ratio, const Score& old, const Score& proposed,
            double log_uniform, size_t& refinements, double fallback_tolerance,
            bool parameter_move) {
  auto& decisions = parameter_move ? quadrature_audit.parameter_decisions : quadrature_audit.path_decisions;
  ++decisions;
  std::vector<Interval> bounds;
  bounds.reserve(old.segments.size() + proposed.segments.size());
  double lower = nonintegral_ratio, upper = nonintegral_ratio;
  const auto add = [&](const Interval& node) {
    lower += node.old ? node.lower : -node.upper;
    upper += node.old ? node.upper : -node.lower;
  };
  const auto initialize = [&](const Score& score, bool previous) {
    for (const auto& leg : score.segments) {
      const Interval node = enclosure(leg.line, 0, leg.duration, previous);
      add(node);
      bounds.push_back(node);
    }
  };
  initialize(old, true);
  initialize(proposed, false);
  if (log_uniform < lower) return true;
  if (log_uniform > upper) return false;
  std::priority_queue<Interval> queue(std::less<Interval>(), std::move(bounds));
  for (int iteration = 0; iteration < 100000; ++iteration) {
    const Interval node = queue.top();
    queue.pop();
    const double split = (node.a + node.b) / 2;
    if (split == node.a || split == node.b || upper - lower < 1e-11) break;
    lower -= node.old ? node.lower : -node.upper;
    upper -= node.old ? node.upper : -node.lower;
    const Interval first = enclosure(*node.line, node.a, split, node.old);
    const Interval second = enclosure(*node.line, split, node.b, node.old);
    add(first);
    add(second);
    ++refinements;
    if (log_uniform < lower) return true;
    if (log_uniform > upper) return false;
    queue.push(first);
    queue.push(second);
  }
  // Floating-point tie or pathological refinement. Return an adaptively
  // integrated decision at the requested per-segment tolerance.
  auto& fallbacks = parameter_move ? quadrature_audit.parameter_fallbacks : quadrature_audit.path_fallbacks;
  ++fallbacks;
  return log_uniform < nonintegral_ratio + integrated_score(old, fallback_tolerance) -
    integrated_score(proposed, fallback_tolerance);
}

double observation_ratio(const Piece& old, const Piece& proposed, double a, double b,
                         const std::vector<double>& times, const NumericMatrix& y,
                         int coordinate, double speed, double sigma, bool update_right) {
  const auto first = std::lower_bound(times.begin(), times.end(), a);
  const auto end = update_right ? times.end() : std::lower_bound(first, times.end(), b);
  size_t current = 0, candidate = 0;
  State old_state = old.start, new_state = proposed.start;
  double old_time = a, new_time = a, sum = 0;
  for (auto t = first; t != end; ++t) {
    while (current < old.flips.size() && old.flips[current] <= *t) {
      old_state.x += speed * old_state.sign * (old.flips[current] - old_time);
      old_state.sign = -old_state.sign;
      old_time = old.flips[current++];
    }
    while (candidate < proposed.flips.size() && proposed.flips[candidate] <= *t) {
      new_state.x += speed * new_state.sign * (proposed.flips[candidate] - new_time);
      new_state.sign = -new_state.sign;
      new_time = proposed.flips[candidate++];
    }
    const double measured = y(t - times.begin(), coordinate);
    const double residual_old = measured - old_state.x - speed * old_state.sign * (*t - old_time);
    const double residual_new = measured - new_state.x - speed * new_state.sign * (*t - new_time);
    sum += (residual_old - residual_new) * (residual_old + residual_new);
  }
  return sum / (2 * sigma * sigma);
}

struct Counters {
  size_t proposed = 0, accepted = 0, moved = 0, ballistic = 0, refinements = 0;
};

void update(Path& p, int d, double a, double b, const Model& model,
            const std::vector<double>& times, const NumericMatrix& y, double sigma,
            double reference_rate, bool left, bool right, Counters& counters, double tolerance) {
  ++counters.proposed;
  std::array<Piece, 2> pieces{p.restrict(0, a, b), p.restrict(1, a, b)};
  const Piece& old = pieces[d];
  Piece proposed;
  if (left) proposed = free_left(p.at(d, b), b, p.speed, reference_rate);
  else if (right) proposed = telegraph_forward(old.start, a, b, reference_rate);
  else {
    if (old.flips.empty()) {
      ++counters.ballistic;
      ++counters.accepted;
      return;
    }
    // Use the old straight-leg occupation lengths to avoid cancellation
    // near the ballistic boundary. They determine both endpoint positions.
    double C = 0, D = 0, previous = a;
    for (size_t j = 0; j <= old.flips.size(); ++j) {
      const double next = j < old.flips.size() ? old.flips[j] : b;
      (j % 2 == 0 ? C : D) += next - previous;
      previous = next;
    }
    const int end_sign = old.start.sign * (old.flips.size() % 2 ? -1 : 1);
    proposed = telegraph_bridge(old.start, a, b, C, D, end_sign, reference_rate);
  }
  if (proposed.flips == old.flips && proposed.start.x == old.start.x && proposed.start.sign == old.start.sign) {
    ++counters.accepted;
    return;
  }
  double nonintegral_ratio = observation_ratio(old, proposed, a, b, times, y, d, p.speed, sigma, right) -
    (static_cast<double>(proposed.flips.size()) - old.flips.size()) * std::log(reference_rate);
  if (left) {
    Vec pos{pieces[0].start.x, pieces[1].start.x};
    const double initial = model.log_stationary(pos);
    pos[d] = proposed.start.x;
    nonintegral_ratio += model.log_stationary(pos) - initial;
  }
  const Score before = path_score(pieces, model, p.speed, a, b);
  pieces[d] = proposed;
  const Score after = path_score(pieces, model, p.speed, a, b);
  nonintegral_ratio += after.event_log - before.event_log;
  if (decide(nonintegral_ratio, before, after, std::log(R::runif(0, 1)), counters.refinements, tolerance, false)) {
    p.replace(d, a, b, proposed);
    ++counters.accepted;
    ++counters.moved;
  }
}

} // namespace algorithm2

// [[Rcpp::export]]
NumericVector algorithm2_quadrature_audit(bool reset = false) {
  using namespace algorithm2;
  if (reset) quadrature_audit = QuadratureAudit{};
  return NumericVector::create(
    _["path_decisions"] = double(quadrature_audit.path_decisions),
    _["parameter_decisions"] = double(quadrature_audit.parameter_decisions),
    _["path_fallbacks"] = double(quadrature_audit.path_fallbacks),
    _["parameter_fallbacks"] = double(quadrature_audit.parameter_fallbacks),
    _["integration_calls"] = double(quadrature_audit.integration_calls));
}

// [[Rcpp::export]]
SEXP algorithm2_initialize(NumericMatrix y, NumericVector times, double speed, double reference_rate) {
  using namespace algorithm2;
  const auto t = validate_data(y, times);
  positive(speed, "Speed must be positive");
  positive(reference_rate, "The reference rate must be positive");
  XPtr<Path> p(new Path{t.back(), speed, {}}, true);
  for (int d = 0; d < 2; ++d) {
    State state{y(0, d), R::runif(0, 1) < .5 ? -1 : 1};
    p->coordinate[d][0] = state;
    for (size_t i = 1; i < t.size(); ++i) {
      const double a = t[i - 1], b = t[i], h = b - a;
      const double dx = std::max(-.95 * speed * h, std::min(.95 * speed * h, y(i, d) - state.x));
      const double C = (h + state.sign * dx / speed) / 2;
      const int right_sign = R::runif(0, 1) < .5 ? -1 : 1;
      const Piece section = telegraph_bridge(state, a, b, C, h - C, right_sign, reference_rate);
      p->replace(d, a, b, section);
      state = p->at(d, b);
    }
  }
  return p;
}

// [[Rcpp::export]]
List algorithm2_sweep(SEXP path, NumericMatrix y, NumericVector times,
                      NumericMatrix means, List covariances, double left_weight,
                      double refresh, double reference_rate, int mesh_pairs,
                      double noise = .14, double integral_tolerance = 1e-9) {
  using namespace algorithm2;
  auto t = validate_data(y, times);
  XPtr<Path> p(path);
  check(t.back() == p->duration && mesh_pairs >= 1, "Invalid checkerboard mesh or data duration");
  positive(reference_rate, "The reference rate must be positive");
  positive(noise, "Observation noise must be positive");
  positive(integral_tolerance, "Numerical tolerance must be positive");
  const Model model(means, covariances, left_weight, refresh);
  const int cells = 2 * mesh_pairs;
  std::vector<double> grid(cells + 1);
  for (int j = 0; j <= cells; ++j) grid[j] = p->duration * j / cells;
  grid.back() = p->duration;
  Counters counters;
  for (int d = 0; d < 2; ++d) {
    for (int parity = 0; parity < 2; ++parity) {
      std::vector<int> order;
      for (int j = parity; j + 2 <= cells; j += 2) {
        order.push_back(j);
      }
      for (int i = static_cast<int>(order.size()) - 1; i > 0; --i)
        std::swap(order[i], order[static_cast<int>(R::runif(0, 1) * (i + 1))]);
      for (int j : order) {
        update(*p, d, grid[j], grid[j + 2], model, t, y, noise,
               reference_rate, false, false, counters, integral_tolerance);
      }
    }
    update(*p, d, grid[cells - 1], grid[cells], model, t, y, noise,
           reference_rate, false, true, counters, integral_tolerance);
    update(*p, d, 0, grid[1], model, t, y, noise,
           reference_rate, true, false, counters, integral_tolerance);
  }
  return List::create(_["path"] = p, _["proposed"] = double(counters.proposed),
    _["accepted"] = double(counters.accepted), _["moved"] = double(counters.moved),
    _["ballistic"] = double(counters.ballistic), _["refinements"] = double(counters.refinements));
}

// [[Rcpp::export]]
double algorithm2_path_loglik(SEXP path, NumericMatrix means, List covariances,
                              double left_weight, double refresh, double integral_tolerance = 1e-9) {
  using namespace algorithm2;
  XPtr<Path> p(path);
  const Model model(means, covariances, left_weight, refresh);
  positive(integral_tolerance, "Numerical tolerance must be positive");
  const std::array<Piece, 2> pieces{p->restrict(0, 0, p->duration), p->restrict(1, 0, p->duration)};
  const Score score = path_score(pieces, model, p->speed, 0, p->duration);
  return model.log_stationary({pieces[0].start.x, pieces[1].start.x}) + score.event_log -
    2 * refresh * p->duration - integrated_score(score, integral_tolerance);
}

// [[Rcpp::export]]
bool algorithm2_parameter_accept(SEXP path, List old, List candidate, double log_prior_ratio,
                                 double log_uniform, double integral_tolerance = 1e-9) {
  using namespace algorithm2;
  XPtr<Path> p(path);
  const Model a(as<NumericMatrix>(old["means"]), as<List>(old["covariances"]),
                as<double>(old["weight"]), as<double>(old["refresh"]));
  const Model b(as<NumericMatrix>(candidate["means"]), as<List>(candidate["covariances"]),
                as<double>(candidate["weight"]), as<double>(candidate["refresh"]));
  const std::array<Piece, 2> pieces{p->restrict(0, 0, p->duration), p->restrict(1, 0, p->duration)};
  const Vec initial{pieces[0].start.x, pieces[1].start.x};
  const Score before = path_score(pieces, a, p->speed, 0, p->duration);
  const Score after = path_score(pieces, b, p->speed, 0, p->duration);
  const double ratio = log_prior_ratio + b.log_stationary(initial) - a.log_stationary(initial) +
    after.event_log - before.event_log - 2 * (b.refresh - a.refresh) * p->duration;
  size_t refinements = 0;
  return decide(ratio, before, after, log_uniform, refinements, integral_tolerance, true);
}

// [[Rcpp::export]]
List algorithm2_refresh_label_count(SEXP path, List model) {
  using namespace algorithm2;
  XPtr<Path> p(path);
  const Model parameters(as<NumericMatrix>(model["means"]), as<List>(model["covariances"]),
                         as<double>(model["weight"]), as<double>(model["refresh"]));
  const std::array<Piece, 2> pieces{p->restrict(0, 0, p->duration), p->restrict(1, 0, p->duration)};
  size_t refresh_events = 0, total_events = 0;
  visit_marked_path(pieces, parameters, p->speed, 0, p->duration,
    [](const Line&, double) {},
    [&](double canonical_rate) {
      ++total_events;
      if (R::runif(0, 1) < parameters.refresh / (parameters.refresh + canonical_rate)) {
        ++refresh_events;
      }
    });
  return List::create(_["refresh"] = static_cast<double>(refresh_events),
                      _["total"] = static_cast<double>(total_events));
}

// [[Rcpp::export]]
NumericMatrix algorithm2_path_values(SEXP path, NumericVector times) {
  using namespace algorithm2;
  XPtr<Path> p(path);
  NumericMatrix values(times.size(), 2);
  for (int i = 0; i < times.size(); ++i) {
    check(std::isfinite(times[i]) && times[i] >= 0 && times[i] <= p->duration, "Time outside path");
    for (int d = 0; d < 2; ++d) values(i, d) = p->at(d, times[i]).x;
  }
  return values;
}

// [[Rcpp::export]]
List algorithm2_path_snapshot(SEXP path) {
  using namespace algorithm2;
  XPtr<Path> p(path);
  List coordinates(2);
  for (int d = 0; d < 2; ++d) {
    const auto& events = p->coordinate[d];
    const auto start = events.begin()->second;
    NumericVector switches(events.size() - 1), switch_positions(events.size() - 1);
    size_t i = 0;
    for (auto e = std::next(events.begin()); e != events.end(); ++e, ++i) {
      switches[i] = e->first;
      switch_positions[i] = e->second.x;
    }
    coordinates[d] = List::create(_["x0"] = start.x, _["v0"] = start.sign,
                                  _["switches"] = switches, _["switch_positions"] = switch_positions);
  }
  return List::create(_["T"] = p->duration, _["speed"] = p->speed, _["coordinates"] = coordinates);
}

// [[Rcpp::export]]
SEXP algorithm2_path_restore(List snapshot) {
  using namespace algorithm2;
  const double duration = as<double>(snapshot["T"]), speed = as<double>(snapshot["speed"]);
  const List coordinates = snapshot["coordinates"];
  positive(duration, "Path duration must be positive");
  positive(speed, "Path speed must be positive");
  check(coordinates.size() == 2, "A bivariate path must have two coordinate snapshots");
  XPtr<Path> p(new Path{duration, speed, {}}, true);
  for (int d = 0; d < 2; ++d) {
    const List coordinate = coordinates[d];
    const NumericVector switches = coordinate["switches"];
    const bool has_positions = coordinate.containsElementNamed("switch_positions");
    const NumericVector positions = has_positions ?
      as<NumericVector>(coordinate["switch_positions"]) : NumericVector(0);
    check(!has_positions || switches.size() == positions.size(), "Invalid switch position cache");
    State state{as<double>(coordinate["x0"]), as<int>(coordinate["v0"])};
    check(std::isfinite(state.x) && (state.sign == -1 || state.sign == 1), "Invalid initial state");
    p->coordinate[d][0] = state;
    double previous = 0;
    for (int j = 0; j < switches.size(); ++j) {
      const double t = switches[j];
      check(t > previous && t < duration, "Switches must be strictly ordered inside (0,T)");
      state.x += speed * state.sign * (t - previous);
      if (has_positions) {
        check(std::abs(state.x - positions[j]) < 1e-8 * (1 + std::abs(state.x)),
              "Invalid cached switch position");
        state.x = positions[j];
      }
      state.sign = -state.sign;
      p->coordinate[d].emplace_hint(p->coordinate[d].end(), t, state);
      previous = t;
    }
  }
  return p;
}
