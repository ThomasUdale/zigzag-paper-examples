#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>

using Rcpp::List;
using Rcpp::NumericMatrix;
using Rcpp::stop;

namespace {

struct Point {
  double x, y;
};

struct Component {
  double mean_x, mean_y, precision_xx, precision_xy, precision_yy, log_mass;

  Point potential_gradient(Point q) const {
    const double dx = q.x - mean_x;
    const double dy = q.y - mean_y;
    return {precision_xx * dx + precision_xy * dy, precision_xy * dx + precision_yy * dy};
  }

  double log_density(Point q, Point gradient) const {
    return log_mass - 0.5 * ((q.x - mean_x) * gradient.x + (q.y - mean_y) * gradient.y);
  }
};

struct Mixture {
  std::array<Component, 2> components;

  Mixture(const NumericMatrix& means, const List& covariances, double left_weight) {
    if (means.nrow() != 2 || means.ncol() != 2 || covariances.size() != 2 ||
        !(left_weight > 0 && left_weight < 1)) {
      stop("Supply two bivariate means, two covariance matrices, and an interior mixture weight");
    }
    for (int j = 0; j < 2; ++j) {
      const NumericMatrix S = covariances[j];
      if (S.nrow() != 2 || S.ncol() != 2 ||
          !std::isfinite(means(j, 0)) || !std::isfinite(means(j, 1))) {
        stop("Mixture means and covariance matrices must be finite and bivariate");
      }
      const double xx = S(0, 0), yy = S(1, 1);
      const double xy = (S(0, 1) + S(1, 0)) / 2;
      const double determinant = xx * yy - xy * xy;
      if (!(xx > 0 && yy > 0 && determinant > 0 && std::isfinite(determinant) &&
            std::abs(S(0, 1) - S(1, 0)) < 1e-10)) {
        stop("Each component covariance must be symmetric positive definite");
      }
      const double w = j == 0 ? left_weight : 1 - left_weight;
      components[j] = {means(j, 0), means(j, 1), yy / determinant, -xy / determinant,
                       xx / determinant, std::log(w) - 0.5 * std::log(determinant)};
    }
  }

  Point potential_gradient(Point q) const {
    const Point first = components[0].potential_gradient(q);
    const Point second = components[1].potential_gradient(q);
    const double difference = components[0].log_density(q, first) -
      components[1].log_density(q, second);
    const double small = std::exp(-std::abs(difference));
    const double denom = 1 + small;
    const double a = difference >= 0 ? 1 / denom : small / denom;
    const double b = difference >= 0 ? small / denom : 1 / denom;
    return {a * first.x + b * second.x, a * first.y + b * second.y};
  }

  double zigzag_bound(Point q, Point velocity, double duration, double refresh) const {
    // The mixture gradient is a convex combination of component gradients.
    // Each component gradient along a straight leg is affine, so its extreme
    // on the remainder of the recording interval is attained at an endpoint.
    const Point endpoint{q.x + duration * velocity.x, q.y + duration * velocity.y};
    double largest_x = 0, largest_y = 0;
    for (const Component& component : components) {
      const Point start_gradient = component.potential_gradient(q);
      const Point end_gradient = component.potential_gradient(endpoint);
      largest_x = std::max(largest_x, std::max(velocity.x * start_gradient.x,
                                             velocity.x * end_gradient.x));
      largest_y = std::max(largest_y, std::max(velocity.y * start_gradient.y,
                                             velocity.y * end_gradient.y));
    }
    return 2 * refresh + largest_x + largest_y;
  }
};

void check_simulation(const NumericMatrix& initial, double interval, int steps) {
  if (initial.ncol() != 2 || initial.nrow() == 0 ||
      !(std::isfinite(interval) && interval > 0) || steps < 1) {
    stop("Supply a nonempty bivariate initial-state matrix and positive time settings");
  }
  for (double x : initial) {
    if (!std::isfinite(x)) stop("Starting positions must be finite");
  }
}

double mean_pair_distance(const NumericMatrix& draws) {
  const int n = draws.nrow();
  const double* const x = draws.begin();
  const double* const y = x + n;
  double distance = 0;
  for (int i = 1; i < n; ++i) {
    for (int j = 0; j < i; ++j) {
      const double dx = x[i] - x[j], dy = y[i] - y[j];
      distance += std::sqrt(dx * dx + dy * dy);
    }
  }
  return 2 * distance / (static_cast<double>(n) * (n - 1));
}

} // namespace

// [[Rcpp::export]]
List simulate_langevin(NumericMatrix initial, NumericMatrix means, List covariances,
                       double left_weight, double diffusivity, double interval,
                       int steps, double max_step) {
  check_simulation(initial, interval, steps);
  if (!(std::isfinite(diffusivity) && diffusivity > 0) ||
      !(std::isfinite(max_step) && max_step > 0)) {
    stop("Diffusivity and the Euler step cap must be finite and positive");
  }
  const Mixture mixture(means, covariances, left_weight);
  const int n = initial.nrow();
  const int substeps = static_cast<int>(std::ceil(interval / max_step - 1e-12));
  const double dt = interval / std::max(1, substeps);
  const double noise = std::sqrt(2 * diffusivity * dt);
  NumericMatrix x(n, steps + 1), y(n, steps + 1);
  for (int i = 0; i < n; ++i) {
    if (i % 128 == 0) Rcpp::checkUserInterrupt();
    Point q{initial(i, 0), initial(i, 1)};
    x(i, 0) = q.x;
    y(i, 0) = q.y;
    for (int k = 1; k <= steps; ++k) {
      if (k % 1024 == 0) Rcpp::checkUserInterrupt();
      for (int s = 0; s < std::max(1, substeps); ++s) {
        const Point g = mixture.potential_gradient(q);
        q.x += -diffusivity * dt * g.x + noise * R::rnorm(0, 1);
        q.y += -diffusivity * dt * g.y + noise * R::rnorm(0, 1);
      }
      x(i, k) = q.x;
      y(i, k) = q.y;
    }
  }
  return List::create(Rcpp::_["x"] = x, Rcpp::_["y"] = y);
}

// [[Rcpp::export]]
List simulate_zigzag(NumericMatrix initial, NumericMatrix means, List covariances,
                     double left_weight, double refresh, double speed,
                     double interval, int steps) {
  check_simulation(initial, interval, steps);
  if (!(std::isfinite(refresh) && refresh > 0) ||
      !(std::isfinite(speed) && speed > 0)) {
    stop("Refresh and speed must be finite and positive");
  }
  const Mixture mixture(means, covariances, left_weight);
  const int n = initial.nrow();
  NumericMatrix x(n, steps + 1), y(n, steps + 1);
  for (int i = 0; i < n; ++i) {
    if (i % 128 == 0) Rcpp::checkUserInterrupt();
    Point q{initial(i, 0), initial(i, 1)};
    Point v{R::runif(0, 1) < .5 ? speed : -speed, R::runif(0, 1) < .5 ? speed : -speed};
    x(i, 0) = q.x;
    y(i, 0) = q.y;
    for (int k = 1; k <= steps; ++k) {
      if (k % 1024 == 0) Rcpp::checkUserInterrupt();
      double remaining = interval;
      while (remaining > 0) {
        const double bound = mixture.zigzag_bound(q, v, remaining, refresh);
        const double wait = R::rexp(1 / bound);
        const double elapsed = std::min(wait, remaining);
        q.x += v.x * elapsed;
        q.y += v.y * elapsed;
        remaining -= elapsed;
        if (remaining == 0) break;
        const Point g = mixture.potential_gradient(q);
        const double rate_x = refresh + std::max(0.0, v.x * g.x);
        const double rate_y = refresh + std::max(0.0, v.y * g.y);
        if (rate_x + rate_y > bound * (1 + 1e-12)) stop("Invalid Zig-Zag thinning bound");
        const double mark = R::runif(0, bound);
        if (mark < rate_x) v.x = -v.x;
        else if (mark < rate_x + rate_y) v.y = -v.y;
      }
      x(i, k) = q.x;
      y(i, k) = q.y;
    }
  }
  return List::create(Rcpp::_["x"] = x, Rcpp::_["y"] = y);
}

// [[Rcpp::export]]
double energy_excess(NumericMatrix forecast, NumericMatrix reference) {
  if (forecast.ncol() != 2 || reference.ncol() != 2 ||
      forecast.nrow() < 2 || reference.nrow() < 2) {
    stop("Supply two independent samples, each with at least two bivariate draws");
  }
  const int n = forecast.nrow(), m = reference.nrow();
  const double* const x = forecast.begin();
  const double* const y = x + n;
  const double* const u = reference.begin();
  const double* const v = u + m;
  double cross_distance = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < m; ++j) {
      const double dx = x[i] - u[j], dy = y[i] - v[j];
      cross_distance += std::sqrt(dx * dx + dy * dy);
    }
  }
  return cross_distance / (static_cast<double>(n) * m) -
    .5 * mean_pair_distance(forecast) - .5 * mean_pair_distance(reference);
}
