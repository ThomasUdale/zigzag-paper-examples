#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace cox_data {

// Invert the cumulative rate gamma + [intercept + slope * t]_+.
double affine_wait(double intercept, double slope, double gamma, double exponential) {
  double delay = 0;
  if (intercept <= 0) {
    if (slope <= 0) return exponential / gamma;
    delay = -intercept / slope;
    const double threshold = gamma * delay;
    if (exponential <= threshold) return exponential / gamma;
    exponential -= threshold;
    intercept = 0;
  } else if (slope < 0) {
    const double crossing = -intercept / slope;
    const double threshold = (gamma + .5 * intercept) * crossing;
    if (exponential >= threshold) return crossing + (exponential - threshold) / gamma;
  }
  const double rate = gamma + intercept;
  if (slope == 0) return exponential / rate;
  const double discriminant = std::fma(2 * slope, exponential, rate * rate);
  return delay + 2 * exponential / (rate + std::sqrt(discriminant));
}

std::vector<std::vector<double>> gaussian_switches(const Rcpp::NumericMatrix& precision,
                                                   const Rcpp::NumericMatrix& initial,
                                                   bool diagonal, double gamma, double horizon) {
  const int dimension = initial.nrow();
  std::vector<std::vector<double>> switches(dimension);
  if (diagonal) {
    for (int j = 0; j < dimension; ++j) {
      double time = 0;
      double signed_gradient = initial(j, 1) * precision(j, j) * initial(j, 0);
      for (;;) {
        const double wait = affine_wait(signed_gradient, precision(j, j), gamma, R::rexp(1));
        const double next = time + wait;
        if (next >= horizon) break;
        if (!std::isfinite(next) || next <= time) Rcpp::stop("Invalid Gaussian switch time");
        signed_gradient = -(signed_gradient + precision(j, j) * wait);
        switches[j].push_back(next);
        time = next;
      }
    }
    return switches;
  }

  std::vector<double> velocity(dimension), gradient(dimension, 0), slope(dimension, 0);
  for (int j = 0; j < dimension; ++j) {
    velocity[j] = initial(j, 1);
    for (int i = 0; i < dimension; ++i) {
      gradient[i] += precision(i, j) * initial(j, 0);
      slope[i] += precision(i, j) * velocity[j];
    }
  }
  double time = 0;
  for (;;) {
    double next_wait = std::numeric_limits<double>::infinity();
    int flipped = -1;
    for (int j = 0; j < dimension; ++j) {
      const double wait = affine_wait(velocity[j] * gradient[j], velocity[j] * slope[j], gamma,
                                      R::rexp(1));
      if (!std::isfinite(wait) || wait <= 0) Rcpp::stop("Invalid Gaussian switching clock");
      if (wait < next_wait) {
        next_wait = wait;
        flipped = j;
      }
    }
    const double next = time + next_wait;
    if (next >= horizon) break;
    if (next <= time) Rcpp::stop("Gaussian switching clock lost time resolution");
    const double velocity_change = -2 * velocity[flipped];
    for (int j = 0; j < dimension; ++j) {
      gradient[j] += slope[j] * next_wait;
      slope[j] += precision(j, flipped) * velocity_change;
    }
    velocity[flipped] += velocity_change;
    switches[flipped].push_back(next);
    time = next;
  }
  return switches;
}

std::vector<double> cox_observations(double position, double velocity,
                                     const std::vector<double>& switches,
                                     double log_alpha, double beta, double horizon) {
  std::vector<double> observations;
  double left = 0;
  for (size_t i = 0; i <= switches.size(); ++i) {
    const double right = i == switches.size() ? horizon : switches[i];
    const double duration = right - left;
    const double log_rate = log_alpha + beta * position;
    const double log_bound = log_rate + std::max(0., beta * velocity * duration);
    const double bound = std::exp(log_bound);
    if (!std::isfinite(bound) || bound <= 0) Rcpp::stop("Invalid Cox simulation rate");
    for (double offset = R::rexp(1 / bound); offset < duration;) {
      if (std::log(R::runif(0, 1)) <= log_rate + beta * velocity * offset - log_bound) {
        observations.push_back(left + offset);
      }
      const double next = offset + R::rexp(1 / bound);
      if (next <= offset) Rcpp::stop("Cox simulation clock lost time resolution");
      offset = next;
    }
    position += velocity * duration;
    velocity = -velocity;
    left = right;
  }
  return observations;
}

}  // namespace cox_data

// [[Rcpp::export]]
Rcpp::List cox_generate_data(Rcpp::NumericVector initial_x, Rcpp::NumericMatrix Q,
                             Rcpp::NumericVector log_alpha, double beta, double gamma, double T) {
  const int dimension = initial_x.size();
  if (dimension < 1 || Q.nrow() != dimension || Q.ncol() != dimension ||
      log_alpha.size() != dimension || !std::isfinite(beta) ||
      !std::isfinite(gamma) || gamma <= 0 || !std::isfinite(T) || T <= 0) {
    Rcpp::stop("Invalid Cox simulation inputs");
  }
  bool diagonal = true;
  Rcpp::NumericMatrix initial(dimension, 2);
  for (int j = 0; j < dimension; ++j) {
    if (!std::isfinite(initial_x[j]) || !std::isfinite(log_alpha[j]) || Q(j, j) <= 0) {
      Rcpp::stop("Invalid Gaussian precision or initial state");
    }
    initial(j, 0) = initial_x[j];
    initial(j, 1) = R::runif(0, 1) < .5 ? -1 : 1;
    for (int i = 0; i < dimension; ++i) {
      if (!std::isfinite(Q(i, j))) Rcpp::stop("Precision entries must be finite");
      if (i != j && Q(i, j) != 0) diagonal = false;
    }
  }
  const auto switches = cox_data::gaussian_switches(Q, initial, diagonal, gamma, T);
  Rcpp::List observations(dimension);
  double total_observations = 0;
  double total_switches = 0;
  for (int j = 0; j < dimension; ++j) {
    const auto channel = cox_data::cox_observations(initial(j, 0), initial(j, 1), switches[j],
                                                     log_alpha[j], beta, T);
    total_observations += channel.size();
    total_switches += switches[j].size();
    observations[j] = Rcpp::wrap(channel);
  }
  return Rcpp::List::create(Rcpp::_["initial"] = initial, Rcpp::_["switches"] = switches,
                            Rcpp::_["observations"] = observations,
                            Rcpp::_["total_switches"] = total_switches,
                            Rcpp::_["total_observations"] = total_observations);
}
