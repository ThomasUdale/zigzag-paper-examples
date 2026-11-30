// Exact diffusion data generator used for the two fixed Cox event records.
#include "diffusion_core.h"
// [[Rcpp::plugins(cpp11)]]
// [[Rcpp::export]]
Rcpp::List SimulateCoxData(std::string model, double T,
                           Rcpp::NumericVector theta, Rcpp::NumericVector grid,
                           double sigma = .2, double block_size = .5,
                           double layer_step = .4, double event_multiplier = 1.) {
  using namespace ddcp;
  Param p{model == "ou" ? 0 : 1, theta[0], theta[1], sigma};
  Counter count;
  std::vector<double> gg = as<std::vector<double>>(grid), outx(gg.size()),
                      outlam(gg.size()), ev;
  double x;
  if (p.model == 0)
    x = norm(mean_x(p), 1 / (2 * p.b));
  else {
    do {
      x = R::rnorm(0, 1);
    } while (unif() > 1 / std::sqrt(1 + x * x));
    x += cauchy_center(p);
  }
  double initial = x, left = 0, xmin = p.model == 0 ? mean_x(p) : 0,
         global = p.model == 0 ? -.5 * p.b : -.5;
  size_t gi = 0;
  while (left < T) {
    double right = std::min(T, left + block_size), h = right - left;
    bool accept = false;
    std::vector<int> gids;
    while (gi < gg.size() && gg[gi] <= right) {
      if (gg[gi] >= left) gids.push_back(gi);
      ++gi;
    }
    for (long long attempt = 0; attempt < 1000000 && !accept; ++attempt) {
      if (attempt % 1000 == 0) checkUserInterrupt();
      count.proposals++;
      double y = endpoint(x, h, p, false),
             a = std::max((2 * std::sqrt(h) - std::abs(y - x)) / 2,
                          .1 * std::sqrt(h));
      int I = layer(h, x, y, a, layer_step * std::sqrt(h), count);
      double w = a + (I - 1) * layer_step * std::sqrt(h),
             L = std::min(x, y) - w, U = std::max(x, y) + w;
      Bounds qb = phi_bounds(L, U, p, false, xmin);
      if (std::log(unif()) > -h * (qb.lo - global)) continue;
      double qr = qb.hi - qb.lo, rate = event_multiplier * link(U, p);
      if (!std::isfinite(rate) || rate * h > 1e7)
        stop(
            "DGP intensity too large for finite resource budget; no clipping "
            "performed");
      int nq = R::rpois(h * qr), nc = R::rpois(h * rate);
      std::vector<Query> qs;
      for (int j = 0; j < nq; ++j) qs.push_back({left + unif() * h, 0, j});
      for (int j = 0; j < nc; ++j) qs.push_back({left + unif() * h, 1, j});
      for (size_t j = 0; j < gids.size(); ++j)
        if (gg[gids[j]] > left && gg[gids[j]] < right)
          qs.push_back({gg[gids[j]], 2, (int)j});
      std::sort(qs.begin(), qs.end(), query_less);
      std::vector<double> tt;
      for (auto z : qs) tt.push_back(z.t);
      auto xx =
          xlayer(left, x, right, y, I, a, layer_step * std::sqrt(h), tt, count);
      bool reject = false;
      std::vector<double> newev, gx(gids.size());
      for (size_t j = 0; j < gids.size(); ++j) {
        if (gg[gids[j]] == left) gx[j] = x;
        if (gg[gids[j]] == right) gx[j] = y;
      }
      for (size_t j = 0; j < qs.size(); ++j) {
        auto z = qs[j];
        if (z.kind == 0) {
          if (unif() < (q(xx[j], p) - qb.lo) / qr) {
            reject = true;
            break;
          }
        } else if (z.kind == 1) {
          if (unif() < event_multiplier * link(xx[j], p) / rate) newev.push_back(z.t);
        } else
          gx[z.index] = xx[j];
      }
      if (reject) continue;
      ev.insert(ev.end(), newev.begin(), newev.end());
      for (size_t j = 0; j < gids.size(); ++j) {
        outx[gids[j]] = gx[j] - (p.model == 1 ? cauchy_center(p) : 0.);
        outlam[gids[j]] = link(gx[j], p);
      }
      x = y;
      accept = true;
    }
    if (!accept) stop("Exact diffusion DGP rejection budget reached");
    left = right;
  }
  std::sort(ev.begin(), ev.end());
  return List::create(
      _["T"] = T, _["model"] = model, _["theta"] = theta, _["sigma_ou"] = sigma,
      _["events"] = ev, _["grid"] = grid, _["x"] = outx,
      _["intensity"] = outlam,
      _["initial_x"] = initial - (p.model == 1 ? cauchy_center(p) : 0.));
}
