#include <Rcpp.h>
#include <cmath>

using namespace Rcpp;

// Kalman likelihood for y = mean + z_fast + z_slow + measurement noise.
// The two stationary OU states are independent, with 2x2 covariances B.
// [[Rcpp::export]]
double bivariate_gp_nll(NumericMatrix y, NumericVector mean, NumericMatrix fast,
                        NumericMatrix slow, double a_fast, double a_slow,
                        double noise_variance) {
  const double a[4] = {a_fast, a_fast, a_slow, a_slow};
  double m[4] = {0., 0., 0., 0.};
  double P[4][4] = {};
  double Q[4][4] = {};
  for (int j = 0; j < 2; ++j) {
    for (int k = 0; k < 2; ++k) {
      P[j][k] = fast(j, k);
      Q[j][k] = (1. - a_fast * a_fast) * fast(j, k);
      P[j + 2][k + 2] = slow(j, k);
      Q[j + 2][k + 2] = (1. - a_slow * a_slow) * slow(j, k);
    }
  }

  double loss = 0.;
  for (int i = 0; i < y.nrow(); ++i) {
    double cross0[4], cross1[4], gain0[4], gain1[4];
    for (int j = 0; j < 4; ++j) {
      cross0[j] = P[j][0] + P[j][2];
      cross1[j] = P[j][1] + P[j][3];
    }
    const double s00 = cross0[0] + cross0[2] + noise_variance;
    const double s11 = cross1[1] + cross1[3] + noise_variance;
    const double s01 = cross1[0] + cross1[2];
    const double determinant = s00 * s11 - s01 * s01;
    if (!(s00 > 0. && s11 > 0. && determinant > 0.))
      return R_PosInf;
    const double r0 = y(i, 0) - mean[0] - m[0] - m[2];
    const double r1 = y(i, 1) - mean[1] - m[1] - m[3];
    loss += std::log(determinant) +
      (s11 * r0 * r0 - 2. * s01 * r0 * r1 + s00 * r1 * r1) / determinant;
    for (int j = 0; j < 4; ++j) {
      gain0[j] = (s11 * cross0[j] - s01 * cross1[j]) / determinant;
      gain1[j] = (s00 * cross1[j] - s01 * cross0[j]) / determinant;
      m[j] = a[j] * (m[j] + gain0[j] * r0 + gain1[j] * r1);
      for (int k = 0; k <= j; ++k) {
        const double value = a[j] * a[k] *
          (P[j][k] - gain0[j] * cross0[k] - gain1[j] * cross1[k]) + Q[j][k];
        P[j][k] = P[k][j] = value;
      }
    }
  }
  return loss / (2. * y.nrow()) + 1.8378770664093455;
}
