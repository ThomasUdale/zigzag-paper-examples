#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;
// [[Rcpp::plugins(cpp11)]]

namespace {
constexpr int dim = 4;
constexpr int paths = 5;
struct State {
  std::array<double, paths> x, v;
};

double zz_integral(double &x, double &v, double mu, double rho, double dt,
                   double speed, double gamma) {
  const double factor = 1.5 * speed * std::pow(rho, .75);
  const double bound = gamma + factor * std::sqrt(std::abs(x - mu) + speed * dt);
  double remain = dt;
  double out = 0;
  while (remain > 0) {
    double wait = R::rexp(1. / bound);
    bool event = wait < remain;
    double step = std::min(wait, remain);
    double slope = speed * v;
    out += std::exp(x) * std::expm1(slope * step) / slope;
    x += slope * step;
    remain -= step;
    if (event) {
      double rate = gamma + factor * std::sqrt(std::max(0., v * (x - mu)));
      if (R::runif(0, 1) * bound < rate) v = -v;
    }
  }
  return out;
}

double loglik(const double* y, const std::array<double, paths> &iv,
              const std::array<double, dim> &b, std::array<double, dim> &mean) {
  double g = iv[0], det_adjust = 1, logdet = 0, q1 = 0, q2 = 0;
  for (int k=0; k<dim; ++k) {
    double d = iv[k+1], b2 = b[k]*b[k];
    mean[k] = -.5*(d + g*b2);
    double z = y[k] - mean[k];
    logdet += std::log(d);
    det_adjust += g*b2/d;
    q1 += z*z/d;
    q2 += b[k]*z/d;
  }
  return -.5*(4*std::log(2*M_PI) + logdet + std::log(det_adjust)
    + q1-g*q2*q2/det_adjust);
}
}

// Frozen equally weighted parameter/end-state draws, each with its own latent
// bootstrap filter updated *after* evaluating each predictive distribution.
// [[Rcpp::export]]
List ForecastStock(NumericMatrix y, NumericMatrix theta, int n_particles,
                   double dt, bool zigzag, double speed=10, double gamma=25) {
  int n_group=theta.nrow(), T=y.nrow();
  if (y.ncol()!=4 || n_group<1 || n_particles<2 ||
      theta.ncol() != 24)
    stop("Wrong forecast matrix dimensions");
  std::vector<State> states(n_group*n_particles);
  std::vector<State> resampled(n_particles);
  std::vector<double> w(n_particles);
  NumericMatrix means(T,dim), cov(T,dim*dim), particle_ess(T,n_group);
  NumericVector logpred(T);
  for (int g=0; g<n_group; ++g)
    for (int p=0; p<n_particles; ++p) {
      State &s=states[g*n_particles+p];
      for (int j=0;j<paths;++j) {
        s.x[j] = theta(g,14+j);
        if (zigzag) s.v[j] = theta(g,19+j);
      }
    }
  const double inv_count=1./(n_particles*n_group);
  for(int t=0;t<T;++t) {
    std::array<double, dim> observed;
    for(int j=0;j<dim;++j) observed[j]=y(t,j);
    double scale=-std::numeric_limits<double>::infinity(), sum_exp=0;
    for(int g=0;g<n_group;++g) {
      std::array<double, paths> mu, spread, phi, sd;
      std::array<double, dim> b;
      for(int j=0;j<paths;++j) {
        mu[j]=theta(g,j); spread[j]=theta(g,5+j);
        if (!zigzag) {
          phi[j]=theta(g,19+j);
          sd[j]=spread[j]*std::sqrt(1-phi[j]*phi[j]);
        }
      }
      for(int j=0;j<dim;++j) b[j]=theta(g,10+j);
      double lmax=-std::numeric_limits<double>::infinity();
      for(int p=0;p<n_particles;++p) {
        State &s=states[g*n_particles+p];
        std::array<double, paths> iv;
        for(int j=0;j<paths;++j) {
          if(zigzag) iv[j]=zz_integral(s.x[j],s.v[j],mu[j],spread[j],dt,speed,gamma);
          else {
            s.x[j]=mu[j]+phi[j]*(s.x[j]-mu[j])+R::rnorm(0,sd[j]);
            iv[j]=dt*std::exp(s.x[j]);
          }
        }
        std::array<double,dim> m;
        w[p]=loglik(observed.data(),iv,b,m);
        if (!R_finite(w[p])) stop("Non-finite weight");
        lmax=std::max(lmax,w[p]);
        for (int i=0;i<dim;++i) {
          means(t,i)+=inv_count*m[i];
          for(int j=0;j<dim;++j) {
            double c=iv[0]*b[i]*b[j]+(i==j ? iv[i+1] : 0.);
            cov(t,dim*i+j)+=inv_count*(c + m[i]*m[j]);
          }
        }
      }
      double sum=0, sqsum=0;
      for(double &value : w) {
        value=std::exp(value-lmax); sum+=value; sqsum+=value*value;
      }
      particle_ess(t,g)=sum*sum/sqsum;
      if(lmax>scale) { sum_exp *= std::exp(scale-lmax); scale=lmax; }
      sum_exp += sum*std::exp(lmax-scale);
      // Systematic resampling inside every parameter group.
      double unit = sum/n_particles, u=R::runif(0,unit);
      int a=0; double cumulative=w[0];
      for(int p=0;p<n_particles;++p) {
        while(a<n_particles-1 && u>cumulative) cumulative+=w[++a];
        resampled[p]=states[g*n_particles+a]; u+=unit;
      }
      std::copy(resampled.begin(),resampled.end(),states.begin()+g*n_particles);
    }
    logpred[t]=scale+std::log(sum_exp*inv_count);
    for(int i=0;i<dim;++i)
      for(int j=0;j<dim;++j) cov(t,dim*i+j)-=means(t,i)*means(t,j);
    if(t%10==0) checkUserInterrupt();
  }
  return List::create(_["means"]=means,_["cov"]=cov,_["logpred"]=logpred,
                      _["ess"]=particle_ess);
}
