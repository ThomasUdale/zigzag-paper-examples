#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
using namespace Rcpp;
// [[Rcpp::plugins(cpp11)]]

namespace {
using Vec = std::vector<double>;
using Paths = std::array<Vec,5>;
using Load = std::array<double,4>;

double obs_ll(const Paths& h, const Load& b, const NumericMatrix& y, double dt) {
  double ans=0;
  for (int t=0;t<y.nrow();++t) {
    double g=dt*std::exp(h[0][t]), q1=0,q2=0,det=1,ld=0;
    for (int j=0;j<4;++j) {
      double m=std::exp(h[j+1][t]), d=dt*m;
      double w=y(t,j)+.5*(d+g*b[j]*b[j]);
      det+=g*b[j]*b[j]/d;
      ld+=h[j+1][t]+std::log(dt);
      q1+=w*w/d; q2+=b[j]*w/d;
    }
    ans+=ld+std::log(det)+q1-g*q2*q2/det;
  }
  return -.5*ans;
}
bool accept(double lr) {return std::log(R::runif(0,1))<lr;}
double tau(double phi) {return std::sqrt((1-phi)*(1+phi));}
double ar_log(const Vec& h,double mu,double phi,double s) {
  double ts=tau(phi), previous=(h[0]-mu), q=previous*previous;
  for(size_t i=1;i<h.size();++i) {
    double cur=h[i]-mu, a=(cur-phi*previous)/ts;
    q+=a*a; previous=cur;
  }
  double n = static_cast<double>(h.size());
  return -n*std::log(s) - (n-1)*std::log(ts)-q/(2*s*s);
}
void fill_standard_ar(Vec &out, double phi){
  double ts=tau(phi);
  out[0]=R::rnorm(0,1);
  for(size_t i=1;i<out.size();++i) out[i]=phi*out[i-1]+R::rnorm(0,ts);
}
double logit(double p){return std::log(p)-std::log1p(-p);}
double expit(double x){return 1/(1+std::exp(-x));}
double hyper_prior(double m,double m0,double f,double s) {
  // In coordinates mu, logit(phi), log(s) the last three terms include
  // Jacobians. Prior is N(m0,2^2), Beta(9,1), half-standard-normal.
  return -.5*(m-m0)*(m-m0)/4. + 9*std::log(f) + std::log1p(-f)
         -.5*s*s+std::log(s);
}
void tune(double &sd, bool accepted, int iter,int warm) {
  if(iter<=warm) {
    double delta=std::pow(30.+iter,-.61)*(static_cast<int>(accepted)-.44);
    sd=std::min(3.,std::max(.005,sd*std::exp(delta)));
  }
}
}

// Sampling code for the discrete-time Gaussian log-volatility factor model.
// The block log-volatility updates use elliptical slice sampling. Interweave
// parameter updates with the AR innovations fixed and with paths fixed.
// [[Rcpp::export]]
List FitFactorSv(NumericMatrix y, double dt, int iterations, int warmup,
                 NumericVector start_mean, NumericVector start_phi,
                 NumericVector start_sd, NumericVector start_loading) {
  if(y.nrow()<2 || y.ncol()!=4 || dt<=0 || iterations<=warmup)
    stop("Invalid arguments");
  int T=y.nrow(), n_saved=iterations-warmup;
  NumericMatrix out(n_saved,24);
  Paths h;
  std::array<double,5> mu, phi, sd, mu0;
  Load b;
  std::array<std::array<double,6>,5> scales;
  NumericMatrix acc(5,7);
  Vec old(T), proposal(T), ar(T);
  double loading_scale=.10;
  int loading_acc=0;
  for(int j=0;j<5;++j) {
    mu[j]=start_mean[j]; phi[j]=start_phi[j]; sd[j]=start_sd[j];
    mu0[j]=std::log(j==0 ? .4 : .04);
    h[j].resize(T);
    fill_standard_ar(h[j],phi[j]);
    for(double &v:h[j]) v=mu[j]+sd[j]*v;
    scales[j]={{.25,.25,.15,.20,.20,.15}};
  }
  for(int j=0;j<4;++j) b[j]=start_loading[j];
  double ll=obs_ll(h,b,y,dt);
  for(int it=1;it<=iterations;++it){
    for(int j=0;j<5;++j){
      Vec &hj=h[j];
      old=hj;
      fill_standard_ar(ar,phi[j]);
      double slice=ll+std::log(R::runif(0,1));
      double a=R::runif(0,2*M_PI), left=a-2*M_PI,right=a;
      int tries=0;
      while(true) {
        ++tries;
        double c=std::cos(a),s=std::sin(a);
        for(int t=0;t<T;++t) hj[t]=mu[j]+(old[t]-mu[j])*c+sd[j]*ar[t]*s;
        double next=obs_ll(h,b,y,dt);
        if(next>slice){ll=next; break;}
        if(a<0) left=a; else right=a;
        a=R::runif(left,right);
        if(tries>1000) stop("Slice search failed");
      }
      if(it>warmup) acc(j,6)+=tries;
      for(int centre=0;centre<2;++centre){
        for(int k=0;k<3;++k){
          double m=mu[j],f=phi[j],s=sd[j];
          double jump=R::rnorm(0,scales[j][3*centre+k]);
          if(k==0) m+=jump;
          if(k==1) f=expit(logit(f)+jump);
          if(k==2) s*=std::exp(jump);
          if(f<=0 || f>=1 || s<=0 || !R_finite(s)) continue;
          double lr=hyper_prior(m,mu0[j],f,s)-hyper_prior(mu[j],mu0[j],phi[j],sd[j]);
          bool yes=false;
          double next_ll=ll;
          if(centre==0){
            lr+=ar_log(hj,m,f,s)-ar_log(hj,mu[j],phi[j],sd[j]);
            yes=accept(lr);
          }else{
            proposal[0]=m+s*(hj[0]-mu[j])/sd[j];
            for(int t=1;t<T;++t){
              double z=(hj[t]-mu[j]-phi[j]*(hj[t-1]-mu[j]))/(sd[j]*tau(phi[j]));
              proposal[t]=m+f*(proposal[t-1]-m)+s*tau(f)*z;
            }
            hj.swap(proposal);
            next_ll=obs_ll(h,b,y,dt);
            yes=accept(lr+next_ll-ll);
            if(!yes) hj.swap(proposal);
          }
          if(yes){mu[j]=m;phi[j]=f;sd[j]=s;ll=next_ll; if(it>warmup) acc(j,3*centre+k)++;}
          tune(scales[j][3*centre+k],yes,it,warmup);
        }
      }
    }
    Load z, b_try;
    double project=0, length=0;
    for(int j=0;j<4;++j){z[j]=R::rnorm(0,1);project+=z[j]*b[j];}
    for(int j=0;j<4;++j){z[j]-=project*b[j];length+=z[j]*z[j];}
    double a=R::rnorm(0,loading_scale);
    for(int j=0;j<4;++j) b_try[j]=std::cos(a)*b[j]+std::sin(a)*z[j]/std::sqrt(length);
    if(b_try[0]<0) for(double &u:b_try) u=-u;
    double next=obs_ll(h,b_try,y,dt);
    bool yes=accept(next-ll);
    if(yes){b=b_try;ll=next;if(it>warmup) ++loading_acc;}
    tune(loading_scale,yes,it,warmup);
    if(it>warmup){
      int i=it-warmup-1;
      for(int j=0;j<5;++j){
        out(i,j)=mu[j];out(i,5+j)=sd[j];out(i,14+j)=h[j].back();out(i,19+j)=phi[j];
      }
      for(int j=0;j<4;++j) out(i,10+j)=b[j];
    }
    if(it%500==0){checkUserInterrupt(); Rcout<<"Sweep "<<it<<" of "<<iterations<<"\n";}
  }
  acc=acc / n_saved;
  return List::create(_["draws"]=out,_["acceptance"]=acc,
                      _["loading_acceptance"]=double(loading_acc)/n_saved);
}
