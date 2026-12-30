// R interface for deterministic replay and the GD sampler.
#include <RcppArmadillo.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>
#ifdef C02_NATIVE
#error M4B requires the R BLAS/LAPACK interface
#endif
#ifdef __FAST_MATH__
#error M4B does not permit fast-math
#endif
namespace gdssgl_c4 {
#include "c4_kernel.h"
}

// [[Rcpp::export(rng=false)]]
Rcpp::List m4b_fixed_native(const arma::vec& y, const arma::mat& W, int p, int h,
                            Rcpp::List pars, const arma::vec& omega,
                            const arma::vec& incoming, const arma::vec& outgoing,
                            double pi, const arma::vec& zgrid, const arma::vec& innovations,
                            double variance, int method) {
  if (method != 3) Rcpp::stop("M4B requires method 3");
  return gdssgl_c4::c02_replay(y,W,p,h,pars,omega,incoming,outgoing,pi,zgrid,
                                innovations,variance,3);
}

// The GD fitting route checks the explicit sampling option before entering
// the kernel. The kernel manages its own random number generator scope.
// [[Rcpp::export(rng=false)]]
Rcpp::List m4b_gd_native(const arma::vec& y, const arma::mat& W, int p, int h,
                         int n_iter, Rcpp::List pars, Rcpp::List init, int burn) {
  SEXP permission = Rf_GetOption1(Rf_install("GDSSGL.allow_sampling"));
  if (TYPEOF(permission)!=LGLSXP || XLENGTH(permission)!=1 ||
      LOGICAL(permission)[0]!=TRUE) Rcpp::stop("Sampling disabled");
  if (p<1 || h<1 || n_iter<=burn || burn<0 ||
      static_cast<double>(W.n_cols)!=1.0+static_cast<double>(p)*(h+1.0))
      Rcpp::stop("Unsupported GD dimensions or warmup");
  return gdssgl_c4::gc_sampler(y,W,p,h,false,false,n_iter,pars,init,false,burn);
}
