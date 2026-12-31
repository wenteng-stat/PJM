#include <Rcpp.h>
#include <cmath>

// For the basis (1,t), every conditional log risk is affine in time.
// The weights index a *prior* Gaussian quadrature shared by the two arms.
// [[Rcpp::export]]
Rcpp::NumericMatrix pjm_areas(Rcpp::NumericVector times, Rcpp::NumericVector jump,
                              Rcpp::NumericVector eta, Rcpp::NumericVector slope,
                              Rcpp::NumericMatrix shift, Rcpp::NumericVector weight,
                              const double horizon) {
  const int n = eta.size(), k = weight.size(), m = times.size();
  if (k == 0 || shift.nrow()!=k || shift.ncol()!=2 || slope.size()!=n ||
      jump.size()!=m || !std::isfinite(horizon) || horizon<=0)
    Rcpp::stop("Invalid survival quadrature.");
  Rcpp::NumericVector lj(m);
  for (int j=0; j<m; ++j) {
    if (!std::isfinite(times[j]) || times[j]<=(j ? times[j-1] : 0.) ||
        !std::isfinite(jump[j]) || jump[j]<=0.) Rcpp::stop("Invalid hazard jumps.");
    lj[j]=std::log(jump[j]);
  }
  Rcpp::NumericMatrix out(n,2);
  for (int i=0; i<n; ++i) {
    if (i%32 == 0) Rcpp::checkUserInterrupt();
    for (int a=0; a<k; ++a) {
      double last=0., cum=0., s=1., area=0.;
      const double u=eta[i]+shift(a,0), v=slope[i]+shift(a,1);
      if (!std::isfinite(u) || !std::isfinite(v)) Rcpp::stop("Non-finite log risk.");
      for (int j=0; j<m && times[j]<=horizon && s>0.; ++j) {
        // Integrate the preceding interval BEFORE applying the jump at its end.
        area += (times[j]-last)*s;
        last = times[j];
        const double log_inc = std::fma(v,last,u+lj[j]);
        if (!std::isfinite(log_inc)) Rcpp::stop("Non-finite log hazard increment.");
        if (log_inc>7.) s=0.;  // exp(-exp(7)) underflows in double precision
        else {
          cum += std::exp(log_inc);
          s = std::exp(-cum);
        }
      }
      out(i,0) += weight[a]*(area + (horizon-last)*s);
      out(i,1) += weight[a]*s;
    }
  }
  return out;
}
