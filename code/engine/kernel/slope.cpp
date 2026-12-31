#include <RcppArmadillo.h>
#include <vector>
#include <limits>
using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]

// One fixed numerical ridge. Disable Armadillo's approximate/SVD fallback.
static arma::mat safe_solve_mat_cpp(const arma::mat& A, const arma::mat& B,
                                    double ridge0 = 1e-10) {
  arma::mat out;
  arma::mat Ak = A + ridge0 * arma::eye(A.n_rows, A.n_cols);
  if (!arma::solve(out, Ak, B, arma::solve_opts::no_approx) || !out.is_finite())
    Rcpp::stop("Matrix solve failed with the fixed numerical ridge; no fallback was used.");
  return out;
}

static arma::vec safe_solve_vec_cpp(const arma::mat& A, const arma::vec& b,
                                    double ridge0 = 1e-10) {
  arma::vec out;
  arma::mat Ak = A + ridge0 * arma::eye(A.n_rows, A.n_cols);
  if (!arma::solve(out, Ak, b, arma::solve_opts::no_approx) || !out.is_finite())
    Rcpp::stop("Vector solve failed with the fixed numerical ridge; no fallback was used.");
  return out;
}

static arma::mat covariance_sqrt_cpp(const arma::mat& A, const double scale) {
  arma::vec eigval;
  arma::mat eigvec;
  if (!arma::eig_sym(eigval, eigvec, A) || !eigval.is_finite())
    Rcpp::stop("Posterior covariance eigendecomposition failed.");
  const double tol = 100.0 * std::numeric_limits<double>::epsilon() *
    static_cast<double>(A.n_rows) * scale;
  if (eigval.min() < -tol)
    Rcpp::stop("Posterior covariance is not positive semidefinite beyond roundoff.");
  eigval.transform([](double x) { return std::sqrt(std::max(x, 0.0)); });
  return eigvec * arma::diagmat(eigval) * eigvec.t();
}

static void build_gh_grid_cpp(const int p_b,
                              const arma::vec& gh_nodes,
                              const arma::vec& gh_weights,
                              arma::mat& node_grid,
                              arma::vec& log_wgh) {
  const int n_nodes = gh_nodes.n_elem;
  int nq = 1;
  for (int d = 0; d < p_b; ++d) nq *= n_nodes;
  
  node_grid.set_size(p_b, nq);
  log_wgh.set_size(nq);
  
  for (int q = 0; q < nq; ++q) {
    int tmp = q;
    double lw = 0.0;
    for (int d = 0; d < p_b; ++d) {
      int idx = tmp % n_nodes;
      tmp /= n_nodes;
      node_grid(d, q) = gh_nodes[idx];
      double w = gh_weights[idx];
      if (w < 1e-300) w = 1e-300;
      lw += std::log(w);
    }
    log_wgh[q] = lw;
  }
}

// Sum nonnegative quantities without exponentiating the separate factors.
static double log_sum_exp_cpp(const arma::vec& x) {
  if (x.n_elem == 0) return -arma::datum::inf;
  const double peak = x.max();
  if (std::isinf(peak)) return peak;
  return peak + std::log(arma::sum(arma::exp(x - peak)));
}

// Each cube slice is the p x m association design at one time.
static arma::mat combined_design_cpp(const arma::cube& design, const arma::vec& gamma) {
  arma::mat ans(design.n_slices, design.n_rows);
  for (arma::uword j = 0; j < design.n_slices; ++j)
    ans.row(j) = (design.slice(j) * gamma).t();
  return ans;
}

static arma::mat association_features_cpp(const arma::cube& design,
                                         const arma::vec& b, const int count) {
  arma::mat ans(count, design.n_cols);
  for (int j = 0; j < count; ++j)
    ans.row(j) = b.t() * design.slice(j);
  return ans;
}

// [[Rcpp::export]]
Rcpp::List slopeE(
    const arma::vec& long_Y,
    const Rcpp::IntegerVector& subj_start,
    const Rcpp::IntegerVector& subj_len,
    const arma::mat& long_C,             // Nobs x p_b
    const arma::cube& surv_A,            // p_b x m x n
    const arma::cube& event_A,           // p_b x m x m_ev
    const arma::mat& Mu_mat,             // n x p_b
    const arma::mat& D,                  // p_b x p_b
    const double sigma,
    const arma::vec& surv_time,          // n
    const Rcpp::IntegerVector& event_vec,// n
    const arma::vec& lp_static,          // n, on the log scale
    const arma::vec& h0_ev,              // m_ev
    const arma::vec& t_ev,               // m_ev
    const arma::vec& gamma,
    const arma::vec& gh_nodes,
    const arma::vec& gh_weights
) {
  const int n = subj_len.size();
  const int m_link = gamma.n_elem;
  if(m_link!=1 || D.n_cols!=2 || arma::accu(abs(surv_A.tube(0,0)))>1e-9 || arma::accu(abs(event_A.tube(0,0)))>1e-9)
    Rcpp::stop("slope only");
  for(unsigned j=0;j<event_A.n_slices;j++) if(std::abs(event_A(1,0,j)-1)>1e-9)Rcpp::stop("slope only");
  arma::vec cs=cumsum(h0_ev);
  arma::mat surv_C = combined_design_cpp(surv_A, gamma);
  arma::mat event_C = combined_design_cpp(event_A, gamma);
  const int m_ev = t_ev.n_elem;
  const int p_b = D.n_rows;
  
  arma::mat node_grid;
  arma::vec log_wgh;
  build_gh_grid_cpp(p_b, gh_nodes, gh_weights, node_grid, log_wgh);
  const int nq = log_wgh.n_elem;
  
  arma::mat e_mu(n, p_b, fill::zeros);
  arma::mat log_e_explong_ev(n, m_ev);
  log_e_explong_ev.fill(-arma::datum::inf);
  arma::cube posterior_nodes(p_b, nq, n, fill::zeros);
  arma::mat posterior_log_weights(nq, n);
  const arma::vec log_h0_ev = arma::log(h0_ev);
  Rcpp::IntegerVector last_ev_vec(n);
  
  arma::mat sum_e_Sigma(p_b, p_b, fill::zeros);
  double sum_e_sigma_sq = 0.0;
  
  for (int i = 0; i < n; ++i) {
    int start = subj_start[i] - 1;
    int len_i = subj_len[i];
    
    arma::vec Y_i = long_Y.subvec(start, start + len_i - 1);
    arma::mat A_i = long_C.rows(start, start + len_i - 1);
    arma::vec Mu_i = Mu_mat.row(i).t();
    
    arma::mat Gamma_11 = A_i * D * A_i.t();
    Gamma_11.diag() += sigma * sigma;
    arma::mat Gamma_12 = A_i * D;
    arma::mat Gamma_21 = Gamma_12.t();
    
    arma::vec r_y = Y_i - A_i * Mu_i;
    arma::vec sol1 = safe_solve_vec_cpp(Gamma_11, r_y);
    arma::vec post_means = Mu_i + Gamma_21 * sol1;
    
    arma::mat sol2 = safe_solve_mat_cpp(Gamma_11, Gamma_12);
    arma::mat post_vars = D - Gamma_21 * sol2;
    post_vars = 0.5 * (post_vars + post_vars.t());
    
    double Ti = surv_time[i];
    int event_i = event_vec[i];
    int last_ev = std::upper_bound(t_ev.begin(), t_ev.end(), Ti) - t_ev.begin();
    last_ev_vec[i] = last_ev;
    
    arma::mat Sigma2 = 2.0 * post_vars;
    Sigma2 = 0.5 * (Sigma2 + Sigma2.t());
    
    // Reference scale before subtraction accounts for cancellation.
    double covariance_scale = 2.0 * (arma::norm(D, "inf") +
      arma::norm(Gamma_21 * sol2, "inf"));
    arma::mat half_i = covariance_sqrt_cpp(Sigma2, covariance_scale);
    
    arma::mat b_store(p_b, nq, fill::zeros);
    arma::mat d_store(p_b, nq, fill::zeros);
    arma::vec sse_store(nq, fill::zeros);
    arma::vec logw(nq, fill::zeros);
    
    arma::vec Lq(nq);
    arma::rowvec design_Ti = surv_C.row(i);
    
    for (int q = 0; q < nq; ++q) {
      arma::vec xy = node_grid.col(q);
      arma::vec b_q = half_i * xy + post_means;
      b_store.col(q) = b_q;
      
      arma::vec d_q = b_q - Mu_i;
      d_store.col(q) = d_q;
      
      arma::vec mean_y = A_i * b_q;
      arma::vec resid = Y_i - mean_y;
      sse_store[q] = arma::dot(resid, resid);
      
      double L_Ti = Lq[q] = gamma[0]*b_q[1];
      double risk_sum = last_ev > 0 ? std::exp(lp_static[i]+L_Ti)*cs[last_ev-1] : 0.;
            logw[q] = log_wgh[q] + event_i * L_Ti - risk_sum;
    }
    
    double mlog = logw.max();
    arma::vec w(nq, fill::zeros);
    double denom = 0.0;
    if (std::isfinite(mlog)) {
      w = arma::exp(logw - mlog);
      denom = arma::sum(w);
    }
    double denom_safe = std::max(denom, 1e-300);
    
    arma::vec Eb = (b_store * w) / denom_safe;
    e_mu.row(i) = Eb.t();
    if (!std::isfinite(mlog) || !(denom > 0.0))
      Rcpp::stop("E-step posterior weights are not finite; inspect the model and current parameters.");
    posterior_nodes.slice(i) = b_store;
    arma::vec log_pi = (logw - mlog) - std::log(denom);
    posterior_log_weights.col(i) = log_pi;
    
    arma::mat EddT(p_b, p_b, fill::zeros);
    for (int q = 0; q < nq; ++q) {
      arma::vec dq = d_store.col(q);
      EddT += w[q] * (dq * dq.t());
    }
    EddT /= denom_safe;
    sum_e_Sigma += EddT;
    
    sum_e_sigma_sq += arma::dot(w, sse_store) / denom_safe;
    
    if (last_ev > 0) {
      const double v=log_sum_exp_cpp(Lq+log_pi);
      for(int ell=0;ell<last_ev;++ell) log_e_explong_ev(i,ell)=v;
    }
  }
  
  return Rcpp::List::create(
    Rcpp::Named("e_mu") = e_mu,
    Rcpp::Named("sum_e_Sigma") = sum_e_Sigma,
    Rcpp::Named("sum_e_sigma_sq") = sum_e_sigma_sq,
    Rcpp::Named("log_e_explong_ev") = log_e_explong_ev,
    Rcpp::Named("last_ev_vec") = last_ev_vec,
    Rcpp::Named("posterior_nodes") = posterior_nodes,
    Rcpp::Named("posterior_log_weights") = posterior_log_weights
  );
}

// [[Rcpp::export]]
Rcpp::List slopeA(const arma::vec& gamma,
                            const arma::cube& surv_A, const arma::cube& event_A,
                            const arma::cube& posterior_nodes,
                            const arma::mat& posterior_log_weights,
                            const arma::vec& h0_ev, const arma::vec& lp_static,
                            const Rcpp::IntegerVector& event_vec,
                            const Rcpp::IntegerVector& last_ev_vec,
                            const bool derivatives = true) {

  if(gamma.n_elem!=1) Rcpp::stop("slope only");
  const arma::vec cs=arma::cumsum(h0_ev);
  double q=0,s=0,h=0;
  for(unsigned i=0;i<posterior_nodes.n_slices;i++){
    int n=last_ev_vec[i];
    for(unsigned j=0;j<posterior_nodes.n_cols;j++){
      double z=posterior_nodes(1,j,i), l=posterior_log_weights(j,i);
      double e=event_vec[i]*std::exp(l),f=gamma[0]*z;
      double r=n>0?cs[n-1]*std::exp(l+f+lp_static[i]):0.;
      q+=e*f-r;
      if(derivatives){s+=z*(e-r); h+=z*z*r;}
    }
  }
  arma::vec score={s}; arma::mat info(1,1); info(0,0)=h;
  return List::create(Named("Q")=q,Named("score")=score,Named("information")=info);
}
