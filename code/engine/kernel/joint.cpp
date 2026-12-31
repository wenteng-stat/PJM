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
Rcpp::List estep_joint_cpp(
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
    
    arma::mat L_store, C_ev_use;
    if (last_ev > 0) {
      C_ev_use = event_C.rows(0, last_ev - 1);
      L_store.set_size(last_ev, nq);
    }
    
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
      
      double L_Ti = arma::as_scalar(design_Ti * b_q);
      double risk_sum = 0.0;
      
      if (last_ev > 0) {
        arma::vec L_ev_q = C_ev_use * b_q;
        L_store.col(q) = L_ev_q;
        risk_sum = std::exp(log_sum_exp_cpp(
          log_h0_ev.head(last_ev) + lp_static[i] + L_ev_q));
      }
      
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
      for (int ell = 0; ell < last_ev; ++ell)
        log_e_explong_ev(i, ell) = log_sum_exp_cpp(L_store.row(ell).t() + log_pi);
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
arma::vec aggregate_log_A_cpp(const arma::vec& h0_ev,
                              const arma::mat& log_e_explong_ev,
                              const Rcpp::IntegerVector& last_ev_vec) {
  const arma::vec log_h0_ev = arma::log(h0_ev);
  arma::vec log_A(last_ev_vec.size());
  log_A.fill(-arma::datum::inf);
  for (int i = 0; i < last_ev_vec.size(); ++i) {
    int le = last_ev_vec[i];
    if (le > 0)
      log_A[i] = log_sum_exp_cpp(log_h0_ev.head(le) + log_e_explong_ev.row(i).head(le).t());
  }
  return log_A;
}

// The posterior nodes and weights are fixed throughout the M-step.
// Only the integrand changes with candidate gamma.
// [[Rcpp::export]]
Rcpp::List association_q_cpp(const arma::vec& gamma,
                            const arma::cube& surv_A, const arma::cube& event_A,
                            const arma::cube& posterior_nodes,
                            const arma::mat& posterior_log_weights,
                            const arma::vec& h0_ev, const arma::vec& lp_static,
                            const Rcpp::IntegerVector& event_vec,
                            const Rcpp::IntegerVector& last_ev_vec,
                            const bool derivatives = true) {
  int m = gamma.n_elem;
  const arma::vec log_h0_ev = arma::log(h0_ev);
  double Q = 0.0;
  arma::vec score(m, fill::zeros);
  arma::mat information(m, m, fill::zeros);
  for (arma::uword i = 0; i < posterior_nodes.n_slices; ++i) {
    int le = last_ev_vec[i];
    for (arma::uword q = 0; q < posterior_nodes.n_cols; ++q) {
      double log_weight = posterior_log_weights(q, i);
      if (log_weight == -arma::datum::inf) continue;
      double weight = std::exp(log_weight);
      arma::vec b = posterior_nodes.slice(i).col(q);
      arma::vec fT = surv_A.slice(i).t() * b;
      if (event_vec[i] != 0) {
        Q += weight * event_vec[i] * arma::dot(gamma, fT);
        if (derivatives) score += weight * event_vec[i] * fT;
      }
      for (int ell = 0; ell < le; ++ell) {
        arma::vec f = event_A.slice(ell).t() * b;
        double risk = std::exp(log_weight + log_h0_ev[ell] + lp_static[i] + arma::dot(gamma, f));
        Q -= risk;
        if (derivatives) {
          score -= risk * f;
          information += risk * f * f.t();
        }
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("Q") = Q,
                            Rcpp::Named("score") = score,
                            Rcpp::Named("information") = information);
}

// [[Rcpp::export]]
Rcpp::List observed_loglik_joint_cpp(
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
    const arma::vec& lp_static,          // n
    const arma::vec& h0_ev,              // m_ev
    const arma::vec& t_ev,               // m_ev
    const arma::vec& h0_subj,            // n
    const arma::vec& gamma,
    const arma::vec& gh_nodes,
    const arma::vec& gh_weights
) {
  const int n = subj_len.size();
  const int m_link = gamma.n_elem;
  arma::mat surv_C = combined_design_cpp(surv_A, gamma);
  arma::mat event_C = combined_design_cpp(event_A, gamma);
  const int p_b = D.n_rows;
  
  arma::mat node_grid;
  arma::vec log_wgh;
  build_gh_grid_cpp(p_b, gh_nodes, gh_weights, node_grid, log_wgh);
  const int nq = log_wgh.n_elem;
  
  arma::vec loglik_i(n, fill::zeros);
  const double log2pi = std::log(2.0 * arma::datum::pi);
  const double logpi  = std::log(arma::datum::pi);
  const arma::vec log_h0_ev = arma::log(h0_ev);
  
  for (int i = 0; i < n; ++i) {
    int start = subj_start[i] - 1;
    int len_i = subj_len[i];
    
    arma::vec Y_i  = long_Y.subvec(start, start + len_i - 1);
    arma::mat A_i  = long_C.rows(start, start + len_i - 1);
    arma::vec Mu_i = Mu_mat.row(i).t();
    
    arma::mat Gamma_11 = A_i * D * A_i.t();
    Gamma_11.diag() += sigma * sigma;
    arma::mat Gamma_12 = A_i * D;
    arma::mat Gamma_21 = Gamma_12.t();
    
    arma::vec r_y = Y_i - A_i * Mu_i;
    
    arma::vec sol1 = safe_solve_vec_cpp(Gamma_11, r_y);
    double quad_long = arma::dot(r_y, sol1);
    
    arma::mat chol_G11;
    if (!arma::chol(chol_G11, Gamma_11))
      Rcpp::stop("Longitudinal covariance is not positive definite in the likelihood.");
    double logdet_G11 = 2.0 * arma::sum(arma::log(chol_G11.diag()));
    
    double log_fZ =
      -0.5 * (static_cast<double>(len_i) * log2pi + logdet_G11 + quad_long);
    
    arma::vec post_means = Mu_i + Gamma_21 * sol1;
    arma::mat sol2 = safe_solve_mat_cpp(Gamma_11, Gamma_12);
    arma::mat post_vars = D - Gamma_21 * sol2;
    post_vars = 0.5 * (post_vars + post_vars.t());
    
    double Ti = surv_time[i];
    int event_i = event_vec[i];
    int last_ev = std::upper_bound(t_ev.begin(), t_ev.end(), Ti) - t_ev.begin();
    
    arma::mat Sigma2 = 2.0 * post_vars;
    Sigma2 = 0.5 * (Sigma2 + Sigma2.t());
    
    // Reference scale before subtraction accounts for cancellation.
    double covariance_scale = 2.0 * (arma::norm(D, "inf") +
      arma::norm(Gamma_21 * sol2, "inf"));
    arma::mat half_i = covariance_sqrt_cpp(Sigma2, covariance_scale);
    
    arma::vec logw(nq, fill::zeros);
    arma::mat C_ev_use;
    if (last_ev > 0) {
      C_ev_use = event_C.rows(0, last_ev - 1);
    }
    
    arma::rowvec design_Ti = surv_C.row(i);
    
    for (int q = 0; q < nq; ++q) {
      arma::vec xy = node_grid.col(q);
      arma::vec b_q = half_i * xy + post_means;
      
      double L_Ti = arma::as_scalar(design_Ti * b_q);
      double risk_sum = 0.0;
      
      if (last_ev > 0) {
        arma::vec L_ev_q = C_ev_use * b_q;
        risk_sum = std::exp(log_sum_exp_cpp(
          log_h0_ev.head(last_ev) + lp_static[i] + L_ev_q));
      }
      
      logw[q] = log_wgh[q] + event_i * L_Ti - risk_sum;
    }
    
    double mlog = logw.max();
    double log_int_cond = -arma::datum::inf;
    
    if (std::isfinite(mlog)) {
      arma::vec w = arma::exp(logw - mlog);
      double sw = std::max(arma::sum(w), 1e-300);
      log_int_cond = mlog + std::log(sw) - 0.5 * static_cast<double>(p_b) * logpi;
    }
    
    double log_surv_const = 0.0;
    if (event_i == 1) {
      log_surv_const = std::log(h0_subj[i]) + lp_static[i];
    }
    
    loglik_i[i] = log_fZ + log_surv_const + log_int_cond;
  }
  
  double total_loglik = arma::sum(loglik_i);
  if (!loglik_i.is_finite() || !std::isfinite(total_loglik))
    Rcpp::stop("Observed log likelihood is non-finite; inspect survival predictors and hazard jumps.");
  
  return Rcpp::List::create(
    Rcpp::Named("logLik") = total_loglik,
    Rcpp::Named("logLik_i") = loglik_i
  );
}

// [[Rcpp::export]]
Rcpp::List comprehensive_info_cpp(
    const arma::vec& long_Y,
    const Rcpp::IntegerVector& subj_start,
    const Rcpp::IntegerVector& subj_len,
    const arma::mat& long_C,             // Nobs x p_b
    const arma::cube& surv_A,            // p_b x m x n
    const arma::cube& event_A,           // p_b x m x m_ev
    const arma::mat& Mu_mat,             // n x p_b, fitted u_i
    const arma::mat& D,                  // p_b x p_b, Sigma
    const double sigma,
    const arma::vec& surv_time,          // n
    const Rcpp::IntegerVector& event_vec,// n
    const Rcpp::IntegerVector& event_pos_vec, // n, 1-based event-grid position; 0 for censored
    const arma::vec& X_vec,              // n
    const arma::vec& W_long_vec,         // n
    const arma::vec& W_surv_raw_vec,     // n, untruncated survival index
    const arma::mat& G_long_mat,         // n x mG_long
    const arma::mat& G_surv_mat,         // n x mG_surv
    const arma::mat& U_chi,              // mG_long x d_chi tangent basis at chi_hat
    const arma::mat& U_alpha,            // mG_surv x d_alpha tangent basis at alpha_hat
    const arma::vec& tau1_vec,           // p_b
    const arma::vec& phi_vec,            // p_b
    const arma::mat& Y_mat,              // n x pY
    const arma::mat& B_lambda_mat,       // n x K, B(W_surv_raw_i)
    const arma::mat& B_lambda_deriv_mat, // n x K, B'(W_surv_raw_i)
    const arma::mat& B_lambda_second_deriv_mat, // n x K, B''(W_surv_raw_i)
    const arma::vec& lambda_coef,        // K
    const double eta,
    const arma::vec& lp_static,          // n, lambda_ext(W2)X + eta W2_raw + beta'Y
    const arma::vec& h0_ev,              // m_ev
    const arma::vec& t_ev,               // m_ev
    const arma::vec& gamma,              // association coefficients
    const arma::vec& gh_nodes,
    const arma::vec& gh_weights
) {
  const int n = subj_len.size();
  const int m_link = gamma.n_elem;
  arma::mat surv_C = combined_design_cpp(surv_A, gamma);
  arma::mat event_C = combined_design_cpp(event_A, gamma);
  const int p_b = D.n_rows;
  const int pY = Y_mat.n_cols;
  const int K = B_lambda_mat.n_cols;
  const int m_ev = t_ev.n_elem;
  const int d_chi = U_chi.n_cols;
  const int d_alpha = U_alpha.n_cols;
  const int q_mean = 4 * p_b + pY * p_b;
  const int q_Sigma = p_b * (p_b + 1) / 2;
  const int idx_mu = 0;
  const int idx_tau0 = idx_mu + p_b;
  const int idx_tau1 = idx_tau0 + p_b;
  const int idx_phi = idx_tau1 + p_b;
  const int idx_rho = idx_phi + p_b;
  const int idx_Sigma = idx_rho + pY * p_b;
  const int idx_logsigma2 = idx_Sigma + q_Sigma;
  const int idx_eta = idx_logsigma2 + 1;
  const int idx_beta = idx_eta + 1;
  const int idx_gamma = idx_beta + pY;
  const int idx_xi = idx_gamma + m_link;
  const int idx_zeta = idx_xi + K;
  const int idx_rchi = idx_zeta + m_ev;
  const int idx_ralpha = idx_rchi + d_chi;
  const int p_full = idx_ralpha + d_alpha;
  const double sigma2 = sigma * sigma;
  const double inv_sigma2 = 1.0 / std::max(sigma2, 1e-300);

  if (W_surv_raw_vec.n_elem != static_cast<arma::uword>(n) ||
      B_lambda_mat.n_rows != static_cast<arma::uword>(n) ||
      B_lambda_deriv_mat.n_rows != static_cast<arma::uword>(n) ||
      B_lambda_second_deriv_mat.n_rows != static_cast<arma::uword>(n)) {
    Rcpp::stop("Survival-index and spline-basis dimensions do not match n.");
  }
  
  arma::mat node_grid;
  arma::vec log_wgh;
  build_gh_grid_cpp(p_b, gh_nodes, gh_weights, node_grid, log_wgh);
  const int nq = log_wgh.n_elem;
  
  arma::mat invD = safe_solve_mat_cpp(D, arma::eye(p_b, p_b));
  invD = 0.5 * (invD + invD.t());
  
  std::vector<arma::mat> E_list;
  E_list.reserve(q_Sigma);
  for (int col = 0; col < p_b; ++col) {
    for (int row = 0; row <= col; ++row) {
      arma::mat E(p_b, p_b, fill::zeros);
      E(row, col) = 1.0;
      E(col, row) = 1.0;
      if (row == col) E(row, col) = 1.0;
      E_list.push_back(E);
    }
  }
  
  arma::mat Ic(p_full, p_full, fill::zeros);
  arma::mat Im(p_full, p_full, fill::zeros);
  arma::mat scores(n,p_full); arma::vec mean_score_total(p_full, fill::zeros);
  
  for (int i = 0; i < n; ++i) {
    int start = subj_start[i] - 1;
    int len_i = subj_len[i];
    
    arma::vec Y_i = long_Y.subvec(start, start + len_i - 1);
    arma::mat A_long_i = long_C.rows(start, start + len_i - 1);
    arma::vec Mu_i = Mu_mat.row(i).t();
    
    arma::mat Gamma_11 = A_long_i * D * A_long_i.t();
    Gamma_11.diag() += sigma2;
    arma::mat Gamma_12 = A_long_i * D;
    arma::mat Gamma_21 = Gamma_12.t();
    
    arma::vec r_y = Y_i - A_long_i * Mu_i;
    arma::vec sol1 = safe_solve_vec_cpp(Gamma_11, r_y);
    arma::vec post_means = Mu_i + Gamma_21 * sol1;
    
    arma::mat sol2 = safe_solve_mat_cpp(Gamma_11, Gamma_12);
    arma::mat post_vars = D - Gamma_21 * sol2;
    post_vars = 0.5 * (post_vars + post_vars.t());
    
    double Ti = surv_time[i];
    int event_i = event_vec[i];
    int event_pos_i = event_pos_vec[i];
    int last_ev = std::upper_bound(t_ev.begin(), t_ev.end(), Ti) - t_ev.begin();
    
    arma::mat Sigma2 = 2.0 * post_vars;
    Sigma2 = 0.5 * (Sigma2 + Sigma2.t());
    // Reference scale before subtraction accounts for cancellation.
    double covariance_scale = 2.0 * (arma::norm(D, "inf") +
      arma::norm(Gamma_21 * sol2, "inf"));
    arma::mat half_i = covariance_sqrt_cpp(Sigma2, covariance_scale);
    
    arma::mat C_ev_use;
    arma::vec log_h0_use;
    if (last_ev > 0) {
      C_ev_use = event_C.rows(0, last_ev - 1);
      log_h0_use = arma::log(h0_ev.head(last_ev));
    }
    
    arma::rowvec design_Ti = surv_C.row(i);
    arma::vec B_i = B_lambda_mat.row(i).t();
    arma::vec Bd_i = B_lambda_deriv_mat.row(i).t();
    arma::vec Bdd_i = B_lambda_second_deriv_mat.row(i).t();
    double X_i = X_vec[i];
    double W1_i = W_long_vec[i];
    double W2_i = W_surv_raw_vec[i];
    arma::vec G_long_i = G_long_mat.row(i).t();
    arma::vec G_surv_i = G_surv_mat.row(i).t();
    
    arma::vec Ybase_i;
    if (pY > 0) {
      Ybase_i = Y_mat.row(i).t();
    } else {
      Ybase_i.set_size(0);
    }
    
    // Complete-data design for u_i in the latent normal density.
    arma::mat ZB(p_b, q_mean, fill::zeros);
    for (int k = 0; k < p_b; ++k) {
      ZB(k, idx_mu + k) = 1.0;
      ZB(k, idx_tau0 + k) = X_i;
      ZB(k, idx_tau1 + k) = X_i * W1_i;
      ZB(k, idx_phi + k) = W1_i;
      for (int j = 0; j < pY; ++j) {
        ZB(k, idx_rho + k * pY + j) = Y_mat(i, j);
      }
    }
    arma::mat Ic_mean_mean = ZB.t() * invD * ZB;
    
    arma::mat Zchi(p_b, d_chi, fill::zeros);
    arma::vec g_chi;
    arma::vec coef_chi = X_i * tau1_vec + phi_vec;
    if (d_chi > 0) {
      g_chi = U_chi.t() * G_long_i;
      Zchi = coef_chi * g_chi.t();
    } else {
      g_chi.set_size(0);
    }
    arma::mat Ic_mean_chi;
    arma::mat Ic_chi_chi;
    if (d_chi > 0) {
      Ic_mean_chi = ZB.t() * invD * Zchi;
      Ic_chi_chi = Zchi.t() * invD * Zchi;
    }
    
    arma::vec g_alpha;
    arma::vec z_alpha;
    // R supplies the polynomially extended basis and its derivatives.
    // The spline and linear main effect both use the raw index.
    double lambda_slope = arma::dot(Bd_i, lambda_coef);
    double lambda_curve = arma::dot(Bdd_i, lambda_coef);
    double alpha_slope = X_i * lambda_slope + eta;
    double alpha_curve = X_i * lambda_curve;
    if (d_alpha > 0) {
      g_alpha = U_alpha.t() * G_surv_i;
      z_alpha = alpha_slope * g_alpha;
    } else {
      g_alpha.set_size(0);
      z_alpha.set_size(0);
    }
    
    arma::mat b_store(p_b, nq, fill::zeros);
    arma::mat FT_store(m_link, nq, fill::zeros);
    arma::vec R0_store(nq, fill::zeros);
    arma::vec sse_store(nq, fill::zeros);
    arma::vec logw(nq, fill::zeros);
    
    for (int q = 0; q < nq; ++q) {
      arma::vec b_q = half_i * node_grid.col(q) + post_means;
      b_store.col(q) = b_q;
      
      arma::vec resid = Y_i - A_long_i * b_q;
      sse_store[q] = arma::dot(resid, resid);
      
      double L_Ti = arma::as_scalar(design_Ti * b_q);
      FT_store.col(q) = surv_A.slice(i).t() * b_q;
      
      double risk0 = 0.0;
      if (last_ev > 0) {
        arma::vec L_ev_q = C_ev_use * b_q;
        risk0 = std::exp(log_sum_exp_cpp(log_h0_use + lp_static[i] + L_ev_q));
      }
      
      R0_store[q] = risk0;
      logw[q] = log_wgh[q] + event_i * L_Ti - risk0;
    }
    
    double mlog = logw.max();
    arma::vec w(nq, fill::zeros);
    double denom = 0.0;
    if (std::isfinite(mlog)) {
      w = arma::exp(logw - mlog);
      denom = arma::sum(w);
    }
    double denom_safe = std::max(denom, 1e-300);
    if (!std::isfinite(mlog) || !std::isfinite(denom) || !(denom > 0.0))
      Rcpp::stop("Information posterior weights cannot be normalized.");
    arma::vec pi_q = w / denom_safe;
    
    arma::vec Sbar(p_full, fill::zeros);
    arma::mat ESS(p_full, p_full, fill::zeros);
    
    for (int q = 0; q < nq; ++q) {
      double pq = pi_q[q];
      if (pq == 0.0) continue;
      arma::vec score(p_full, fill::zeros);
      arma::mat Ic_q(p_full, p_full, fill::zeros);
      arma::vec b_q = b_store.col(q);
      arma::vec R_ev_q;
      arma::vec risk1(m_link, fill::zeros);
      arma::mat risk2(m_link, m_link, fill::zeros);
      if (last_ev > 0) {
        R_ev_q = arma::exp(log_h0_use + lp_static[i] + C_ev_use * b_q);
        arma::mat features = association_features_cpp(event_A, b_q, last_ev);
        risk1 = features.t() * R_ev_q;
        risk2 = features.t() * (features.each_col() % R_ev_q);
      }
      arma::vec dq = b_q - Mu_i;
      arma::vec v = invD * dq;
      
      // Latent normal mean block: mu, tau0, tau1, phi, rho.
      score.subvec(0, q_mean - 1) = ZB.t() * v;
      Ic_q.submat(0, 0, q_mean - 1, q_mean - 1) = Ic_mean_mean;
      
      // Longitudinal projection tangent block r_chi.  This includes both the
      // first-derivative contribution u_a' Sigma^{-1} u_b and the curvature
      // correction -u_ab' Sigma^{-1}(b_i-u_i) induced by W1 = chi(r)'G.
      if (d_chi > 0) {
        score.subvec(idx_rchi, idx_rchi + d_chi - 1) = Zchi.t() * v;
        Ic_q.submat(0, idx_rchi, q_mean - 1, idx_rchi + d_chi - 1) = Ic_mean_chi;
        Ic_q.submat(idx_rchi, 0, idx_rchi + d_chi - 1, q_mean - 1) = Ic_mean_chi.t();
        Ic_q.submat(idx_rchi, idx_rchi, idx_rchi + d_chi - 1, idx_rchi + d_chi - 1) = Ic_chi_chi;
        for (int aa = 0; aa < d_chi; ++aa) {
          double ga = g_chi[aa];
          int ira = idx_rchi + aa;
          for (int k = 0; k < p_b; ++k) {
            double add_tau1 = -X_i * ga * v[k];
            int itau1 = idx_tau1 + k;
            Ic_q(itau1, ira) += add_tau1;
            Ic_q(ira, itau1) += add_tau1;
            double add_phi = -ga * v[k];
            int iphi = idx_phi + k;
            Ic_q(iphi, ira) += add_phi;
            Ic_q(ira, iphi) += add_phi;
          }
          // d^2 u_i / d r_chi_a^2 = -(X_i tau1 + phi) W1_i.
          Ic_q(ira, ira) += W1_i * arma::dot(coef_chi, v);
        }
      }
      
      // Latent covariance block: vech(Sigma), including cross curvature with
      // the latent mean block and the longitudinal projection tangent block.
      for (int a = 0; a < q_Sigma; ++a) {
        const arma::mat& Ea = E_list[a];
        int ia = idx_Sigma + a;
        double tr_a = arma::trace(invD * Ea);
        double quad_a = arma::as_scalar(v.t() * Ea * v);
        score[ia] = 0.5 * (quad_a - tr_a);
        arma::vec cross_mean_a = ZB.t() * invD * Ea * v;
        Ic_q.submat(0, ia, q_mean - 1, ia) = cross_mean_a;
        Ic_q.submat(ia, 0, ia, q_mean - 1) = cross_mean_a.t();
        if (d_chi > 0) {
          arma::vec cross_chi_a = Zchi.t() * invD * Ea * v;
          Ic_q.submat(idx_rchi, ia, idx_rchi + d_chi - 1, ia) = cross_chi_a;
          Ic_q.submat(ia, idx_rchi, ia, idx_rchi + d_chi - 1) = cross_chi_a.t();
        }
      }
      for (int a = 0; a < q_Sigma; ++a) {
        const arma::mat& Ea = E_list[a];
        int ia = idx_Sigma + a;
        for (int b = 0; b < q_Sigma; ++b) {
          const arma::mat& Eb = E_list[b];
          int ib = idx_Sigma + b;
          double term1 = arma::as_scalar(v.t() * Ea * invD * Eb * v);
          double term2 = 0.5 * arma::trace(invD * Eb * invD * Ea);
          Ic_q(ia, ib) = term1 - term2;
        }
      }
      
      // Longitudinal measurement variance parameterized by log(sigma^2).
      score[idx_logsigma2] = -0.5 * static_cast<double>(len_i) + 0.5 * sse_store[q] * inv_sigma2;
      Ic_q(idx_logsigma2, idx_logsigma2) = 0.5 * sse_store[q] * inv_sigma2;
      
      // Survival block: eta, beta, gamma, xi, baseline log-jumps, and r_alpha.
      double ev_minus_R0 = static_cast<double>(event_i) - R0_store[q];
      score[idx_eta] = W2_i * ev_minus_R0;
      if (pY > 0) {
        score.subvec(idx_beta, idx_beta + pY - 1) = Ybase_i * ev_minus_R0;
      }
      score.subvec(idx_gamma, idx_gamma + m_link - 1) = static_cast<double>(event_i) * FT_store.col(q) - risk1;
      score.subvec(idx_xi, idx_xi + K - 1) = X_i * B_i * ev_minus_R0;
      if (d_alpha > 0) {
        score.subvec(idx_ralpha, idx_ralpha + d_alpha - 1) = z_alpha * ev_minus_R0;
      }
      
      if (event_i == 1 && event_pos_i >= 1 && event_pos_i <= m_ev) {
        score[idx_zeta + event_pos_i - 1] += 1.0;
      }
      
      const int d_static = 1 + pY + K + d_alpha;
      arma::vec z_static(d_static, fill::zeros);
      arma::uvec idx_static(d_static);
      z_static[0] = W2_i;
      idx_static[0] = idx_eta;
      for (int j = 0; j < pY; ++j) {
        z_static[1 + j] = Ybase_i[j];
        idx_static[1 + j] = idx_beta + j;
      }
      for (int kk = 0; kk < K; ++kk) {
        z_static[1 + pY + kk] = X_i * B_i[kk];
        idx_static[1 + pY + kk] = idx_xi + kk;
      }
      for (int aa = 0; aa < d_alpha; ++aa) {
        z_static[1 + pY + K + aa] = z_alpha[aa];
        idx_static[1 + pY + K + aa] = idx_ralpha + aa;
      }
      
      for (arma::uword a = 0; a < idx_static.n_elem; ++a) {
        int ia = idx_static[a];
        for (arma::uword b = 0; b < idx_static.n_elem; ++b) {
          int ib = idx_static[b];
          Ic_q(ia, ib) = z_static[a] * z_static[b] * R0_store[q];
        }
        Ic_q.submat(ia, idx_gamma, ia, idx_gamma + m_link - 1) = z_static[a] * risk1.t();
        Ic_q.submat(idx_gamma, ia, idx_gamma + m_link - 1, ia) = z_static[a] * risk1;
      }
      Ic_q.submat(idx_gamma, idx_gamma, idx_gamma + m_link - 1, idx_gamma + m_link - 1) = risk2;
      
      // Survival projection curvature: add (R0 - Delta) q_ab for the
      // nonzero second derivatives involving r_alpha.
      if (d_alpha > 0) {
        double q2_weight = R0_store[q] - static_cast<double>(event_i);
        for (int aa = 0; aa < d_alpha; ++aa) {
          double ga = g_alpha[aa];
          int ira = idx_ralpha + aa;
          double add_eta = q2_weight * ga;
          Ic_q(idx_eta, ira) += add_eta;
          Ic_q(ira, idx_eta) += add_eta;
          for (int kk = 0; kk < K; ++kk) {
            double add_xi = q2_weight * X_i * Bd_i[kk] * ga;
            int ixi = idx_xi + kk;
            Ic_q(ixi, ira) += add_xi;
            Ic_q(ira, ixi) += add_xi;
          }
          for (int bb = 0; bb < d_alpha; ++bb) {
            double gb = g_alpha[bb];
            int irb = idx_ralpha + bb;
            double qab = alpha_curve * ga * gb;
            if (aa == bb) qab -= alpha_slope * W2_i;
            Ic_q(ira, irb) += q2_weight * qab;
          }
        }
      }
      
      if (last_ev > 0) {
        for (int ell = 0; ell < last_ev; ++ell) {
          int iz = idx_zeta + ell;
          double Rell = R_ev_q[ell];
          arma::vec fell = event_A.slice(ell).t() * b_q;
          score[iz] -= Rell;
          Ic_q(iz, iz) += Rell;
          for (arma::uword a = 0; a < idx_static.n_elem; ++a) {
            int ia = idx_static[a];
            Ic_q(iz, ia) += Rell * z_static[a];
            Ic_q(ia, iz) += Rell * z_static[a];
          }
          Ic_q.submat(iz, idx_gamma, iz, idx_gamma + m_link - 1) += Rell * fell.t();
          Ic_q.submat(idx_gamma, iz, idx_gamma + m_link - 1, iz) += Rell * fell;
        }
      }
      
      Sbar += pq * score;
      ESS += pq * (score * score.t());
      Ic += pq * Ic_q;
    }
    
    Im += ESS - Sbar * Sbar.t();
    scores.row(i)=Sbar.t(); mean_score_total += Sbar;
  }
  
  Ic = 0.5 * (Ic + Ic.t());
  Im = 0.5 * (Im + Im.t());
  arma::mat Io = Ic - Im;
  Io = 0.5 * (Io + Io.t());
  if (!Ic.is_finite() || !Im.is_finite() || !Io.is_finite() ||
      !mean_score_total.is_finite())
    Rcpp::stop("Observed information is non-finite; inspect survival predictors and hazard jumps.");
  
  return Rcpp::List::create(
    Rcpp::Named("scores")=scores, Rcpp::Named("Ic") = Ic,
    Rcpp::Named("Im") = Im,
    Rcpp::Named("Io") = Io,
    Rcpp::Named("mean_score") = mean_score_total,
    Rcpp::Named("full_dim") = p_full,
    Rcpp::Named("idx_tau0") = idx_tau0 + 1,
    Rcpp::Named("idx_tau1") = idx_tau1 + 1,
    Rcpp::Named("idx_gamma") = idx_gamma + 1,
    Rcpp::Named("m_link") = m_link,
    Rcpp::Named("idx_xi") = idx_xi + 1,
    Rcpp::Named("idx_zeta") = idx_zeta + 1,
    Rcpp::Named("idx_rchi") = idx_rchi + 1,
    Rcpp::Named("idx_ralpha") = idx_ralpha + 1,
    Rcpp::Named("m_ev") = m_ev,
    Rcpp::Named("d_chi") = d_chi,
    Rcpp::Named("d_alpha") = d_alpha,
    Rcpp::Named("projection_second_order") = true,
    Rcpp::Named("lambda_second_derivative_used") = true,
    Rcpp::Named("polynomial_spline_derivatives_used") = true
  );
}
