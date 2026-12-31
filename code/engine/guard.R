# R13.1. Versioned consistency checks for a local Slope REFIT.
# A checksum detects accidental stale/corrupt records. It does not authenticate
# the writer. Only use private, trusted checkpoints made by this implementation.
hash13 <- function(x) unname(tools::sha256sum(bytes=serialize(x,NULL,version=2)))
data_params13 <- function(p) {
  need13(is.list(p) && !anyDuplicated(names(p)), "invalid parameter record")
  p[setdiff(names(p),c("lambda","lambda_grad"))]
}
field13 <- function(x,k) if(is.list(x)) x[[k]] else NULL
# Numeric endpoint and criterion evidence are separate. A failed criterion
# must never discard a valid point estimate or promote a runner-up.
fit_key13 <- function(f,meta) {
  names0 <- c("run_mode","control","factors_long","factors_surv","penalty_matrix",
    "association_event_design","pg_history","hist_est_change","hist_obs_loglik",
    "hist_surv_Q_gain","hist_gamma_Q_gain","final_observed_loglik","converged",
    "knot_spec_result")
  hash13(list(meta=meta,params=data_params13(f[["params"]]),
              fit=f[names0],link=f[["association"]][c("link","method","p","settings")]))
}
ic_key13 <- function(f,key) hash13(list(key=key,info=f[["observed_information_result"]],
       criterion=f[["information_criteria_result"]],row=f[["refit_score"]],GIC=f[["GIC"]]))
stamp13 <- function(f,scope,phase,debit,ne) {
  m <- list(scope=scope,phase=phase,debit=as.integer(debit),calls=as.integer(ne))
  k <- fit_key13(f,m)
  f$proof13 <- list(meta=m,key=k,ic_key=ic_key13(f,k))
  f
}

# Scope + exact fit/last-iteration consistency, checked anew on import.
check_stop13 <- function(f,scope,ctl) {
  need13(is.list(f) && !anyDuplicated(names(f)), "not a complete REFIT")
  tag <- f[["proof13"]]; m <- tag[["meta"]]; fc <- f[["control"]]
  h <- f[["hist_est_change"]]; pg <- f[["pg_history"]]; k <- length(h)
  need13(identical(m$scope,scope) && m$phase %in% c("prefix","continuation","full","restart"),
         "unverified fit origin or different controls")
  debit <- if(m$phase=="continuation")11L else 0L
  limit <- if(m$phase=="prefix")11L else ctl$max_iter-debit
  first <- max(1L,ctl$min_iter_stop-debit)
  need13(m$debit==debit && fc$max_iter==limit && fc$min_iter_stop==first &&
         fc$tolerance_est==ctl$tolerance_est && is.numeric(h) && is.null(dim(h)) &&
         k>=1L && k==m$calls && k<=limit && k+debit<=ctl$max_iter &&
         all(is.finite(h) & h>=0), "missing or incompatible convergence history")
  need13(is.matrix(pg) && is.numeric(pg) && nrow(pg)==k &&
         identical(colnames(pg),c("iter_L","iter_S","residual_L","residual_S")) &&
         all(is.finite(pg)) && all(pg>=0), "missing or invalid PG history")
  need13(identical(tag$key,fit_key13(f,m)), "stale parameter/history pair")
  if (isTRUE(f[["converged"]])) {
    need13(k>=first && h[k]<ctl$tolerance_est,"not converged under requested tolerance")
    if (k>first) need13(all(h[first:(k-1L)]>=ctl$tolerance_est),"inconsistent stopping time")
  }
  invisible(TRUE)
}

verify_ic13 <- function(f,n,L,S,ny,K,tt,rho,Omega,ll) {
  info <- f[["observed_information_result"]]; crit <- f[["information_criteria_result"]]
  tag <- f[["proof13"]]
  need13(identical(tag$ic_key,ic_key13(f,tag$key)), "changed information product")
  seqnm <- function(prefix,n)if(n>0L)paste0(prefix,seq_len(n)) else character()
  names0 <- c("mu_1","mu_2","tau0_1","tau0_2","tau1_1","tau1_2","phi_1","phi_2",
    paste0("rho_",seq_len(ny),"_1"),paste0("rho_",seq_len(ny),"_2"),
    "Sigma_1_1","Sigma_1_2","Sigma_2_2","log_sigma2","eta",seqnm("beta_",ny),
    "gamma_slope",seqnm("lambda_coef_",K),seqnm("log_h0_jump_",length(tt$times)),
    seqnm("r_chi_",length(L)-1L),seqnm("r_alpha_",length(S)-1L))
  j <- match(seqnm("lambda_coef_",K),names0); d <- length(names0)
  mat <- function(x,nr,nc) is.matrix(x) && is.numeric(x) &&
     identical(dim(x),as.integer(c(nr,nc))) && all(is.finite(x))
  U <- info[["scores"]]
  need13(identical(info$full_parameter_names,names0) &&
         identical(as.integer(info$spline_index),j) && mat(U,n,d) &&
         (is.null(colnames(U)) || identical(colnames(U),names0)) &&
         length(info$mean_score)==d && max(abs(colSums(U)-info$mean_score))<1e-6 &&
         mat(info$Omega,K,K) && max(abs(info$Omega-Omega))<1e-8,"invalid GIC coordinates or scores")
  for (a in c("Io_data","Ic_data","Im_data")) {
    x <- info[[a]]
    need13(mat(x,d,d) && identical(rownames(x),names0) && identical(colnames(x),names0) &&
           isSymmetric(x), "malformed observed information")
  }
  A <- info$Io_data
  need13(max(abs(A-(info$Ic_data-info$Im_data)))<1e-7, "information decomposition mismatch")
  A[j,j] <- A[j,j,drop=FALSE]+rho*info$Omega
  tr <- gic_trace(A,U) # centered scores, Cholesky, no ridge
  gic <- 2*(tr-ll)
  row <- f[["refit_score"]]
  need13(is.data.frame(row) && nrow(row)==1L && isTRUE(row$converged) &&
         row$n_subjects==n && row$link=="slope" && row$rho_lambda==rho &&
         abs(row$observed_loglik-ll)<1e-7 && abs(row$trace-tr)<1e-7 &&
         abs(row$GIC-gic)<1e-7,"stale refit score")
  need13(crit$n_subjects==n && crit$n_baseline_log_jumps==length(tt$times) &&
       crit$rho_lambda==rho && finite13(tr) && finite13(f[["GIC"]]) &&
       abs(crit$observed_loglik-ll)<1e-7 && abs(crit$trace-tr)<1e-7 &&
       abs(crit$GIC-gic)<1e-7 && abs(f[["GIC"]]-gic)<1e-7, "GIC trace mismatch")
  TRUE
}
