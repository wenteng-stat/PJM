# Criteria on the total likelihood scale. No penalty is subtracted from ll.
projection_criterion <- function(ll, n, sL, sS) {
  z <- c(n, sL, sS)
  if (length(z) != 3L || any(!is.finite(z) | z < 1 | z != floor(z)))
    stop("PS-BIC needs nonempty supports and a positive subject count.")
  -2 * ll + log(n) * (sL + sS - 2L)
}

gic_trace <- function(A, scores) {
  if (!is.matrix(A) || nrow(A) != ncol(A) || !isSymmetric(unname(A)) ||
      !is.matrix(scores) || ncol(scores) != nrow(A) ||
      any(!is.finite(A)) || any(!is.finite(scores))) stop("Invalid information or scores.")
  U <- scale(scores, center = TRUE, scale = FALSE)
  R <- tryCatch(chol(A), error = function(e)
    stop("Cholesky failed for the penalized observed information. No GIC."))
  sum(forwardsolve(t(R), t(U))^2)
}

validate_engine_controls <- function(x, defaults) {
  if (length(x) && (is.null(names(x)) || anyDuplicated(names(x)) ||
      any(!names(x) %in% names(defaults))))
    stop("Unknown or duplicate control: ", paste(setdiff(names(x), names(defaults)), collapse = ", "))
  v <- utils::modifyList(defaults, x, keep.null = TRUE)
  ints <- c("n_nodes","max_iter","min_iter_stop","max_iter_lambda","pg_max_iter",
            "lambda_grid_stop_n","K_lambda","deg_lambda")
  for (key in c(ints, "tolerance_est","tol_lambda","pg_t_long","pg_t_surv",
                "pg_tol_long","pg_tol_surv","pg_shrink","pg_omega",
                "gamma_armijo_c","gamma_line_search_shrink")) {
    a <- v[[key]]
    if (!is.numeric(a) || length(a) != 1L || !is.finite(a) || a <= 0 ||
        (key %in% ints && a != floor(a))) stop("Invalid positive control: ", key)
  }
  for (key in c("pg_shrink","pg_omega","gamma_armijo_c","gamma_line_search_shrink"))
    if (v[[key]] >= 1) stop(key, " must be strictly between 0 and 1.")
  for (key in c("rho_lambda","penalty_proj_long","penalty_proj_surv")) {
    a <- v[[key]]
    if (length(a) != 1L || !is.numeric(a) || !is.finite(a) || a < 0) stop("Invalid penalty: ", key)
  }
  if (!isTRUE(v$info_ridge == 0)) stop("COMPASS requires info_ridge = 0.")
  if (v$deg_lambda != 3 || v$K_lambda < 4 || v$n_nodes < 2) stop("Require cubic splines and at least two nodes.")
  invisible(TRUE)
}

# Compute diagnostics separately from eligibility. The penalized score is not
# the centered empirical score matrix used for the GIC trace.
information_diagnostics <- function(fit) {
  o <- fit$observed_information_result
  if (is.null(o)) return(c(min_scaled_eig=NA_real_, gain=NA_real_, max_scaled_score=NA_real_))
  A <- o$Io_data
  j <- o$spline_index
  P <- fit$control$rho_lambda * o$Omega
  A[j,j] <- A[j,j] + P
  s <- as.numeric(o$mean_score)
  s[j] <- s[j] - drop(P %*% fit$params$lambda_coef)
  R <- tryCatch(chol(A), error=function(e) NULL)
  ok <- all(is.finite(A)) && all(diag(A)>0)
  c(min_scaled_eig=if (ok) min(eigen(cov2cor(A), symmetric=TRUE, only.values=TRUE)$values) else NA_real_,
    gain=if (!is.null(R)) sum(forwardsolve(t(R),s)^2)/2 else NA_real_,
    max_scaled_score=if (ok) max(abs(s)/sqrt(diag(A))) else NA_real_)
}

# One path is a single fixed design, association, basis, rho, precision and start.
rank_ps_path <- function(tab) {
  if (!nrow(tab) || length(unique(tab$rho)) != 1L ||
      length(unique(tab$path_id)) != 1L || !all(tab$mode == "PS_BIC"))
    stop("Rank each PS-BIC path separately.")
  ok <- which(tab$eligible & tab$converged & is.finite(tab$PS_BIC) &
              is.finite(tab$logLik) & tab$sL > 0 & tab$sS > 0)
  tab$delta_PS_BIC <- NA_real_
  tab$representative <- FALSE
  if (length(ok)) {
    tab$delta_PS_BIC[ok] <- tab$PS_BIC[ok] - min(tab$PS_BIC[ok])
    idx <- ok[order(tab$PS_BIC[ok], tab$penalty_L[ok], tab$penalty_S[ok])]
    tab$representative[idx[!duplicated(tab$support_key[idx])]] <- TRUE
  }
  reps <- tab[tab$representative,,drop=FALSE]
  list(grid=tab, supports=reps[order(reps$PS_BIC),,drop=FALSE])
}

rank_gic <- function(tab) {
  if (length(unique(tab$comparison_key)) != 1L || any(!tab$mode %in% c("GIC","REFIT")))
    stop("GIC requires common data, responses, event representation and precision.")
  ok <- which(tab$eligible & tab$converged & is.finite(tab$GIC) & is.finite(tab$logLik))
  tab$delta_GIC <- NA_real_
  if (length(ok)) tab$delta_GIC[ok] <- tab$GIC[ok] - min(tab$GIC[ok])
  tab[order(tab$delta_GIC,na.last=TRUE),,drop=FALSE]
}
