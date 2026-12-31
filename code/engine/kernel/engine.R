# COMPASS 196-time engine. Numerical updates follow the archived implementation.
# Common-covariance longitudinal GLS reduces to the multivariate normal equations.
# The small fixed stabilizers in the updates are never applied to the GIC matrix.
.pjm_cpp <- new.env(parent = emptyenv())

load_joint_cpp <- function(cpp_file, require_information = FALSE) {
  if (!requireNamespace("Rcpp", quietly = TRUE)) stop("Package 'Rcpp' is required.")
  if (!requireNamespace("statmod", quietly = TRUE)) stop("Package 'statmod' is required.")
  if (!requireNamespace("splines", quietly = TRUE)) stop("Package 'splines' is required.")

  cpp_file <- normalizePath(cpp_file, mustWork = TRUE)
  required_cpp <- c("estep_joint_cpp", "aggregate_log_A_cpp", "association_q_cpp", "observed_loglik_joint_cpp")
  if (isTRUE(require_information)) {
    required_cpp <- c(required_cpp, "comprehensive_info_cpp")
  }
  missing_cpp <- required_cpp[!vapply(required_cpp, exists, logical(1), mode = "function")]
  key <- list(path = cpp_file, hash = unname(tools::md5sum(cpp_file)))
  loaded_same_file <- identical(.pjm_cpp$key, key)
  if (!loaded_same_file || length(missing_cpp) > 0) {
    Rcpp::sourceCpp(cpp_file)
    .pjm_cpp$key <- key
  }

  missing_cpp <- required_cpp[!vapply(required_cpp, exists, logical(1), mode = "function")]
  if (length(missing_cpp) > 0) {
    stop("The C++ file does not export required functions: ", paste(missing_cpp, collapse = ", "))
  }
  invisible(TRUE)
}

# All coefficient responses share the same subject design and covariance.
# The normal equations cancel D^-1. Retain the two legacy diagonal increments
# in their original order for reproducibility, after a rank check on raw Z.
longitudinal_gls <- function(Z, M) {
  if (qr(Z)$rank < ncol(Z)) stop("Rank deficient longitudinal design.")
  ZZ <- crossprod(Z) + diag(1e-8,ncol(Z))
  t(solve(ZZ + diag(1e-10,ncol(Z)), crossprod(Z,M)))
}

fit_joint_model <- function(full_data,
                            surv_data,
                            cpp_file,
                            run_mode = c("GIC", "PS_BIC", "REFIT"),
                            factors_long = NULL,
                            factors_surv = NULL,
                            control = list(),
                            init = NULL,
                            c_fun = NULL,
                            association,
                            verbose = TRUE,
                            allow_partial = FALSE,
                            resume13 = NULL, prefix13 = FALSE) {
  if (is.null(c_fun)) {
    c_fun <- function(t) c(1, t)
  }
  run_mode <- match.arg(run_mode)
  if (any(!is.finite(surv_data$X)) || !all(surv_data$X %in% 0:1) ||
      !all(surv_data$event %in% 0:1) || any(!is.finite(surv_data$surv_time)) ||
      any(surv_data$surv_time <= 0) || any(!is.finite(full_data$time)) ||
      any(!is.finite(full_data$Y))) stop("Invalid treatment, follow-up, event or longitudinal data.")
  load_joint_cpp(cpp_file, require_information = run_mode %in% c("GIC", "REFIT"))
  start_time <- proc.time()
  vcat <- function(...) if (isTRUE(verbose)) cat(...)
  if (verbose) print_link_spec(association)

  # =========================================================
  # 0) Data preprocess
  # =========================================================
  required_surv_cols <- c("id", "X", "surv_time", "event")
  required_long_cols <- c("id", "time", "Y")

  miss_surv <- setdiff(required_surv_cols, names(surv_data))
  miss_long <- setdiff(required_long_cols, names(full_data))
  if (length(miss_surv) > 0) stop("surv_data is missing required columns: ", paste(miss_surv, collapse = ", "))
  if (length(miss_long) > 0) stop("full_data is missing required columns: ", paste(miss_long, collapse = ", "))

  surv_data <- surv_data[order(surv_data$id), ]
  long_data <- full_data[order(full_data$id, full_data$time), ]

  ids <- unique(long_data$id)
  n <- length(ids)

  idx_long <- split(seq_len(nrow(long_data)), long_data$id)
  idx_surv <- match(ids, surv_data$id)

  if (anyDuplicated(surv_data$id)) stop("surv_data should contain one row per subject id.")
  if (anyNA(idx_surv)) stop("Some subject ids in full_data are missing in surv_data.")
  if (nrow(surv_data) != n) stop("This script currently assumes one survival row per subject.")

  # subject pointers for Rcpp E-step
  rle_id <- rle(long_data$id)
  subj_len <- as.integer(rle_id$lengths)
  subj_start <- cumsum(c(1L, head(subj_len, -1L)))
  stopifnot(length(subj_len) == n)
  stopifnot(all(as.integer(rle_id$values) == as.integer(ids)))

  # baseline covariates in survival: Y1, Y2, ...
  Y_cols <- grep("^Y[0-9]+$", names(surv_data), value = TRUE)
  pY <- length(Y_cols)
  Y_mat <- if (pY > 0) {
    as.matrix(surv_data[idx_surv, Y_cols, drop = FALSE])
  } else {
    matrix(0, nrow = n, ncol = 0)
  }

  # Genetic-factor matrices for the two projections.
  G_cols_all <- grep("^W[0-9]+$", names(surv_data), value = TRUE)
  if (length(G_cols_all) == 0) stop("No genetic-score columns found in surv_data. Expected columns named W1, W2, ...")
  factor_numbers_all <- as.integer(sub("^W", "", G_cols_all))
  factors_long <- resolve_factor_numbers(factors_long, factor_numbers_all)
  factors_surv <- resolve_factor_numbers(factors_surv, factor_numbers_all)
  G_cols_long <- paste0("W", factors_long)
  G_cols_surv <- paste0("W", factors_surv)
  G_long_mat <- as.matrix(surv_data[idx_surv, G_cols_long, drop = FALSE])
  G_surv_mat <- as.matrix(surv_data[idx_surv, G_cols_surv, drop = FALSE])
  if (any(!is.finite(c(G_long_mat, G_surv_mat, Y_mat)))) stop("Non-finite design.")
  mG_long <- ncol(G_long_mat)
  mG_surv <- ncol(G_surv_mat)

  # generalized longitudinal basis c(t)
  if (!exists("c_fun")) {
    c_fun <- function(t) c(1, t)
  }
  c0 <- c_fun(0)
  stopifnot(is.numeric(c0), length(c0) >= 1)
  p_long <- length(c0)
  if (association$p != p_long) stop("Association and measurement basis dimensions differ.")

  make_c_mat <- function(t_vec) {
    make_c_mat_simple(t_vec, c_fun = c_fun)
  }

  long_C <- make_c_mat(long_data$time)
  deaths <- which(surv_data$event == 1)
  if (!length(deaths)) stop("At least one observed event is required.")
  event_times <- sort(unique(surv_data$surv_time[deaths]))
  event_group <- match(surv_data$surv_time[deaths], event_times)
  event_count <- tabulate(event_group, length(event_times))
  t_ev <- event_times
  m_ev <- length(t_ev)
  event_A <- make_link_array(event_times, association)
  surv_A <- make_link_array(surv_data$surv_time[idx_surv], association)

  EPS <- 1e-12
  drop1 <- function(x) as.numeric(x)
  l2norm <- function(x) sqrt(sum(x^2))

  extend_vec <- function(x, len_out, fill = 0) {
    x <- as.numeric(x)
    if (length(x) >= len_out) return(x[seq_len(len_out)])
    c(x, rep(fill, len_out - length(x)))
  }

  safe_solve <- function(A, b, ridge0 = 1e-10) {
    # One fixed numerical ridge; never increase it or switch to an approximate solve.
    solve(A + diag(ridge0, nrow(A)), b)
  }

  get_betaY_vec <- function(beta, Ymat, n_obs) {
    if (length(beta) > 0) drop1(Ymat %*% beta) else rep(0, n_obs)
  }

  # =========================================================
  # 1) Tuning parameters
  # =========================================================
  control_defaults <- list(
    penalty_proj_surv = 0,
    penalty_proj_long = 0,
    projection_active_tol = 1e-4,
    K_lambda = 12,
    deg_lambda = 3,
    rho_lambda = 1e0,
    max_iter_lambda = 30,
    tol_lambda = 1e-6,
    knot_spec = "fixed",
    n_pilot_knot_updates = 2L,
    adaptive_bnd_probs = c(0, 1),
    adaptive_bnd_padding = 0.05,
    bnd = c(-2.1, 2.1),
    specified_bnd = NULL,
    specified_interior_knots = NULL,
    lambda_grid_stop_n = 100,
    tolerance_est = 5e-2,
    min_iter_stop = 5,
    n_nodes = 2,
    max_iter = 100,
    pg_t_long = 0.01,
    pg_t_surv = 0.005,
    pg_max_iter = 100,
    # PG tolerances measure ||x_new - x|| / accepted step size.
    pg_tol_long = 1e-3,
    pg_tol_surv = 2e-2,
    pg_shrink = 0.5,
    pg_omega = 0.5,
    gamma_armijo_c = 1e-4,
    gamma_line_search_shrink = 0.5,
    var_lambda_grid = NULL,
    var_effect_grid = NULL,
    # Fixed user-specified information ridge; no automatic fallback.
    info_ridge = 0
  )
  validate_engine_controls(control, control_defaults)
  control <- utils::modifyList(control_defaults, control, keep.null = TRUE)

  if (run_mode == "PS_BIC") {
    if (!control$knot_spec %in% c("specified","fixed")) stop("Freeze knots before PS-BIC screening.")
    penalty_proj_surv <- as.numeric(control$penalty_proj_surv)
    penalty_proj_long <- as.numeric(control$penalty_proj_long)
    if (any(!is.finite(c(penalty_proj_surv, penalty_proj_long))) ||
        penalty_proj_surv < 0 || penalty_proj_long < 0) {
      stop("Projection L1 penalties must be finite and nonnegative in PS_BIC mode.")
    }
  } else {
    penalty_proj_surv <- 0
    penalty_proj_long <- 0
    control$penalty_proj_surv <- 0
    control$penalty_proj_long <- 0
  }
  projection_active_tol <- as.numeric(control$projection_active_tol)
  if (!isTRUE(projection_active_tol == 1e-4)) stop("Use the COMPASS active threshold of 1e-4.")
  if (length(projection_active_tol) != 1L || !is.finite(projection_active_tol) ||
      projection_active_tol < 0) {
    stop("projection_active_tol must be one finite nonnegative value.")
  }

  K_lambda <- control$K_lambda
  deg_lambda <- control$deg_lambda
  rho_lambda <- control$rho_lambda
  max_iter_lambda <- control$max_iter_lambda
  tol_lambda <- control$tol_lambda
  knot_spec <- as.character(control$knot_spec)[1]
  n_pilot_knot_updates_input <- control$n_pilot_knot_updates
  adaptive_bnd_probs <- control$adaptive_bnd_probs
  adaptive_bnd_padding <- control$adaptive_bnd_padding
  bnd <- control$bnd
  lambda_grid_stop_n <- control$lambda_grid_stop_n
  tolerance_est <- control$tolerance_est
  min_iter_stop <- control$min_iter_stop
  n_nodes <- control$n_nodes
  max_iter <- control$max_iter
  pg_t_long <- control$pg_t_long
  pg_t_surv <- control$pg_t_surv
  pg_max_iter <- control$pg_max_iter
  pg_tol_long <- control$pg_tol_long
  pg_tol_surv <- control$pg_tol_surv
  pg_shrink <- control$pg_shrink
  pg_omega <- control$pg_omega
  gamma_armijo_c <- control$gamma_armijo_c
  gamma_line_search_shrink <- control$gamma_line_search_shrink
  var_lambda_grid <- control$var_lambda_grid
  var_effect_grid <- control$var_effect_grid
  info_ridge <- as.numeric(control$info_ridge)

  valid_knot_specs <- c("fixed", "specified", "adaptive_interior", "adaptive_all")
  if (!(knot_spec %in% valid_knot_specs)) {
    stop("control$knot_spec must be one of: ", paste(valid_knot_specs, collapse = ", "))
  }
  if (length(bnd) != 2L || any(!is.finite(bnd)) || bnd[1] >= bnd[2]) {
    stop("control$bnd must contain two finite, strictly increasing values.")
  }
  if (!is.finite(info_ridge) || info_ridge < 0) {
    stop("control$info_ridge must be finite and nonnegative.")
  }
  if (knot_spec %in% c("adaptive_interior", "adaptive_all") &&
      (length(n_pilot_knot_updates_input) != 1L ||
       !is.finite(n_pilot_knot_updates_input) ||
       n_pilot_knot_updates_input < 1 ||
       n_pilot_knot_updates_input != as.integer(n_pilot_knot_updates_input))) {
    stop("control$n_pilot_knot_updates must be a positive integer for adaptive knot modes.")
  }
  if (knot_spec == "adaptive_all" &&
      (length(adaptive_bnd_probs) != 2L || any(!is.finite(adaptive_bnd_probs)) ||
       adaptive_bnd_probs[1] < 0 || adaptive_bnd_probs[2] > 1 ||
       adaptive_bnd_probs[1] >= adaptive_bnd_probs[2])) {
    stop("control$adaptive_bnd_probs must be two increasing probabilities in [0, 1].")
  }

  specified_knots <- NULL
  if (knot_spec == "adaptive_all" &&
      (length(adaptive_bnd_padding) != 1L || !is.finite(adaptive_bnd_padding) || adaptive_bnd_padding < 0))
    stop("adaptive_bnd_padding must be one finite nonnegative number.")

  if (knot_spec == "specified") {
    specified_bnd <- if (is.null(control$specified_bnd)) {
      bnd
    } else {
      as.numeric(control$specified_bnd)
    }
    specified_knots <- as.numeric(control$specified_interior_knots)
    n_interior_expected <- max(K_lambda - deg_lambda - 1L, 0L)
    if (length(specified_bnd) != 2L || any(!is.finite(specified_bnd)) ||
        specified_bnd[1] >= specified_bnd[2]) {
      stop("control$specified_bnd must contain two finite, strictly increasing values.")
    }
    if (length(specified_knots) != n_interior_expected) {
      stop("control$specified_interior_knots must contain K_lambda - deg_lambda - 1 values.")
    }
    if (length(specified_knots) > 0L &&
        (any(!is.finite(specified_knots)) || any(diff(specified_knots) <= 0) ||
         specified_knots[1] <= specified_bnd[1] ||
         specified_knots[length(specified_knots)] >= specified_bnd[2])) {
      stop("Specified interior knots must be finite, strictly increasing, and strictly inside specified_bnd.")
    }
    bnd <- specified_bnd
  }

  n_pilot_knot_updates <- if (knot_spec %in% c("fixed", "specified")) {
    0L
  } else {
    as.integer(n_pilot_knot_updates_input)
  }

  if (is.null(var_lambda_grid)) var_lambda_grid <- seq(bnd[1], bnd[2], length.out = 20L)
  if (is.null(var_effect_grid)) {
    var_effect_grid <- data.frame(
      w1 = c(-1, 0, 1),
      w2 = c(-1, 0, 1),
      time = c(6, 12, 18)
    )
  }

  if (verbose) {
    cat("Run mode:", run_mode, "\n")
    cat("Knot specification:", knot_spec, "\n")
  }

  # rebuild GH nodes if needed
  quad <- statmod::gauss.quad(n_nodes, kind = "hermite")
  gh_nodes <- quad$nodes
  gh_weights <- quad$weights

  lambda_grid_stop <- seq(bnd[1], bnd[2], length.out = lambda_grid_stop_n)

  # =========================================================
  # Helper: estimate-change metrics
  # =========================================================
  rel_change <- function(new, old, floor = 1e-4) {
    new <- as.numeric(new)
    old <- as.numeric(old)
    sqrt(sum((new - old)^2)) / (sqrt(sum(old^2)) + floor)
  }

  proj_change <- function(new, old) {
    min(
      sqrt(sum((new - old)^2)),
      sqrt(sum((new + old)^2))
    )
  }

  fun_change <- function(f_new, f_old, grid, floor = 1e-4) {
    v_new <- as.numeric(f_new(grid))
    v_old <- as.numeric(f_old(grid))
    sqrt(mean((v_new - v_old)^2)) / (sqrt(mean(v_old^2)) + floor)
  }

  # =========================================================
  # 2) Survival spline update for lambda(W), eta, beta
  # =========================================================
  default_interior_knots <- function(K = 15, degree = 3, bnd = c(0, 1)) {
    ord <- degree + 1
    m_int <- max(K - ord, 0)
    if (m_int > 0) {
      seq(bnd[1], bnd[2], length.out = m_int + 2)[-c(1, m_int + 2)]
    } else NULL
  }

  make_bspline_basis <- function(K = 15, degree = 3, bnd = c(0, 1),
                                 knots_int = NULL) {
    ord <- degree + 1
    m_int <- max(K - ord, 0)
    if (is.null(knots_int)) {
      knots_int <- default_interior_knots(K = K, degree = degree, bnd = bnd)
    }
    knots_int <- as.numeric(knots_int)
    if (length(knots_int) != m_int) {
      stop("The number of interior knots must equal K - degree - 1.")
    }
    if (length(knots_int) > 0L &&
        (any(!is.finite(knots_int)) || any(diff(knots_int) <= 0) ||
         knots_int[1] <= bnd[1] || knots_int[length(knots_int)] >= bnd[2])) {
      stop("Interior knots must be finite, strictly increasing, and strictly inside bnd.")
    }

    knots_all <- c(rep(bnd[1], ord), knots_int, rep(bnd[2], ord))

    Bmat <- function(x, deriv = 0) {
      bspline_basis_matrix(x, knots_all, degree = degree, deriv = deriv)
    }

    # Integrate each polynomial piece exactly up to roundoff.
    # For cubic splines, two Gauss points integrate B_i'' * B_j'' exactly.
    quad <- statmod::gauss.quad(degree - 1L, kind = "legendre")
    breaks <- c(bnd[1], knots_int, bnd[2])
    Omega <- matrix(0, nrow = K, ncol = K)
    for (j in seq_len(length(breaks) - 1L)) {
      half_width <- (breaks[j + 1L] - breaks[j]) / 2
      midpoint <- (breaks[j + 1L] + breaks[j]) / 2
      B2 <- Bmat(midpoint + half_width * quad$nodes, deriv = 2)
      Omega <- Omega + crossprod(B2, B2 * (half_width * quad$weights))
    }

    list(Bmat = Bmat, Omega = Omega, bnd = bnd,
         knots_int = knots_int, knots_all = knots_all)
  }

  quantile_interior_knots <- function(W_raw, K = 15, degree = 3,
                                      bnd = c(0, 1)) {
    m_int <- max(K - degree - 1L, 0L)
    if (m_int == 0L) return(NULL)
    W_inside <- as.numeric(W_raw)
    W_inside <- W_inside[is.finite(W_inside) & W_inside > bnd[1] & W_inside < bnd[2]]
    if (length(W_inside) < m_int + 2L) {
      stop("Too few raw W values inside bnd to construct pilot quantile knots.")
    }
    knots_int <- as.numeric(stats::quantile(
      W_inside,
      probs = seq_len(m_int) / (m_int + 1),
      names = FALSE,
      type = 8
    ))
    knot_tol <- sqrt(.Machine$double.eps) * max(1, diff(bnd))
    if (any(diff(knots_int) <= knot_tol)) {
      stop("Pilot quantile knots are repeated or numerically too close.")
    }
    knots_int
  }

  quantile_boundary_knots <- function(W_raw, probs = c(0, 1), padding = 0.05) {
    W_finite <- as.numeric(W_raw)
    W_finite <- W_finite[is.finite(W_finite)]
    if (length(W_finite) < 2L) {
      stop("Too few finite raw W values to construct adaptive boundary knots.")
    }
    bnd_new <- as.numeric(stats::quantile(
      W_finite,
      probs = probs,
      names = FALSE,
      type = 8
    ))
    bnd_tol <- sqrt(.Machine$double.eps) * max(1, diff(range(W_finite)))
    if (any(!is.finite(bnd_new)) || diff(bnd_new) <= bnd_tol) {
      stop("Adaptive boundary knots are repeated or numerically too close.")
    }
    bnd_new + c(-1, 1) * padding * diff(bnd_new)
  }

  bind_lambda_to_basis <- function(coef, K, degree, bnd, knots_int) {
    coef <- as.numeric(coef)
    if (length(coef) != K) stop("lambda coefficient length does not match K_lambda.")
    bas <- make_bspline_basis(K = K, degree = degree, bnd = bnd, knots_int = knots_int)
    Bmat <- bas$Bmat
    list(
      lambda = function(x) drop1(Bmat(x, deriv = 0) %*% coef),
      lambda_grad = function(x) drop1(Bmat(x, deriv = 1) %*% coef),
      Omega = bas$Omega
    )
  }

  fit_surv_lambda_eta_beta <- function(W, X, Ymat, Delta, log_A,
                                       coef_prev, lambda_prev_fun,
                                       eta_prev = 0, beta_prev = numeric(0),
                                       K = 15, degree = 3, rho = 1e-3,
                                       max_iter = 40, tol = 1e-6,
                                       bnd = c(0, 1), knots_int = NULL) {
    W_raw <- as.numeric(W)

    X <- as.numeric(X)
    Delta <- as.numeric(Delta)
    log_A <- as.numeric(log_A)

    if (is.null(Ymat)) {
      Ymat <- matrix(0, nrow = length(W_raw), ncol = 0)
    } else {
      Ymat <- as.matrix(Ymat)
    }
    pY_local <- ncol(Ymat)

    bas <- make_bspline_basis(K = K, degree = degree, bnd = bnd,
                              knots_int = knots_int)
    Bmat <- bas$Bmat
    Omega <- bas$Omega

    B0 <- Bmat(W_raw, deriv = 0)
    Zs <- B0 * X

    Dlin <- cbind(W_raw, Ymat)
    D <- cbind(Zs, Dlin)
    p_all <- ncol(D)

    S <- matrix(0, nrow = p_all, ncol = p_all)
    S[1:K, 1:K] <- rho * Omega

    # Only the first lambda update fits the supplied starting curve.
    # Later updates start from the current spline coefficients.
    if (is.null(coef_prev)) {
      y0 <- as.numeric(lambda_prev_fun(W_raw))
      coef_prev <- as.numeric(safe_solve(
        crossprod(B0) + diag(1e-8, K), crossprod(B0, y0)))
    }

    theta <- c(coef_prev, eta_prev, beta_prev)
    objective <- function(th) {
      lp <- drop1(D %*% th)
      sum(exp(log_A + lp)) - sum(Delta * lp) +
        0.5 * as.numeric(crossprod(th, S %*% th))
    }
    value <- objective(theta)
    if (!is.finite(value)) stop("Initial survival conditional objective is non-finite.")
    initial_value <- value
    for (it in seq_len(max_iter)) {
      mu <- exp(log_A + drop1(D %*% theta))
      gradient <- drop1(crossprod(D, mu - Delta) + S %*% theta)
      lhs <- crossprod(D, D * pmax(mu, 1e-10)) + S
      direction <- -drop1(safe_solve(lhs, gradient))
      slope <- sum(gradient * direction)
      if (!is.finite(slope) || slope > 0)
        stop("Survival Newton direction is not a finite descent direction.")
      step <- 1
      repeat {
        theta_new <- theta + step * direction
        value_new <- objective(theta_new)
        if (is.finite(value_new) && value_new <= value + 1e-4 * step * slope) break
        step <- step / 2
        if (step == 0) stop("Survival conditional-objective line search exhausted step sizes.")
      }
      change <- sqrt(sum((theta_new - theta)^2))
      theta <- theta_new
      value <- value_new
      if (change < tol) break
    }

    coef <- theta[1:K]
    eta_hat <- theta[K + 1]
    beta_hat <- if (pY_local > 0) theta[(K + 2):(K + 1 + pY_local)] else numeric(0)

    lambda_fun <- function(x) {
      x <- as.numeric(x)
      drop1(Bmat(x, deriv = 0) %*% coef)
    }
    lambda_grad_fun <- function(x) {
      x <- as.numeric(x)
      drop1(Bmat(x, deriv = 1) %*% coef)
    }

    list(coef = coef, Q_gain = initial_value - value,
         lambda = lambda_fun,
         lambda_grad = lambda_grad_fun,
         eta = eta_hat,
         beta = beta_hat,
         knots_int = bas$knots_int,
         Omega = Omega)
  }

  knots_lambda <- if (knot_spec == "specified") {
    specified_knots
  } else {
    default_interior_knots(K = K_lambda, degree = deg_lambda, bnd = bnd)
  }
  knots_history <- list(initial = knots_lambda)
  bnd_history <- list(initial = bnd)

  # =========================================================
  # 3) Two-step proximal gradient on the sphere
  # =========================================================
  # tol measures ||x_new - x|| / t for the accepted step.
  soft_threshold <- function(y, p) sign(y) * pmax(abs(y) - p, 0)

  PG_sphere <- function(objective_f, gradient_f, lambda, x0, t0 = 1.0,
                        max_iter = 100, tol = 1e-5,
                        shrink = 0.5, omega = 0.5) {
    x_k <- x0 / sqrt(sum(x0^2))
    full_objective <- function(x) objective_f(x) + lambda * sum(abs(x))
    F_k <- full_objective(x_k)
    if (!is.finite(F_k)) stop("Nonfinite projection objective.")

    for (k in seq_len(max_iter)) {
      grad_f_k <- gradient_f(x_k)
      if (any(!is.finite(grad_f_k))) stop("Nonfinite projection gradient.")
      t_k <- t0

      repeat {
        if (t_k == 0) stop("Sphere PG line search exhausted floating-point step sizes; this update did not converge.")
        w <- soft_threshold(x_k - t_k * grad_f_k, t_k * lambda)
        norm_w <- sqrt(sum(w^2))
        if (norm_w == 0) {
          t_k <- shrink * t_k
          next
        }

        x_candidate <- w / norm_w
        step_sq <- sum((x_candidate - x_k)^2)
        F_candidate <- full_objective(x_candidate)
        if (is.finite(F_candidate) && F_candidate <= F_k - omega * step_sq / (2 * t_k)) break
        t_k <- shrink * t_k
      }

      x_k <- x_candidate
      F_k <- F_candidate
      if (sqrt(step_sq) / t_k < tol) break
    }
    list(x_final = x_k, iterations = k, residual = sqrt(step_sq) / t_k)
  }

  # =========================================================
  # 4) Initialize parameters
  # =========================================================
  init_mu   <- extend_vec(c(-0.2, 0.0), p_long, fill = 0)
  init_tau0 <- extend_vec(c(-0.5, -0.1), p_long, fill = 0)
  init_tau1 <- extend_vec(c(0.2, 0.05), p_long, fill = 0)
  init_phi  <- extend_vec(c(0.1, 0.0), p_long, fill = 0)
  init_rho  <- if (pY > 0) matrix(0, nrow = pY, ncol = p_long) else matrix(0, nrow = 0, ncol = p_long)

  init_proj_long <- c(10, 10, 5)
  if (length(init_proj_long) != mG_long) init_proj_long <- rep(1, mG_long)
  init_proj_long <- init_proj_long / (l2norm(init_proj_long) + EPS)

  init_sigma <- 1
  init_D <- diag(extend_vec(c(1, 1), p_long, fill = 1), nrow = p_long)

  init_gamma <- setNames(rep(0.1, length(association$link)), association$link)
  init_eta <- 0
  init_beta <- if (pY > 0) rep(0, pY) else numeric(0)
  init_lambda <- function(w) -1.8 * plogis(2 * as.numeric(w))
  init_h0 <- 0.04 * event_count

  init_proj_surv <- c(10, 10, 5)
  if (length(init_proj_surv) != mG_surv) init_proj_surv <- rep(1, mG_surv)
  init_proj_surv <- init_proj_surv / (l2norm(init_proj_surv) + EPS)

  # Optional user-specified initial values
  if (!is.null(init)) {
    if (!is.null(init$mu)) init_mu <- init$mu
    if (!is.null(init$tau0)) init_tau0 <- init$tau0
    if (!is.null(init$tau1)) init_tau1 <- init$tau1
    if (!is.null(init$phi)) init_phi <- init$phi
    if (!is.null(init$rho)) init_rho <- init$rho
    if (!is.null(init$proj_long)) init_proj_long <- prepare_projection_init(init$proj_long, factors_long, length(factor_numbers_all))
    if (!is.null(init$sigma)) init_sigma <- init$sigma
    if (!is.null(init$D)) init_D <- init$D
    if (!is.null(init$gamma)) init_gamma <- init$gamma
    if (!is.null(init$eta)) init_eta <- init$eta
    if (!is.null(init$beta)) init_beta <- init$beta
    if (!is.null(init[["lambda"]])) {
      if (!is.function(init[["lambda"]])) stop("Initial lambda must be a function.")
      init_lambda <- init[["lambda"]]
    } else if (!is.null(init[["lambda_coef"]])) {
      stop("Reconstruct the starting function on the source basis before using spline coefficients.")
    }
    if (!is.null(init[["h0"]])) {
      h <- as.numeric(init$h0)
      if (!is.null(init$h0_times)) {
        if (!identical(as.numeric(init$h0_times),as.numeric(t_ev))) stop("Jump grid mismatch")
        init_h0 <- h
      } else if (length(h)==1L) {
        init_h0 <- h * event_count # legacy scalar is per death
      } else if (length(h)==nrow(surv_data)) {
        init_h0 <- as.numeric(rowsum(h[deaths], event_group, reorder=TRUE))
      } else if (length(h)==m_ev) init_h0 <- h else stop("Invalid initial jumps")
      stopifnot(length(init_h0)==m_ev, all(is.finite(init_h0)), all(init_h0>0))
    }
    if (!is.null(init$proj_surv)) init_proj_surv <- prepare_projection_init(init$proj_surv, factors_surv, length(factor_numbers_all))
  }

  init_gamma <- check_gamma(init_gamma, association, "init$gamma")
  params <- list(
    # longitudinal fixed
    mu = init_mu,
    tau0 = init_tau0,
    tau1 = init_tau1,
    phi = init_phi,
    rho = init_rho,
    proj_long = init_proj_long,

    # longitudinal random/measurement
    sigma = init_sigma,
    D = init_D,

    # survival
    gamma = init_gamma,
    eta = init_eta,
    beta = init_beta,
    lambda = init_lambda,
    lambda_grad = function(w) {
      p <- plogis(2 * as.numeric(w))
      -1.8 * 2 * p * (1 - p)
    },
    lambda_coef = NULL,
    h0 = init_h0, h0_times = t_ev, h0_counts = event_count,
    proj_surv = init_proj_surv
  )

  # The first sweep initializes the spline within the lambda update.

  # =========================================================
  # 5) EM loop
  # =========================================================
  # R13 only. Use a complete fixed-specification state before the FIRST E
  # step. No stored E step, projection renormalization or new spline basis.
  if (!is.null(resume13)) {
    stopifnot(run_mode == "REFIT", knot_spec == "specified",
              n_pilot_knot_updates == 0L, is.null(init),
              identical(resume13$h0_times,t_ev),
              identical(resume13$h0_counts,event_count),
              length(resume13$lambda_coef)==K_lambda,
              is.function(resume13$lambda), is.function(resume13$lambda_grad))
    params <- resume13
  }
  hist_est_change <- numeric(0)
  hist_gamma_Q_gain <- numeric(0)
  hist_surv_Q_gain <- numeric(0)
  hist_obs_loglik <- numeric(0)
  converged <- FALSE

  pg_history <- matrix(NA_real_, nrow = n_pilot_knot_updates + max_iter, ncol = 4L,
                       dimnames = list(NULL, c("iter_L", "iter_S", "residual_L", "residual_S")))
  for (run_iter in seq_len(n_pilot_knot_updates + max_iter)) {
    is_pilot <- run_iter <= n_pilot_knot_updates
    iter <- if (is_pilot) run_iter else run_iter - n_pilot_knot_updates
    params_old <- params

    # ---- event grid ----

    # ---- refresh subject-level quantities for E-step ----
    W_long_vec <- drop1(G_long_mat %*% params$proj_long)
    surv_data$W_surv_raw <- drop1(G_surv_mat %*% params$proj_surv)
    surv_data$W_surv <- surv_data$W_surv_raw
    W_surv_vec_raw <- as.numeric(surv_data$W_surv_raw[idx_surv])
    W_surv_vec <- as.numeric(surv_data$W_surv[idx_surv])

    X_vec <- as.numeric(surv_data[idx_surv, "X"])
    surv_time_vec <- as.numeric(surv_data[idx_surv, "surv_time"])
    event_vec <- as.integer(surv_data[idx_surv, "event"])

    rho_term_mat <- if (pY > 0) Y_mat %*% params$rho else matrix(0, nrow = n, ncol = p_long)
    Mu_mat <- matrix(rep(params$mu, each = n), nrow = n, ncol = p_long, byrow = FALSE) +
      outer(X_vec, params$tau0) +
      outer(X_vec * W_long_vec, params$tau1) +
      outer(W_long_vec, params$phi) +
      rho_term_mat

    betaY_vec <- get_betaY_vec(params$beta, Y_mat, n)
    lp_static_vec <- params$lambda(W_surv_vec) * X_vec +
      params$eta * W_surv_vec_raw + betaY_vec
    h0_ev <- params$h0

    # ---- E-step in C++ ----
    est <- estep_joint_cpp(
      long_Y = as.numeric(long_data$Y),
      subj_start = as.integer(subj_start),
      subj_len = as.integer(subj_len),
      long_C = long_C,
      surv_A = surv_A,
      event_A = event_A,
      Mu_mat = Mu_mat,
      D = params$D,
      sigma = params$sigma,
      surv_time = surv_time_vec,
      event_vec = event_vec,
      lp_static = lp_static_vec,
      h0_ev = h0_ev,
      t_ev = t_ev,
      gamma = params$gamma,
      gh_nodes = gh_nodes,
      gh_weights = gh_weights
    )

    e_mu <- est$e_mu
    log_e_explong_ev <- est$log_e_explong_ev
    last_ev_vec <- est$last_ev_vec
    sum_e_sigma_sq <- est$sum_e_sigma_sq
    sum_e_Sigma <- est$sum_e_Sigma

    # =====================================================
    # M-step
    # =====================================================

    # (1) sigma, D
    Nobs <- nrow(long_data)
    params$sigma <- sqrt(sum_e_sigma_sq / Nobs)
    params$D <- sum_e_Sigma / n
    params$D <- 0.5 * (params$D + t(params$D))
    invD <- safe_solve(params$D, diag(p_long))

    # (2) longitudinal fixed effects given current proj_long: closed-form regression
    Z_fix <- cbind(1, X_vec, X_vec * W_long_vec, W_long_vec, if (pY > 0) Y_mat else NULL)

    Uhat <- longitudinal_gls(Z_fix,e_mu)

    params$mu   <- Uhat[, 1]
    params$tau0 <- Uhat[, 2]
    params$tau1 <- Uhat[, 3]
    params$phi  <- Uhat[, 4]
    if (pY > 0) params$rho <- t(Uhat[, 5:(4 + pY), drop = FALSE])

    # (3) update proj_long via two-step PG on sphere
    proj_long_obj <- function(proj_vec) {
      W <- drop1(G_long_mat %*% proj_vec)

      Z <- cbind(1, X_vec, X_vec * W, W, if (pY > 0) Y_mat else NULL)
      U <- cbind(params$mu, params$tau0, params$tau1, params$phi,
                 if (pY > 0) t(params$rho) else NULL)
      u_pred <- t(U %*% t(Z))
      R <- e_mu - u_pred
      0.5 * sum(rowSums((R %*% invD) * R))
    }

    proj_long_grad <- function(proj_vec) {
      W <- drop1(G_long_mat %*% proj_vec)

      Z <- cbind(1, X_vec, X_vec * W, W, if (pY > 0) Y_mat else NULL)
      U <- cbind(params$mu, params$tau0, params$tau1, params$phi,
                 if (pY > 0) t(params$rho) else NULL)
      u_pred <- t(U %*% t(Z))
      R <- e_mu - u_pred

      g <- rep(0, length(proj_vec))
      for (i in 1:n) {
        Gi <- G_long_mat[i, ]
        ci <- params$tau1 * X_vec[i] + params$phi
        si <- as.numeric(t(ci) %*% invD %*% R[i, ])
        g <- g - Gi * si
      }
      g
    }

    proj_long_res <- PG_sphere(proj_long_obj, proj_long_grad,
                               lambda = penalty_proj_long, x0 = params$proj_long,
                               t0 = pg_t_long, max_iter = pg_max_iter, tol = pg_tol_long,
                               shrink = pg_shrink, omega = pg_omega)
    params$proj_long <- proj_long_res$x_final

    # re-fit fixed effects once after proj_long update
    W_long_vec <- drop1(G_long_mat %*% params$proj_long)
    Z_fix <- cbind(1, X_vec, X_vec * W_long_vec, W_long_vec, if (pY > 0) Y_mat else NULL)
    Uhat <- longitudinal_gls(Z_fix,e_mu)
    params$mu   <- Uhat[, 1]
    params$tau0 <- Uhat[, 2]
    params$tau1 <- Uhat[, 3]
    params$phi  <- Uhat[, 4]
    if (pY > 0) params$rho <- t(Uhat[, 5:(4 + pY), drop = FALSE])

    # (4) survival: update h0 at event times
    lp_common <- params$lambda(surv_data$W_surv) * surv_data$X +
      params$eta * surv_data$W_surv_raw + betaY_vec

    h0_ev_new <- numeric(m_ev)
    for (jj in seq_len(m_ev)) {
      valid <- surv_data$surv_time >= t_ev[jj]
      log_denom <- log_sum_exp(lp_common[valid] + log_e_explong_ev[valid, jj])
      h0_ev_new[jj] <- event_count[jj] * exp(-log_denom)
    }
    if (any(!is.finite(h0_ev_new)) || any(h0_ev_new <= 0))
      stop("Baseline hazard update is not representable as finite positive jumps.")
    params$h0 <- h0_ev_new

    # Recompute exposure with updated baseline jumps; gamma is still fixed.
    log_A_vec <- drop1(aggregate_log_A_cpp(h0_ev_new, log_e_explong_ev, last_ev_vec))

    # (5) update lambda(.), eta, beta
    surv_fit <- fit_surv_lambda_eta_beta(
      W = surv_data$W_surv_raw,
      X = surv_data$X,
      Ymat = if (pY > 0) Y_mat else NULL,
      Delta = surv_data$event,
      log_A = log_A_vec,
      coef_prev = params$lambda_coef,
      lambda_prev_fun = params$lambda,
      eta_prev = params$eta,
      beta_prev = params$beta,
      K = K_lambda,
      degree = deg_lambda,
      rho = rho_lambda,
      max_iter = max_iter_lambda,
      tol = tol_lambda,
      bnd = bnd,
      knots_int = knots_lambda
    )
    hist_surv_Q_gain <- c(hist_surv_Q_gain, surv_fit$Q_gain)
    params$lambda <- surv_fit$lambda
    params$lambda_grad <- surv_fit$lambda_grad
    params$lambda_coef <- surv_fit$coef
    params$eta <- surv_fit$eta
    params$beta <- surv_fit$beta
    betaY_vec <- get_betaY_vec(params$beta, Y_mat, n)

    # (6) update proj_surv via two-step PG on sphere
    proj_surv_nll <- function(proj_vec) {
      W_raw <- drop1(G_surv_mat %*% proj_vec)
      lam <- params$lambda(W_raw)
      lin_static <- lam * surv_data$X + params$eta * W_raw + betaY_vec
      vx <- surv_data$event * (lam * surv_data$X + params$eta * W_raw)
      wx <- exp(log_A_vec + lin_static)
      sum(wx) - sum(vx)
    }

    proj_surv_grad <- function(proj_vec) {
      W_raw <- drop1(G_surv_mat %*% proj_vec)

      lam <- params$lambda(W_raw)
      lam_grad <- params$lambda_grad(W_raw)

      lin_static <- lam * surv_data$X + params$eta * W_raw + betaY_vec
      dlin_dW <- surv_data$X * lam_grad + params$eta

      vx <- surv_data$event * dlin_dW
      wx <- exp(log_A_vec + lin_static) * dlin_dW
      drop1(t(G_surv_mat) %*% (wx - vx))
    }

    proj_surv_res <- PG_sphere(proj_surv_nll, proj_surv_grad,
                               lambda = penalty_proj_surv, x0 = params$proj_surv,
                               t0 = pg_t_surv, max_iter = pg_max_iter, tol = pg_tol_surv,
                               shrink = pg_shrink, omega = pg_omega)
    params$proj_surv <- proj_surv_res$x_final
    pg_history[run_iter, ] <- c(proj_long_res$iterations, proj_surv_res$iterations,
                               proj_long_res$residual, proj_surv_res$residual)

    # refresh W_surv after updating proj_surv
    surv_data$W_surv_raw <- drop1(G_surv_mat %*% params$proj_surv)
    surv_data$W_surv <- surv_data$W_surv_raw

    # (7) Association update: one Newton step with actual conditional-Q backtracking.
    lin_static <- params$lambda(surv_data$W_surv[idx_surv]) * surv_data$X[idx_surv] +
      params$eta * surv_data$W_surv_raw[idx_surv] + betaY_vec
    gamma_objective <- function(gamma, derivatives = TRUE) {
      association_q_cpp(gamma, surv_A, event_A, est$posterior_nodes,
                        est$posterior_log_weights, h0_ev_new, lin_static,
                        event_vec, last_ev_vec, derivatives)
    }
    gamma_now <- gamma_objective(params$gamma)
    if (!is.finite(gamma_now$Q) || any(!is.finite(gamma_now$score)) ||
        any(!is.finite(gamma_now$information)))
      stop("Association Q, score or curvature is non-finite.")
    d_gamma <- drop1(solve(gamma_now$information, gamma_now$score))
    directional_gain <- sum(gamma_now$score * d_gamma)
    if (directional_gain < 0) stop("Association Newton direction is not an ascent direction.")
    step_size <- 1
    repeat {
      gamma_candidate <- params$gamma + step_size * d_gamma
      Q_candidate <- gamma_objective(gamma_candidate, derivatives = FALSE)$Q
      if (is.finite(Q_candidate) &&
          Q_candidate >= gamma_now$Q + gamma_armijo_c * step_size * directional_gain) break
      step_size <- step_size * gamma_line_search_shrink
      if (step_size == 0) stop("Association Q line search exhausted floating-point step sizes.")
    }
    params$gamma <- gamma_candidate
    hist_gamma_Q_gain <- c(hist_gamma_Q_gain, Q_candidate - gamma_now$Q)

    # Pilot K-step: update the adaptive knot specification after the M-step.
    if (is_pilot) {
      if (knot_spec == "adaptive_all") {
        bnd <- quantile_boundary_knots(
          W_raw = surv_data$W_surv_raw,
          probs = adaptive_bnd_probs,
          padding = adaptive_bnd_padding
        )
      }
      knots_lambda <- quantile_interior_knots(
        W_raw = surv_data$W_surv_raw,
        K = K_lambda,
        degree = deg_lambda,
        bnd = bnd
      )
      rebound <- bind_lambda_to_basis(
        coef = params$lambda_coef,
        K = K_lambda,
        degree = deg_lambda,
        bnd = bnd,
        knots_int = knots_lambda
      )
      params$lambda <- rebound$lambda
      params$lambda_grad <- rebound$lambda_grad
      knots_history[[paste0("pilot_", iter)]] <- knots_lambda
      bnd_history[[paste0("pilot_", iter)]] <- bnd
      var_lambda_grid <- seq(bnd[1], bnd[2], length.out = length(var_lambda_grid))
      lambda_grid_stop <- seq(bnd[1], bnd[2], length.out = lambda_grid_stop_n)
      if (verbose) {
        cat("Pilot run", iter, "- lambda/index bnd:",
            paste(signif(bnd, 6), collapse = ", "), "\n")
        cat("Pilot run", iter, "- lambda interior knots:",
            paste(signif(knots_lambda, 6), collapse = ", "), "\n")
      }
      next
    }

    # =====================================================
    # stopping rule
    # =====================================================
    est_change <- max(
      rel_change(params$mu, params_old$mu),
      rel_change(params$tau0, params_old$tau0),
      rel_change(params$tau1, params_old$tau1),
      rel_change(params$phi, params_old$phi),
      if (pY > 0) rel_change(params$rho, params_old$rho) else 0,
      rel_change(params$sigma, params_old$sigma),
      rel_change(params$D, params_old$D),
      rel_change(params$gamma, params_old$gamma),
      rel_change(params$eta, params_old$eta),
      if (pY > 0) rel_change(params$beta, params_old$beta) else 0,
      proj_change(params$proj_long, params_old$proj_long),
      proj_change(params$proj_surv, params_old$proj_surv),
      fun_change(params$lambda, params_old$lambda, lambda_grid_stop),
      # Preserve the historical per-death relative norm without expanding the grid.
      rel_change(params$h0/sqrt(event_count), params_old$h0/sqrt(event_count))
    )
    hist_est_change <- c(hist_est_change, est_change)
    # R13. A prefix is never an endpoint; no convergence or GIC claim.
    if (prefix13 && iter==11L && !(iter >= min_iter_stop && est_change < tolerance_est)) {
      stopifnot(run_mode=="REFIT", n_pilot_knot_updates==0L)
      return(list(A=params_old,O=params,hist=hist_est_change,
                  old=list(y=est,lp=lp_static_vec,args=list(Mu_mat=Mu_mat))))
    }

    if (verbose) {
      cat("Iteration", iter, "- max estimate change:", signif(est_change, 4), "\n")
    }

    if (iter >= min_iter_stop && est_change < tolerance_est) {
      converged <- TRUE
      if (verbose) cat("Converged at iteration:", iter, "\n")
      break
    }

    if (iter == max_iter && verbose) cat("Maximum Step Limit Reached:", iter, "\n")
  }

  knot_spec_result <- list(
    mode = knot_spec,
    n_pilot_updates = n_pilot_knot_updates,
    adaptive_bnd_probs = if (knot_spec == "adaptive_all") adaptive_bnd_probs else NULL,
    adaptive_bnd_padding = if (knot_spec == "adaptive_all") adaptive_bnd_padding else NULL,
    initial_bnd = bnd_history$initial,
    final_bnd = bnd,
    final_interior_knots = knots_lambda,
    bnd_history = bnd_history,
    knots_history = knots_history
  )

  # =========================================================
  # 5b) Final observed log-likelihood
  # =========================================================
  h0_ev <- params$h0
  event_A <- make_link_array(t_ev, association)

  # final subject-level quantities
  W_long_vec <- drop1(G_long_mat %*% params$proj_long)

  W_surv_vec_raw <- drop1(G_surv_mat %*% params$proj_surv)
  W_surv_vec <- W_surv_vec_raw
  surv_data$W_surv_raw <- W_surv_vec_raw
  surv_data$W_surv <- W_surv_vec

  # Describe extrapolation without changing the fitted score or parameters.
  score_range <- range(W_surv_vec_raw)
  knot_spec_result$extrapolation <- list(
    score_range = score_range,
    below = sum(W_surv_vec_raw < bnd[1]),
    above = sum(W_surv_vec_raw > bnd[2]),
    max_distance = max(0, bnd[1] - score_range[1], score_range[2] - bnd[2])
  )
  if (verbose) {
    cat("Final survival score range:", paste(signif(score_range, 6), collapse = ", "), "\n")
    cat("Polynomial extrapolation: below =", knot_spec_result$extrapolation$below,
        "; above =", knot_spec_result$extrapolation$above,
        "; maximum distance =", signif(knot_spec_result$extrapolation$max_distance, 6), "\n")
  }

  X_vec <- as.numeric(surv_data[idx_surv, "X"])
  surv_time_vec <- as.numeric(surv_data[idx_surv, "surv_time"])
  event_vec <- as.integer(surv_data[idx_surv, "event"])
  event_pos_vec <- integer(n)
  observed <- which(event_vec == 1L)
  event_pos_vec[observed] <- match(surv_time_vec[observed], t_ev)
  stopifnot(!anyNA(event_pos_vec), all(tabulate(event_pos_vec,m_ev)==event_count))
  surv_A <- make_link_array(surv_time_vec, association)

  rho_term_mat <- if (pY > 0) Y_mat %*% params$rho else matrix(0, nrow = n, ncol = p_long)
  Mu_mat <- matrix(rep(params$mu, each = n), nrow = n, ncol = p_long, byrow = FALSE) +
    outer(X_vec, params$tau0) +
    outer(X_vec * W_long_vec, params$tau1) +
    outer(W_long_vec, params$phi) +
    rho_term_mat

  betaY_vec <- get_betaY_vec(params$beta, Y_mat, n)
  lp_static_vec <- params$lambda(W_surv_vec) * X_vec +
    params$eta * W_surv_vec_raw + betaY_vec

  h0_subj_vec <- numeric(n)
  h0_subj_vec[observed] <- h0_ev[event_pos_vec[observed]]

  postfit_errors <- character()
  run_postfit <- function(stage, expr) {
    if (!allow_partial) return(force(expr))
    tryCatch(expr, error = function(e) {
      postfit_errors[stage] <<- conditionMessage(e)
      NULL
    })
  }

  final_observed_loglik <- run_postfit("Observed log-likelihood", {
    obs_ll <- observed_loglik_joint_cpp(
      long_Y = as.numeric(long_data$Y),
      subj_start = as.integer(subj_start),
      subj_len = as.integer(subj_len),
      long_C = long_C,
      surv_A = surv_A,
      event_A = event_A,
      Mu_mat = Mu_mat,
      D = params$D,
      sigma = params$sigma,
      surv_time = surv_time_vec,
      event_vec = as.integer(event_vec),
      lp_static = lp_static_vec,
      h0_ev = h0_ev,
      t_ev = t_ev,
      h0_subj = h0_subj_vec,
      gamma = params$gamma,
      gh_nodes = gh_nodes,
      gh_weights = gh_weights
    )
    loglik <- as.numeric(obs_ll$logLik)
    if (!is.finite(loglik)) stop("Final observed log-likelihood is not finite.")
    loglik
  })
  if (is.null(final_observed_loglik)) final_observed_loglik <- NA_real_
  hist_obs_loglik <- c(hist_obs_loglik, final_observed_loglik)
  if (verbose) cat("Final observed log-likelihood:", signif(final_observed_loglik, 8), "\n")

  # =========================================================
  # 5bb) Comprehensive observed-data information
  #      Used only by GIC and REFIT modes
  # =========================================================
  variance_result <- NULL
  information_criteria_result <- NULL
  refit_score <- NULL
  observed_information_result <- NULL
  GIC <- NULL
  PS_BIC <- NULL

  safe_information_inverse <- function(Io, ridge0 = 0) {
    Io <- 0.5 * (Io + t(Io))
    M <- Io + diag(ridge0, ncol(Io))
    # A covariance inverse requires positive definite information.
    # Cholesky fails directly for a non-positive-definite matrix.
    out <- chol2inv(chol(M))
    if (any(!is.finite(out))) stop("Information inverse is non-finite.")
    list(inv = 0.5 * (out + t(out)), ridge = ridge0, used_qr = FALSE)
  }

  make_target_theta_names <- function(p_long, K_lambda) {
    c(
      paste0("tau0_", seq_len(p_long)),
      paste0("tau1_", seq_len(p_long)),
      paste0("gamma_", association$link),
      paste0("lambda_coef_", seq_len(K_lambda))
    )
  }

  make_full_vartheta_names <- function(p_long, pY, K_lambda, m_ev = 0L, d_chi = 0L, d_alpha = 0L) {
    rho_names <- if (pY > 0) {
      unlist(lapply(seq_len(p_long), function(k) paste0("rho_", seq_len(pY), "_", k)), use.names = FALSE)
    } else character(0)
    Sigma_names <- unlist(lapply(seq_len(p_long), function(col) {
      paste0("Sigma_", seq_len(col), "_", col)
    }), use.names = FALSE)
    beta_names <- if (pY > 0) paste0("beta_", seq_len(pY)) else character(0)
    zeta_names <- if (m_ev > 0) paste0("log_h0_jump_", seq_len(m_ev)) else character(0)
    rchi_names <- if (d_chi > 0) paste0("r_chi_", seq_len(d_chi)) else character(0)
    ralpha_names <- if (d_alpha > 0) paste0("r_alpha_", seq_len(d_alpha)) else character(0)
    c(
      paste0("mu_", seq_len(p_long)),
      paste0("tau0_", seq_len(p_long)),
      paste0("tau1_", seq_len(p_long)),
      paste0("phi_", seq_len(p_long)),
      rho_names,
      Sigma_names,
      "log_sigma2",
      "eta",
      beta_names,
      paste0("gamma_", association$link),
      paste0("lambda_coef_", seq_len(K_lambda)),
      zeta_names,
      rchi_names,
      ralpha_names
    )
  }

  make_tangent_basis <- function(x) {
    x <- as.numeric(x)
    x <- x / sqrt(sum(x^2))
    m <- length(x)
    if (m <= 1L) return(matrix(0, nrow = m, ncol = 0))
    Q <- qr.Q(qr(matrix(x, ncol = 1)), complete = TRUE)
    Q[, -1, drop = FALSE]
  }

  normalize_effect_grid <- function(x) {
    x <- as.data.frame(x)
    if (ncol(x) < 3) stop("var_effect_grid must have at least three columns: w1, w2, time.")
    if (!all(c("w1", "w2") %in% names(x))) names(x)[1:2] <- c("w1", "w2")
    if (!("time" %in% names(x))) {
      if ("t" %in% names(x)) names(x)[names(x) == "t"] <- "time" else names(x)[3] <- "time"
    }
    x[, c("w1", "w2", "time")]
  }

  if (run_mode == "PS_BIC") {
    active_long <- which(abs(params$proj_long) > projection_active_tol)
    active_surv <- which(abs(params$proj_surv) > projection_active_tol)
    s_long <- length(active_long)
    s_surv <- length(active_surv)
    if (s_long < 1L || s_surv < 1L) {
      stop("Empty support under the specified PS-BIC threshold.")
    }

    d_proj <- (s_long - 1L) + (s_surv - 1L)
    PS_BIC <- projection_criterion(final_observed_loglik, n, s_long, s_surv)
    information_criteria_result <- list(
      run_mode = run_mode,
      observed_loglik = final_observed_loglik,
      n_subjects = n,
      rho_lambda = rho_lambda,
      knot_spec = knot_spec,
      bnd = bnd,
      interior_knots = knots_lambda,
      projection_active_tol = projection_active_tol,
      active_long_indices = active_long,
      active_surv_indices = active_surv,
      active_long_factors = G_cols_long[active_long],
      active_surv_factors = G_cols_surv[active_surv],
      s_long = s_long,
      s_surv = s_surv,
      d_proj = d_proj,
      PS_BIC = PS_BIC
    )

    vcat("Longitudinal active support size:", s_long, "\n")
    vcat("Survival active support size:", s_surv, "\n")
    vcat("Projection-selection df:", d_proj, "\n")
    vcat("PS-BIC:", signif(PS_BIC, 8), "\n")
  }

  if (run_mode %in% c("GIC", "REFIT")) {
    observed_information_result <- run_postfit("Observed information", {
      vcat("Computing comprehensive observed-data information and variance...\n")
      if (!exists("comprehensive_info_cpp", mode = "function")) {
        stop("comprehensive_info_cpp() is not available. Please source joint.cpp.")
      }
      if (is.null(params$lambda_coef)) {
        warning("params$lambda_coef is NULL; reconstructing spline coefficients from fitted lambda values.")
      }

      bas_info <- make_bspline_basis(
        K = K_lambda,
        degree = deg_lambda,
        bnd = bnd,
        knots_int = knots_lambda
      )
      B_Wsurv <- bas_info$Bmat(W_surv_vec, deriv = 0)
      B_Wsurv_deriv <- bas_info$Bmat(W_surv_vec, deriv = 1)
      B_Wsurv_second_deriv <- bas_info$Bmat(W_surv_vec, deriv = 2)
      Omega_lambda <- bas_info$Omega

      lambda_coef_final <- params$lambda_coef
      if (is.null(lambda_coef_final) || length(lambda_coef_final) != K_lambda) {
        lambda_coef_final <- drop1(safe_solve(
          crossprod(B_Wsurv) + diag(1e-8, K_lambda),
          crossprod(B_Wsurv, params$lambda(W_surv_vec))
        ))
      }
      params$lambda_coef <- lambda_coef_final

      Y_info_mat <- if (pY > 0) Y_mat else matrix(0, nrow = n, ncol = 0)
      U_chi <- make_tangent_basis(params$proj_long)
      U_alpha <- make_tangent_basis(params$proj_surv)
      d_chi <- ncol(U_chi)
      d_alpha <- ncol(U_alpha)
      m_ev <- length(t_ev)

      info_raw <- comprehensive_info_cpp(
        long_Y = as.numeric(long_data$Y),
        subj_start = as.integer(subj_start),
        subj_len = as.integer(subj_len),
        long_C = long_C,
        surv_A = surv_A,
        event_A = event_A,
        Mu_mat = Mu_mat,
        D = params$D,
        sigma = params$sigma,
        surv_time = surv_time_vec,
        event_vec = as.integer(event_vec),
        event_pos_vec = as.integer(event_pos_vec),
        X_vec = X_vec,
        W_long_vec = W_long_vec,
        W_surv_raw_vec = W_surv_vec_raw,
        G_long_mat = G_long_mat,
        G_surv_mat = G_surv_mat,
        U_chi = U_chi,
        U_alpha = U_alpha,
        tau1_vec = params$tau1,
        phi_vec = params$phi,
        Y_mat = Y_info_mat,
        B_lambda_mat = B_Wsurv,
        B_lambda_deriv_mat = B_Wsurv_deriv,
        B_lambda_second_deriv_mat = B_Wsurv_second_deriv,
        lambda_coef = params$lambda_coef,
        eta = params$eta,
        lp_static = lp_static_vec,
        h0_ev = h0_ev,
        t_ev = t_ev,
        gamma = params$gamma,
        gh_nodes = gh_nodes,
        gh_weights = gh_weights
      )

      if (!isTRUE(info_raw$projection_second_order) ||
          !isTRUE(info_raw$lambda_second_derivative_used) ||
          !isTRUE(info_raw$polynomial_spline_derivatives_used)) {
        stop("Loaded comprehensive_info_cpp() lacks the required polynomial-spline/second-order terms. Restart R and source joint.cpp.")
      }

      Ic_data <- 0.5 * (as.matrix(info_raw$Ic) + t(as.matrix(info_raw$Ic)))
      Im_data <- 0.5 * (as.matrix(info_raw$Im) + t(as.matrix(info_raw$Im)))
      Io_data <- 0.5 * ((Ic_data - Im_data) + t(Ic_data - Im_data))

      full_names <- make_full_vartheta_names(
        p_long = p_long,
        pY = pY,
        K_lambda = K_lambda,
        m_ev = m_ev,
        d_chi = d_chi,
        d_alpha = d_alpha
      )
      if (length(full_names) != ncol(Io_data)) {
        stop("Internal naming error: full_names does not match the information dimension.")
      }
      colnames(Ic_data) <- rownames(Ic_data) <- full_names
      colnames(Im_data) <- rownames(Im_data) <- full_names
      colnames(Io_data) <- rownames(Io_data) <- full_names

      idx_xi_full <- match(paste0("lambda_coef_", seq_len(K_lambda)), full_names)
      if (anyNA(idx_xi_full)) stop("Could not locate the spline coefficient block.")

      list(
        Ic_data = Ic_data,
        Im_data = Im_data,
        Io_data = Io_data,
        full_parameter_names = full_names,
        spline_index = idx_xi_full,
        scores = info_raw$scores, Omega = Omega_lambda,
        mean_score = info_raw$mean_score
      )
    })
  }

  # =========================================================
  # Full-coordinate GIC, total likelihood scale. No ridge for model comparison.
  if (!is.null(observed_information_result)) {
    information_criteria_result <- run_postfit("GIC", {
      A <- Io_data
      j <- idx_xi_full
      A[j,j] <- A[j,j,drop=FALSE] + rho_lambda * Omega_lambda
      U <- as.matrix(info_raw$scores)
      stopifnot(nrow(U)==n, ncol(U)==ncol(A), all(is.finite(U)),
                max(abs(colSums(U)-info_raw$mean_score)) < 1e-6)
      tr <- gic_trace(A, U)
      criterion <- -2 * final_observed_loglik + 2 * tr
      if (!is.finite(criterion)) stop("Nonfinite GIC")
      list(observed_loglik=final_observed_loglik, trace=tr, GIC=criterion,
           n_subjects=n, n_baseline_log_jumps=length(t_ev), rho_lambda=rho_lambda)
    })
    GIC <- information_criteria_result$GIC
  }

  # =========================================================
  # 5d) Variance estimation for GIC and REFIT modes
  #      Uses the same raw observed information, with spline penalty added.
  #      Projection L1 penalties are not added.
  # =========================================================
  if (!is.null(observed_information_result)) {
    variance_result <- run_postfit("Variance", {
      vcat("Computing observed-information variance from the shared EM-BC information block...\n")

      # Add only the spline roughness curvature before inverting the full
      # penalized information.
      Ic <- Ic_data
      Ic[idx_xi_full, idx_xi_full] <-
        Ic[idx_xi_full, idx_xi_full, drop = FALSE] + rho_lambda * Omega_lambda
      Im <- Im_data
      Io <- 0.5 * ((Ic - Im) + t(Ic - Im))
      colnames(Io) <- rownames(Io) <- full_names

      inv_info <- safe_information_inverse(Io, ridge0 = info_ridge)
      full_cov <- inv_info$inv
      colnames(full_cov) <- rownames(full_cov) <- full_names

      theta_names <- make_target_theta_names(p_long, K_lambda)
      theta_idx <- match(theta_names, full_names)
      if (anyNA(theta_idx)) {
        stop("Could not locate all treatment-effect target parameters in the comprehensive block.")
      }
      theta_cov <- full_cov[theta_idx, theta_idx, drop = FALSE]
      theta_se <- se_from_variance(diag(theta_cov), label = "Target-parameter variance")
      theta_est <- c(params$tau0, params$tau1, params$gamma, params$lambda_coef)
      names(theta_est) <- theta_names
      colnames(theta_cov) <- rownames(theta_cov) <- theta_names

      theta_table <- data.frame(
        parameter = theta_names,
        estimate = as.numeric(theta_est),
        se = as.numeric(theta_se),
        row.names = NULL
      )

      B_grid <- bas_info$Bmat(var_lambda_grid, deriv = 0)
      idx_xi_theta <- match(paste0("lambda_coef_", seq_len(K_lambda)), theta_names)
      cov_xi <- theta_cov[idx_xi_theta, idx_xi_theta, drop = FALSE]
      lambda_hat_grid <- drop1(B_grid %*% params$lambda_coef)
      lambda_var_grid <- rowSums((B_grid %*% cov_xi) * B_grid)
      lambda_se_grid <- se_from_variance(
        lambda_var_grid, rowSums((abs(B_grid) %*% abs(cov_xi)) * abs(B_grid)),
        label = "Spline variance")
      lambda_table <- data.frame(
        w = as.numeric(var_lambda_grid),
        estimate = lambda_hat_grid,
        se = lambda_se_grid,
        lower = lambda_hat_grid - 1.96 * lambda_se_grid,
        upper = lambda_hat_grid + 1.96 * lambda_se_grid
      )

      effect_grid <- normalize_effect_grid(var_effect_grid)
      effect_rows <- vector("list", nrow(effect_grid))
      for (rr in seq_len(nrow(effect_grid))) {
        w1 <- as.numeric(effect_grid$w1[rr])
        w2 <- as.numeric(effect_grid$w2[rr])
        tt <- as.numeric(effect_grid$time[rr])
        assoc_tt <- association$design(tt)
        assoc_direction <- drop1(assoc_tt %*% params$gamma)
        B_w2 <- drop1(bas_info$Bmat(w2, deriv = 0))
        tau_w1 <- params$tau0 + params$tau1 * w1
        logE <- as.numeric(sum(B_w2 * params$lambda_coef) + sum(assoc_direction * tau_w1))
        Ehat <- exp(logE)
        a_logE <- c(
          assoc_direction,
          w1 * assoc_direction,
          drop1(crossprod(assoc_tt, tau_w1)),
          B_w2
        )
        var_logE <- as.numeric(t(a_logE) %*% theta_cov %*% a_logE)
        se_logE <- se_from_variance(
          var_logE, as.numeric(t(abs(a_logE)) %*% abs(theta_cov) %*% abs(a_logE)),
          label = "Log treatment-effect variance")
        effect_rows[[rr]] <- data.frame(
          w1 = w1,
          w2 = w2,
          time = tt,
          estimate = Ehat,
          log_estimate = logE,
          se_log = se_logE,
          se = Ehat * se_logE,
          lower = exp(logE - 1.96 * se_logE),
          upper = exp(logE + 1.96 * se_logE)
        )
      }
      effect_table <- do.call(rbind, effect_rows)

      result <- list(
        theta = theta_est,
        theta_cov = theta_cov,
        theta_table = theta_table,
        full_cov = full_cov,
        full_parameter_names = full_names,
        Ic = Ic,
        Im = Im,
        Io = Io,
        Io_data = Io_data,
        info_ridge = inv_info$ridge,
        info_used_qr = inv_info$used_qr,
        mean_score = info_raw$mean_score,
        lambda_grid = lambda_table,
        effect_grid = effect_table,
        settings = list(
          variance_block = "Full observed information with polynomial extrapolation and projection curvature",
          variance_increment = "consolidated_comprehensive_only",
          projection_second_order = TRUE,
          longitudinal_projection_second_order = TRUE,
          survival_projection_second_order = TRUE,
          lambda_second_derivative_used = TRUE,
          cpp_projection_second_order = isTRUE(info_raw$projection_second_order),
          cpp_lambda_second_derivative_used = isTRUE(info_raw$lambda_second_derivative_used),
          cpp_polynomial_spline_derivatives_used = isTRUE(info_raw$polynomial_spline_derivatives_used),
          rho_lambda = rho_lambda,
          projection_vectors_fixed = FALSE,
          baseline_hazard_jumps_fixed = FALSE,
          projection_tangent_dim_long = d_chi,
          projection_tangent_dim_surv = d_alpha,
          n_baseline_log_jumps = m_ev,
          projection_l1_penalties_forced_zero = TRUE,
          lambda_grid = var_lambda_grid,
          effect_grid = effect_grid
        )
      )

      vcat("Variance calculation complete. Information ridge used:", signif(inv_info$ridge, 4), "\n")
      vcat("Target-parameter standard errors extracted from the EM-BC comprehensive block:\n")
      if (verbose) print(theta_table)
      vcat("Lambda grid standard errors are stored in variance_result$lambda_grid.\n")
      vcat("Treatment-effect standard errors are stored in variance_result$effect_grid.\n")
      result
    })
  }

  if (run_mode == "REFIT") {

    refit_score <- data.frame(
      link = paste(association$link, collapse = "+"),
      converged = converged,
      n_subjects = n,
      rho_lambda = rho_lambda,
      observed_loglik = final_observed_loglik,
      trace = if (is.null(GIC)) NA_real_ else information_criteria_result$trace,
      GIC = if (is.null(GIC)) NA_real_ else GIC,
      stringsAsFactors = FALSE
    )
    if (length(postfit_errors)) {
      refit_score$error <- paste(names(postfit_errors), postfit_errors, sep = ": ", collapse = "; ")
    }
  }

  elapsed_time <- proc.time() - start_time
  if (verbose) print(elapsed_time["elapsed"])

  list(
    params = params,
    association = association,
    association_event_design = event_A,
    pg_history = pg_history[seq_len(run_iter), , drop = FALSE],
    hist_gamma_Q_gain = hist_gamma_Q_gain,
    hist_surv_Q_gain = hist_surv_Q_gain,
    surv_data = surv_data,
    long_data = long_data,
    full_data = full_data,
    penalty_matrix = surv_fit$Omega,
    hist_est_change = hist_est_change,
    hist_obs_loglik = hist_obs_loglik,
    final_observed_loglik = final_observed_loglik,
    elapsed_time = elapsed_time,
    converged = converged,
    run_mode = run_mode,
    control = control,
    factors_long = factors_long,
    factors_surv = factors_surv,
    knot_spec_result = knot_spec_result,
    information_criteria_result = information_criteria_result,
    refit_score = refit_score,
    observed_information_result = observed_information_result,
    variance_result = variance_result,
    postfit_errors = postfit_errors,
    GIC = GIC,
    PS_BIC = PS_BIC
  )
}
