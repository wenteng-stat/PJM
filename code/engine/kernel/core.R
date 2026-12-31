# Basis functions and fixed association operators. No I/O.
# Evaluate the ordinary B-spline basis and its derivatives at raw scores.
# Outside the boundary knots, continue the first/last polynomial piece.
bspline_basis_matrix <- function(x, knots, degree = 3L, deriv = 0L) {
  x <- as.numeric(x)
  ord <- degree + 1L
  bnd <- knots[c(ord, length(knots) - degree)]
  B <- matrix(0, nrow = length(x), ncol = length(knots) - ord)
  inside <- x >= bnd[1] & x <= bnd[2]
  if (any(inside))
    B[inside, ] <- splines::splineDesign(
      knots, x[inside], ord = ord, derivs = rep(deriv, sum(inside)))
  # An interior pivot avoids endpoint conventions for the highest derivative.
  pivots <- c((bnd[1] + knots[ord + 1L]) / 2,
              (knots[length(knots) - ord] + bnd[2]) / 2)
  for (side in 1:2) {
    outside <- if (side == 1L) x < bnd[1] else x > bnd[2]
    if (any(outside)) {
      dx <- x[outside] - pivots[side]
      piece <- matrix(0, nrow = length(dx), ncol = ncol(B))
      for (j in deriv:degree) {
        Bj <- as.numeric(splines::splineDesign(
          knots, pivots[side], ord = ord, derivs = j))
        piece <- piece + outer(dx^(j - deriv) / factorial(j - deriv), Bj)
      }
      B[outside, ] <- piece
    }
  }
  B
}

# Log of a sum of nonnegative terms, including an empty/zero sum.
log_sum_exp <- function(x) {
  if (length(x) == 0L) return(-Inf)
  peak <- max(x)
  if (is.infinite(peak)) return(peak)
  peak + log(sum(exp(x - peak)))
}

drop1 <- function(x) as.numeric(x)
l2norm <- function(x) sqrt(sum(x^2))

# Only quadratic-form cancellation at floating-point scale may be clipped.
# scale is the sum of absolute terms in that quadratic form; for a diagonal
# variance the default abs(v) rejects every strictly negative value.
se_from_variance <- function(v, scale = abs(v), label = "variance") {
  tol <- 100 * .Machine$double.eps * scale
  if (any(!is.finite(v)) || any(!is.finite(scale)) || any(v < -tol))
    stop(label, " is negative beyond roundoff or non-finite; inference is invalid.")
  sqrt(pmax(v, 0))
}

normalize_vec <- function(x) {
  x <- as.numeric(x)
  if (!length(x) || any(!is.finite(x)) || !is.finite(sum(x^2)) || sum(x^2) <= 0) stop("Projection must be finite and nonzero.")
  x / sqrt(sum(x^2))
}

resolve_factor_numbers <- function(factors, available) {
  available <- as.integer(available)
  if (is.null(factors)) return(available)
  if (!is.numeric(factors) || any(!is.finite(factors)) || any(factors != trunc(factors))) stop("Expected integer W indices.")
  factors <- as.integer(factors)
  if (length(factors) == 0L || anyDuplicated(factors) || any(!factors %in% available)) {
    stop("Invalid projection-factor specification.")
  }
  factors
}

prepare_projection_init <- function(x, factors, p_all) {
  x <- as.numeric(x)
  # Local order is authoritative. Only a longer global vector is subset.
  if (length(x) == p_all && length(x) != length(factors)) x <- x[factors]
  if (length(x) != length(factors)) stop("Projection initial value has the wrong length.")
  normalize_vec(x)
}

extend_vec <- function(x, len_out, fill = 0) {
  x <- as.numeric(x)
  if (length(x) >= len_out) return(x[seq_len(len_out)])
  c(x, rep(fill, len_out - length(x)))
}

c_fun_default <- function(t) c(1, t)

# Fixed linear association features on the longitudinal coefficient space.
make_link_spec <- function(c_fun, link = "value", method = "numeric",
                           c_deriv_fun = NULL, c_integral_fun = NULL,
                           diff_step = 1e-4, integral_rel_tol = 1e-8,
                           integral_abs_tol = 1e-10, integral_subdivisions = 200L,
                           time_range = c(0, Inf)) {
  if (!length(link) || anyDuplicated(link) ||
      any(!link %in% c("value", "slope", "cumulative")))
    stop("LINK must select distinct entries from value, slope, cumulative.")
  if (length(method) != 1L || !method %in% c("analytic", "numeric"))
    stop("LINK_METHOD must be analytic or numeric.")
  if (length(time_range) != 2L || anyNA(time_range) ||
      time_range[1] != 0 || time_range[2] <= 0)
    stop("LINK_TIME_RANGE must be c(0, upper), with upper > 0.")
  if (method == "numeric" && (diff_step <= 0 || !is.finite(diff_step) ||
      integral_rel_tol <= 0 || integral_abs_tol < 0 || integral_subdivisions < 1))
    stop("Invalid numerical differentiation/integration settings.")
  if (method == "analytic") {
    if ("slope" %in% link && !is.function(c_deriv_fun))
      stop("Analytic slope requires c_deriv_fun.")
    if ("cumulative" %in% link && !is.function(c_integral_fun))
      stop("Analytic cumulative link requires c_integral_fun.")
  }
  p <- length(c_fun(0))
  basis_value <- function(fun, t, label) {
    x <- fun(t)
    if (!is.numeric(x) || length(x) != p || any(!is.finite(x)))
      stop(label, " must return ", p, " finite values at t = ", t)
    as.numeric(x)
  }
  design <- function(t) {
    if (length(t) != 1L || !is.finite(t) || t < 0 || t > time_range[2])
      stop("Association time lies outside LINK_TIME_RANGE.")
    value <- function(s) basis_value(c_fun, s, "c_fun")
    columns <- lapply(link, function(kind) {
      if (kind == "value") return(value(t))
      if (kind == "slope") {
        if (method == "analytic") return(basis_value(c_deriv_fun, t, "c_deriv_fun"))
        # Second-order central differences, or one-sided at a time boundary.
        h <- min(diff_step * max(1, abs(t)), time_range[2] / 4)
        if (t - h < 0) return((-3 * value(t) + 4 * value(t + h) - value(t + 2*h)) / (2*h))
        if (t + h > time_range[2]) return((3 * value(t) - 4 * value(t - h) + value(t - 2*h)) / (2*h))
        return((value(t + h) - value(t - h)) / (2*h))
      }
      if (method == "analytic") return(basis_value(c_integral_fun, t, "c_integral_fun"))
      if (t == 0) return(numeric(p))
      vapply(seq_len(p), function(k) {
        integrate(function(s) vapply(s, function(u) value(u)[k], numeric(1)),
                  lower = 0, upper = t, rel.tol = integral_rel_tol,
                  abs.tol = integral_abs_tol, subdivisions = integral_subdivisions,
                  stop.on.error = TRUE)$value
      }, numeric(1))
    })
    out <- matrix(unlist(columns, use.names = FALSE), nrow = p, ncol = length(link))
    if (any(!is.finite(out))) stop("Association design is non-finite at t = ", t)
    colnames(out) <- link
    out
  }
  # Check the selected functions only; numeric mode never calls analytic functions.
  design(0)
  list(link = link, method = method, design = design, p = p,
       settings = list(diff_step = diff_step, integral_rel_tol = integral_rel_tol,
                       integral_abs_tol = integral_abs_tol,
                       integral_subdivisions = integral_subdivisions, time_range = time_range))
}

make_link_array <- function(times, association) {
  # p x m x time, matching Armadillo cube slices.
  times <- as.numeric(times)
  unique_times <- unique(times)
  values <- lapply(unique_times, association$design)
  out <- array(0, dim = c(association$p, length(association$link), length(times)))
  if (length(times)) out[] <- unlist(values[match(times, unique_times)], use.names = FALSE)
  out
}

check_gamma <- function(gamma, association, label = "gamma") {
  if (!is.numeric(gamma) || length(gamma) != length(association$link) ||
      any(!is.finite(gamma)) || !identical(names(gamma), association$link))
    stop(label, " must have one finite value per LINK, named in the same order.")
  gamma
}

print_link_spec <- function(association) {
  cat("Association:", paste(association$link, collapse = " + "), "\n")
  for (kind in association$link)
    cat(" ", kind, ": ", if (kind == "value") "c_fun" else association$method, "\n", sep = "")
}

association_effect <- function(association, gamma, t, tau) {
  as.numeric(crossprod(gamma, crossprod(association$design(t), tau)))
}


make_c_mat_simple <- function(t_vec, c_fun = c_fun_default) {
  # Evaluate a fixed numeric basis at scalar times, including the p_long = 1 case.
  # Preserve the original c1, c2, ... column names for existing callers.
  c0 <- c_fun(0)
  if (!is.numeric(c0) || !length(c0) || any(!is.finite(c0)))
    stop("c_fun(0) must return nonempty, finite numeric basis values.")
  p_long <- length(c0)
  values <- vapply(t_vec, function(tt) {
    z <- c_fun(tt)
    if (!is.numeric(z) || length(z) != p_long || any(!is.finite(z)))
      stop("c_fun(t) must return ", p_long, " finite numeric values at every time; failed at t = ", tt)
    as.numeric(z) # Also retain support for scalar-time spline matrix output.
  }, numeric(p_long))
  # vapply simplifies to a vector for a one-component basis; retain both dimensions.
  out <- t(matrix(values, nrow = p_long, ncol = length(t_vec)))
  rownames(out) <- names(t_vec)
  colnames(out) <- paste0("c", seq_len(p_long))
  out
}
