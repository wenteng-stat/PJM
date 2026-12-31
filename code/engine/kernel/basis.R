spline_function <- function(coef,b,kn,deriv=0L) {
  stopifnot(length(b)==2L, length(coef)==length(kn)+4L, all(is.finite(c(b,kn,coef))),
            all(diff(c(b[1],kn,b[2]))>0))
  e <- new.env(parent=baseenv())
  e$B <- bspline_basis_matrix
  environment(e$B) <- baseenv()
  e$co <- as.numeric(coef)
  e$knots <- c(rep(b[1],4),kn,rep(b[2],4))
  e$deriv <- deriv
  eval(quote(function(x) as.numeric(B(x,knots,deriv=deriv) %*% co)),e)
}
event_grid <- function(d) {
  deaths <- which(d$event==1L)
  times <- sort(unique(d$surv_time[deaths]))
  group <- match(d$surv_time[deaths],times)
  list(times=times, counts=tabulate(group,length(times)), deaths=deaths, group=group)
}
