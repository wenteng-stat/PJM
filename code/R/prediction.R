# A positive benefit score favors arm 1. Boundaries belong to "undecided".
decision <- function(x, margin) {
  ifelse(x>margin,"arm1",ifelse(x < -margin,"arm0","undecided"))
}
effects <- function(fit, profiles, time=12, horizon=12, h_margin=0, d_margin=.5, nodes=15L) {
  check(inherits(fit,"pjm_fit"),"Expected a fitted PJM.")
  check(scalar(time) && time>=0 && scalar(horizon) && horizon>0 &&
          max(time,horizon)<=fit$followup, "Requested time exceeds the observed follow-up or is invalid.")
  check(scalar(h_margin) && h_margin>=0 && scalar(d_margin) && d_margin>=0 &&
          count_in(nodes,2), "Use nonnegative thresholds and at least two quadrature nodes.")
  cols <- c(fit$clinical,wn(union(fit$L,fit$S)))
  fields(profiles,cols,"profiles")
  profiles <- as.data.frame(profiles)
  numeric_fields(profiles,cols)
  compile_one(file.path(root,"R","areas.cpp"))
  p <- fit$params
  y <- as.matrix(profiles[fit$clinical])
  u <- drop(as.matrix(profiles[wn(fit$L)])%*%p$proj_long)
  v <- drop(as.matrix(profiles[wn(fit$S)])%*%p$proj_surv)
  check(all(is.finite(c(u,v))),"Nonfinite genetic scores.")
  static <- drop(bspline_basis_matrix(v,knots_for(fit$ctl))%*%p$lambda_coef)
  tau <- outer(rep(1,length(u)),p$tau0)+outer(u,p$tau1)
  gamma <- c(value=0,slope=0)
  gamma[names(p$gamma)] <- p$gamma
  # The common latent deviation cancels in H, but must be integrated out in D.
  trajectory <- drop(tau%*%c(gamma[1],gamma[2]+time*gamma[1]))
  H <- static + trajectory
  gh <- statmod::gauss.quad.prob(as.integer(nodes),"normal")
  weights <- c(outer(gh$weights,gh$weights))
  z <- as.matrix(expand.grid(gh$nodes,gh$nodes))%*%chol(p$D)
  shift <- cbind(drop(z%*%gamma),z[,2]*gamma[1])
  mean0 <- outer(rep(1,length(u)),p$mu)+outer(u,p$phi)+y%*%p$rho
  arm <- function(x) {
    m <- mean0+x*tau
    base <- drop(y%*%p$beta)+v*p$eta+x*static+drop(m%*%gamma)
    pjm_areas(p$h0_times,p$h0,base,m[,2]*gamma[1],shift,weights,horizon)
  }
  a <- arm(0)
  b <- arm(1)
  D <- b[,1]-a[,1]
  check(all(is.finite(c(a,b,H,D))) && min(a,b)>=0 &&
        max(a[,1],b[,1])<=horizon+1e-8 && max(a[,2],b[,2])<=1+1e-8,
        "Invalid survival prediction.")
  data.frame(U=u,V=v,static=static,trajectory=trajectory,H=H,
    R0=a[,1],R1=b[,1],D=D,survival0=a[,2],survival1=b[,2],
    H_group=decision(-H,h_margin),D_group=decision(D,d_margin),
    extrapolated=v<fit$ctl$bnd[1] | v>fit$ctl$bnd[2],row.names=NULL)
}
