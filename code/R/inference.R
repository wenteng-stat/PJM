# Working inference for prespecified ORIGINAL profiles, Section 4.
# Coordinates match the joint observed information, including the log jumps.
tangent <- function(x) {
  if (length(x)==1L) return(matrix(0,1,0))
  qr.Q(qr(matrix(normalize_vec(x),ncol=1)),complete=TRUE)[,-1,drop=FALSE]
}
gradients <- function(fit,profiles,point,time,horizon,nodes) {
  p <- fit$params
  nm <- colnames(fit$vcov)
  J <- which(p$h0_times<horizon)
  times <- p$h0_times[J]
  g <- c(value=0,slope=0)
  g[fit$link] <- p$gamma
  gh <- statmod::gauss.quad.prob(nodes,"normal")
  Z <- as.matrix(expand.grid(gh$nodes,gh$nodes))
  wt <- c(outer(gh$weights,gh$weights))
  R <- chol(p$D)
  z <- Z%*%R
  u <- point$U
  v <- point$V
  y <- as.matrix(profiles[fit$clinical])
  B <- bspline_basis_matrix(v,knots_for(fit$ctl))
  dv <- drop(bspline_basis_matrix(v,knots_for(fit$ctl),deriv=1L)%*%p$lambda_coef)
  TL <- as.matrix(profiles[wn(fit$L)])%*%tangent(p$proj_long)
  TS <- as.matrix(profiles[wn(fit$S)])%*%tangent(p$proj_surv)
  idx <- function(s,n) if (n>0L) paste0(s,seq_len(n)) else character()
  cn <- idx("r_chi_",ncol(TL))
  sn <- idx("r_alpha_",ncol(TS))
  H <- D <- matrix(0,length(u),length(nm),dimnames=list(NULL,nm))
  k <- c(g[1],g[2]+time*g[1])
  H[,c("tau0_1","tau0_2")] <- outer(rep(1,length(u)),k)
  H[,c("tau1_1","tau1_2")] <- outer(u,k)
  H[,idx("lambda_coef_",ncol(B))] <- B
  tau <- outer(rep(1,length(u)),p$tau0)+outer(u,p$tau1)
  if ("value" %in% fit$link) H[,"gamma_value"] <- tau[,1]+time*tau[,2]
  if ("slope" %in% fit$link) H[,"gamma_slope"] <- tau[,2]
  if (length(cn)) H[,cn] <- TL*sum(k*p$tau1)
  if (length(sn)) H[,sn] <- TS*dv

  arm <- function(i,x) {
    m <- p$mu+u[i]*p$phi+drop(y[i,,drop=FALSE]%*%p$rho)+x*tau[i,]
    b <- sweep(z,2,m,"+")
    base <- sum(y[i,]*p$beta)+v[i]*p$eta+x*point$static[i]+drop(b%*%g)
    lin <- outer(b[,2]*g[1],times)+base
    log_inc <- sweep(lin,2,log(p$h0[J]),"+")
    inc <- exp(pmin(log_inc,7))
    # Each jump influences exactly the area to its right. One forward pass
    # gives survival, one reverse pass gives all derivatives w.r.t. log jumps.
    tail_area <- inc
    mJ <- length(J)
    cum <- numeric(nrow(z))
    widths <- diff(c(times,horizon))
    for (j in seq_len(mJ)) {
      cum <- cum+inc[,j]
      tail_area[,j] <- exp(-cum)*widths[j]
    }
    if (mJ>1) for (j in (mJ-1L):1L) tail_area[,j] <- tail_area[,j]+tail_area[,j+1L]
    mult <- -inc*tail_area*wt
    a <- rowSums(mult)
    at <- drop(mult%*%times)
    dm <- cbind(a*g[1],a*g[2]+at*g[1])
    s <- colSums(dm)
    # Chain rule through the upper Cholesky factor R with t(R) %*% R = D.
    dr <- crossprod(Z,dm)
    dc <- dr[2,2]/(2*R[2,2])
    db <- (dr[1,2]-2*R[1,2]*dc)/R[1,1]
    ds <- c((dr[1,1]-R[1,2]*db)/(2*R[1,1]),db,dc)
    dg <- c(value=sum(a*b[,1]+at*b[,2]),slope=sum(a*b[,2]))
    jumps <- numeric(length(p$h0))
    jumps[J] <- colSums(mult)
    c(s,x*s,x*u[i]*s,u[i]*s,as.vector(outer(y[i,],s)),ds,0,
      v[i]*sum(a),y[i,]*sum(a),dg[fit$link],x*sum(a)*B[i,],jumps,
      sum(s*(p$phi+x*p$tau1))*TL[i,],sum(a)*(p$eta+x*dv[i])*TS[i,])
  }
  layout <- c(idx("mu_",2),idx("tau0_",2),idx("tau1_",2),idx("phi_",2),
     paste0("rho_",seq_len(ncol(y)),"_1"),paste0("rho_",seq_len(ncol(y)),"_2"),
     "Sigma_1_1","Sigma_1_2","Sigma_2_2","log_sigma2","eta",idx("beta_",ncol(y)),
     paste0("gamma_",fit$link),idx("lambda_coef_",ncol(B)),idx("log_h0_jump_",length(p$h0)),cn,sn)
  check(identical(layout,nm),"Covariance coordinates do not match the fitted model.")
  if (length(J)) for (i in seq_along(u)) D[i,] <- arm(i,1)-arm(i,0)
  check(all(is.finite(c(H,D))), "Nonfinite profile gradient.")
  list(H=H,D=D)
}

gaussian_critical <- function(M,level,draws,seed) {
  check(count_in(draws,1000) && count_in(seed,0,.Machine$integer.max),
        "Use at least 1000 Gaussian draws and a nonnegative integer seed.")
  old <- get0(".Random.seed",.GlobalEnv,inherits=FALSE)
  kind <- RNGkind()
  on.exit({
    do.call(RNGkind,as.list(kind))
    if (is.null(old)) rm(".Random.seed",envir=.GlobalEnv)
    else assign(".Random.seed",old,envir=.GlobalEnv)
  })
  set.seed(as.integer(seed),kind="Mersenne-Twister",normal.kind="Inversion")
  # Generate in the common parameter space. This handles repeated targets.
  maxima <- numeric(draws)
  for (start in seq(1,draws,by=512)) {
    j <- start:min(start+511,draws)
    w <- matrix(rnorm(ncol(M)*length(j)),nrow=ncol(M))
    maxima[j] <- apply(abs(M%*%w),2,max)
  }
  unname(quantile(maxima,level,type=1))
}
intervals <- function(fit, profiles, time=12,horizon=12,h_margin=0,d_margin=.5,nodes=15L,
                      method=c("pointwise","bonferroni","gaussian"),level=.95,
                      draws=20000L,seed=101L) {
  method <- match.arg(method)
  check(scalar(level) && level>0 && level<1,"Use a confidence level in (0,1).")
  check(inherits(fit,"pjm_fit") && is.matrix(fit$vcov) && all(is.finite(fit$vcov)),
        "Working covariance unavailable. Check fit$postfit_errors.")
  point <- effects(fit,profiles,time,horizon,h_margin,d_margin,nodes)
  grad <- gradients(fit,as.data.frame(profiles),point,time,horizon,nodes)
  A <- rbind(grad$H,grad$D)%*%t(chol(fit$vcov))
  se <- sqrt(rowSums(A^2))
  check(all(is.finite(se) & se>0),
        "Degenerate first-order target. Check the horizon and profile.")
  critical <- switch(method,
    pointwise=qnorm((1-level)/2,lower.tail=FALSE),
    bonferroni=qnorm((1-level)/(2*nrow(A)),lower.tail=FALSE),
    gaussian=gaussian_critical(A/se,level,draws,seed))
  band <- function(x,s,margin,sign) {
    lo <- x-critical*s
    hi <- x+critical*s
    lower <- if (sign==1) lo else -hi
    upper <- if (sign==1) hi else -lo
    data.frame(estimate=x,se=s,lower=lo,upper=hi,
      inner1=lower>margin,outer1=upper>margin,inner0=upper < -margin,outer0=lower < -margin,
      classification=ifelse(lower>margin,"arm1",ifelse(upper < -margin,"arm0",
        ifelse(lower>= -margin & upper<=margin,"small","unresolved"))))
  }
  i <- seq_len(nrow(point))
  list(H=band(point$H,se[i],h_margin,-1),D=band(point$D,se[i+length(i)],d_margin,1),
       method=method,level=level,critical=critical)
}
