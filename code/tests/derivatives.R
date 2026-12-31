# Independent central differences in the engine's coordinates. In particular,
# perturb a covariance entry on both sides and renormalize direction vectors.
bump <- function(fit,j,h) {
  p <- fit$params
  nm <- colnames(fit$vcov)[j]
  split <- strsplit(nm,"_",fixed=TRUE)[[1]]
  first <- split[1L]
  last <- suppressWarnings(as.integer(tail(split,1L)))
  if (first %in% c("mu","tau0","tau1","phi","beta")) {
    p[[first]][last] <- p[[first]][last]+h
  } else if (first=="rho") {
    i <- as.integer(split[2L])
    p$rho[i,last] <- p$rho[i,last]+h
  } else if (first=="Sigma") {
    i <- as.integer(split[2L])
    p$D[i,last] <- p$D[i,last]+h
    p$D[last,i] <- p$D[i,last]
  } else if (nm=="log_sigma2") {
    p$sigma <- p$sigma*exp(h/2)
  } else if (nm=="eta") {
    p$eta <- p$eta+h
  } else if (first=="gamma") {
    k <- split[2L]
    p$gamma[k] <- p$gamma[k]+h
  } else if (first=="lambda") {
    p$lambda_coef[last] <- p$lambda_coef[last]+h
  } else if (first=="log") {
    p$h0[last] <- p$h0[last]*exp(h)
  } else if (first=="r") {
    key <- if (split[2]=="chi") "proj_long" else "proj_surv"
    old <- p[[key]]
    tangent <- qr.Q(qr(matrix(old/sqrt(sum(old^2)),ncol=1L)),complete=TRUE)[,last+1L]
    x <- old+h*tangent
    p[[key]] <- x/sqrt(sum(x^2))
  } else stop("Unexpected parameter ", nm)
  fit$params <- p
  fit
}

check_derivatives <- function(fit,profiles,time=4,horizon=5,nodes=7L) {
  predict <- function(f) pjm$effects(f,profiles,time,horizon,nodes=nodes)
  grad <- environment(pjm$intervals)$gradients(fit,profiles,predict(fit),time,horizon,nodes)
  full <- rbind(grad$H,grad$D)
  check <- function(f) {
    y <- predict(f)
    c(y$H,y$D)
  }
  jac <- vapply(seq_len(ncol(full)), function(j) {
    h <- if (startsWith(colnames(full)[j],"Sigma")) 1e-7 else 1e-6
    (check(bump(fit,j,h))-check(bump(fit,j,-h)))/(2*h)
  }, numeric(nrow(full)))
  err <- max(abs(jac-full)/(1+abs(full)))
  if (err>=2e-5) {
    ix <- which(abs(jac-full)/(1+abs(full))==err,arr.ind=TRUE)[1,]
    stop("Derivative mismatch for ",colnames(full)[ix[2]]," err=",err)
  }
  band <- pjm$intervals(fit,profiles,time,horizon,nodes=nodes)
  se <- sqrt(diag(jac%*%fit$vcov%*%t(jac)))
  stopifnot(max(abs(se-c(band$H$se,band$D$se))/(1+se))<2e-5)
  cat(sprintf("PASS  %d analytic derivatives, max scaled difference %.3g\n",length(full),err))
}
