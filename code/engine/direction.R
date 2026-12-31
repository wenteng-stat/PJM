# R13: hardened replacement of R12 mk5 (basic), scan6, prefix7 and post7.
# No import-time data access, authorization flag, historical entry point or RNG.
time5 <- function() unname(sum(proc.time()[1:2]))
finite13 <- function(x) is.numeric(x) && length(x)==1L && is.finite(x)
need13 <- function(ok, why) if (!isTRUE(ok)) stop(why, call.=FALSE)
audit13 <- function() {
  e <- new.env(parent=emptyenv())
  e$entries <- list()
  e
}
# Nested rows are inclusive. Only the outer CPU total should be used for budgeting.
attempt13 <- function(log, stage, expr, ix=NA_integer_, rad=NA_real_) {
  t0 <- time5()
  w <- character()
  err <- ""
  ans <- tryCatch(withCallingHandlers(force(expr),warning=function(e){
    w <<- c(w,conditionMessage(e))
    invokeRestart("muffleWarning")
  }),error=function(e){err <<- conditionMessage(e); NULL})
  log$entries[[length(log$entries)+1L]] <- list(stage=stage,ix=ix,rad=rad,
      ok=!nzchar(err),reason=err,warning=paste(unique(w),collapse=" | "),cpu=time5()-t0)
  ans
}
log13 <- function(log) {
  a <- log$entries
  data.frame(stage=vapply(a,"[[","","stage"),ix=vapply(a,"[[",0.,"ix"),
             rad=vapply(a,"[[",0.,"rad"),ok=vapply(a,"[[",TRUE,"ok"),
             reason=vapply(a,"[[","","reason"),warning=vapply(a,"[[","","warning"),
             cpu=vapply(a,"[[",0.,"cpu"),stringsAsFactors=FALSE)
}
total13 <- function(out,log,t0) {
  out$log <- log13(log)
  out$errors <- sum(!out$log$ok)
  out$all_errors <- out$errors +
    (if(is.list(out$scan))sum(out$scan$all_errors) else 0) +
    (if(is.list(out$post))sum(out$post$all_errors) else 0)
  out$cpu <- time5()-t0
  out
}

# Slope, fixed posterior nodes, two-dimensional survival direction, unchanged gamma.
# cfg is produced by bind13(). The reference does NOT require a successful C solve.
mk5 <- function(rec,mode,old,cfg,solver=solveBlock5) {
  need13(identical(mode,"basic"),"only the audited basic slope scan is enabled")
  p <- rec$p; e <- rec$dat$surv_data; n <- nrow(e); tt <- event_grid(e)
  d <- as.numeric(tt$counts); G <- cfg$features(e,cfg$S); X <- e$X
  Y <- cfg$covar(e); ev <- as.numeric(e$event)
  o <- order(-e$surv_time)
  at <- as.integer(colSums(outer(e$surv_time,tt$times,">="))-1)
  last <- findInterval(e$surv_time,tt$times)
  E <- old$y; b <- E$posterior_nodes[2,,]; logpi <- E$posterior_log_weights
  pi0 <- exp(logpi); a0 <- as.numeric(p$gamma); lp0 <- old$lp
  need13(length(d)>0 && all(at>=0 & at<n) && length(lp0)==n && is.matrix(b) &&
         ncol(b)==n && identical(dim(logpi),dim(b)) && all(is.finite(c(b,lp0,pi0))) &&
         max(abs(colSums(pi0)-1))<1e-8, "invalid posterior or risk sets")
  h0 <- as.numeric(p$h0)
  need13(length(h0)==length(d) && all(is.finite(h0) & h0>0),"invalid incumbent jumps")
  haz0 <- a0*b+rep(lp0,each=nrow(b))
  inc0 <- exp(haz0)*rep(c(0,cumsum(h0))[last+1L],each=nrow(b))
  colLSE <- function(z) {
    m <- apply(z,2L,max)
    m+log(colSums(exp(z-rep(m,each=nrow(z)))))
  }
  off <- colLSE(logpi+a0*b)
  theta <- atan2(p$proj_surv[2],p$proj_surv[1])
  qold <- c(p$lambda_coef,p$eta,p$beta)
  K <- length(p$lambda_coef); k <- length(qold)
  P <- matrix(0,k,k)
  P[seq_len(K),seq_len(K)] <- cfg$ctl$rho_lambda*cfg$Omega
  pen <- function(x) .5*sum(x*(P%*%x))
  # solveBlock5 omits sum d_j(log d_j - 1). Subtract it here even for
  # nonprofiled incumbent jumps; no QR, Newton iteration or log jump ratio.
  ref <- sum(ev*lp0)+sum(d*log(h0))-sum(pi0*inc0)-pen(qold)-sum(d*(log(d)-1))
  need13(is.finite(ref) && all(is.finite(off)),"nonfinite incumbent Q or offset")
  opp <- pi0[,o,drop=FALSE]; bb <- b[,o,drop=FALSE]
  one <- function(angle) {
    a <- c(cos(angle),sin(angle))
    w <- drop(G%*%a); B0 <- cfg$B(w)
    need13(all(is.finite(B0)),"nonfinite spline design")
    need13(qr(B0[X==1,,drop=FALSE])$rank==K,"treated spline rank deficient")
    M <- cbind(X*B0,w,Y); g <- drop(crossprod(M,ev))
    f <- solver(M[o,,drop=FALSE],off[o],bb,opp,at,d,P,g,numeric(k),FALSE,35L)
    need13(is.list(f) && finite13(f$val) && finite13(f$gmax) && f$gmax>=0 &&
           length(f$par)==k && all(is.finite(f$par)) && length(f$h)==length(d) &&
           all(is.finite(f$h) & f$h>0),"invalid block solution or jumps")
    need13(f$gmax<=1e-4,"block gradient above tolerance")
    f$angle <- angle
    f$lp <- drop(M%*%f$par)
    f
  }
  evaluate <- function(f,qa=FALSE) {
    x <- drop(f$par); h <- as.numeric(f$h)
    if (qa) {
      pp <- p
      pp$proj_surv <- c(cos(f$angle),sin(f$angle))
      pp$lambda_coef <- x[seq_len(K)]
      pp$eta <- x[K+1L]; pp$beta <- x[-seq_len(K+1L)]
      pp$h0 <- h
      return(list(p=cfg$restore(pp)))
    }
    haz <- a0*b+rep(f$lp,each=nrow(b))
    inc <- exp(haz)*rep(c(0,cumsum(h))[last+1L],each=nrow(b))
    lr <- (haz-haz0)*rep(ev,each=nrow(b))+inc0-inc
    lh <- sum(colLSE(logpi+lr))
    gain <- lh+sum(d*(log(h)-log(h0)))-pen(x)+pen(qold)
    kl <- lh-sum(lr*pi0); gainq <- f$val-ref
    c(lb=gainq,gain=gain,KL=kl,score=f$gmax)
  }
  list(one=one,eval=evaluate,theta=theta)
}

# Grid of 36 + C + at most one local refinement about the best coarse Q.
# No Q-sign filter. Failures are isolated, including refinement evaluations.
scan6 <- function(i,rec,mode,old,cfg,make=mk5) {
  t0 <- time5(); log <- audit13()
  scan <- function() {
    f <- make(rec,mode,old,cfg)
    need13(finite13(f$theta),"invalid angle")
    dt <- pi/18; ang <- c((0:35)*dt,f$theta,NA_real_)
    one <- function(a,j,stage="block") attempt13(log,stage,{
      g <- f$one(a)
      need13(is.list(g) && finite13(g$val),"nonfinite block objective")
      g
    },j,a)
    z <- lapply(1:37,function(j)one(ang[j],j))
    s <- vapply(z[1:36],function(u)if(is.null(u)) -Inf else u$val,0.)
    if (any(is.finite(s))) {
      a <- ang[which.max(s)]
      top <- attempt13(log,"refine",{
        opt <- optimize(function(t) {
          v <- one(t,38L,"refine.block")
          if(is.null(v)) -1e90 else v$val
        },c(a-dt,a+dt),maximum=TRUE,tol=1e-5)
        need13(finite13(opt$maximum),"no finite refinement")
        opt$maximum
      },38L,a)
      if (!is.null(top)) ang[38] <- top
    }
    z[38L] <- list(if(is.finite(ang[38L])) one(ang[38L],38L) else NULL)
    t1 <- time5()
    q <- matrix(NA_real_,38,4,dimnames=list(NULL,c("lb","gain","KL","score")))
    states <- vector("list",38)
    for (j in seq_along(z)) if (!is.null(z[[j]])) {
      item <- attempt13(log,"evaluate",{
        v <- f$eval(z[[j]])
        need13(is.numeric(v) && all(colnames(q)%in%names(v)) &&
               all(is.finite(v[colnames(q)])),"nonfinite trial statistics")
        need13(v["KL"]>=-1e-7 && abs(v["gain"]-v["lb"]-v["KL"])<1e-7,
               "invalid KL or gain identity")
        pp <- f$eval(z[[j]],TRUE)
        need13(is.list(pp) && is.list(pp$p) && length(pp$p)>0,"missing trial state")
        list(v=v[colnames(q)],p=pp$p)
      },j,ang[j])
      if (!is.null(item)) {
        q[j,] <- item$v
        states[[j]] <- item$p
      }
    }
    good <- which(is.finite(q[,"gain"]))
    best <- function(column) if(length(good)) good[which.max(q[good,column])] else NA_integer_
    k <- best("lb"); m <- best("gain")
    aa <- ang*180/pi
    row <- data.frame(i,leader=k,idx=m,valid=length(good),
      score=if(length(good))max(q[good,"score"]) else NA_real_,
      lower=q[k,"lb"],pilot=q[k,"gain"],gain=q[m,"gain"],lb=q[m,"lb"],kl=q[m,"KL"],
      initial=aa[37],selected=aa[m],init_lb=q[37,"lb"],init_gain=q[37,"gain"],
      scan=t1-t0,rerank=time5()-t1,row.names=NULL)
    list(C=states[[37]],row=row,grids=data.frame(i,ix=1:38,angle=aa,q,valid=1:38%in%good),
         p=if(length(good))states[[m]] else NULL,
         status=if(length(good))"ok" else "no_valid_trial")
  }
  out <- attempt13(log,"scan",scan())
  if (is.null(out)) out <- list(status="scan_error",p=NULL,C=NULL)
  total13(out,log,t0)
}

# Both decisions always evaluate F directly before accepting a trial. The
# cached gains provide the ordering, with KL consistency checked in scan6.
score13 <- function(score,p) {
  need13(is.list(p) && length(p)>0,"missing state")
  v <- score(p)
  need13(finite13(v),"nonfinite observed objective")
  as.numeric(v)
}
checked13 <- function(scan,what,score,base) {
  current <- identical(what,"C")
  p <- if(current)scan$C else scan$p
  predicted <- if(current)scan$row$init_gain else scan$row$gain
  v <- score13(score,p)
  need13(finite13(predicted) && abs((v-base)-predicted)<1e-6,"direct and cached gain mismatch")
  v
}
optional13 <- function(log,diagnostic,...) {
  if (is.null(diagnostic)) return(NULL)
  attempt13(log,"diagnostic",{
    z <- diagnostic(...)
    need13(is.numeric(z) && length(z)>0 && all(is.finite(z)),"invalid optional diagnostic")
    z
  })
}

# Optional budget comparator only. ordinary() returns a complete ordinary GEM
# update from A; search(A) scans from A using the same posterior.
prefix7 <- function(A,ordinary,search,score,diagnostic=NULL) {
  t0 <- time5(); log <- audit13()
  v <- c(A=NA_real_,O=NA_real_,C=NA_real_,B=NA_real_)
  v["A"] <- attempt13(log,"A",score13(score,A)) %or13% NA_real_
  if (!is.finite(v["A"])) return(total13(list(status="no_reference",p=NULL,F=v),log,t0))
  o <- attempt13(log,"O",{
    op <- ordinary()
    list(p=op,F=score13(score,op))
  })
  if (!is.null(o)) v["O"] <- o$F
  use <- if(!is.null(o) && o$F>=v["A"]) "O" else "A"
  p <- if(use=="O")o$p else A
  s <- attempt13(log,"prefix.scan",search(A))
  if(is.list(s) && identical(s$status,"ok")) {
    v["C"] <- attempt13(log,"C",checked13(s,"C",score,v["A"])) %or13% NA_real_
    v["B"] <- attempt13(log,"B",checked13(s,"B",score,v["A"])) %or13% NA_real_
    if (all(is.finite(v[c(use,"C","B")])) && v["B"]>max(v[use],v["C"])+1e-4) {
      use <- "B"; p <- s$p
    }
  }
  dg <- optional13(log,diagnostic,A,o$p,s)
  total13(list(status=use,p=p,F=v,scan=s,diagnostic=dg),log,t0)
}
`%or13%` <- function(x,y) if(is.null(x)) y else x

# A supplied endpoint must already have passed the engine's complete checks.
# The callback is responsible for that decision; no trial carries this flag.
endpoint13 <- function(z,spec,score) {
  need13(is.list(z) && isTRUE(z$eligible),"ineligible endpoint")
  need13(!is.null(spec) && identical(spec,z$spec),"endpoint specification mismatch")
  if(is.list(spec) && !is.null(spec$scope)) {
    check <- attr(score,"validate13")
    need13(is.function(check),"missing endpoint verifier")
    check(z)
  }
  need13(finite13(z$F),"nonfinite endpoint F")
  v <- score13(score,z$p)
  need13(abs(v-z$F)<1e-6,"reported endpoint objective mismatch")
  v
}
post7 <- function(incumbent,search,score,resume,diagnostic=NULL) {
  t0 <- time5(); log <- audit13()
  # Completed reports must be checked by the binding, never by this raw transition.
  if(inherits(incumbent,"post13")) return(list(status="binding_required",best=NULL))
  out <- list(status="no_eligible_incumbent",best=NULL,scan=NULL,
              trigger=FALSE,restarts=0L,restart=NULL,F_old=NA_real_,
              F_trial=NA_real_,F_new=NA_real_,floor_gap=NA_real_,
              floor_alert=FALSE,restart_below_trial=NA,diagnostic=NULL)
  finish <- function(status) {
    out$status <- status
    if(finite13(out$F_trial) && finite13(out$F_old)) {
      retained <- if(identical(status,"replaced"))out$F_new else out$F_old
      out$floor_gap <- max(0,out$F_trial-retained)
      out$floor_alert <- out$floor_gap>1e-7
    }
    out$floor_material <- isTRUE(out$floor_gap>.1)
    vv <- c(out$F_trial,out$F_old,out$F_new)
    out$feasible <- if(any(is.finite(vv)))max(vv[is.finite(vv)]) else NA_real_
    structure(total13(out,log,t0),class="post13")
  }
  if(!is.list(incumbent) || !isTRUE(incumbent$eligible) ||
     !finite13(incumbent$F) || !is.list(incumbent$p) || is.null(incumbent$spec))
    return(finish("no_eligible_incumbent"))
  fa <- attempt13(log,"incumbent",endpoint13(incumbent,incumbent$spec,score))
  if(is.null(fa)) return(finish("incumbent_recheck_failed"))
  out$best <- incumbent
  out$F_old <- fa
  s <- attempt13(log,"post.scan",{
    tmp <- search(incumbent$p)
    need13(is.list(tmp) && tmp$status %in% c("ok","no_valid_trial","scan_error"),
           "malformed scan result")
    tmp
  })
  out$scan <- s
  if(is.null(s)) return(finish("scan_error"))
  if(!identical(s$status,"ok"))return(finish(s$status))
  fb <- attempt13(log,"post.direct",checked13(s,"B",score,fa))
  if(is.null(fb))return(finish("trial_recheck_failed"))
  out$F_trial <- fb
  out$diagnostic <- optional13(log,diagnostic,s)
  # Compare at F_old + gate (not rounded differences).
  if(fb<=fa+.1)return(finish("gate_not_passed"))
  out$trigger <- TRUE; out$restarts <- 1L
  z <- attempt13(log,"restart",resume(s$p))
  if(is.null(z))return(finish("restart_error"))
  out$restart <- z
  ff <- attempt13(log,"restart.check",endpoint13(z,incumbent$spec,score))
  if(is.null(ff))return(finish("restart_invalid"))
  out$F_new <- ff
  out$restart_below_trial <- ff<fb-1e-7
  if(ff<=fa)return(finish("restart_no_improvement"))
  out$best <- z
  finish("replaced")
}
