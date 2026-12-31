# Data-free wiring for the R12 Slope fixed REFIT engine. Use source("load.R").
# Host membership, fit eligibility and objective are checked separately.
bind13 <- function(dat,L,S,ctl,cpp="kernel/joint.cpp",journal=NULL,path_id="single",
                   purpose=c("fixed","gic_grid")) {
  purpose <- match.arg(purpose)
  need13(is.character(path_id) && length(path_id)==1L && !is.na(path_id) &&
         nzchar(path_id) && (is.null(journal) || !missing(path_id)),
         "persistent paths require a specific path_id")
  if(is.null(ctl$min_iter_stop))ctl$min_iter_stop <- 5L
  if(is.null(ctl$tolerance_est))ctl$tolerance_est <- .05
  need13(finite13(ctl$tolerance_est) && ctl$tolerance_est>0 &&
         finite13(ctl$min_iter_stop) && ctl$min_iter_stop>=1 &&
         ctl$min_iter_stop==as.integer(ctl$min_iter_stop) &&
         finite13(ctl$max_iter) && ctl$max_iter==as.integer(ctl$max_iter) &&
         ctl$max_iter<=500L && ctl$max_iter>11L &&
         ctl$min_iter_stop<=ctl$max_iter && identical(cpp,"kernel/joint.cpp"),
         "invalid stopping policy or kernel")
  need13(!anyDuplicated(names(ctl)), "duplicate control")

  e <- dat$surv_data; t <- dat$full_data; n <- nrow(e)
  yn <- grep("^Y[0-9]+$",names(e),value=TRUE)
  ny <- length(yn)
  covar <- function(d)as.matrix(d[yn])
  features <- function(d,ids)as.matrix(d[paste0("W",ids)])
  pool <- as.integer(sub("^W","",grep("^W[0-9]+$",names(e),value=TRUE)))
  L <- resolve_factor_numbers(L,pool); S <- resolve_factor_numbers(S,pool)
  need13(length(S)==2L && n>=2L && all(e$id==seq_len(n)) &&
         ny%in%1:2 && identical(yn,paste0("Y",seq_len(ny))) &&
         all(e$event%in%0:1) && all(e$X%in%0:1) && sum(e$event)>0 &&
         all(is.finite(e$surv_time) & e$surv_time>0) &&
         all(is.finite(c(covar(e),features(e,L),features(e,S)))) &&
         isTRUE(all.equal(order(t$id,t$time),seq_len(nrow(t)))) &&
         all(is.finite(c(t$Y,t$time))) && identical(as.numeric(unique(t$id)),as.numeric(e$id)),
         "require aligned sorted arrays, two survival factors and Y1 or Y1,Y2")
  le <- as.integer(tabulate(t$id,nbins=n)); tt <- event_grid(e)
  k <- ctl$specified_interior_knots; b <- ctl$bnd; K <- ctl$K_lambda
  need13(identical(ctl$knot_spec,"specified") && length(b)==2L &&
         (is.null(ctl$specified_bnd) || identical(ctl$specified_bnd,b)) &&
         K==4L+length(k) && all(diff(c(b[1],k,b[2]))>0) &&
         (is.null(ctl$deg_lambda) || ctl$deg_lambda==3L) &&
         ctl$n_nodes>=2 && ctl$rho_lambda>=0 &&
         all(c(ctl$penalty_proj_surv,ctl$penalty_proj_long,0)==0),
         "requires specified cubic knots and an unpenalized projection REFIT")
  knots <- c(rep(b[1],4),k,rep(b[2],4))
  B <- function(x,deriv=0L)bspline_basis_matrix(x,knots,deriv=deriv)
  Omega <- matrix(0,K,K); br <- c(b[1],k,b[2])
  g <- statmod::gauss.quad(2L,"legendre")
  for(j in seq_len(length(br)-1L)) {
    u <- diff(br[j+0:1])/2
    M <- B(mean(br[j+0:1])+u*g$nodes,2L)
    Omega <- Omega+crossprod(M,M*(u*g$weights))
  }
  restore <- function(p) {
    p$lambda <- spline_function(p$lambda_coef,b,k)
    p$lambda_grad <- spline_function(p$lambda_coef,b,k,1L)
    p
  }
  cfg <- list(ctl=ctl,L=L,S=S,features=features,covar=covar,
              B=B,Omega=Omega,restore=restore)
  # The binding token also prevents mixing two resamples in one live session.
  scope <- hash13(list(version="R13.1",src=source_id13,R=R.version.string,
      path=path_id,purpose=purpose,dat=dat,L=L,S=S,ctl=ctl))
  store <- journal13(journal,scope)
  spec <- list(scope=scope,token=new.env(parent=emptyenv()),L=L,S=S,bnd=b,knots=k,
               rho=ctl$rho_lambda,nodes=ctl$n_nodes,link="slope")
  assoc <- make_link_spec(c_fun_default,"slope","analytic",function(t)c(0,1))
  q <- statmod::gauss.quad(ctl$n_nodes,"hermite")
  sa <- make_link_array(e$surv_time,assoc); ea <- make_link_array(tt$times,assoc)
  Y <- covar(e)
  args <- function(p) {
    need13(identical(p$h0_times,tt$times) && identical(p$h0_counts,tt$counts) &&
           length(p$h0)==length(tt$times) && all(p$h0>0) &&
           length(p$proj_long)==length(L) && length(p$proj_surv)==2L &&
           abs(sum(p$proj_long^2)-1)<1e-8 && abs(sum(p$proj_surv^2)-1)<1e-8 &&
           identical(names(p$gamma),"slope") && length(p$eta)==1L &&
           length(p$beta)==ny && length(p$lambda_coef)==K &&
           all(lengths(p[c("mu","tau0","tau1","phi")])==2L) &&
           all(dim(p$D)==c(2,2)) && is.matrix(p$D) && isSymmetric(p$D) &&
           is.matrix(p$rho) && all(dim(p$rho)==c(ny,2)) &&
           finite13(p$sigma) && p$sigma>0 &&
           all(is.finite(unlist(p[c("h0","mu","tau0","tau1","phi","D","rho",
                                    "lambda_coef","eta","beta","gamma")]))),
           "state, grid or coefficient mismatch")
    chol(p$D)
    U <- drop(features(e,L)%*%p$proj_long); V <- drop(features(e,S)%*%p$proj_surv)
    M <- outer(rep(1,n),p$mu)+outer(e$X,p$tau0)+outer(e$X*U,p$tau1)+outer(U,p$phi)+Y%*%p$rho
    lp <- drop(Y%*%p$beta)+V*p$eta+drop(B(V)%*%p$lambda_coef)*e$X
    need13(all(is.finite(c(lp,M))),"nonfinite linear predictor")
    list(long_Y=t$Y,subj_start=as.integer(cumsum(c(1L,head(le,-1L)))),
         subj_len=le,long_C=cbind(1,t$time),surv_A=sa,event_A=ea,Mu_mat=M,
         D=p$D,sigma=p$sigma,surv_time=e$surv_time,event_vec=as.integer(e$event),
         lp_static=lp,h0_ev=as.numeric(p$h0),t_ev=tt$times,gamma=p$gamma,
         gh_nodes=q$nodes,gh_weights=q$weights)
  }
  posterior <- function(p) {
    a <- args(p)
    list(y=do.call(slopeE,a),lp=a$lp_static,args=a)
  }
  penalty <- function(p).5*ctl$rho_lambda*sum(p$lambda_coef*(Omega%*%p$lambda_coef))
  score <- function(p) {
    subj <- numeric(n); subj[tt$deaths] <- p$h0[tt$group]
    ans <- do.call(observed_loglik_joint_cpp,c(args(p),list(h0_subj=subj)))
    as.numeric(ans$logLik)-penalty(p)
  }
  search <- function(p,make=mk5,i=1L)
    scan6(i,list(dat=dat,p=p),"basic",posterior(p),cfg,make)
  endpoint <- function(f) tryCatch({
    check_stop13(f,scope,ctl)
    m <- f$proof13$meta
    fc <- f$control
    need13(identical(f$run_mode,"REFIT") && identical(f$association$link,"slope") &&
        identical(f$factors_long,L) && identical(f$factors_surv,S) &&
        identical(f$surv_data[names(e)],e) && identical(f$full_data,t) &&
        identical(fc$knot_spec,"specified") && fc$n_nodes==ctl$n_nodes &&
        fc$rho_lambda==ctl$rho_lambda && fc$info_ridge==0 && fc$deg_lambda==3 &&
        fc$penalty_proj_long==0 && fc$penalty_proj_surv==0 &&
        identical(as.numeric(f$knot_spec_result$final_bnd),as.numeric(b)) &&
        identical(as.numeric(f$knot_spec_result$final_interior_knots),as.numeric(k)) &&
        max(abs(f$penalty_matrix-Omega))<1e-8, "fit outside current specification")
    p <- restore(f$params); ll <- f$final_observed_loglik
    rank <- qr(B(drop(features(e,S)%*%p$proj_surv))[e$X==1,,drop=FALSE])$rank
    pg <- tail(f$pg_history,1)[1,c("residual_L","residual_S")]
    F <- ll-penalty(p)
    ok <- isTRUE(f$converged) && finite13(ll) && finite13(F) &&
          all(is.finite(pg) & pg<pmin(c(.001,.02),c(fc$pg_tol_long,fc$pg_tol_surv))) && rank==K && abs(score(p)-F)<1e-7
    gic <- isTRUE(ok) && tryCatch(isTRUE(verify_ic13(f,n,L,S,ny,K,tt,ctl$rho_lambda,Omega,ll)),
                                    error=function(e)FALSE)
    f$params <- p
    f$association <- assoc
    list(eligible=isTRUE(ok),gic_eligible=gic,r12_eligible=gic,p=p,F=F,spec=spec,
         rank=rank,pg=pg,iterations=length(f$hist_est_change),fit=f,
         phase=m$phase,total_iterations=m$debit+m$calls,
         reason=if(ok)"" else if(!isTRUE(f$converged))"not_converged" else "numerical_checks")
  },error=function(err)list(eligible=FALSE,gic_eligible=FALSE,r12_eligible=FALSE,
          F=NA_real_,iterations=NA_integer_,reason=conditionMessage(err)))
  # Local R12 Slope acceleration; leave global C++ exports unchanged.
  # Count attempted GEM E calls, including those in failed paths.
  count <- new.env(parent=emptyenv()); count$n <- 0L
  runner <- fit_joint_model
  env <- new.env(parent=environment(runner))
  env$estep_joint_cpp <- function(...) { count$n <- count$n+1L; slopeE(...) }
  env$association_q_cpp <- slopeA
  environment(runner) <- env
  count$prefixes <- character()
  fit <- function(init=NULL,state=NULL,prefix=FALSE,spent=0L,force11=FALSE) {
    cc <- ctl
    need13(!prefix || (spent==0L && is.null(state)), "invalid prefix state")
    if(prefix) {
      cc$max_iter <- 11L
      if(force11)cc$min_iter_stop <- 12L
    } else if(spent==11L) {
      need13(!is.null(state) && hash13(data_params13(state)) %in% count$prefixes,
             "unverified continuation debit")
      cc$max_iter <- cc$max_iter-11L
      cc$min_iter_stop <- max(1L,ctl$min_iter_stop-11L)
    } else need13(spent==0L,"invalid prefix debit")
    oldcount <- count$n
    result <- runner(t,e,cpp,"REFIT",L,S,cc,init,c_fun_default,assoc,
           verbose=FALSE,allow_partial=TRUE,resume13=state,prefix13=prefix)
    if(is.null(result$params)) {
      if(prefix && !force11 && count$n-oldcount==11L && length(result$hist)==11L &&
         all(is.finite(result$hist))) {
        count$prefixes <- unique(c(count$prefixes,hash13(data_params13(result$O))))
      }
      return(result)
    }
    phase <- if(prefix)"prefix" else if(spent==11L)"continuation" else
             if(!is.null(state))"restart" else "full"
    stamp13(result,scope,phase,spent,count$n-oldcount)
  }
  resume <- function(p,spent=0L) {
    args(p)
    fitted <- fit(state=restore(p),spent=spent)
    endpoint(fitted)
  }
  key <- function(u)u$fit$proof13$key
  # A wrapper is never itself the proof. Reconstruct the endpoint.
  checked <- function(x,recover=FALSE) {
    need13(is.list(x) && !anyDuplicated(names(x)) && isTRUE(x$eligible) &&
           identical(x$spec$scope,scope) && (recover || identical(x$spec,spec)),
           "foreign or invalid endpoint")
    u <- endpoint(x$fit)
    need13(isTRUE(u$eligible) && finite13(x$F) && abs(u$F-x$F)<1e-7 &&
           identical(data_params13(x$p),data_params13(u$p)) &&
           identical(x[c("pg","rank","iterations","phase","total_iterations")],
                     u[c("pg","rank","iterations","phase","total_iterations")]),
           "endpoint and wrapper disagree")
    u
  }
  # post7 is internal. Even a raw transition with a real specification must
  # not accept a stale wrapper, an unchecked GIC flag or a GIC-grid binding.
  attr(score,"validate13") <- function(x) {
    need13(purpose=="fixed","post disabled in this binding")
    u <- checked(x)
    need13(identical(u$gic_eligible,x$gic_eligible) &&
           identical(u$r12_eligible,x$r12_eligible),"stale criterion flag")
  }
  rebind <- function(x) {
    if(isTRUE(x$eligible))return(checked(x,TRUE))
    if(is.null(x$fit))return(x)
    u <- endpoint(x$fit)
    need13(!isTRUE(u$eligible),"inconsistent endpoint flag")
    u
  }
  revive <- function(z) {
    need13(inherits(z,"post13") && identical(z$scope,scope),"different report scope")
    z$best <- checked(z$best,TRUE)
    if(!is.null(z$restart))z$restart <- rebind(z$restart)
    if(!is.null(z$scan$p))z$scan$p <- restore(z$scan$p)
    if(!is.null(z$scan$C))z$scan$C <- restore(z$scan$C)
    need13((z$status=="replaced" && identical(key(z$best),key(z$restart)) &&
           z$best$phase=="restart" && z$best$F>z$F_old && abs(z$best$F-z$F_new)<1e-7) ||
           (z$status!="replaced" && identical(key(z$best),z$pre_key) &&
            abs(z$best$F-z$F_old)<1e-7),"post winner or stage mismatch")
    z
  }
  refuse <- function(s)list(status=s,best=NULL,gem_E=0L,added_gem_E=0L,
                             new_scan=FALSE,cache_hit=FALSE)
  post <- function(incumbent) {
    if(purpose!="fixed")return(refuse("post_disabled"))
    report <- inherits(incumbent,"post13")
    x <- if(report)field13(incumbent,"best") else incumbent
    u <- tryCatch(checked(x),error=function(e)NULL)
    if(is.null(u))return(refuse("incumbent_recheck_failed"))
    cached <- function(z) {
      if(!(key(u)%in%c(z$pre_key,key(z$best))))return(refuse("different_path"))
      hit <- z
      hit$added_gem_E <- 0L
      hit$new_scan <- FALSE
      hit$cache_hit <- TRUE
      if(report) {
        # An already completed report is an immutable historical receipt.
        expected <- if(isTRUE(incumbent$cache_hit))hit else z
        if(!identical(hash13(plain13(incumbent)),hash13(plain13(expected))))
          return(refuse("report_mismatch"))
        return(expected)
      }
      hit
    }
    if(store$occupied("post")) {
      z <- store$once("post",function()stop("missing committed stage"),revive)
      return(cached(z))
    }
    if(report || u$phase=="restart")return(refuse("no_matching_commit"))
    if(store$occupied("pre")) {
      a <- prepare()
      if(is.null(a$best) || !identical(key(a$best),key(u)))return(refuse("not_selected"))
    }
    executed <- FALSE
    result <- store$once("post",function() {
      executed <<- TRUE
      start <- count$n
      z <- post7(u,search,score,resume)
      need13(!is.null(z$best),"unverified transition")
      z$scope <- scope
      z$pre_key <- key(u)
      z$gem_E <- z$added_gem_E <- count$n-start
      z$new_scan <- TRUE
      z$cache_hit <- FALSE
      z
    },revive)
    if(executed)result else cached(result)
  }
  cold <- function(angle) {
    a <- angle*pi/180
    list(mu=c(-.2,0),tau0=c(0,0),tau1=c(0,0),phi=c(.1,0),
         rho=matrix(0,ny,2),sigma=1,D=diag(2),gamma=c(slope=.5),eta=.1,
         beta=numeric(ny),lambda=function(w)-1.8*plogis((4/3)*as.numeric(w)),
         h0=.04*tt$counts,h0_times=tt$times,proj_long=rep(1/sqrt(length(L)),length(L)),
         proj_surv=c(cos(a),sin(a)))
  }
  prefix <- function(angle)fit(init=cold(angle),prefix=TRUE,force11=TRUE)
  # Optional only. Reuse the E step at A, do not compute a second one.
  compare <- function(pre,diagnostic=NULL)
    prefix7(pre$A,function()pre$O,function(p)scan6(1L,list(dat=dat,p=p),
      "basic",pre$old,cfg),score,diagnostic)
  # Screen ordinary prefixes only. Ties keep the earlier angle. No recursion.
  run_pre <- function() {
    t0 <- time5(); log <- audit13(); start <- count$n
    angles <- c(45,135,-45)
    tab <- data.frame(angle=angles,F=NA_real_,gem_E=0L,cpu=NA_real_,early=FALSE)
    early <- NULL
    winner <- NULL; high <- -Inf; j <- NA_integer_
    for(h in seq_along(angles)) {
      k0 <- count$n; t1 <- time5()
      d <- attempt13(log,"ordinary11",{
        pp <- fit(init=cold(angles[h]),prefix=TRUE)
        if(!is.null(pp$params)) {
          ep <- endpoint(pp)
          need13(ep$eligible && ep$iterations<=11L,"ineligible early result")
          list(p=ep$p,F=ep$F,end=ep)
        } else {
          need13(length(pp$hist)==11L && count$n-k0==11L,"incomplete prefix")
          list(p=pp$O,F=score13(score,pp$O),end=NULL)
        }
      },h,angles[h]*pi/180)
      tab$gem_E[h] <- count$n-k0
      tab$cpu[h] <- time5()-t1
      if(is.null(d))next
      tab$F[h] <- d$F
      tab$early[h] <- !is.null(d$end)
      if(!is.null(d$end) && (is.null(early) || d$F>early$F))early <- d$end
      if(d$F>high) {winner <- d$p; high <- d$F; j <- h}
    }
    out <- list(prefix=tab,selected=angles[j],selected_E=NA_integer_,
                post=NULL,pre_post=NULL,best=NULL,early=early,continued=NULL)
    done <- function(status) {
      out$status <- status
      out$total_gem_E <- count$n-start
      vals <- c(tab$F,out$post$feasible,out$best$F)
      out$feasible <- if(any(is.finite(vals)))max(vals[is.finite(vals)]) else NA_real_
      out$floor_gap <- if(is.null(out$best))NA_real_ else out$feasible-out$best$F
      out$floor_alert <- isTRUE(out$floor_gap>1e-7)
      out$floor_material <- isTRUE(out$floor_gap>.1)
      total13(out,log,t0)
    }
    if(is.null(winner))return(done("no_valid_prefix"))
    k0 <- count$n
    ep <- early
    if(!tab$early[j]) {
      ext <- attempt13(log,"continuation",resume(winner,11L))
      out$continued <- ext
      if(!is.null(ext) && ext$eligible && (is.null(ep) || ext$F>ep$F))ep <- ext
    }
    out$selected_E <- tab$gem_E[j]+count$n-k0
    out$pre_post <- ep
    if(is.null(ep) || !isTRUE(ep$eligible))return(done("no_eligible_endpoint"))
    out$best <- ep
    done("prepared")
  }
  prepare <- function() {
    need13(purpose=="fixed","GIC grid uses only the two scheduled starts")
    need13(store$occupied("pre") || !store$occupied("post"),"separate import path already used")
    store$once("pre",run_pre,function(a) {
      for(nm in c("pre_post","best","early","continued")) {
        if(!is.null(a[[nm]]))a[[nm]] <- rebind(a[[nm]])
      }
      if(!is.null(a$best))
        need13(isTRUE(a$best$eligible) && identical(key(a$best),key(a$pre_post)) &&
             a$best$phase %in% c("prefix","continuation"),"invalid prepared endpoint")
      a
    })
  }
  three <- function() {
    start <- count$n; t0 <- time5()
    a <- prepare()
    if(!is.null(a$best)) {
      z <- post(a$pre_post)
      need13(!is.null(z$best),"no verified result from post")
      a$post <- z
      a$best <- z$best
      a$status <- z$status
      a$total_gem_E <- a$total_gem_E+z$gem_E
      a$feasible <- max(a$feasible,z$feasible,z$best$F,na.rm=TRUE)
      a$floor_gap <- a$feasible-z$best$F
      a$floor_alert <- a$floor_gap>1e-7
      a$floor_material <- a$floor_gap>.1
      a$all_errors <- a$all_errors+z$all_errors
    }
    a$added_gem_E <- count$n-start
    a$pre_cpu <- a$cpu
    a$cpu <- time5()-t0
    a$endpoint_ok <- isTRUE(a$best$eligible)
    a$exceptions <- a$all_errors
    a$numerical_failures <- sum(vapply(list(a$continued,a$post$restart),
                 function(v)!is.null(v) && !isTRUE(v$eligible),TRUE))
    a$stage_complete <- a$endpoint_ok && !is.null(a$post) &&
       a$status %in% c("replaced","gate_not_passed","restart_no_improvement")
    a
  }
  list(cfg=cfg,spec=spec,posterior=posterior,score=score,search=search,
       fit=fit,endpoint=endpoint,resume=resume,post=post,prefix=prefix,
       compare=compare,prepare=prepare,three=three)
}
