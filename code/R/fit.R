# Fixed supports. A single call to branch() returns the ordinary endpoint and,
# if requested, the result of one guarded search from that very endpoint.
penalized <- function(f, l1=0, s1=0) {
  p <- f$params
  f$final_observed_loglik - .5*f$control$rho_lambda*
    sum(p$lambda_coef*(f$penalty_matrix%*%p$lambda_coef)) -
    l1*sum(abs(p$proj_long)) - s1*sum(abs(p$proj_surv))
}
compact <- function(f,F,gic_ok,strategy,E,prefix=NULL,angle=NA_real_,post=NULL) {
  # Avoid serializing the training frames, per-subject scores or R closures.
  p <- data_params13(f$params)
  pg <- tail(f$pg_history,1L)
  result <- list(strategy=strategy,link=f$association$link, L=f$factors_long,S=f$factors_surv,
    clinical=ynames(f$surv_data), params=p, ctl=f$control,
    vcov=f$variance_result$full_cov,
    n=nrow(f$surv_data), followup=max(f$surv_data$surv_time),
    F=as.numeric(F), logLik=f$final_observed_loglik,
    GIC=if (isTRUE(gic_ok)) f$GIC else NA_real_,
    gic_eligible=isTRUE(gic_ok), postfit_errors=f$postfit_errors,
    gem_E=as.integer(E), residual=pg[1,c("residual_L","residual_S")],
    selected_angle=angle, prefix=prefix, status="off", restarted=FALSE,
    scan=NULL, trial=NULL, diagnostics=NULL)
  if (!is.null(post)) {
    result$status <- post$status
    result$restarted <- isTRUE(post$trigger)
    result$scan <- post$scan$grids
    result$trial <- post$scan$row
    result$diagnostics <- list(F_before=post$F_old,F_trial=post$F_trial,
        F_restart=post$F_new, added_E=post$gem_E, failures=post$all_errors,
        trial_log=post$scan$log, search_log=post$log)
  }
  structure(result,class="pjm_fit")
}
branch <- function(dat,L,S,ctl,contest,search) {
  build()
  b <- bind13(dat,L,S,ctl)
  start <- if (contest) "P" else "S"
  if (contest) {
    run <- b$prepare()
    prefix <- run$prefix
    angle <- run$selected
    if (is.null(run$best)) {
      failures <- unique(c(run$log$reason,run$continued$reason))
      stop("No eligible endpoint: ",run$status," ",paste(failures,collapse=" "),call.=FALSE)
    }
    ep <- run$best
    E <- run$total_gem_E
  } else {
    # Use the same cold state, early stopping and 11-step accounting as the
    # first path of the competition, even for a single starting direction.
    angle <- 45
    cold <- environment(b$fit)$cold
    first <- b$fit(init=cold(angle),prefix=TRUE)
    early <- !is.null(first$params)
    if (early) {
      ep <- b$endpoint(first)
      prefix_F <- ep$F
    } else {
      prefix_F <- b$score(first$O)
      ep <- b$resume(first$O,11L)
    }
    check(ep$eligible, paste("No eligible single-start endpoint.",ep$reason))
    E <- ep$total_iterations
    prefix <- data.frame(angle=angle,F=prefix_F,gem_E=min(11L,E),early=early)
  }
  keep <- function(z,stage,steps,post=NULL) {
    fit <- compact(z$fit,z$F,z$gic_eligible,paste0(start,stage),steps,
                   prefix[setdiff(names(prefix),"cpu")],angle,post)
    fit$prefix_log <- if (contest) run$log else NULL
    fit$gap <- max(c(prefix$F,post$feasible,z$F),na.rm=TRUE)-z$F
    fit
  }
  before <- keep(ep,0,E)
  if (!search) return(list(before=before))
  z <- b$post(ep)
  check(!is.null(z$best) && isTRUE(z$best$eligible), "No verified result from post-search.")
  if (!z$status %in% c("gate_not_passed","replaced","restart_no_improvement"))
    warning("Search incomplete. Returning verified incumbent (",z$status,").",call.=FALSE)
  list(before=before,after=keep(z$best,1,E+z$gem_E,z))
}

# A single generic GEM run for other support sizes, other associations, and
# selection. No competition or directional search in the screening/GIC grid.
ordinary <- function(dat,L,S,ctl,link,init=NULL,mode="REFIT") {
  assoc <- link_spec(link)
  load_joint_cpp()
  run <- fit_joint_model
  if (identical(link,"slope")) {
    compile_one(file.path(eng,"kernel","slope.cpp"))
    environment(run) <- list2env(list(estep_joint_cpp=slopeE,association_q_cpp=slopeA),
                                parent=environment(run))
  }
  if (is.null(init)) {
    # Same non-directional cold values for all support sizes.
    init <- list(proj_long=rep(1,length(L)),proj_surv=rep(1,length(S)),
      tau0=c(0,0),tau1=c(0,0),eta=.1,
      gamma=setNames(ifelse(link=="slope",.5,.1),link),
      lambda=function(w) -1.8*plogis((4/3)*as.numeric(w)))
  }
  f <- run(dat$full_data,dat$surv_data,"kernel/joint.cpp",mode,L,S,ctl,init,
           c_fun_default,assoc,verbose=FALSE,allow_partial=TRUE)
  p <- f$params
  check(f$converged,"GEM reached the iteration limit.")
  r <- tail(f$pg_history,1)[1,c("residual_L","residual_S")]
  check(all(is.finite(r)) && all(r<c(.001,.02)), "Final projection residual too large.")
  check(all(is.finite(unlist(data_params13(p)))) && p$sigma>0 && all(p$h0>0) &&
        is.finite(f$final_observed_loglik) && abs(sum(p$proj_long^2)-1)<1e-8 &&
        abs(sum(p$proj_surv^2)-1)<1e-8, "Invalid fitted state.")
  chol(p$D)
  e <- dat$surv_data
  v <- drop(as.matrix(e[e$X==1,wn(S),drop=FALSE])%*%p$proj_surv)
  check(qr(bspline_basis_matrix(v,knots_for(ctl)))$rank==ctl$K_lambda,
        "Treated spline design is rank deficient.")
  value <- penalized(f,ctl$penalty_proj_long,ctl$penalty_proj_surv)
  check(scalar(value),"Non-finite objective.")
  # Separately recompute the GIC using the full, centered score matrix.
  ok <- mode=="REFIT" && scalar(f$GIC) && isTRUE(tryCatch({
    o <- f$observed_information_result
    A <- o$Io_data
    j <- o$spline_index
    A[j,j] <- A[j,j,drop=FALSE] + ctl$rho_lambda*o$Omega
    tr <- gic_trace(A,o$scores)
    nrow(o$scores)==nrow(e) && abs(f$GIC-2*(tr-f$final_observed_loglik))<1e-7
  },error=function(e) FALSE))
  list(f=f,F=value,gic=ok,E=length(f$hist_est_change))
}
fit <- function(data,L,S,ctl=control(),link="slope",strategy="auto") {
  d <- validated(data)
  validate_control(ctl)
  link_spec(link)
  sets <- resolve(d$surv_data,L,S)
  L <- sets$L
  S <- sets$S
  check(is.character(strategy) && length(strategy)==1L &&
          strategy %in% c("auto","S0","S1","P0","P1"),
        "Unknown strategy. Use auto, S0, S1, P0 or P1.")
  supported <- identical(link,"slope") && length(S)==2L
  if (strategy=="auto") strategy <- if (supported) "P1" else "S0"
  if (!supported) {
    check(strategy=="S0","P0, P1 and S1 require slope and exactly two survival columns.")
    z <- ordinary(d,L,S,ctl,link)
    return(compact(z$f,z$F,z$gic,"S0",z$E))
  }
  search <- endsWith(strategy,"1")
  result <- branch(d,L,S,ctl,startsWith(strategy,"P"),search)
  if (search) result$after else result$before
}

