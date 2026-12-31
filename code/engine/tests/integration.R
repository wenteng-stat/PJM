cat("Rcpp integration: deterministic 160-row arrays with tied event times\n")
exercise <- function(ny) {
  d <- make_fixture()
  if(ny==1L)d$dat$surv_data$Y2 <- NULL
  b <- do.call(bind13,d)
  tri <- b$three()
  ep <- tri$pre_post
  p <- tri$post
  check(paste("ny =",ny,"three independent 11-step prefixes"),
        all(tri$prefix$gem_E==11L) && all(is.finite(tri$prefix$F)) &&
        identical(tri$prefix$angle,c(45,135,-45)) &&
        tri$selected==tri$prefix$angle[which.max(tri$prefix$F)])
  check("only winning prefix completed; prefix debit and post cap",
        tri$selected_E==11L+ep$iterations && tri$selected_E<=500L &&
        p$gem_E==p$restart$iterations && p$gem_E<=500L &&
        tri$total_gem_E==22L+tri$selected_E+p$gem_E && timed(tri) && timed(p))
  check("actual restart and numerical endpoint retained",
        ep$eligible && p$trigger && p$restarts==1 && p$best$eligible &&
        p$best$F>ep$F && identical(p$best,p$restart) && !p$floor_alert)
  check("separate GIC eligibility reported",isTRUE(ep$gic_eligible) && isTRUE(p$best$gic_eligible))
  cat(sprintf("ny=%d   prefix F=(%s)   start=%g   selected E=%d   post E=%d   all GEM E=%d\n",
      ny,paste(sprintf("%.6f",tri$prefix$F),collapse=", "),tri$selected,
      tri$selected_E,p$gem_E,tri$total_gem_E))
  cat(sprintf("numeric F: old=%.9f   trial=%.9f   new=%.9f   gate=0.1\n",
              p$F_old,p$F_trial,p$F_new))
  cat(sprintf("inclusive CPU: total=%.3f   post=%.3f   scan=%.3f   failed calls=%d\n",
              tri$cpu,p$cpu,p$scan$cpu,tri$all_errors))
  if(ny==1L)return(invisible(NULL))
  # Re-evaluate every finite trial, comparing with the archived R12 formulas.
  rec <- list(dat=d$dat,p=ep$p)
  old <- b$posterior(ep$p); sc <- p$scan
  legacy <- list2env(c(b$cfg,list(grid=event_grid)),parent=globalenv())
  sys.source("tests/r12_trial.R",envir=legacy)
  orig <- legacy$scan6(1L,rec,"basic",old)
  keep <- sc$grids$valid
  check("R12 valid mask and selected candidate match",
        identical(keep,is.finite(orig$grids$gain)) && sc$row$idx==orig$row$idx)
  tab <- c("lb","gain","KL")
  dev <- max(abs(sc$grids[keep,tab]-orig$grids[keep,tab]))
  check("R12 delta Q, delta F and KL agreement",is.finite(dev) && dev<1e-6)
  problem <- mk5(rec,"basic",old,b$cfg)
  direct <- vapply(which(keep),function(j) {
    sol <- problem$one(sc$grids$angle[j]*pi/180)
    state <- problem$eval(sol,TRUE)$p
    b$score(state)-ep$F-sc$grids$gain[j]
  },0.)
  check("all valid trial gains vs observed_loglik_joint_cpp",max(abs(direct))<1e-6)
  cat(sprintf("nValid=%d/38   max |new-old|=%.3g   max |direct-cached|=%.3g\n",
              sum(keep),dev,max(abs(direct))))
  # Instrument the actual first E call. A trial must replace all its fields,
  # not just its angle; no old posterior can enter the continued GEM fit.
  Eenv <- environment(environment(b$fit)$runner)
  saved <- Eenv$estep_joint_cpp
  first <- NULL
  Eenv$estep_joint_cpp <- function(...) {
    if(is.null(first))first <<- list(...)
    saved(...)
  }
  rr <- b$resume(sc$p)
  Eenv$estep_joint_cpp <- saved
  expect <- b$posterior(sc$p)$args
  cols <- c("Mu_mat","D","sigma","lp_static","h0_ev","gamma","gh_nodes")
  check("first resumed GEM E recomputed at complete trial state",
        all(vapply(cols,function(k)max(abs(first[[k]]-expect[[k]]))<1e-10,TRUE)) &&
        abs(rr$F-p$F_new)<1e-8)
  # Inject failures below or within actual scan6. Keep real posterior, solver,
  # observed likelihood and qualified endpoints unless the test says otherwise.
  noC <- function(...) {
    f <- mk5(...); g <- f$one
    f$one <- function(a)if(a==f$theta)fault() else g(a)
    f
  }
  nc <- b$search(ep$p,noC)
  check("bad C recorded by real scanner without losing trial",
        nc$row$valid==sum(keep)-1 && is.null(nc$C) && !is.null(nc$p) &&
        any(!nc$log$ok & nc$log$ix==37,na.rm=TRUE) && timed(nc))
  r <- post7(ep,function(p)nc,b$score,function(p)rr)
  check("real gain above gate accepted even without C",r$trigger && identical(r$best,rr))
  cat(sprintf("fault example: ix=37   status=%s   reason=%s   scan CPU=%.3f\n",
              r$status,nc$log$reason[which(nc$log$ix==37)][1],nc$cpu))
  none <- b$search(ep$p,function(...)mk5(...,solver=fault))
  hold <- function(z)identical(z$best,ep) && timed(z)
  check("every solve fails, no replacement",
        none$status=="no_valid_trial" && none$errors>=37 &&
        hold(post7(ep,function(p)none,b$score,fault)))
  failrank <- b$cfg
  failrank$B <- function(x) b$cfg$B(rep(0,length(x)))
  rankcheck <- scan6(1L,rec,"basic",old,failrank)
  check("rank collapse without Newton call; C not required for reference",
        rankcheck$status=="no_valid_trial" &&
        sum(grepl("rank deficient",rankcheck$log$reason))==37)
  extreme <- old; extreme$y$posterior_nodes[2,1,1] <- 1e305
  extreme$lp[1] <- 1e306
  overflow <- scan6(1L,rec,"basic",extreme,b$cfg)
  check("extreme incumbent exponent returns a logged scan failure",
        overflow$status=="scan_error" && timed(overflow) && overflow$errors>0)
  contam <- function(...) {
    j <- 0L
    solver <- function(...) {
      z <- solveBlock5(...)
      j <<- j+1L
      if(j==1L)z$h[1] <- NaN
      if(j==2L)z$par[1] <- Inf
      if(j==3L)z$gmax <- .009
      z
    }
    mk5(...,solver=solver)
  }
  withBad <- b$search(ep$p,contam)
  check("nonfinite jump, coefficient, excessive gradient isolated",
        withBad$row$valid==sum(keep)-3L && withBad$errors>=3)
  shifted <- ep$p; shifted$h0 <- 1.2*shifted$h0
  nonprof <- b$search(shifted)
  check("nonprofiled reference jumps give correct delta F",
        abs(b$score(nonprof$p)-b$score(shifted)-nonprof$row$gain)<1e-7)
  pre <- b$prefix(45)
  cmp <- b$compare(pre,fault)
  check("actual 11th E prefix, optional glue failure isolated",
        cmp$status=="B" && cmp$errors==1 && cmp$F["B"]>max(cmp$F[1:3])+1e-4)
  pre$O$beta[1] <- NaN
  check("invalid ordinary state, valid B remains usable",b$compare(pre)$status=="B")
  check("invalid C and invalid O keep A",
        prefix7(pre$A,function()pre$O,function(p)b$search(p,noC),b$score)$status=="A")
  check("exception during posterior/scan retains endpoint",hold(post7(ep,fault,b$score,b$resume)))
  rerun <- function(z)post7(ep,function(p)sc,b$score,function(p)z)
  failed <- rr; failed$eligible <- FALSE
  check("restart error, disqualification and tie retain incumbent",
        hold(post7(ep,function(p)sc,b$score,fault)) && hold(rerun(failed)) && hold(rerun(ep)))
  # Use a distinct, lower-scoring, legitimately qualified numerical endpoint.
  z0 <- b$endpoint(b$fit(list(proj_surv=c(1,1)/sqrt(2))))
  check("qualified but lower actual F cannot replace incumbent",
        z0$eligible && z0$F<ep$F && hold(rerun(z0)))
  noIC <- rr$fit; noIC$GIC <- NULL; noIC$observed_information_result <- NULL
  icFail <- b$endpoint(noIC)
  selected <- rerun(icFail)$best
  check("top numeric F survives unavailable GIC; no second-place substitution",
        selected$eligible && !selected$gic_eligible && selected$F>ep$F)
  check("incompatible binding rejected",hold(rerun(do.call(bind13,d)$endpoint(rr$fit))))
  wrong <- b$search(ep$p,function(...)stop("cannot initialize scanner"))
  check("scanner setup failure timed",wrong$status=="scan_error" &&
        wrong$errors==1 && timed(wrong) && hold(post7(ep,function(p)wrong,b$score,fault)))
  invisible(NULL)
}
exercise(2L)
exercise(1L)

# Separate stress test of ordinary early stopping; loose tolerance only here.
short <- make_fixture()
short$ctl$min_iter_stop <- 10L
short$ctl$tolerance_est <- .1
early <- do.call(bind13,short)$three()
check("early endpoint retained before post; no redundant continuation",
      all(early$prefix$early) && all(early$prefix$gem_E==10L) &&
      is.null(early$continued) && identical(early$early,early$pre_post) &&
      early$pre_post$F==max(early$prefix$F) && early$best$F>=early$pre_post$F)
