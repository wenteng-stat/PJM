# Regression checks derived from the R13 independent fault probes.
# No patient data and no simulation drivers.
options(rcpp.cache.dir=Sys.getenv("R13_CACHE",tempdir()),digits=12)
source("load.R"); source("tests/fixture.R")
d <- make_fixture(); b <- do.call(bind13,d); env <- environment(b$three)
z <- b$three(); ep <- z$pre_post; sc <- z$post$scan
assert <- function(tag,...) {
  if(!all(vapply(list(...),isTRUE,TRUE)))stop(tag)
  cat("PASS",tag,"\n")
}
reject <- function(m) is.null(m$best) && m$added_gem_E==0L
assert("BASE qualified unchanged",ep$eligible,ep$gic_eligible,z$endpoint_ok,z$stage_complete,
       z$total_gem_E==45L,abs(z$best$F+938.639047110336)<1e-6,reject(b$post(sc$p)))
x <- d;x$ctl$rho_lambda <- 1; other <- do.call(bind13,x)
assert("FOREIGN current F=-978.104, no imported best",
       abs(other$score(z$best$p)+978.104433500738)<1e-6,
       reject(other$post(ep)),reject(other$post(z$post)),!other$endpoint(ep$fit)$eligible,
       reject(do.call(bind13,d)$post(z$post)))
before <- env$count$n; saved <- env$search; scans <- 0L
env$search <- function(...) {scans <<- scans+1L;saved(...)}
a <- b$post(ep); r <- b$post(z$best); dup <- b$three()
assert("DUP_PRE DUP_BEST valid report, no second scan or E",a$cache_hit,r$cache_hit,
       !a$new_scan,!r$new_scan,dup$added_gem_E==0L,identical(b$post(z$post),z$post),
       env$count$n==before,scans==0L)
env$search <- saved
bad <- z$post; bad$status <- "gate_not_passed"
assert("changed completion status",reject(b$post(bad)))
bad <- z$post;bad$best$F <- bad$best$F+1
assert("changed completion score",reject(b$post(bad)))
bad <- ep;bad$F <- bad$F+1
assert("WRONG_F",reject(b$post(bad)),
      is.null(post7(bad,b$search,b$score,b$resume)$best))
bad <- ep;bad$p <- sc$p; bad$F <- b$score(sc$p)
assert("TRIAL_WRAPPER",reject(b$post(bad)),is.null(post7(bad,b$search,b$score,b$resume)$best))
assert("unverified continuation debit",inherits(try(b$resume(sc$p,11L),silent=TRUE),"try-error"))
assert("cached receipt can be read again",identical(b$post(a),a))
bad <- ep$fit; bad$observed_information_result <- NA_real_
v <- b$endpoint(bad)
assert("non-list information does not discard F",v$eligible,!v$gic_eligible)
bad <- ep$fit;bad$params <- sc$p
bad$final_observed_loglik <- b$score(sc$p)+.5*d$ctl$rho_lambda*sum(sc$p$lambda_coef*
                   (b$cfg$Omega%*%sc$p$lambda_coef))
assert("STALE_HISTORY_TRIAL",!b$endpoint(bad)$eligible)
bad <- ep$fit; bad$proof13 <- NULL
assert("unbound legacy fit",!b$endpoint(bad)$eligible)
bad <- ep$fit;bad$pg_history <- NULL
assert("MISSING_PG",!b$endpoint(bad)$eligible)
bad <- ep$fit;bad$hist_est_change <- NULL
assert("MISSING_CHANGES",!b$endpoint(bad)$eligible)
bad <- ep$fit;bad$pg_history[4,3] <- -.001
bad <- stamp13(bad,b$spec$scope,"continuation",11L,4L)
assert("negative residual",!b$endpoint(bad)$eligible)
bad <- ep$fit;bad$hist_est_change[4] <- 1
bad <- stamp13(bad,b$spec$scope,"continuation",11L,4L)
assert("last change above tolerance",!b$endpoint(bad)$eligible)
loose <- d;loose$ctl$tolerance_est <- .1;loose$ctl$min_iter_stop <- 10L
early <- do.call(bind13,loose)$three()
strict <- d;strict$ctl$tolerance_est <- 1e-4; bs <- do.call(bind13,strict)
assert("LOOSE_TO_STRICT",early$pre_post$eligible,!bs$endpoint(early$pre_post$fit)$eligible,
       tail(early$pre_post$fit$hist_est_change,1)>strict$ctl$tolerance_est)
o <- ep$fit$observed_information_result; A <- o$Io_data; j <- o$spline_index
A[j,j] <- A[j,j]+d$ctl$rho_lambda*o$Omega
U <- scale(o$scores,center=TRUE,scale=FALSE)
tr <- sum(diag(solve(A,crossprod(U))))
assert("TRACE_RECALC centered 160 x 88",all(dim(U)==c(160,88)),
     abs(tr-ep$fit$information_criteria_result$trace)<1e-7,
     abs(2*(tr-ep$fit$final_observed_loglik)-ep$fit$GIC)<1e-7)
for(i in 1:6) {
  bad <- ep$fit
  if(i==1)bad$observed_information_result$scores <- matrix(NA_real_,160,1)
  if(i==2)bad$observed_information_result$scores[1,4] <- NaN
  if(i==3)bad$observed_information_result$full_parameter_names[2] <- "x"
  if(i==4)bad$observed_information_result$Io_data[2,2] <- A[2,2]+1
  if(i==5)bad$information_criteria_result$trace <- tr+1
  if(i==6)bad$refit_score$GIC <- bad$GIC-1
  for(j in 1:2) {
    if(j==2)bad$proof13$ic_key <- ic_key13(bad,bad$proof13$key)
    v <- b$endpoint(bad)
    stopifnot(v$eligible,!v$gic_eligible,v$F==ep$F)
  }
}
assert("CORRUPT_GIC invalid product, F retained",TRUE)
late <- d;late$ctl$min_iter_stop <- 25L;bl <- do.call(bind13,late)
l <- bl$three();full <- bl$endpoint(bl$fit(init=environment(bl$fit)$cold(l$selected)))
assert("MIN_25 segmented and continuous",l$selected_E==25L,l$pre_post$total_iterations==25L,
      l$pre_post$eligible,full$iterations==25L,full$eligible,abs(l$pre_post$F-full$F)<1e-7)
short <- d;short$ctl$max_iter <- 12L;short$ctl$tolerance_est <- 1e-12
a <- do.call(bind13,short)$three()
assert("CAP 34 E charged, no endpoint despite zero exceptions",
       a$status=="no_eligible_endpoint",!a$stage_complete,!a$endpoint_ok,
       a$exceptions==0L,a$numerical_failures==1L,a$total_gem_E==34L)
g <- do.call(bind13,c(d,list(purpose="gic_grid")))
assert("GIC grid cannot start a post",reject(g$post(ep)),
       inherits(try(g$three(),silent=TRUE),"try-error"),environment(g$three)$count$n==0L)
for(fail in c("search","resume")) {
  bb <- do.call(bind13,d);p <- bb$prepare(); ee <- environment(bb$three)
  ee[[fail]] <- function(...)stop("test failure")
  y <- bb$three()
  assert(paste("verified incumbent survives failed",fail),y$endpoint_ok,!y$stage_complete,
         y$best$F==p$pre_post$F,bb$three()$added_gem_E==0L)
}
