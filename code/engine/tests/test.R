# Run from engine/, with optional --integration. Deterministic and data-free.
source("direction.R")
ncheck <- 0L
check <- function(id,ok) {
  if(!isTRUE(ok))stop("FAIL ",id)
  ncheck <<- ncheck+1L
  cat(sprintf("PASS %02d   %s\n",ncheck,id))
}
timed <- function(z)finite13(z$cpu) && z$cpu>=0 && all(is.finite(z$log$cpu) & z$log$cpu>=0)
fault <- function(...)stop("injected test failure")
# Exercise scan6 itself, mocking the lower-level problem only.
fake <- function(keys=c(1,2,37),bad=FALSE) {
  force(keys)
  make <- function(...) {
    calls <- 0L
    one <- function(rad) {
      calls <<- calls+1L
      h <- calls
      if(!h%in%keys) {
        if(h%%2L==0L)return(list(val=NaN))
        fault()
      }
      list(val=if(h==2)-.25 else .1,j=h)
    }
    eval <- function(z,qa=FALSE) {
      j <- z$j
      v <- if(j==2).5 else if(j==37).2 else .15
      if(bad && j==1)return(c(lb=0,gain=NaN,KL=0,score=0))
      if(bad && j==37)return(if(qa)NA else c(lb=.1,gain=.2,KL=.1,score=0))
      if(qa)return(list(p=list(F=v)))
      c(lb=z$val,gain=v,KL=v-z$val,score=0)
    }
    list(one=one,eval=eval,theta=.05)
  }
  scan6(1L,NULL,"basic",NULL,NULL,make)
}
s <- fake()
check("all finite trials reranked, winner has negative delta Q",
      s$row$idx==2 && s$row$leader==1 && s$row$lb<0 && s$row$valid==3)
noc <- fake(1:2)
check("invalid C leaves the post candidate available",is.null(noc$C) && noc$row$idx==2)
single <- fake(2L)
check("single surviving trial",single$row$idx==2 && single$row$valid==1)
cc <- fake(37L)
check("C only, no valid coarse angle to refine",cc$row$idx==37 && is.na(cc$grids$angle[38]))
empty <- fake(integer())
check("empty grid, solver errors and NaNs recorded",
      empty$status=="no_valid_trial" && empty$errors==37 && is.null(empty$p) &&
      all(nzchar(empty$log$reason[!empty$log$ok])) && timed(empty))
bad <- fake(bad=TRUE)
check("nonfinite score and atomic state rejected per trial",bad$row$valid==1 && bad$row$idx==2)
ps <- function(p)p$F
A <- list(F=0)
pre <- function(ss=s,fo=.25,diag=NULL)
  prefix7(A,function()list(F=fo),function(p)ss,ps,diag)
check("invalid C disables prefix competition",pre(noc)$status=="O")
check("all invalid trials keep ordinary",pre(empty)$status=="O")
check("O invalid and C absent keeps A",pre(noc,NaN)$status=="A")
check("O invalid but C and B usable",pre(s,Inf)$status=="B")
check("unused diagnostic throws",pre(diag=fault)$status=="B" && timed(pre(diag=fault)))
check("nonfinite diagnostic isolated",pre(diag=function(...)NaN)$errors==1)
check("bad ordinary and bad scan keep A",prefix7(A,fault,fault,ps)$status=="A")
check("no finite A, no manufactured prefix",is.null(prefix7(list(F=NaN),fault,fault,ps)$p))
end <- function(v,ok=TRUE,sp="same")list(p=list(F=v),eligible=ok,spec=sp,F=v)
old <- end(0)
run <- function(z=end(.7),ss=s,score=ps)post7(old,function(p)ss,score,function(p)z)
kept <- function(z)identical(z$best,old) && timed(z)
check("bad post scan",kept(post7(old,fault,ps,fault)))
check("empty post scan",kept(run(ss=empty)) && !run(ss=empty)$trigger)
check("restart fails",kept(post7(old,function(p)s,ps,fault)))
check("ineligible restart",kept(run(end(1,FALSE))))
check("lower or tied restart",kept(run(end(-.1))) && kept(run(end(0))))
check("nonfinite restart",kept(run(end(Inf))))
check("changed specification",kept(run(end(2,TRUE,"other"))))
check("better than incumbent but below trial; retain and flag",
      run(end(.15))$best$F==.15 && run(end(.15))$floor_alert && run(end(.15))$restart_below_trial)
check("no need for C at post",run(ss=noc)$best$F==.7)
check("genuine restart only, never the trial",run()$best$F==.7 && run()$restarts==1L)
gate <- s; gate$row$gain <- gate$p$F <- .1
check("exact gate does not restart",!run(ss=gate)$trigger && kept(run(ss=gate)))
gate$row$gain <- gate$p$F <- .1000001
check("strictly above gate",run(ss=gate)$trigger)
gate$row$gain <- .2
check("gain disagreement blocks restart",run(ss=gate)$status=="trial_recheck_failed")
check("nonfinite direct score",kept(run(score=function(p)if(p$F>0)NaN else 0)))
check("no qualified incumbent",is.null(post7(end(0,FALSE),fault,ps,fault)$best))
check("stale F detected",post7(old,fault,function(p)1,fault)$status=="incumbent_recheck_failed")
r <- run()
check("bare transition cannot accept unvalidated completed report",is.null(post7(r,fault,fault,fault)$best))
if("--integration"%in%commandArgs(trailingOnly=TRUE)) {
  options(rcpp.cache.dir=Sys.getenv("R13_CACHE",tempdir()))
  source("load.R")
  source("tests/fixture.R")
  source("tests/integration.R")
}
cat(sprintf("%d checks passed\n",ncheck))
