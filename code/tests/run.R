# Quick public-interface tests. No files beyond the distribution are read.
source("pjm.R")
source("engine/tests/fixture.R")
source("tests/derivatives.R")
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
set.seed(111L)
saved <- .Random.seed
a <- pjm$simulate(1)
b <- pjm$simulate(1,"sumdiff")
stopifnot(identical(saved,.Random.seed), identical(a$truth,b$truth),
          identical(a$data$full_data,b$data$full_data),nrow(a$data$surv_data)==245,
          sum(a$data$surv_data$event)==205,nrow(a$data$full_data)==969,
          max(abs((b$profiles$W16-b$profiles$W17)/sqrt(2)-a$profiles$W3))<1e-12)
reject(pjm$simulate(0))
reject(pjm$control(knots=c(1,0)))
d <- make_fixture()
e <- d$dat$surv_data
m <- d$dat$full_data
reject(pjm$data(rbind(e,e[1,]),m))
reject(pjm$data(e,subset(m,id!=15)))
reject(pjm$data(e,transform(m,Y=Inf)))
reject(pjm$data(e,transform(m,time=time+100)))
reject(pjm$data(transform(e,event=0),m))
reject(pjm$fit(a$data,1:2,1:3,strategy="P1"))
reject(pjm$fit(a$data,1:2,1:2,link="value",strategy="S1"))
reject(pjm$fit(a$data,1:2,c(1,1)))
reject(pjm$screen(a$data,grid=data.frame(lambda_L=-1,lambda_S=2)))
cat("PASS  data validation, RNG isolation and scope restrictions\n")

e$id <- paste0("s",e$id)
m$id <- paste0("s",m$id)
dd <- pjm$data(e,m[nrow(m):1,])
cc <- pjm$control(c(-.8,-.5,-.23,.15,.44,.75),c(-1.7,1.7),.1,9,.001)
f <- pjm$fit(dd,d$L,d$S,cc)
stopifnot(f$status=="replaced",f$gem_E==45L,f$gic_eligible,
  abs(f$F+938.639047110336)<1e-6, f$F>f$diagnostics$F_before,
  all(f$prefix$gem_E==11L), !any(vapply(f$params,is.function,TRUE)),
  max(abs(with(subset(f$scan,valid),gain-lb-KL)))<1e-7)
cat("PASS  tied times, early path accounting, restart, GIC and gain identity\n")
new <- head(e,3)
est <- pjm$effects(f,new,4,5)
est2 <- pjm$effects(f,transform(new,X=1-X,surv_time=77,event=0),2,5)
stopifnot(identical(est,est2),max(abs(est$H-est$static-est$trajectory))<1e-12,
          max(abs(est$D-(est$R1-est$R0)))<1e-12,
          max(abs(est$H[1]+.5303904))<1e-6)
reject(pjm$effects(f,new[-which(names(new)=="W3")],4,5))
reject(pjm$effects(f,new,4,100))
reject(pjm$effects(f,new,4,5,d_margin=-1))
# A right-continuous jump changes survival at its instant, but not area through it.
jump <- function(h) environment(pjm$effects)$pjm_areas(
  c(1,2),c(log(2),log(2)),0,0,matrix(0,1,2),1,h)
stopifnot(max(abs(jump(1)-c(1,.5)))<1e-12,max(abs(jump(2)-c(1.5,.25)))<1e-12)
cat("PASS  baseline-only prediction, step integration and hazard sign\n")
check_derivatives(f,new,4,5)
seed <- .Random.seed
replicated <- new[c(1,1),]
ci <- pjm$intervals(f,replicated,4,5,method="gaussian",draws=3000)
bon <- pjm$intervals(f,replicated,4,5,method="bonferroni")
stopifnot(identical(.Random.seed,seed), ci$critical>1.9,ci$critical<bon$critical,
          ci$D$se[1]==ci$D$se[2],all(!ci$D$inner1 | ci$D$outer1))
cat("PASS  joint intervals for duplicate profiles and subgroup bounds\n")
if ("--extended" %in% commandArgs(TRUE)) {
  for (link in list("value",c("value","slope"),"slope")) {
    S <- if (identical(link,"slope")) 1L else a$S
    alt <- pjm$fit(a$data,a$L,S,link=link)
    stopifnot(alt$strategy=="S0",is.finite(alt$GIC))
    check_derivatives(alt,head(a$profiles,3),11,12)
  }
  source("examples/selection.R",local=TRUE)
  stopifnot(all(path$grid$eligible),nrow(result$grid)==4L,result$complete,
            abs(result$best$GIC-4675.27896)<1e-4,
            all(result$fit$ctl$penalty_proj_long==0,result$fit$ctl$penalty_proj_surv==0))
  reject(pjm$select(pjm$simulate(2L)$data,path))
  reject(pjm$select(s$data,path,list(pjm$control(),pjm$control(nodes=9))))
  wrong <- path
  wrong$supports$delta[1] <- 100
  reject(pjm$select(s$data,wrong))
  cat("PASS  PS-BIC, refits, selection integrity and common precision\n")
}

