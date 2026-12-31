# The slope experiment in Section 5.6. Generate a training sample and the
# independent baseline panel separately. No observed study data are needed.
draw_features <- function(n) {
  g <- as.data.frame(matrix(runif(15L*n, -sqrt(3), sqrt(3)), nrow=n))
  names(g) <- c("Y1",wn(c(1:12,14:15)))  # original nonconsecutive column IDs
  g
}
os_scores <- function(g) {
  v <- .8*g$W1-.6*g$W3
  list(u=.8*g$W1+.6*g$W2, v=v, f=-.16-.38*v+.10*v^2+.08*pmax(abs(v)-.5,0)^3)
}
# Conditional exponential survival allows analytic integration over time.
# Integrating the single Gaussian log-risk offset is an independent check
# of the two-dimensional, time-quadrature calculation used in the article.
panel_truth <- function(g) {
  q <- os_scores(g)
  sdlog <- sqrt(.4^2*.49 + 3.9^2*.0144 - 2*.4*3.9*.0168)
  gh <- statmod::gauss.quad.prob(45L,"normal")
  arm <- function(x) {
    b0 <- .15*g$Y1-.1*x+(.35+.30*(x-.5))*q$u
    b1 <- .035+.01*g$Y1-.01*x+(.035+.06*(x-.5))*q$u
    lp <- log(.1)+.2*g$Y1+.4*q$v+x*q$f+.4*b0+3.9*b1
    rate <- exp(outer(lp,sdlog*gh$nodes,"+"))
    drop((-expm1(-12*rate)/rate)%*%gh$weights)
  }
  a <- arm(0)
  b <- arm(1)
  data.frame(H=q$f-.079+.354*q$u,R0=a,R1=b,D=b-a)
}
recode <- function(g) {
  g$W16 <- (g$W1+g$W3)/sqrt(2)
  g$W17 <- (g$W1-g$W3)/sqrt(2)
  g
}
simulate_os <- function(id=603L, coding=c("original","sumdiff")) {
  coding <- match.arg(coding)
  check(count_in(id,1,1000),"Training ID must be an integer in 1:1000.")
  # Preserve the caller's RNG settings and position, even after an error.
  seed <- get0(".Random.seed",.GlobalEnv,inherits=FALSE)
  kind <- RNGkind()
  on.exit({
    do.call(RNGkind,as.list(kind))
    if (is.null(seed)) {
      if (exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)
    } else assign(".Random.seed",seed,envir=.GlobalEnv)
  })
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  set.seed(311226014L)
  state <- get(".Random.seed",.GlobalEnv)
  for (j in seq_len(1000L)) {
    if (j==id) training <- state
    state <- parallel::nextRNGStream(state)
  }
  assign(".Random.seed",training,envir=.GlobalEnv)
  # Reproduce the full 500-row draw order before taking the 245-row sample.
  n <- 500L
  g <- draw_features(n)
  x <- rbinom(n,1L,.5)
  z <- matrix(rnorm(n*2L),nrow=n)
  expo <- rexp(n)
  cen <- rexp(n,rate=.006)
  err <- matrix(rnorm(n*9L,sd=.45),nrow=n)
  i <- seq_len(245L)
  g <- g[i,]
  x <- x[i]
  q <- os_scores(g)
  R <- chol(matrix(c(.49,-.0168,-.0168,.0144),2L))
  b0 <- .15*g$Y1-.1*x+(.35+.30*(x-.5))*q$u+z[i,1]*R[1,1]
  b1 <- .035+.01*g$Y1-.01*x+(.035+.06*(x-.5))*q$u+z[i,1]*R[1,2]+z[i,2]*R[2,2]
  slope <- (.4*b0+3.9*b1)/5.9
  death <- expo[i]*exp(-(log(.1)+.2*g$Y1+.4*q$v+x*q$f+5.9*slope))
  end <- pmin(death,cen[i],24)
  visit <- c(0,2,4,6,9,12,15,18,24)
  ij <- which(t(outer(end,visit,">=")),arr.ind=TRUE)
  j <- ij[,2]
  v <- ij[,1]
  measurements <- data.frame(id=as.integer(j),time=visit[v],
                             Y=b0[j]+visit[v]*slope[j]+err[cbind(j,v)])
  subjects <- data.frame(id=i,X=x,surv_time=end,event=as.integer(death<=end),g)
  assign(".Random.seed",state,envir=.GlobalEnv)  # independent stream 1001
  test <- draw_features(2048L)
  if (coding=="sumdiff") {
    subjects <- recode(subjects)
    test <- recode(test)
  }
  list(id=as.integer(id),coding=coding,data=prepare_data(subjects,measurements),
       L=1:2,S=if (coding=="sumdiff") 16:17 else c(1L,3L),
       profiles=test,truth=panel_truth(test))
}
