# Deterministic arithmetic fixture only. No RNG, records, bootstrap or file inputs.
make_fixture <- function() {
  i <- 1:160
  e <- data.frame(id=i, X=i%%2, W1=sin(.74*i), W2=cos(.81*i),
                  W3=sin(.63*i), W4=cos(1.43*i), Y1=sin(2.1*i), Y2=cos(.21*i),
                  event=as.integer(i%%7>0), surv_time=4+((i*37)%%41)/10)
  e$surv_time <- round(e$surv_time+1.5*sin(5*e$W4)*e$X,1)
  j <- rep(i,each=4)
  t <- rep(c(0,.55,1.2,2.2),length(i))
  m <- .3*e$W1 - .4*e$X + .4*e$W2*e$X + .7*sin(1.13*i)
  s <- .2*e$Y1 + .6*e$X*e$W1 + .4*cos(2.41*i)
  d <- data.frame(id=j,time=t,Y=m[j]+s[j]*t+.22*cos(2.89*j+3.2*t)+.27*sin(1.74*j+2*t))
  list(dat=list(surv_data=e,full_data=d), L=1:2, S=3:4,
       ctl=list(max_iter=500L, tolerance_est=.001, K_lambda=10L, rho_lambda=.1,
                n_nodes=9L, bnd=c(-1.7,1.7), knot_spec='specified',
                specified_interior_knots=c(-.8,-.5,-.23,.15,.44,.75)))
}
