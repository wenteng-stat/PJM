time5=function()unname(sum(proc.time()[1:2]))
mk5=function(rec,mode,old){
 p=rec$p;e=rec$dat$surv_data;long=rec$dat$full_data;n=nrow(e);tt=grid(e)
 d=as.numeric(tt$counts);G=features(e,S);X=e$X;Y=covar(e);ev=as.numeric(e$event)
 o=order(-e$surv_time);at=as.integer(colSums(outer(e$surv_time,tt$times,">="))-1)
 last=findInterval(e$surv_time,tt$times)
 E=old$y;b=E$posterior_nodes[2,,];logpi=E$posterior_log_weights;pi0=exp(logpi)
 a0=as.numeric(p$gamma);mu0=old$args$Mu_mat
 lp0=old$lp;haz0=a0*b+rep(lp0,each=nrow(b))
 inc0=exp(haz0)*rep(c(0,cumsum(p$h0))[last+1L],each=nrow(b))
 offset=log(colSums(pi0*exp(a0*b)))
 theta=atan2(p$proj_surv[2],p$proj_surv[1])
 main0=c(p$lambda_coef,p$eta,p$beta)
 pg=matrix(0,13,13);pg[1:10,1:10]=ctl$rho_lambda*Omega
 gamma=mode=="gamma";means=mode=="means"
 if(means){
  lm=drop(features(e,L)%*%p$proj_long);Z=cbind(1,X,X*lm,lm,Y);m=ncol(Z)
  cc=rbind(p$mu,p$tau0,p$tau1,p$phi,p$rho)
  stopifnot(max(abs(mu0-Z%*%cc))<1e-8)
  V=matrix(0,n,2*m);g0=rep(0,2*m);P0=matrix(0,2*m,2*m)
  for(i in seq_len(n)){
   ind=which(long$id==i);C=cbind(1,long$time[ind]);ell=length(ind)
   r=long$Y[ind]-drop(C%*%mu0[i,])
   Q=crossprod(C,solve(C%*%p$D%*%t(C)+diag(p$sigma^2+1.e-10,ell),cbind(C,r)))
   H=Q[,1:2];U=diag(2)-p$D%*%H;J=kronecker(diag(2),t(Z[i,]))
   V[i,]=a0*drop(U[2,]%*%J)
   P0=P0+crossprod(J,H%*%J);g0=g0+drop(crossprod(J,Q[,3]))
  }
 }
 ord=if(means)2*m else as.integer(gamma)
 P=matrix(0,13+ord,13+ord);P[1:13,1:13]=pg
 if(means)P[13+(1:ord),13+(1:ord)]=P0
 pin=if(gamma)rep(0,n)else offset
 opp=pi0[,o];bb=b[,o];tq=if(gamma)sum(ev*colSums(pi0*b))else NULL
 qold=c(main0,if(gamma)a0 else if(means)rep(0,ord))
 one=function(angle,ref=FALSE){
  a=c(cos(angle),sin(angle));w=drop(G%*%a);B0=B(w)
  if(qr(B0[X==1,,drop=FALSE])$rank<10L)return(list(val=-Inf))
  MM=cbind(X*B0,w,Y);M=if(means)cbind(MM,V)else if(gamma)cbind(MM,0)else MM
  g=c(crossprod(MM,ev),if(means)(g0+drop(crossprod(V,ev)))else tq)
  f=solveBlock5(M[o,,drop=FALSE],pin[o],bb,opp,at,d,P,g,if(ref)qold else c(rep(0,13),tail(qold,ord)),gamma,if(ref)0L else 35L)
  if(!ref && f$gmax>1e-4)return(list(val=-Inf))
  f$angle=angle;f$lp=drop(MM%*%f$par[1:13]);f
 }
 base=one(theta,TRUE);r=drop(p$h0/base$h);ref=base$val-sum(d*(r-1-log(r)))
 evaluate=function(f,qa=FALSE){
  if(!is.finite(f$val))return(c(lb=-Inf,gain=-Inf,KL=NA,score=NA))
  x=drop(f$par);bh=if(gamma)x[14] else a0
  delta=if(means)drop(V%*%x[-(1:13)]) else rep(0,n)
  haz=bh*b+rep(f$lp+delta,each=nrow(b))
  inc=exp(haz)*rep(c(0,cumsum(f$h))[last+1L],each=nrow(b))
  lr=(haz-haz0)*rep(ev,each=nrow(b))+inc0-inc
  lp=logpi+lr;mxx=apply(lp,2,max)
  lh=sum(mxx+log(colSums(exp(lp-rep(mxx,each=nrow(b))))))
  jy=if(means)sum(g0*x[-(1:13)])-.5*sum(x[-(1:13)]*(P0%*%x[-(1:13)]))else 0
  deltaP=.5*(sum(x*(P%*%x))-sum(qold*(P%*%qold)))-if(means).5*sum(x[-(1:13)]*(P0%*%x[-(1:13)]))else 0
  gain=lh+sum(d*log(f$h/p$h0))+jy-deltaP;kl=lh-sum(lr*pi0);gainq=f$val-ref
  stopifnot(abs(gain-gainq-kl)<1e-7)
  if(!qa)return(c(lb=gainq,gain=gain,KL=kl,score=f$gmax))
  pp=p;pp$proj_surv=c(cos(f$angle),sin(f$angle));pp$lambda_coef=x[1:10];pp$lambda=spline_function(pp$lambda_coef,ctl$bnd,ctl$specified_interior_knots);pp$lambda_grad=spline_function(pp$lambda_coef,ctl$bnd,ctl$specified_interior_knots,1L)
  pp$gamma[1]=bh;pp$eta=x[11];pp$beta=x[12:13];pp$h0=f$h
  if(means){
   C=cc+matrix(x[-(1:13)],m,2)
   pp$mu=C[1,];pp$tau0=C[2,];pp$tau1=C[3,];pp$phi=C[4,];pp$rho=C[5:6,]
  }
  list(p=pp)
 }
 list(one=one,eval=evaluate,theta=theta)
}
scan6=function(i,rec,mode,old){
 t0=time5();f=mk5(rec,mode,old);dt=pi/18;ang=c((0:35)*dt,f$theta)
 z=lapply(ang,f$one);scores=vapply(z,function(h)h$val,0.)
 k=which.max(scores[1:36]);a=ang[k]
 top=optimize(function(t){s=f$one(t)$val;if(is.finite(s))s else -1e90},c(a-dt,a+dt),maximum=TRUE,tol=1e-5)
 z=c(z,list(f$one(top$maximum)));t1=time5()
 q=do.call(rbind,lapply(z,f$eval))
 leader=which.max(q[,'lb']); idx=which.max(q[,'gain']);t2=time5()
 r=f$eval(z[[idx]],TRUE)
 a0=f$theta*180/pi; aa=c(ang,top$maximum)*180/pi
 row=data.frame(i,leader,idx,valid=sum(is.finite(q[,'lb'])),score=max(q[,'score'],na.rm=T),
   lower=q[leader,'lb'],pilot=q[leader,'gain'],gain=q[idx,'gain'],lb=q[idx,'lb'],kl=q[idx,'KL'],
   initial=a0,selected=aa[idx],init_lb=q[37,'lb'],init_gain=q[37,'gain'],
   scan=t1-t0,rerank=t2-t1,accept=q[idx,'gain']>1e-9,row.names=NULL)
 list(C=f$eval(z[[37]],TRUE)$p,row=row,grids=cbind(i,ix=seq_along(z),angle=aa,as.data.frame(q)),p=r$p)
}
