#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace arma;
// Ordered risk counts, largest T first. The last column is reserved for gamma when update=true.
// [[Rcpp::export]]
Rcpp::List solveBlock5(const mat &M,const vec &off, const mat &b,const mat &pi,const uvec &at,const vec &d,
 const mat &P,const vec &g, vec x,bool update=false,int nit=32){
  uword n=M.n_rows, p=M.n_cols, k=p-1;mat R=M;
  vec u(n),v(n),w(n),logR(d.n_elem),gr;
  auto f = [&](const vec& a){
    vec eta=M*a+off;
    if(update){
      for(uword i=0;i<n;i++){
        double y0=0,y1=0,y2=0;
        for(uword j=0;j<b.n_rows;j++){
          double z=b(j,i),y=pi(j,i)*std::exp(a(k)*z);
          y0+=y;y1+=z*y;y2+=z*z*y;
        }
        eta(i)+=std::log(y0);R(i,k)=y1/y0;v(i)=y2/y0-R(i,k)*R(i,k);
      }
    }
    double mx=eta.max();w=exp(eta-mx);vec s=cumsum(w);
    logR=mx+log(s.elem(at));
    return dot(g,a)-.5*dot(a,P*a)-dot(logR,d);
  };
  double val=f(x);int iter=0;
  for(;iter<=nit;iter++){
    if(!std::isfinite(val))Rcpp::stop("invalid block");
    vec s=cumsum(w);vec den=s.elem(at);
    vec a(n,fill::zeros);for(uword j=0;j<at.n_elem;++j)a(at(j))+=d(j)/den(j);
    u=w%reverse(cumsum(reverse(a)));
    gr=g-P*x-R.t()*u;if(max(abs(gr))<3.e-7||iter==nit)break;
    mat W=cumsum(R.each_col()%w,0);mat m=W.rows(at);m.each_col()/=den;
    mat H=P+R.t()*(R.each_col()%u)-m.t()*(m.each_col()%d);
    if(update)H(k,k)+=dot(u,v);
    H.diag()+=1.e-10;vec dx;if(!solve(dx,H,gr,solve_opts::no_approx+solve_opts::likely_sympd))break;
    double dv=dot(gr,dx);if(dv<1.e-14)break;
    double h=1;bool ok=false;
    for(int j=0;j<22;j++,h*=.5){
      double trial=f(x+h*dx);
      if(std::isfinite(trial)&&trial>=val+1.e-4*h*dv-1.e-11){val=trial;x+=h*dx;ok=true;break;}
    }
    if(!ok){val=f(x);break;}
  }
  return Rcpp::List::create(Rcpp::Named("par")=x,Rcpp::Named("gmax")=max(abs(gr)),Rcpp::Named("val")=val,
    Rcpp::Named("iter")=iter,Rcpp::Named("h")=d%exp(-logR));
}
