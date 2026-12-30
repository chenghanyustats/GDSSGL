#include <RcppArmadillo.h>
#include <cmath>
#include <chrono>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using arma::mat; using arma::vec;
namespace {
struct Stats {
 double calls=0,fit_sec=0,fallback=0,nonfinite=0,legacy_floor_avoided=0,zero_chi_limit=0,alpha_refresh=0;
 List list(){return List::create(_["evidence_calls"]=calls,_["proposal_fit_seconds"]=fit_sec,_["optimizer_fallbacks"]=fallback,_["nonfinite_events"]=nonfinite,_["actual_floor_clip_activations"]=0,_["historical_floor_threshold_encounters_exactly_evaluated"]=legacy_floor_avoided,_["exact_zero_chi_gamma_limit"]=zero_chi_limit,_["alpha_refreshes"]=alpha_refresh);}
};
double variance_shape(double asig,int n,int d,bool collapsed){return asig+.5*(n-(collapsed?1:0)+d);}
double pos(double x){if(!(x>0)||!std::isfinite(x))stop("Nonpositive/nonfinite state; no floor applied");return x;}
double logistic(double x){return x>=0?1/(1+std::exp(-x)):std::exp(x)/(1+std::exp(x));}
vec normal(int n){vec z(n);for(int i=0;i<n;++i)z(i)=R::rnorm(0,1);return z;}
vec solve_precision(const mat& R,const vec& b){return arma::solve(arma::trimatu(R),arma::solve(arma::trimatl(R.t()),b));}
vec gaussian(const mat& R,const vec& mean,double v){return mean+std::sqrt(pos(v))*arma::solve(arma::trimatu(R),normal(R.n_rows));}
struct Block {
 mat V,S;vec d,c;double v,pi,a,beta[2];Stats* st;
 Block(const mat& A,const vec& b,double variance,double prob,double l0,double l1,Stats* stats):v(variance),pi(prob),a((A.n_cols+1.)/2),st(stats){
  pos(v); if(!(pi>0&&pi<1))stop("pi endpoint not silently clipped");
  S=A.t()*A;mat U;vec singular;
  if(!arma::svd(U,singular,V,A))stop("SVD failed");
  d=vec(A.n_cols,arma::fill::zeros);d.head(singular.n_elem)=arma::square(singular);c=V.t()*b;
  beta[0]=l0*l0/2;beta[1]=l1*l1/2;
 }
 double ell(double z){
  double ans=0;
  // log1p(exp(x)) and logistic are evaluated without exp(z) overflow.
  for(unsigned k=0;k<d.n_elem;++k){
   if(d(k)>0){double x=z+std::log(d(k));double ld=x>0?x+std::log1p(std::exp(-x)):std::log1p(std::exp(x));ans+=-.5*ld+.5/v*c(k)*c(k)/d(k)*logistic(x);}
   else {double t=std::exp(z);if(!std::isfinite(t)&&c(k)==0)continue;ans+=.5/v*t*c(k)*c(k);}
  }
  return ans;
 }
 double H(int g,double z){st->calls++;if(!std::isfinite(z))return R_NegInf;double bt=std::exp(std::log(beta[g])+z);if(!std::isfinite(bt))return R_NegInf;return (g?std::log(pi):std::log1p(-pi))+a*std::log(beta[g])-std::lgamma(a)+a*z-bt+ell(z);}
 double curvature(int g,double z){
  double result=-std::exp(std::log(beta[g])+z);
  for(unsigned k=0;k<d.n_elem;++k){
   if(d(k)>0){double u=logistic(z+std::log(d(k)));result+=-.5*u*(1-u)+.5/v*c(k)*c(k)/d(k)*u*(1-u)*(1-2*u);}
   else result+=.5/v*std::exp(z)*c(k)*c(k);
  }return result;
 }
 vec mean(double z){vec w(d.n_elem);for(unsigned k=0;k<d.n_elem;++k)w(k)=1/(d(k)+std::exp(-z));return V*(w%c);}
 mat covariance(double z){vec w(d.n_elem);for(unsigned k=0;k<d.n_elem;++k)w(k)=v/(d(k)+std::exp(-z));return V*arma::diagmat(w)*V.t();}
 vec refresh(double z){vec inv(d.n_elem);for(unsigned k=0;k<d.n_elem;++k)inv(k)=1/(d(k)+std::exp(-z));st->alpha_refresh++;return V*(inv%c+arma::sqrt(v*inv)%normal(d.n_elem));}
};
struct Proposal {double mu[2],scale[2];double logq(int g,double z){return -std::log(2.)-std::log(scale[g])+R::dt((z-mu[g])/scale[g],5,true);}};
Proposal fit(Block& B){
 auto begin=std::chrono::steady_clock::now();Proposal q;
 for(int g=0;g<2;++g){
  // Complement-only expanded grid; no use of the current block state.
  double center=std::log(B.a/B.beta[g]),best=R_NegInf,location=center;
  bool bounded=false;
  double step=1.;int besti=0;
  for(int expansion=0;expansion<8;++expansion){
   best=R_NegInf;
   for(int i=-12;i<=12;++i){double z=center+i*step,h=B.H(g,z);if(h>best){best=h;location=z;besti=i;}}
   if(besti>-12&&besti<12&&std::isfinite(best)){bounded=true;break;}step*=2.;
  }
  if(!bounded){q.mu[g]=center;q.scale[g]=8.;B.st->fallback++;continue;}
  // Golden section on the best grid cell. Multiple modes affect efficiency only.
  double lo=location-step,hi=location+step,phi=(std::sqrt(5.)-1)/2;
  double x1=hi-phi*(hi-lo),x2=lo+phi*(hi-lo),f1=B.H(g,x1),f2=B.H(g,x2);
  for(int k=0;k<90 && hi-lo>1e-9*(1+std::abs(location));++k){if(f1>f2){hi=x2;x2=x1;f2=f1;x1=hi-phi*(hi-lo);f1=B.H(g,x1);}else{lo=x1;x1=x2;f1=f2;x2=lo+phi*(hi-lo);f2=B.H(g,x2);}}
  q.mu[g]=(lo+hi)/2.;double curv=-B.curvature(g,q.mu[g]);
  if(!std::isfinite(curv)||!std::isfinite(B.H(g,q.mu[g]))){q.mu[g]=center;q.scale[g]=8.;B.st->fallback++;}
  else q.scale[g]=std::max(.35,1.4/std::sqrt(std::max(curv,1e-5)));
 }
 B.st->fit_sec+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();return q;
}
struct Move {int g,accepted=0,changed=0;double z;};
Move pair_move(Block& B,Proposal& q,int g,double z,int steps,mat& attempts,mat& accepts,int row){
 Move x;x.g=g;x.z=z;
 for(int k=0;k<steps;++k){int gp=R::rbinom(1,.5);double zp=q.mu[gp]+q.scale[gp]*R::rt(5);int direction=2*x.g+gp;attempts(row,direction)++;
  double ratio=B.H(gp,zp)-B.H(x.g,x.z)+q.logq(x.g,x.z)-q.logq(gp,zp);
  if(std::isnan(ratio)){B.st->nonfinite++;stop("NaN MH ratio");}
  if(std::log(R::runif(0,1))<std::min(0.,ratio)){x.accepted++;x.changed+=(gp!=x.g);accepts(row,direction)++;x.g=gp;x.z=zp;}
 }return x;
}
double gig_half(Function& rgig,double chi,double L,Stats& st){
 if(chi<1e-12||L<1e-12)st.legacy_floor_avoided++;
 if(chi==0){st.zero_chi_limit++;return pos(R::rgamma(.5,2/pos(L)));}
 if(!(chi>0))stop("negative GIG chi");
 // GIGrvg::rgig owns GetRNGstate/PutRNGstate; synchronize around the R callback.
 PutRNGstate();
 NumericVector x=rgig(1,.5,chi,pos(L));
 GetRNGstate();
 return pos(x[0]);
}
}
// Actual math exported for tests; identical functions called by sampler.
// [[Rcpp::export]]
List cc_evaluate(const mat& A,const vec& b,double v,double pi,double l0,double l1,int g,double z){Stats st;Block B(A,b,v,pi,l0,l1,&st);Proposal q=fit(B);return List::create(_["ell"]=B.ell(z),_["H"]=B.H(g,z),_["curvature"]=B.curvature(g,z),_["mean"]=B.mean(z),_["covariance"]=B.covariance(z),_["mu"]=NumericVector::create(q.mu[0],q.mu[1]),_["scale"]=NumericVector::create(q.scale[0],q.scale[1]),_["logq"]=q.logq(g,z));}
// [[Rcpp::export]]
List cc_fixed_block(const mat& A,const vec& residual,double v,double pi,double l0,double l1,int n,int g,double z){
 Stats st;Block B(A,A.t()*residual,v,pi,l0,l1,&st);Proposal q=fit(B);mat attempts(1,4,arma::fill::zeros),accepts=attempts;mat alpha(A.n_cols,n);vec gs(n),zs(n),acc(n),change(n);
 for(int i=0;i<n;++i){Move m=pair_move(B,q,g,z,2,attempts,accepts,0);g=m.g;z=m.z;alpha.col(i)=B.refresh(z);gs(i)=g;zs(i)=z;acc(i)=m.accepted;change(i)=m.changed;}
 return List::create(_["alpha"]=alpha,_["gamma"]=gs,_["z"]=zs,_["accepted"]=acc,_["changed"]=change,_["attempts"]=attempts,_["accepts"]=accepts,_["instrumentation"]=st.list());
}
// [[Rcpp::export]]
mat cc_gaussian_draws(const mat& A,const vec& b,double v,double z,int n){Stats st;Block B(A,b,v,.5,15,2,&st);mat out(A.n_cols,n);for(int i=0;i<n;++i)out.col(i)=B.refresh(z);return out;}
// [[Rcpp::export]]
List cc_sampler(const vec& y,const mat& W,int p,int h,bool ws,bool collapsed,int n_iter,List pars,List init){
 RNGScope rng;Stats st;int n=W.n_rows,d=ws?p*h:p+p*h,q=W.n_cols;
 if(q!=d+1)stop("W dimension mismatch");
 double l0=as<double>(pars["lambda0"]),l1=as<double>(pars["lambda1"]),asig=as<double>(pars["a_sigma"]),bsig=as<double>(pars["b_sigma"]),ag=as<double>(pars["a_gamma"]),bg=as<double>(pars["b_gamma"]);
 double at=ws?1:as<double>(pars["a_theta"]),bt=ws?1:as<double>(pars["b_theta"]);
 vec xi=as<vec>(init["xi"]),gamma=as<vec>(init["gamma"]),tau=as<vec>(init["tau"]),omega=ws?vec():as<vec>(init["omega"]);
 double v=as<double>(init["sigma2"]),pi=as<double>(init["pi_gamma"]),L=ws?1:as<double>(init["lambda_theta2"]);
 mat D=W.cols(1,q-1);vec dc=arma::mean(D,0).t();double ym=arma::mean(y);
 mat E=collapsed?D.each_row()-dc.t():W;vec yy=collapsed?y-ym:y;
 mat G=E.t()*E;vec rhs=E.t()*yy;vec Ey=E.t()*yy;
 mat rawG=W.t()*W;vec rawrhs=W.t()*y;double y2=arma::dot(y,y),yc2=arma::dot(yy,yy);
 // Matrices with projected designs only in the intercept-collapsed representation.
 std::vector<mat> A;std::vector<Block> cache;
 for(int j=0;j<p;++j){int first=(ws?0:p)+j*h+(collapsed?0:1);A.push_back(E.cols(first,first+h-1));cache.emplace_back(A.back(),vec(h,arma::fill::zeros),v,pi,l0,l1,&st);}
 mat xdraw(q,n_iter),gdraw(p,n_iter),tdraw(p,n_iter),odraw(ws?0:p,n_iter),qdraw(p,n_iter),acceptdraw(p,n_iter),changedraw(p,n_iter);
 vec vd(n_iter),pd(n_iter),Ld(n_iter),ll(n_iter),lp(n_iter);mat attempts(p,4,arma::fill::zeros),accepts=attempts;
 Environment env=Environment::namespace_env("GIGrvg");Function rgig=env["rgig"];
 std::vector<std::string> trace;
 CharacterVector order=ws?CharacterVector::create("joint_gaussian","variance","pi","pair_2_substeps","alpha_regeneration","residual_update","q_alpha_recomputed"):CharacterVector::create("joint_gaussian","variance","all_psi","L","pi","pair_2_substeps","alpha_regeneration","residual_update","q_alpha_recomputed");
 for(int it=0;it<n_iter;++it){
  if(it%100==0)checkUserInterrupt();
  vec prior(d,arma::fill::zeros);
  if(!ws)for(int j=0;j<p;++j)prior(j)=1/pos(omega(j));
  for(int j=0;j<p;++j)prior.subvec((ws?0:p)+j*h,(ws?0:p)+(j+1)*h-1).fill(1/pos(tau(j)));
  mat precision=G; if(collapsed)precision.diag()+=prior;else {for(int k=0;k<d;++k)precision(k+1,k+1)+=prior(k);}
  mat R;if(!arma::chol(R,precision))stop("Gaussian precision Cholesky failed; no jitter");
  vec coefficients=gaussian(R,solve_precision(R,rhs),v);if(it==0)trace.push_back("joint_gaussian");
  if(collapsed)xi.subvec(1,d)=coefficients;else xi=coefficients;
  vec delta=xi.subvec(1,d);
  double sse=collapsed?yc2-2*arma::dot(delta,rhs)+arma::dot(delta,G*delta):y2-2*arma::dot(xi,rhs)+arma::dot(xi,G*xi);
  double penalty=arma::dot(arma::square(delta),prior);
  if(sse<0)stop("negative SSE; no clipping");
  double shape=variance_shape(asig,n,d,collapsed),rate=bsig+.5*(sse+penalty);
  v=pos(1/R::rgamma(shape,1/pos(rate)));if(it==0)trace.push_back("variance");
  if(!ws){for(int j=0;j<p;++j)omega(j)=gig_half(rgig,xi(1+j)*xi(1+j)/v,L,st);L=pos(R::rgamma(at+p,1/(bt+.5*arma::sum(omega))));}
  if(it==0&&!ws){trace.push_back("all_psi");trace.push_back("L");}
  pi=R::rbeta(ag+arma::sum(gamma),bg+p-arma::sum(gamma));if(!(pi>0&&pi<1))stop("pi endpoint");
  if(it==0)trace.push_back("pi");
  // Maintained design cross-product residual E'(y-E coefficients), exact algebraically.
  vec coeff=collapsed?xi.subvec(1,d):xi;vec residual_cross=rhs-G*coeff;
  for(int j=0;j<p;++j){
   int first=(ws?0:p)+j*h+(collapsed?0:1);arma::uvec idx=arma::regspace<arma::uvec>(first,first+h-1);vec old=coeff.elem(idx);
   vec b=residual_cross.elem(idx)+G.submat(idx,idx)*old;
   Block B=cache[j];B.c=B.V.t()*b;B.v=v;B.pi=pi;Proposal proposal=fit(B);
   if(it==0)trace.push_back("pair_2_substeps_block_"+std::to_string(j+1));
   Move m=pair_move(B,proposal,(int)gamma(j),std::log(pos(tau(j))),2,attempts,accepts,j);
   gamma(j)=m.g;tau(j)=pos(std::exp(m.z));
   // No complement update is permitted here. Always refresh, even if both MH steps rejected.
   vec fresh=B.refresh(m.z);if(it==0)trace.push_back("alpha_regeneration_block_"+std::to_string(j+1));coeff.elem(idx)=fresh;
   residual_cross-=G.cols(idx)*(fresh-old);if(it==0)trace.push_back("residual_update_block_"+std::to_string(j+1));
   acceptdraw(j,it)=m.accepted;changedraw(j,it)=m.changed;
  }
  if(collapsed){xi.subvec(1,d)=coeff;xi(0)=ym-arma::dot(dc,coeff)+std::sqrt(v/n)*R::rnorm(0,1);}else xi=coeff;
  for(int j=0;j<p;++j){int first=1+(ws?0:p)+j*h;vec block=xi.subvec(first,first+h-1);qdraw(j,it)=logistic(std::log(pi)-std::log1p(-pi)+h*std::log(l1/l0)+(l0-l1)*arma::norm(block)/std::sqrt(v));}
  if(it==0)trace.push_back("q_alpha_recomputed");
  // Original posterior under Lebesgue measure for all positive scales and v, counting labels.
  double ss=y2-2*arma::dot(xi,rawrhs)+arma::dot(xi,rawG*xi);
  ll(it)=-.5*n*std::log(2*M_PI*v)-.5*ss/v;
  double priorlog=asig*std::log(bsig)-std::lgamma(asig)-(asig+1)*std::log(v)-bsig/v+R::dbeta(pi,ag,bg,true);
  if(!ws){priorlog+=R::dgamma(L,at,1/bt,true);for(int j=0;j<p;++j)priorlog+=R::dnorm(xi(1+j),0,std::sqrt(v*omega(j)),true)+std::log(L/2)-L*omega(j)/2;}
  for(int j=0;j<p;++j){int first=1+(ws?0:p)+j*h;vec a=xi.subvec(first,first+h-1);double beta=(gamma(j)?l1*l1:l0*l0)/2;priorlog+=-.5*h*std::log(2*M_PI*v*tau(j))-.5*arma::dot(a,a)/(v*tau(j))+R::dgamma(tau(j),(h+1.)/2,1/beta,true)+(gamma(j)?std::log(pi):std::log1p(-pi));}
  lp(it)=priorlog;
  if(!xi.is_finite()||!std::isfinite(lp(it))||!std::isfinite(ll(it))){st.nonfinite++;stop("Nonfinite restored state");}
  xdraw.col(it)=xi;gdraw.col(it)=gamma;tdraw.col(it)=tau;if(!ws)odraw.col(it)=omega;vd(it)=v;pd(it)=pi;Ld(it)=L;
 }
 return List::create(_["xi"]=xdraw,_["gamma"]=gdraw,_["tau"]=tdraw,_["omega"]=odraw,_["q_alpha"]=qdraw,_["sigma2"]=vd,_["pi"]=pd,_["L"]=Ld,_["log_likelihood"]=ll,_["log_prior"]=lp,_["log_posterior"]=ll+lp,_["accepted"]=acceptdraw,_["label_changes"]=changedraw,_["attempts_direction_00_01_10_11"]=attempts,_["accepts_direction_00_01_10_11"]=accepts,_["instrumentation"]=st.list(),_["sweep_order"]=order,_["executed_first_sweep_trace"]=trace);
}

// [[Rcpp::export]]
List cc_regression_conditional(const vec& y,const mat& W,const vec& prior,double v,bool collapsed){
 int n=W.n_rows,q=W.n_cols;mat E=W;vec yy=y;
 if(collapsed){E=W.cols(1,q-1);E.each_row()-=arma::mean(E,0);yy-=arma::mean(yy);}
 mat Q=E.t()*E;if(collapsed)Q.diag()+=prior;else for(int k=0;k<q-1;++k)Q(k+1,k+1)+=prior(k);
 mat R;if(!arma::chol(R,Q))stop("Cholesky failed");vec m=solve_precision(R,E.t()*yy);mat id=arma::eye(Q.n_rows,Q.n_cols);mat C=arma::solve(arma::trimatu(R),arma::solve(arma::trimatl(R.t()),id));
 return List::create(_["mean"]=m,_["covariance"]=v*C,_["shape"]=variance_shape(.5,n,q-1,collapsed));
}

// Diagnostic exports only; candidate prefix is byte-identical to corrected_candidate_v1.cpp.
// [[Rcpp::export]]
List recert_rng_probe(int n,int kind){
 RNGScope scope;Stats st;Environment env=Environment::namespace_env("GIGrvg");Function rgig=env["rgig"];
 NumericVector first(n),second(n),third(n);
 for(int i=0;i<n;++i){
  if(kind==1){first[i]=gig_half(rgig,1.,1.,st);second[i]=R::rnorm(0,1);third[i]=R::runif(0,1);}
  else {first[i]=R::rnorm(0,1);second[i]=gig_half(rgig,1.,1.,st);third[i]=kind==2?R::rgamma(2.5,1/1.7):R::runif(0,1);}
 }
 return List::create(_["first"]=first,_["second"]=second,_["third"]=third,_["instrumentation"]=st.list());
}
// C1 controlled hierarchy fixture. Same corrected private GIG helper and Gamma update.
// [[Rcpp::export]]
List recert_c1_run(int n,double theta,double v,double at,double bt,double psi,double L){
 RNGScope scope;Stats st;Environment env=Environment::namespace_env("GIGrvg");Function rgig=env["rgig"];
 NumericVector ps(n),ls(n);
 for(int it=0;it<n;++it){psi=gig_half(rgig,theta*theta/v,L,st);L=pos(R::rgamma(at+1,1/(bt+.5*psi)));ps[it]=psi;ls[it]=L;}
 return List::create(_["psi"]=ps,_["L"]=ls,_["instrumentation"]=st.list());
}
// Global-only C2/C3 conditional fixtures; corrected candidate Gaussian/GIG helpers reused deliberately.
// [[Rcpp::export]]
List recert_global_run(const vec& y,const vec& X,bool collapsed,bool random_v,int n_iter,List pars,List init){
 RNGScope scope;Stats st;Environment env=Environment::namespace_env("GIGrvg");Function rgig=env["rgig"];
 int n=y.n_elem;double at=as<double>(pars["a_theta"]),bt=as<double>(pars["b_theta"]),asig=as<double>(pars["a_sigma"]),bsig=as<double>(pars["b_sigma"]);
 double psi=as<double>(init["psi"]),L=as<double>(init["L"]),v=as<double>(init["v"]);vec coef(2);coef(0)=as<double>(init["beta0"]);coef(1)=as<double>(init["theta"]);
 mat W(n,2);W.col(0).ones();W.col(1)=X;mat D(n,1);D.col(0)=X-arma::mean(X);vec yc=y-arma::mean(y);mat E=collapsed?D:W;vec yy=collapsed?yc:y;mat S=E.t()*E;vec rhs=E.t()*yy;
 mat draws(5,n_iter);
 for(int it=0;it<n_iter;++it){mat Q=S;Q(Q.n_rows-1,Q.n_cols-1)+=1/pos(psi);mat R;if(!arma::chol(R,Q))stop("global fixture Cholesky failed");vec c=gaussian(R,solve_precision(R,rhs),v);if(collapsed)coef(1)=c(0);else coef=c;
  if(random_v){vec residual;if(collapsed)residual=yc-D.col(0)*coef(1);else residual=y-W*coef;double shape=variance_shape(asig,n,1,collapsed),rate=bsig+.5*(arma::dot(residual,residual)+coef(1)*coef(1)/psi);v=pos(1/R::rgamma(shape,1/rate));}
  psi=gig_half(rgig,coef(1)*coef(1)/v,L,st);L=pos(R::rgamma(at+1,1/(bt+psi/2)));
  if(collapsed)coef(0)=arma::mean(y)-arma::mean(X)*coef(1)+std::sqrt(v/n)*R::rnorm(0,1);
  draws(0,it)=coef(0);draws(1,it)=coef(1);draws(2,it)=psi;draws(3,it)=L;draws(4,it)=v;
 }
 return List::create(_["draws"]=draws,_["instrumentation"]=st.list());
}
// C4 conditional fixtures. fixed_gamma=-1 means random label, fixed pi.
// The production candidate is unchanged. Fixed-label fixtures restrict each reversible
// one-substep kernel to its declared label by rejecting exits from that conditional space.
// [[Rcpp::export]]
List recert_partial_p1_run(const vec& y,const mat& W,bool collapsed,int fixed_gamma,double fixed_pi,int n_iter,List pars,List init){
 RNGScope scope;Stats st;int n=W.n_rows;double asig=as<double>(pars["a_sigma"]),bsig=as<double>(pars["b_sigma"]),at=as<double>(pars["a_theta"]),bt=as<double>(pars["b_theta"]),l0=as<double>(pars["lambda0"]),l1=as<double>(pars["lambda1"]);
 vec xi=as<vec>(init["xi"]);double psi=as<double>(init["psi"]),L=as<double>(init["L"]),v=as<double>(init["v"]),tau=as<double>(init["tau"]);int g=as<int>(init["gamma"]);if(fixed_gamma>=0)g=fixed_gamma;
 mat D=W.cols(1,2);vec dc=arma::mean(D,0).t();double ym=arma::mean(y);mat E=collapsed?D.each_row()-dc.t():W;vec yy=collapsed?y-ym:y;mat S=E.t()*E;vec rhs=E.t()*yy;int ai=collapsed?1:2;mat A=E.col(ai);Block cache(A,vec(1,arma::fill::zeros),v,fixed_pi,l0,l1,&st);
 mat draws(8,n_iter),attempts(1,4,arma::fill::zeros),accepts=attempts;vec qa(n_iter),acc(n_iter),changes(n_iter);double restricted_exits=0;
 Environment env=Environment::namespace_env("GIGrvg");Function rgig=env["rgig"];
 for(int it=0;it<n_iter;++it){mat Q=S;Q(Q.n_rows-2,Q.n_cols-2)+=1/psi;Q(Q.n_rows-1,Q.n_cols-1)+=1/tau;mat R;if(!arma::chol(R,Q))stop("C4 precision failure");vec c=gaussian(R,solve_precision(R,rhs),v);if(collapsed)xi.subvec(1,2)=c;else xi=c;
  vec coef=collapsed?xi.subvec(1,2):xi;vec residual=yy-E*coef;double shape=variance_shape(asig,n,2,collapsed),rate=bsig+.5*(arma::dot(residual,residual)+xi(1)*xi(1)/psi+xi(2)*xi(2)/tau);v=pos(1/R::rgamma(shape,1/rate));
  psi=gig_half(rgig,xi(1)*xi(1)/v,L,st);L=pos(R::rgamma(at+1,1/(bt+psi/2)));
  double b=rhs(ai)-arma::dot(S.row(ai),coef)+S(ai,ai)*coef(ai);Block B=cache;B.c=B.V.t()*vec({b});B.v=v;B.pi=fixed_pi;Proposal prop=fit(B);double z=std::log(tau);int accepted=0,changed=0;
  if(fixed_gamma<0){Move m=pair_move(B,prop,g,z,2,attempts,accepts,0);g=m.g;z=m.z;accepted=m.accepted;changed=m.changed;}
  else for(int step=0;step<2;++step){int oldg=g;double oldz=z;Move m=pair_move(B,prop,g,z,1,attempts,accepts,0);if(m.g!=fixed_gamma){restricted_exits++;accepts(0,2*oldg+m.g)--;g=oldg;z=oldz;}else{g=m.g;z=m.z;accepted+=m.accepted;}}
  tau=pos(std::exp(z));xi(2)=B.refresh(z)(0);if(collapsed)xi(0)=ym-arma::dot(dc,xi.subvec(1,2))+std::sqrt(v/n)*R::rnorm(0,1);
  draws(0,it)=xi(0);draws(1,it)=xi(1);draws(2,it)=xi(2);draws(3,it)=psi;draws(4,it)=tau;draws(5,it)=L;draws(6,it)=v;draws(7,it)=g;
  qa(it)=logistic(std::log(fixed_pi)-std::log1p(-fixed_pi)+std::log(l1/l0)+(l0-l1)*std::abs(xi(2))/std::sqrt(v));acc(it)=accepted;changes(it)=changed;
 }
 return List::create(_["draws"]=draws,_["q_alpha"]=qa,_["accepted"]=acc,_["label_changes"]=changes,_["attempts"]=attempts,_["accepts"]=accepts,_["restricted_label_exit_rejections"]=restricted_exits,_["instrumentation"]=st.list());
}

// New global-collapse candidate. Every preceding byte is an unchanged certified/diagnostic prefix.
namespace {
struct GCContext {
 int n,p,h,d;bool ws;mat W,G,rawG,T;vec b,rawb,dc,yq;double ym,y2,rawy2,asig,bsig,l0,l1,ag,bg,at,bt,yorth2;
 GCContext(const vec& y,const mat& design,int pp,int hh,bool ww,List pars):n(y.n_elem),p(pp),h(hh),ws(ww),W(design){
  d=W.n_cols-1;if(d!=(ws?p*h:p+p*h))stop("GC dimension mismatch");
  mat D=W.cols(1,d);dc=arma::mean(D,0).t();ym=arma::mean(y);D.each_row()-=dc.t();vec yc=y-ym;
  G=D.t()*D;b=D.t()*yc;y2=arma::dot(yc,yc);rawG=W.t()*W;rawb=W.t()*y;rawy2=arma::dot(y,y);
  mat U;if(!arma::qr_econ(U,T,D))stop("GC fixed-design QR failed");yq=U.t()*yc;vec yr=yc-U*yq;yorth2=arma::dot(yr,yr);
  asig=as<double>(pars["a_sigma"]);bsig=as<double>(pars["b_sigma"]);l0=as<double>(pars["lambda0"]);l1=as<double>(pars["lambda1"]);ag=as<double>(pars["a_gamma"]);bg=as<double>(pars["b_gamma"]);at=ws?1:as<double>(pars["a_theta"]);bt=ws?1:as<double>(pars["b_theta"]);
 }
 vec precision(const vec& psi,const vec& tau){vec pr(d);if(!ws)for(int j=0;j<p;++j)pr(j)=1/pos(psi(j));for(int j=0;j<p;++j)pr.subvec((ws?0:p)+j*h,(ws?0:p)+(j+1)*h-1).fill(1/pos(tau(j)));return pr;}
 arma::uvec indices(int j){int first=(ws?0:p)+j*h;return arma::regspace<arma::uvec>(first,first+h-1);}
 double shape(){return asig+.5*(n-1);}
 void factor(const vec& pr,mat& R,vec& mu,double& rss){mat Q=G;Q.diag()+=pr;if(!arma::chol(R,Q))stop("GC full Cholesky failed; no jitter");mu=solve_precision(R,b);rss=y2-arma::dot(b,mu);pos(bsig+.5*rss);}
 void restore(const vec& pr,bool collapsed,vec& xi,double& v){mat R;vec mu;double rss;factor(pr,R,mu,rss);v=pos(1/R::rgamma(shape(),1/pos(bsig+.5*rss)));
  if(collapsed){xi.subvec(1,d)=gaussian(R,mu,v);xi(0)=ym-arma::dot(dc,xi.subvec(1,d))+std::sqrt(v/n)*R::rnorm(0,1);}
  else {mat Q=rawG;for(int k=0;k<d;++k)Q(k+1,k+1)+=pr(k);if(!arma::chol(R,Q))stop("GC direct restore Cholesky failed; no jitter");xi=gaussian(R,solve_precision(R,rawb),v);}
 }
 void density(const vec& xi,const vec& psi,const vec& tau,const vec& gam,double v,double pi,double L,double& ll,double& lp){
  double rss=rawy2-2*arma::dot(xi,rawb)+arma::dot(xi,rawG*xi);if(rss<0)stop("GC negative raw SSE");ll=-.5*n*std::log(2*M_PI*v)-.5*rss/v;
  lp=asig*std::log(bsig)-std::lgamma(asig)-(asig+1)*std::log(v)-bsig/v+R::dbeta(pi,ag,bg,true);
  if(!ws){lp+=R::dgamma(L,at,1/bt,true);for(int j=0;j<p;++j)lp+=R::dnorm(xi(j+1),0,std::sqrt(v*psi(j)),true)+std::log(L/2)-L*psi(j)/2;}
  for(int j=0;j<p;++j){vec aa=xi.elem(indices(j)+1);double rt=std::pow(gam(j)?l1:l0,2)/2;lp+=-.5*h*std::log(2*M_PI*v*tau(j))-.5*arma::dot(aa,aa)/(v*tau(j))+R::dgamma(tau(j),(h+1.)/2,1/rt,true)+(gam(j)?std::log(pi):std::log1p(-pi));}
  if(!xi.is_finite()||!std::isfinite(ll)||!std::isfinite(lp))stop("GC nonfinite restored state");
 }
};
struct GCBlock {
 vec d,c,eta2;double R0,base,shape,bsig,pi,a,rate[2];Stats* st;
 // A and y are whitened under the nuisance covariance. No Gram subtraction,
 // eigenvalue clipping, rank truncation or jitter is performed.
 GCBlock(const mat& A,const vec& y,double orth2,GCContext& ctx,double prob,Stats* stats):shape(ctx.shape()),bsig(ctx.bsig),pi(prob),a((ctx.h+1.)/2),st(stats){
  mat U,V;vec singular;if(!arma::svd_econ(U,singular,V,A,"both","dc"))stop("GC whitened-design SVD failed");d=arma::square(singular);vec eta=U.t()*y;c=singular%eta;eta2=arma::square(eta);vec yr=y-U*eta;base=orth2+arma::dot(yr,yr);R0=orth2+arma::dot(y,y);rate[0]=ctx.l0*ctx.l0/2;rate[1]=ctx.l1*ctx.l1/2;
 }
 double ell(double z){double ld=0,B=bsig+.5*base;for(unsigned k=0;k<d.n_elem;++k){double retain=1;if(d(k)>0){double x=z+std::log(d(k));ld+=x>0?x+std::log1p(std::exp(-x)):std::log1p(std::exp(x));retain=logistic(-x);}B+=.5*eta2(k)*retain;}return -.5*ld-shape*std::log(pos(B));}
 double H(int g,double z){st->calls++;if(!std::isfinite(z))return R_NegInf;double t=std::exp(std::log(rate[g])+z);if(!std::isfinite(t))return R_NegInf;return(g?std::log(pi):std::log1p(-pi))+a*std::log(rate[g])-std::lgamma(a)+a*z-t+ell(z);}
 double curvature(int g,double z){double det2=0,q1=0,q2=0,B=bsig+.5*base;for(unsigned k=0;k<d.n_elem;++k){double u=d(k)>0?logistic(z+std::log(d(k))):0;double retain=d(k)>0?logistic(-z-std::log(d(k))):1;det2+=u*retain;q1+=eta2(k)*u*retain;q2+=eta2(k)*u*retain*(1-2*u);B+=.5*eta2(k)*retain;}return-rate[g]*std::exp(z)-.5*det2+shape*(.5*q2/pos(B)+.25*q1*q1/(B*B));}
};
Proposal gc_fit(GCBlock& B){auto begin=std::chrono::steady_clock::now();Proposal q;
 for(int g=0;g<2;++g){double center=std::log(B.a/B.rate[g]),location=center,best=R_NegInf,step=1.;bool bounded=false;int besti=0;
  for(int expansion=0;expansion<8;++expansion){best=R_NegInf;for(int i=-12;i<=12;++i){double z=center+i*step,h=B.H(g,z);if(h>best){best=h;location=z;besti=i;}}if(besti>-12&&besti<12&&std::isfinite(best)){bounded=true;break;}step*=2.;}
  if(!bounded){q.mu[g]=center;q.scale[g]=8.;B.st->fallback++;continue;}
  double lo=location-step,hi=location+step,phi=(std::sqrt(5.)-1)/2,x1=hi-phi*(hi-lo),x2=lo+phi*(hi-lo),f1=B.H(g,x1),f2=B.H(g,x2);
  for(int k=0;k<90&&hi-lo>1e-9*(1+std::abs(location));++k){if(f1>f2){hi=x2;x2=x1;f2=f1;x1=hi-phi*(hi-lo);f1=B.H(g,x1);}else{lo=x1;x1=x2;f1=f2;x2=lo+phi*(hi-lo);f2=B.H(g,x2);}}
  q.mu[g]=(lo+hi)/2;double curv=-B.curvature(g,q.mu[g]);if(!std::isfinite(curv)||!std::isfinite(B.H(g,q.mu[g]))){q.mu[g]=center;q.scale[g]=8.;B.st->fallback++;}else q.scale[g]=std::max(.35,1.4/std::sqrt(std::max(curv,1e-5)));
 }B.st->fit_sec+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();return q;
}
GCBlock gc_from_complement(GCContext& ctx,const vec& pr,int j,double pi,Stats* st){
 arma::uvec ii=ctx.indices(j),mask(ctx.d,arma::fill::ones);mask.elem(ii).zeros();arma::uvec nn=arma::find(mask);
 mat C=arma::eye(ctx.d,ctx.d);
 if(nn.n_elem){mat F=ctx.T.cols(nn);F.each_row()%=arma::sqrt(1/pr.elem(nn)).t();C+=F*F.t();}
 mat R;if(!arma::chol(R,C))stop("GC nuisance covariance Cholesky failed; no jitter");
 mat A=arma::solve(arma::trimatl(R.t()),ctx.T.cols(ii));vec yy=arma::solve(arma::trimatl(R.t()),ctx.yq);
 return GCBlock(A,yy,ctx.yorth2,ctx,pi,st);
}
}
// [[Rcpp::export]]
List gc_evaluate(const vec& y,const mat& W,int p,int h,bool ws,List pars,const vec& psi,const vec& tau,double pi,int j,int g,double z){GCContext ctx(y,W,p,h,ws,pars);Stats st;vec pr=ctx.precision(psi,tau);GCBlock B=gc_from_complement(ctx,pr,j-1,pi,&st);Proposal q=gc_fit(B);return List::create(_["ell"]=B.ell(z),_["H"]=B.H(g,z),_["curvature"]=B.curvature(g,z),_["mu"]=NumericVector::create(q.mu[0],q.mu[1]),_["scale"]=NumericVector::create(q.scale[0],q.scale[1]),_["d"]=B.d,_["c"]=B.c,_["R0"]=B.R0,_["shape"]=B.shape,_["logq"]=q.logq(g,z));}
// [[Rcpp::export]]
List gc_marginal(const vec& y,const mat& W,int p,int h,bool ws,List pars,const vec& psi,const vec& tau){GCContext ctx(y,W,p,h,ws,pars);vec pr=ctx.precision(psi,tau);mat R;vec mu;double rss;ctx.factor(pr,R,mu,rss);mat C=arma::solve(arma::trimatu(R),arma::solve(arma::trimatl(R.t()),arma::eye(ctx.d,ctx.d)));double ld=2*arma::sum(arma::log(R.diag()))-arma::sum(arma::log(pr));double rate=ctx.bsig+.5*rss;return List::create(_["mean"]=mu,_["covariance_per_v"]=C,_["shape"]=ctx.shape(),_["rate"]=rate,_["log_marginal"]= -.5*ld-ctx.shape()*std::log(rate),_["logdet"]=ld,_["rss"]=rss);}
// [[Rcpp::export]]
List gc_restore_draws(const vec& y,const mat& W,int p,int h,bool ws,List pars,const vec& psi,const vec& tau,bool collapsed,int n){RNGScope scope;GCContext ctx(y,W,p,h,ws,pars);vec pr=ctx.precision(psi,tau),xi(ctx.d+1),vv(n);mat xx(ctx.d+1,n);double v=1;for(int i=0;i<n;++i){ctx.restore(pr,collapsed,xi,v);xx.col(i)=xi;vv(i)=v;}return List::create(_["xi"]=xx,_["v"]=vv);}
// Frozen-state numerical regression: actual stable block path versus independent dense marginal.
// [[Rcpp::export]]
List gc_snapshot_evaluate(const vec& y,const mat& W,int p,int h,bool ws,List pars,const vec& psi,const vec& tau,double pi,const vec& zs){
 GCContext ctx(y,W,p,h,ws,pars);vec pr=ctx.precision(psi,tau);Stats st;List blocks(p);
 for(int j=0;j<p;++j){GCBlock B=gc_from_complement(ctx,pr,j,pi,&st);mat H(2,zs.n_elem);vec dense(zs.n_elem);
  for(unsigned k=0;k<zs.n_elem;++k){for(int g=0;g<2;++g)H(g,k)=B.H(g,zs(k));vec pr2=pr;pr2.elem(ctx.indices(j)).fill(std::exp(-zs(k)));mat R;vec mu;double rss;ctx.factor(pr2,R,mu,rss);double ld=2*arma::sum(arma::log(R.diag()))-arma::sum(arma::log(pr2));dense(k)=-.5*ld-ctx.shape()*std::log(ctx.bsig+.5*rss);}
  blocks[j]=List::create(_["H"]=H,_["dense_log_marginal"]=dense,_["d"]=B.d,_["c"]=B.c,_["eta2"]=B.eta2,_["base"]=B.base,_["R0"]=B.R0);
 }
 return List::create(_["blocks"]=blocks,_["coefficient_dimensions_retained"]=ctx.d,_["orthogonal_residual_norm2"]=ctx.yorth2,_["shape"]=ctx.shape());
}
// [[Rcpp::export]]
List gc_sampler(const vec& y,const mat& W,int p,int h,bool ws,bool collapsed,int n_iter,List pars,List init,bool progress=false){
 RNGScope scope;GCContext ctx(y,W,p,h,ws,pars);Stats st;int d=ctx.d,q=d+1;vec xi=as<vec>(init["xi"]),gam=as<vec>(init["gamma"]),tau=as<vec>(init["tau"]),psi=ws?vec():as<vec>(init["omega"]);double v=as<double>(init["sigma2"]),pi=as<double>(init["pi_gamma"]),L=ws?1:as<double>(init["lambda_theta2"]);
 mat xx(q,n_iter),gg(p,n_iter),tt(p,n_iter),oo(ws?0:p,n_iter),qa(p,n_iter),aa(p,n_iter),changes(p,n_iter),attempt(p,4,arma::fill::zeros),accept=attempt,bst(p,3,arma::fill::zeros);arma::cube atr(p,4,n_iter,arma::fill::zeros),act=atr;vec vv(n_iter),pp(n_iter),LL(n_iter),ll(n_iter),lp(n_iter);
 Environment env=Environment::namespace_env("GIGrvg");Function rgig=env["rgig"];double maxCacheMu=0,maxCacheRSS=0;int cacheAudits=0;
 for(int it=0;it<n_iter;++it){
  if(it%100==0){checkUserInterrupt();if(progress){Rcout<<"GC SWEEP "<<it<<"/"<<n_iter<<"\n";}}
  if(!ws){for(int j=0;j<p;++j)psi(j)=gig_half(rgig,xi(j+1)*xi(j+1)/pos(v),L,st);L=pos(R::rgamma(ctx.at+p,1/(ctx.bt+.5*arma::sum(psi))));}
  pi=R::rbeta(ctx.ag+arma::sum(gam),ctx.bg+p-arma::sum(gam));if(!(pi>0&&pi<1))stop("GC pi endpoint");
  vec pr=ctx.precision(psi,tau);
  for(int j=0;j<p;++j){
   arma::uvec ii=ctx.indices(j);
   double calls0=st.calls,fb0=st.fallback;GCBlock B=gc_from_complement(ctx,pr,j,pi,&st);Proposal prop=gc_fit(B);int g=(int)gam(j),accepted=0,changed=0;double z=std::log(pos(tau(j))),oldtau=tau(j);mat a0=attempt,c0=accept;
   for(int k=0;k<2;++k){int gp=R::rbinom(1,.5),dir=2*g+gp;double zp=prop.mu[gp]+prop.scale[gp]*R::rt(5);attempt(j,dir)++;double lr=B.H(gp,zp)-B.H(g,z)+prop.logq(g,z)-prop.logq(gp,zp);if(std::isnan(lr)){st.nonfinite++;stop("GC NaN MH ratio");}if(std::log(R::runif(0,1))<std::min(0.,lr)){accept(j,dir)++;accepted++;changed+=(gp!=g);g=gp;z=zp;}}
   gam(j)=g;tau(j)=pos(std::exp(z));aa(j,it)=accepted;changes(j,it)=changed;atr.slice(it).row(j)=attempt.row(j)-a0.row(j);act.slice(it).row(j)=accept.row(j)-c0.row(j);
   pr.elem(ii).fill(1/tau(j));
   bst(j,0)+=st.calls-calls0;bst(j,1)+=st.fallback-fb0;
  }
  // Independent observation/coefficient-space audit. No inverse cache is used.
  if(it%100==0){mat Rd;vec md;double rd;ctx.factor(pr,Rd,md,rd);mat F=ctx.T;F.each_row()%=arma::sqrt(1/pr).t();mat C=arma::eye(d,d)+F*F.t(),Rc;if(!arma::chol(Rc,C))stop("GC full covariance audit Cholesky failed");vec yy=arma::solve(arma::trimatl(Rc.t()),ctx.yq),mo=(ctx.T.t()*solve_precision(Rc,ctx.yq))/pr;double ro=ctx.yorth2+arma::dot(yy,yy);double em=arma::abs(md-mo).max(),er=std::abs(rd-ro);maxCacheMu=std::max(maxCacheMu,em);maxCacheRSS=std::max(maxCacheRSS,er);cacheAudits++;if(em>1e-7*(1+arma::abs(md).max())||er>1e-7*(1+std::abs(rd)))stop("GC observation/coefficient identity audit mismatch");}
  ctx.restore(pr,collapsed,xi,v);st.alpha_refresh+=p;bst.col(2)+=arma::ones<vec>(p);
  for(int j=0;j<p;++j){qa(j,it)=logistic(std::log(pi)-std::log1p(-pi)+h*std::log(ctx.l1/ctx.l0)+(ctx.l0-ctx.l1)*arma::norm(xi.elem(ctx.indices(j)+1))/std::sqrt(v));}
  double lik,prior;ctx.density(xi,psi,tau,gam,v,pi,L,lik,prior);xx.col(it)=xi;gg.col(it)=gam;tt.col(it)=tau;if(!ws)oo.col(it)=psi;vv(it)=v;pp(it)=pi;LL(it)=L;ll(it)=lik;lp(it)=prior;
 }
 List terminal=List::create(_["xi"]=xi,_["gamma"]=gam,_["tau"]=tau,_["omega"]=psi,_["sigma2"]=v,_["pi_gamma"]=pi,_["lambda_theta2"]=L);
 return List::create(_["xi"]=xx,_["gamma"]=gg,_["tau"]=tt,_["omega"]=oo,_["q_alpha"]=qa,_["sigma2"]=vv,_["pi"]=pp,_["L"]=LL,_["log_likelihood"]=ll,_["log_prior"]=lp,_["log_posterior"]=ll+lp,_["accepted"]=aa,_["label_changes"]=changes,_["attempts_direction_00_01_10_11"]=attempt,_["accepts_direction_00_01_10_11"]=accept,_["attempt_trace"]=atr,_["accept_trace"]=act,_["block_stats"]=bst,_["instrumentation"]=st.list(),_["cache_audits"]=List::create(_["scope"]="observation versus coefficient identity; no inverse cache",_["count"]=cacheAudits,_["max_mean_error"]=maxCacheMu,_["max_rss_error"]=maxCacheRSS),_["terminal"]=terminal,_["sweep_order"]="psi,L,pi from restored state; globally collapsed gamma/logtau pair2 all blocks; exact marginal v; joint Gaussian coefficients/intercept; q recomputation");
}
