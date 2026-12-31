// prints random boxes, words, points and verify2's enclosures of N_w^mu; checked by vtest2.py with Arb.  vlib2.cpp = verify2.cpp without main (see controls.sh)
#include "vlib2.cpp"
#include <random>
int main(int argc,char**argv){ std::mt19937_64 rng(atoi(argv[1])); auto U01=[&](){return std::uniform_real_distribution<double>(-1,1)(rng);}; int n=atoi(argv[2]);
  for(int t=0;t<n;t++){ CB=false; FT=rng()%2; GT=rng()%2; double ctr[7]={0.4*(1+U01()),0.8*(1+U01()),0.4*U01(),1.57*U01(),GT?-1.5+1.9*U01():0.5*(1+U01()),1.57*U01(),FT?-1.2+1.6*U01():0.5*(1+U01())}; if(FT){ ctr[0]=0.9+0.2*U01(); ctr[1]=0.2*(1+U01()); } if(GT){ ctr[2]=0.9+0.2*U01(); ctr[3]=0.4*U01(); }
    Box B; double sc=pow(10.0,-0.7-3.5*0.5*(1+U01())); for(int j=0;j<7;j++){ double h=sc*0.5*(1+U01()); if(rng()%7==0) h=0; B.lo[j]=ctr[j]-h; B.hi[j]=ctr[j]+h; }
    prepare(B); int len=1+rng()%14; vector<signed char> w; while((int)w.size()<len){ int l=rng()%4; if(!w.empty()&&w.back()==(l^1)) continue; w.push_back(l); } M m; matrix(w,m); double mu=rng()%2?1:exp(1.5*U01()); R2 q; rzero(q); Nform(m,mu,nd.G.F,q); double hi=rsup(q);
    R2 neg; rzero(neg); radd(neg,q,pt(-1)); double lo=-rsup(neg);
    for(int s=0;s<4;s++){ double x[7]; for(int j=0;j<7;j++){ double u=s<2?((rng()&1)?0.0:1.0):0.5*(1+U01()); x[j]=B.lo[j]+u*(B.hi[j]-B.lo[j]); if(x[j]>B.hi[j]) x[j]=B.hi[j]; if(x[j]<B.lo[j]) x[j]=B.lo[j]; }
      I xi[7]; for(int j=0;j<7;j++) xi[j]=nd.G.F.h[j]>1e-290?(pt(x[j])-pt(nd.G.F.m[j]))*inv(pt(nd.G.F.h[j])):pt(0); auto ev=[&](const R2&q){ I v=q.c; for(int i=0;i<7;i++){ v=v+q.g[i]*xi[i]; for(int j=i;j<7;j++) v=v+q.H[ix(i,j)]*(i==j?sqr(xi[i]):xi[i]*xi[j]); } return I{dn(v.lo-q.r),up(v.hi+q.r)}; }; I v=ev(q);
      // scalar enclosures of the entries of W (centre normalisation): |w_e(x)-c0| bound
      P p0=ent(m,0,nd.G.F); double e0=au(p0.n1,au(p0.n2,p0.r));
      string W; for(auto c:w) W+="fFgG"[(int)c]; printf("%s %d %d %a",W.c_str(),FT,GT,mu); for(int j=0;j<7;j++) printf(" %a",x[j]); printf(" %a %a %a %a %a %a %a\n",v.lo,v.hi,lo,hi,0.5*(p0.c[0].re.lo+p0.c[0].re.hi),0.5*(p0.c[0].im.lo+p0.c[0].im.hi),up(up(e0)+1e-15*(1+p0.n0))); } } }
