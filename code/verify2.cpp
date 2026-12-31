// Independent verifier for the certificate stream of csearch, chart 2 (angle/trace type coordinates; see CERT2.md).  Reads stdin.
// All real numbers are enclosed in intervals with outward rounding (default rounding mode, explicit one-ulp widening).
// Compile WITHOUT -ffast-math and WITH -ffp-contract=off.
// usage: verify2 c=0.775 c0=0.104 B=0 ft=0 gt=0 gs=1 th0=0.8 mode=top out=frontier.txt   |  mode=tasks boxes=frontier.txt log=FILE
//
// Coordinates x0..x6.  Letters normalised at p (p = height 1 on the vertical axis, the common perpendicular of the axes of f and g):
//   ft=0: f=[[cosh u, e^{x6} sinh u],[e^{-x6} sinh u, cosh u]], u=x0+i x1 (case B: this is F=f^(1/2), u=L_f/4, x6=0)
//   ft=1: f=[[a, e^{x6}],[e^{-x6}(a^2-1), a]], a=x0+i x1
//   gt=0: g=[[cosh v, e^{-(x4+i x5)} sinh v],[e^{x4+i x5} sinh v, cosh v]], v=x2+i x3
//   gt=1: g=[[b, e^{-(x4+i x5)}(b^2-1)],[e^{x4+i x5}, b]], b=x2+i x3
// Let c6 = centre of x6, H = x6-c6.  With D=diag(e^{H/2},e^{-H/2}) the letters are D W D^{-1}, where W is holomorphic in
//   z0=(x0+i x1)-centre, z1=(x2+i x3)-centre, z2=((x4+x6)+i x5)-centre, so words are D W(z) D^{-1} with W(z) computed by Taylor models of degree 2.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <string>
#include <vector>
#include <algorithm>
using std::string; using std::vector;

[[noreturn]] static void die(const char*m){ fprintf(stderr,"VERIFY FAILED: %s\n",m); printf("FAIL %s\n",m); fflush(stdout); exit(2); }

// ---------------------------------------------------------------- intervals
static const double U=0x1p-52, T0=1e-300;
static inline double dn(double x){ return x-std::fabs(x)*U-T0; }   // < true value of an operation whose rounded result is x
static inline double up(double x){ return x+std::fabs(x)*U+T0; }
struct I { double lo,hi; };
static inline I pt(double x){ return {x,x}; }
static inline I operator+(I a,I b){ return {dn(a.lo+b.lo),up(a.hi+b.hi)}; }
static inline I operator-(I a,I b){ return {dn(a.lo-b.hi),up(a.hi-b.lo)}; }
static inline I operator-(I a){ return {-a.hi,-a.lo}; }
static inline double mn(double a,double b){ return a<b?a:b; }
static inline double mx(double a,double b){ return a>b?a:b; }
static inline I operator*(I a,I b){ double p=a.lo*b.lo,q=a.lo*b.hi,r=a.hi*b.lo,s=a.hi*b.hi; return {dn(mn(mn(p,q),mn(r,s))),up(mx(mx(p,q),mx(r,s)))}; }
static inline I sqr(I a){ double p=a.lo*a.lo,q=a.hi*a.hi; double h=up(mx(p,q)); double l=(a.lo<=0&&a.hi>=0)?0.0:mx(0.0,dn(mn(p,q))); return {l,h}; }
static inline I inv(I a){ if(!(a.lo>0)) die("division by interval containing 0"); return {dn(1/a.hi),up(1/a.lo)}; }
static inline double mag(I a){ return mx(std::fabs(a.lo),std::fabs(a.hi)); }
static inline double mig(I a){ return a.lo>0?a.lo:a.hi<0?-a.hi:0.0; }
static inline double sqrtup(double x){ return up(std::sqrt(x)); }
static inline double sqrtdn(double x){ return x<=0?0.0:mx(0.0,dn(std::sqrt(x))); }
// upward / downward arithmetic on non-negative doubles
static inline double au(double a,double b){ return up(a+b); }
static inline double mu_(double a,double b){ return up(a*b); }
static void ck(double x,double m){ if(!(std::fabs(x)<=m)) die("argument out of range"); }
// Taylor series at a point; the tail after the last term t (index n) is bounded by |t| because the ratio of consecutive terms is < 1/2
static I sinhcosh_i(double x,bool odd,int sg){ ck(x,4); I x2=pt(x)*pt(x); if(sg<0) x2=-x2; I t=odd?pt(x):pt(1),s=t; for(int n=1;n<=22;n++){ double q=odd?(2.0*n)*(2.0*n+1):(2.0*n-1)*(2.0*n); t=t*x2*inv(pt(q)); s=s+t; } double r=mag(t); return {dn(s.lo-r),up(s.hi+r)}; }
static I cosh_i(double x){ return sinhcosh_i(x,false,1); }
static I sinh_i(double x){ return sinhcosh_i(x,true,1); }
static I cos_i(double x){ return sinhcosh_i(x,false,-1); }
static I sin_i(double x){ return sinhcosh_i(x,true,-1); }
static I exp_i(double x){ I e=cosh_i(std::fabs(x))+sinh_i(std::fabs(x)); return x>=0?e:inv(e); }

struct CI { I re,im; };
static inline CI operator+(CI a,CI b){ return {a.re+b.re,a.im+b.im}; }
static inline CI operator-(CI a,CI b){ return {a.re-b.re,a.im-b.im}; }
static inline CI operator*(CI a,CI b){ return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re}; }
static inline CI cpt(double x,double y){ return {pt(x),pt(y)}; }
static inline double cmag(CI a){ return sqrtup(up(mu_(mag(a.re),mag(a.re))+mu_(mag(a.im),mag(a.im)))); }
static inline double cmig(CI a){ double p=mig(a.re),q=mig(a.im); return sqrtdn(dn(dn(p*p)+dn(q*q))); }
static inline CI cinv(CI a){ I n=inv(sqr(a.re)+sqr(a.im)); return {a.re*n,-(a.im*n)}; }

// ---------------------------------------------------------------- box data
static int FT=0,GT=0,GS=1; static double TH0=0; static bool CB; static double Cc,C0; static I c2c,c2c0;
struct Box { double lo[7],hi[7]; };
struct Frame { double m[7],h[7],hz[6],rho[3]; I e6; };   // hz: half widths of Re z0,Im z0,Re z1,Im z1,Re z2,Im z2 ; rho_t >= |z_t| ; e6=exp(c6)
static void frame(const Box&B,Frame&F){ for(int j=0;j<7;j++){ if(!(B.lo[j]<=B.hi[j])||!(std::fabs(B.lo[j])<=4&&std::fabs(B.hi[j])<=4)) die("empty or unbounded box"); double m=0.5*(B.lo[j]+B.hi[j]); F.m[j]=m; F.h[j]=up(mx(up(B.hi[j]-m),up(m-B.lo[j]))); }
  for(int j=0;j<6;j++) F.hz[j]=F.h[j]; F.hz[4]=au(F.h[4],F.h[6]); F.e6=exp_i(F.m[6]);
  for(int t=0;t<3;t++) F.rho[t]=sqrtup(up(mu_(F.hz[2*t],F.hz[2*t])+mu_(F.hz[2*t+1],F.hz[2*t+1]))); }

// matrix Taylor model W(z) = sum_{|al|<=2} C_al z^al + E(z).  monomials: 0:1 | 1:z0 2:z1 3:z2 | 4:00 5:01 6:02 7:11 8:12 9:22
// Splitting M=R+T with R=(M+M^)/2, T=(M-M^)/2, M^=[[conj d,-conj c],[-conj b,conj a]]: R lies in the quaternions H=R*SU(2), T in iH.  On H and iH the
// operator norm nu is multiplicative, i*R is of type T and i*T of type R, nu(T)=|(a-conj d,b+conj c)|/2, nu(R)=|(a+conj d,b-conj c)|/2.
// Sp: t_k,r_k = upper bounds over the box of nu(T), nu(R) of the homogeneous part of degree k ; eT,eR the same for E.
static const int PROD[4][4]={{0,1,2,3},{1,4,5,6},{2,5,7,8},{3,6,8,9}};
static const int QA[6]={0,0,0,1,1,2},QB[6]={0,1,2,1,2,2};
struct M { CI c[10][4]; bool nz[10]; double t0,r0,t1,r1,t2,r2,eT,eR; };
static inline double hyp4(double a,double b,double c,double d){ return sqrtup(au(au(mu_(a,a),mu_(b,b)),au(mu_(c,c),mu_(d,d)))); }
static void split(const CI*m,double&t,double&r){ t=0.5*hyp4(mag(m[0].re-m[3].re),mag(m[0].im+m[3].im),mag(m[1].re+m[2].re),mag(m[1].im-m[2].im)); r=0.5*hyp4(mag(m[0].re+m[3].re),mag(m[0].im-m[3].im),mag(m[1].re-m[2].re),mag(m[1].im+m[2].im)); }
// bound of |z_u z_v| type factors: even part XX'+YY' (real factor), odd part XY'+YX' (imaginary factor)
static inline void evod(const Frame&F,int q,double&ev,double&od){ const double*h=F.hz; double X=h[2*QA[q]],Y=h[2*QA[q]+1],X2=h[2*QB[q]],Y2=h[2*QB[q]+1]; ev=au(mu_(X,X2),mu_(Y,Y2)); od=au(mu_(X,Y2),mu_(Y,X2)); }
static void norms(M&W,const Frame&F){ double t,r; split(W.c[0],W.t0,W.r0); W.t1=W.r1=W.t2=W.r2=0;
  for(int v=0;v<3;v++) if(W.nz[1+v]){ split(W.c[1+v],t,r); double X=F.hz[2*v],Y=F.hz[2*v+1]; W.t1=au(W.t1,au(mu_(X,t),mu_(Y,r))); W.r1=au(W.r1,au(mu_(X,r),mu_(Y,t))); }
  for(int q=0;q<6;q++) if(W.nz[4+q]){ split(W.c[4+q],t,r); double ev,od; evod(F,q,ev,od); W.t2=au(W.t2,au(mu_(t,ev),mu_(r,od))); W.r2=au(W.r2,au(mu_(r,ev),mu_(t,od))); }
  if(!(W.t0<1e50&&W.r0<1e50&&W.t1<1e50&&W.r1<1e50&&W.t2<1e50&&W.r2<1e50&&W.eT<1e50&&W.eR<1e50)) die("magnitude guard"); }
static inline void mm(const CI*a,const CI*b,CI*o,bool add){ for(int i=0;i<2;i++) for(int j=0;j<2;j++){ CI v=a[2*i]*b[j]+a[2*i+1]*b[2+j]; o[2*i+j]=add?o[2*i+j]+v:v; } }
static void mmul(M&o,const M&x,const M&y,const Frame&F){ for(int i=0;i<10;i++) o.nz[i]=false; auto put=[&](int i,int j,int k){ mm(x.c[i],y.c[j],o.c[k],o.nz[k]); o.nz[k]=true; };
  for(int j=0;j<10;j++) if(y.nz[j]) put(0,j,j); for(int i=1;i<10;i++) if(x.nz[i]) put(i,0,i); for(int i=1;i<4;i++) if(x.nz[i]) for(int j=1;j<4;j++) if(y.nz[j]) put(i,j,PROD[i][j]);
  // E = x.E*y + (x0+x1+x2)*y.E + x1 y2 + x2 y1 + x2 y2 ; nu_T(XY)<=T_X R_Y+R_X T_Y , nu_R(XY)<=R_X R_Y+T_X T_Y
  double yT=au(au(y.t0,y.t1),au(y.t2,y.eT)),yR=au(au(y.r0,y.r1),au(y.r2,y.eR)),xT=au(x.t0,au(x.t1,x.t2)),xR=au(x.r0,au(x.r1,x.r2)); double T=0,R=0;
  auto pr=[&](double aT,double aR,double bT,double bR){ T=au(T,au(mu_(aT,bR),mu_(aR,bT))); R=au(R,au(mu_(aR,bR),mu_(aT,bT))); };
  pr(x.eT,x.eR,yT,yR); pr(xT,xR,y.eT,y.eR); pr(x.t1,x.r1,y.t2,y.r2); pr(x.t2,x.r2,y.t1,y.r1); pr(x.t2,x.r2,y.t2,y.r2); o.eT=T; o.eR=R; norms(o,F); }
static inline CI cneg(CI a){ return {-a.re,-a.im}; }
static inline CI cs(I s,CI a){ return {s*a.re,s*a.im}; }
static void set(M&o,int k,CI a,CI b,CI c,CI d){ o.c[k][0]=a; o.c[k][1]=b; o.c[k][2]=c; o.c[k][3]=d; o.nz[k]=true; }
static void minit(M&o){ for(int i=0;i<10;i++) o.nz[i]=false; o.eT=o.eR=0; }
static M minv(M o,const Frame&F){ for(int k=0;k<10;k++) if(o.nz[k]){ std::swap(o.c[k][0],o.c[k][3]); o.c[k][1]=cneg(o.c[k][1]); o.c[k][2]=cneg(o.c[k][2]); } norms(o,F); return o; }  // letters have equal diagonal entries; the norms of T and R do not change
struct Gens { M l[4]; Frame F; };
static double chs(double x){ return cosh_i(x).hi; } static double shs(double x){ return mx(0.0,sinh_i(x).hi); }
static void gens(const Box&B,Gens&G){ frame(B,G.F); const Frame&F=G.F; const CI one=cpt(1,0),z=cpt(0,0); I be=F.e6,ib=inv(be),half=pt(0.5);
  M f; minit(f); double h0=F.hz[0],h1=F.hz[1];
  if(FT==0){ double x=F.m[0],y=F.m[1]; I cx=cosh_i(x),sx=sinh_i(x),cy=cos_i(y),sy=sin_i(y); CI C={cx*cy,sx*sy},S={sx*cy,cx*sy}; set(f,0,C,cs(be,S),cs(ib,S),C); set(f,1,S,cs(be,C),cs(ib,C),S); set(f,4,cs(half,C),cs(half*be,S),cs(half*ib,S),cs(half,C));
    // remainder: sum over derivatives of order 3, i in Re u and 3-i in Im u, h^al/al! sup|d^al|, of the vectors (i Im C, cosh r Re S + i sinh r Im S) and (Re C, sinh r Re S + i cosh r Im S), r=c6
    double X=au(std::fabs(x),h0),CX=chs(X),SX=shs(X),Cr=chs(std::fabs(F.m[6])),Sr=shs(std::fabs(F.m[6])); double w[4]={up(mu_(h1,mu_(h1,h1))/6),mu_(h0,mu_(h1,h1))/2,mu_(h1,mu_(h0,h0))/2,up(mu_(h0,mu_(h0,h0))/6)};
    for(int i=0;i<4;i++){ double ev=(i&1)?CX:SX,od=(i&1)?SX:CX; f.eT=au(f.eT,mu_(w[i],au(mu_(ev,sqrtup(au(1,mu_(Cr,Cr)))),mu_(Sr,od)))); f.eR=au(f.eR,mu_(w[i],au(od,au(mu_(od,Cr),mu_(ev,Sr))))); } }
  else { CI a=cpt(F.m[0],F.m[1]); set(f,0,a,CI{be,pt(0)},cs(ib,a*a-one),a); set(f,1,one,z,cs(ib,a+a),one); set(f,4,z,z,CI{ib,pt(0)},z); }
  M g; minit(g); I ex=exp_i(F.m[4]),cp=cos_i(F.m[5]),sp=sin_i(F.m[5]); CI q={ex*cp,ex*sp},p={inv(ex)*cp,-(inv(ex)*sp)};   // e^{x4+ix5}, e^{-(x4+ix5)} at the centre: entries 21 and 12 at D=1
  if(GT==0){ double x=F.m[2],y=F.m[3]; I cx=cosh_i(x),sx=sinh_i(x),cy=cos_i(y),sy=sin_i(y); CI C={cx*cy,sx*sy},S={sx*cy,cx*sy},pS=p*S,qS=q*S,pC=p*C,qC=q*C; set(g,0,C,pS,qS,C); set(g,2,S,pC,qC,S); set(g,3,z,cneg(pS),qS,z); set(g,7,cs(half,C),cs(half,pS),cs(half,qS),cs(half,C)); set(g,8,z,cneg(pC),qC,z); set(g,9,z,cs(half,pS),cs(half,qS),z);
    // components (i Im C, e^{-i phi}(cosh rho Re S - i sinh rho Im S)) and (Re C, e^{-i phi}(-sinh rho Re S + i cosh rho Im S)); variables Re v, Im v, rho, phi with |rho|<=P
    const double*h=F.hz+2; double X=au(std::fabs(x),h[0]),P=au(std::fabs(F.m[4]),h[2]),CX=chs(X),SX=shs(X),CP=chs(P),SP=shs(P); static const double fac[4]={1,1,2,6};
    for(int i=0;i<=3;i++) for(int j=0;i+j<=3;j++) for(int k=0;i+j+k<=3;k++){ int l=3-i-j-k; double w=1; for(int t=0;t<i;t++) w=mu_(w,h[0]); for(int t=0;t<j;t++) w=mu_(w,h[1]); for(int t=0;t<k;t++) w=mu_(w,h[2]); for(int t=0;t<l;t++) w=mu_(w,h[3]); w=up(w/(fac[i]*fac[j]*fac[k]*fac[l]));
      double ev=(i&1)?CX:SX,od=(i&1)?SX:CX,pc=(k&1)?SP:CP,ps=(k&1)?CP:SP; bool dg=k==0&&l==0; g.eT=au(g.eT,mu_(w,au(dg?ev:0,au(mu_(pc,ev),mu_(ps,od))))); g.eR=au(g.eR,mu_(w,au(dg?od:0,au(mu_(pc,od),mu_(ps,ev))))); } }
  else { CI b=cpt(F.m[2],F.m[3]),B1=b*b-one,pB=p*B1,pb=p*b; set(g,0,b,pB,q,b); set(g,2,one,pb+pb,z,one); set(g,3,z,cneg(pB),q,z); set(g,7,z,p,z,z); set(g,8,z,cneg(pb+pb),z,z); set(g,9,z,cs(half,pB),cs(half,q),z);
    // third derivative of e^{-s-t d}((b+t u)^2-1) and of e^{s+t d} along a segment, |d|<=rho2, |u|<=rho1
    double u=F.rho[1],d=F.rho[2],bs=au(cmag(b),u),Bs=au(cmag(B1),au(mu_(2,mu_(cmag(b),u)),mu_(u,u))),e=exp_i(F.hz[4]).hi,d2=mu_(d,d),d3=up(mu_(d2,d)/6); double e12=mu_(cmag(p),au(mu_(d3,Bs),au(mu_(d2,mu_(bs,u)),mu_(d,mu_(u,u))))),e21=mu_(cmag(q),d3); g.eT=g.eR=0.5*mu_(e,au(e12,e21)); }
  norms(f,F); norms(g,F); G.l[0]=f; G.l[1]=minv(f,F); G.l[2]=g; G.l[3]=minv(g,F); }

// ---------------------------------------------------------------- real Taylor models of degree 2 in xi in [-1,1]^7
static inline int ix(int i,int j){ if(i>j) std::swap(i,j); return i*7-i*(i-1)/2+(j-i); }
struct R2 { I c,g[7],H[28]; double r; };
static void rzero(R2&q){ q.c=pt(0); for(int i=0;i<7;i++) q.g[i]=pt(0); for(int i=0;i<28;i++) q.H[i]=pt(0); q.r=0; }
static void radd(R2&o,const R2&x,I s){ o.c=o.c+x.c*s; for(int i=0;i<7;i++) o.g[i]=o.g[i]+x.g[i]*s; for(int i=0;i<28;i++) o.H[i]=o.H[i]+x.H[i]*s; o.r=au(o.r,mu_(x.r,mag(s))); }
static double rsup(const R2&q){ double s=q.c.hi; for(int i=0;i<7;i++){ s=up(s+mag(q.g[i])); s=up(s+mx(0.0,q.H[ix(i,i)].hi)); for(int j=i+1;j<7;j++) s=up(s+mag(q.H[ix(i,j)])); } return up(s+q.r); }
// degree <=2 part of |w e^{ka h6 xi6}|^2 for the entry e of W, as a polynomial in xi (added to o with factor s); z0=h0 xi0+i h1 xi1, z1=h2 xi2+i h3 xi3, z2=h4 xi4+h6 xi6+i h5 xi5
static void addabs2(R2&o,const M&W,int e,int ka,const Frame&F,I s){ static const int VAR[7]={0,0,1,1,2,2,2}; static const bool IM[7]={0,1,0,1,0,1,0}; const CI&c0=W.c[0][e]; CI c1[7]; bool nz[7];
  I hh[7]; for(int i=0;i<7;i++) hh[i]=pt(F.h[i]); I k6=ka==0?pt(0):ka>0?hh[6]:-hh[6];
  for(int i=0;i<7;i++){ nz[i]=W.nz[1+VAR[i]]; if(nz[i]){ const CI&d=W.c[1+VAR[i]][e]; c1[i]=IM[i]?CI{-(d.im*hh[i]),d.re*hh[i]}:CI{d.re*hh[i],d.im*hh[i]}; } }
  CI c6w=nz[6]?c1[6]:cpt(0,0); if(ka){ CI x=cs(k6,c0); c1[6]=nz[6]?c1[6]+x:x; nz[6]=true; }
  o.c=o.c+s*(sqr(c0.re)+sqr(c0.im)); I cr=pt(2)*s*c0.re,ci=pt(2)*s*c0.im;    // 2 s Re(conj(c0) x) = cr x.re + ci x.im
  for(int i=0;i<7;i++) if(nz[i]) o.g[i]=o.g[i]+cr*c1[i].re+ci*c1[i].im;
  for(int i=0;i<7;i++) if(nz[i]) for(int j=i;j<7;j++) if(nz[j]){ I v=(i==j)?sqr(c1[i].re)+sqr(c1[i].im):pt(2)*(c1[i].re*c1[j].re+c1[i].im*c1[j].im); o.H[ix(i,j)]=o.H[ix(i,j)]+s*v; }
  auto sec=[&](int i,int j,CI v){ o.H[ix(i,j)]=o.H[ix(i,j)]+cr*v.re+ci*v.im; };   // 2 s Re(conj(c0) v) xi_i xi_j
  static const int VS[3][3]={{0,1,-1},{2,3,-1},{4,5,6}};
  for(int q=0;q<6;q++) if(W.nz[4+q]){ const CI&d=W.c[4+q][e]; for(int a=0;a<3;a++) for(int b=0;b<3;b++){ int i=VS[QA[q]][a],j=VS[QB[q]][b]; if(i<0||j<0) continue; I hq=hh[i]*hh[j]; CI v=cs(hq,d); int n=(IM[i]?1:0)+(IM[j]?1:0); if(n==1) v=CI{-v.im,v.re}; else if(n==2) v=cneg(v); sec(i,j,v); } }
  if(ka){ for(int i=0;i<6;i++) if(nz[i]) sec(i,6,cs(k6,c1[i])); sec(6,6,cs(k6,c6w)+cs(pt(0.5)*sqr(hh[6]),c0)); } }
// N^mu = |w11|^2+|w22|^2+|w12|^2/mu+mu|w21|^2 of D W D^{-1}: 12 entry carries e^{h6 xi6}, 21 entry e^{-h6 xi6}.
// Since det=1, N^mu-2 = |tau|^2, tau=(a-conj d, t b+conj(c)/t), t=e^{h6 xi6}/sqrt(mu).  tau=tau0+tau1+tau2+eps by degree in xi, so the remainder of
// the degree 2 Taylor polynomial of N^mu is bounded by 2 n1 n2+n2^2+2(n0+n1+n2)e+e^2 with n_k>=|tau_k|, e>=|eps|.
static void Nform(const M&W,double mu,const Frame&F,R2&o){ I um=pt(mu),ium=inv(um); addabs2(o,W,0,0,F,pt(1)); addabs2(o,W,3,0,F,pt(1)); addabs2(o,W,1,1,F,ium); addabs2(o,W,2,-1,F,um);
  double h=F.h[6]; I t0={sqrtdn(ium.lo),sqrtup(ium.hi)},it={sqrtdn(um.lo),sqrtup(um.hi)};
  auto pr=[&](int k,double&tt,double&rr,double&bm,double&bp){ const CI*m=W.c[k]; CI b=cs(t0,m[1]),c=cs(it,m[2]); double p1=mag(b.re+c.re),p2=mag(b.im-c.im),m1=mag(b.re-c.re),m2=mag(b.im+c.im); bp=hyp4(p1,p2,0,0); bm=hyp4(m1,m2,0,0); tt=hyp4(mag(m[0].re-m[3].re),mag(m[0].im+m[3].im),p1,p2); rr=hyp4(mag(m[0].re+m[3].re),mag(m[0].im-m[3].im),m1,m2); };
  double n0,rr,tt,bm,bp,M0,P0,A1=0,A2=0,M1=0,M2=0,P1=0,P2=0; pr(0,n0,rr,M0,P0);
  for(int v=0;v<3;v++) if(W.nz[1+v]){ pr(1+v,tt,rr,bm,bp); double X=F.hz[2*v],Y=F.hz[2*v+1]; A1=au(A1,au(mu_(X,tt),mu_(Y,rr))); M1=au(M1,au(mu_(X,bm),mu_(Y,bp))); P1=au(P1,au(mu_(X,bp),mu_(Y,bm))); }
  for(int q=0;q<6;q++) if(W.nz[4+q]){ pr(4+q,tt,rr,bm,bp); double ev,od; evod(F,q,ev,od); A2=au(A2,au(mu_(tt,ev),mu_(rr,od))); M2=au(M2,au(mu_(bm,ev),mu_(bp,od))); P2=au(P2,au(mu_(bp,ev),mu_(bm,od))); }
  // cosh(h xi)-1<=c1, |sinh(h xi)-h xi|<=s1, cosh(h xi)-1-(h xi)^2/2<=c2
  double h2=mu_(h,h),ch=chs(h),c1=mu_(h2/2,ch),s1=mu_(up(mu_(h2,h)/6),ch),c2=mu_(up(mu_(h2,h2)/24),ch);
  double ln; { I e=exp_i(h); double ta=mu_(t0.hi,e.hi),tb=mu_(it.hi,e.hi); ln=mx(ta,tb); } /* e^{|log t|} <= ln */ double lni=inv(pt(ln)).hi,cx=au(ln,lni)/2,sx=up(ln-dn(1/ln))/2;
  double n1=au(A1,mu_(h,M0)),n2=au(A2,au(mu_(h,M1),mu_(h2/2,P0))),e=au(mu_(2,au(mu_(cx,W.eT),mu_(sx,W.eR))),au(mu_(h,M2),au(mu_(c1,au(P1,P2)),au(mu_(s1,au(M0,au(M1,M2))),mu_(c2,P0)))));
  o.r=au(o.r,au(au(mu_(2,mu_(n1,n2)),mu_(n2,n2)),au(mu_(2,mu_(au(n0,au(n1,n2)),e)),mu_(e,e)))); }

// ---------------------------------------------------------------- scalar polynomials: single entries, for the non-triviality conditions
struct P { CI c[10]; bool nz[10]; double r; double n0,n1,n2; };
static void bounds(P&p,const Frame&F){ const double*R=F.rho; p.n0=p.nz[0]?cmag(p.c[0]):0; double s=0; for(int t=0;t<3;t++) if(p.nz[1+t]) s=au(s,mu_(cmag(p.c[1+t]),R[t])); p.n1=s; s=0; for(int q=0;q<6;q++) if(p.nz[4+q]) s=au(s,mu_(cmag(p.c[4+q]),mu_(R[QA[q]],R[QB[q]]))); p.n2=s; if(!(p.n0<1e60&&p.n1<1e60&&p.n2<1e60&&p.r<1e60)) die("magnitude guard"); }
static P ent(const M&W,int e,const Frame&F){ P p; for(int k=0;k<10;k++){ p.nz[k]=W.nz[k]; p.c[k]=W.nz[k]?W.c[k][e]:cpt(0,0); } p.r=au(W.eT,W.eR); bounds(p,F); return p; }   // |entry of E| <= nu(T)+nu(R)
static void pzero(P&p){ for(int i=0;i<10;i++){ p.c[i]=cpt(0,0); p.nz[i]=false; } p.r=0; p.n0=p.n1=p.n2=0; }
static inline double psup(const P&p){ return au(au(p.n0,p.n1),au(p.n2,p.r)); }
static inline double pinf(const P&p){ return dn(cmig(p.c[0])-au(p.n1,au(p.n2,p.r))); }
static inline void acc(P&o,int i,CI v){ if(o.nz[i]) o.c[i]=o.c[i]+v; else { o.c[i]=v; o.nz[i]=true; } }
// o += x*y
static void addmul(P&o,const P&x,const P&y){
  if(x.nz[0]) for(int j=0;j<10;j++) if(y.nz[j]) acc(o,j,x.c[0]*y.c[j]);
  for(int i=1;i<10;i++) if(x.nz[i]&&y.nz[0]) acc(o,i,x.c[i]*y.c[0]);
  for(int i=1;i<4;i++) if(x.nz[i]) for(int j=1;j<4;j++) if(y.nz[j]) acc(o,PROD[i][j],x.c[i]*y.c[j]);
  double hi=au(au(mu_(x.n1,y.n2),mu_(x.n2,y.n1)),mu_(x.n2,y.n2));
  o.r=au(o.r,au(hi,au(mu_(x.r,psup(y)),mu_(au(x.n0,au(x.n1,x.n2)),y.r)))); }
static void psub(P&o,const P&x,const P&y,const Frame&F){ for(int i=0;i<10;i++){ o.nz[i]=x.nz[i]||y.nz[i]; o.c[i]=x.c[i]-y.c[i]; } o.r=au(x.r,y.r); bounds(o,F); }
// ---------------------------------------------------------------- words
struct Wd { vector<signed char> l; int inG; int shape; int k; };   // letters 0..3; shape: 0 generic, 1 H-type, 2 pure power of g
static vector<Wd> words;
static vector<signed char> red(const vector<signed char>&w){ vector<signed char> r; for(auto c:w){ if(!r.empty()&&r.back()==(c^1)) r.pop_back(); else r.push_back(c); } return r; }
static vector<signed char> winv(const vector<signed char>&w){ vector<signed char> r(w.rbegin(),w.rend()); for(auto&c:r) c^=1; return r; }
static vector<signed char> cat(vector<signed char> a,const vector<signed char>&b){ a.insert(a.end(),b.begin(),b.end()); return a; }
// can the reduced word be 1 ?  returns true only if elementary algebra forbids it (torsion-free Kleinian, f,g do not commute)
static bool never1(const vector<signed char>&w){ size_t i=0,j=w.size(); while(j>=i+2&&w[i]==(w[j-1]^1)){ i++; j--; } vector<signed char> c(w.begin()+i,w.begin()+j); if(c.empty()) return false;
  // syllables, cyclically merged
  vector<std::pair<int,long>> s; for(auto x:c){ int g=x>>1; long e=(x&1)?-1:1; if(!s.empty()&&s.back().first==g) s.back().second+=e; else s.push_back({g,e}); }
  if(s.size()>1&&s.front().first==s.back().first){ s.front().second+=s.back().second; s.pop_back(); if(s.front().second==0) return false; }
  if(s.size()<=2) return true; if(s.size()!=4) return false; long p=s[0].second,q=s[1].second,r=s[2].second,t=s[3].second;
  if(p==-r&&(q==t||q==-t)) return true; if(q==-t&&(p==r||p==-r)) return true; if(p==r&&q==t) return true; return false; }
static vector<signed char> root(const vector<signed char>&w){ size_t i=0,j=w.size(); while(j>=i+2&&w[i]==(w[j-1]^1)){ i++; j--; } size_t n=j-i; for(size_t p=1;p<=n;p++) if(n%p==0){ bool ok=true; for(size_t q=i+p;q<j&&ok;q++) ok=w[q]==w[q-p]; if(ok){ vector<signed char> r(w.begin(),w.begin()+i+p); r.insert(r.end(),w.begin()+j,w.end()); return red(r); } } return w; }

// ---------------------------------------------------------------- the checker state for the current box
struct Node { Gens G; bool ready=false; R2 Nref,Ng; vector<int> cid; vector<M> cm; };
static Node nd; static long nrows=0,nmats=0;
static void matrix(const vector<signed char>&w,M&o){ if(w.empty()) die("empty word"); o=nd.G.l[(int)w[0]]; M t; for(size_t i=1;i<w.size();i++){ mmul(t,o,nd.G.l[(int)w[i]],nd.G.F); o=t; } nmats+=w.size(); }
static void prepare(const Box&B){ nd.ready=true; nd.cid.clear(); nd.cm.clear(); gens(B,nd.G); rzero(nd.Nref); if(CB){ M t; mmul(t,nd.G.l[0],nd.G.l[0],nd.G.F); Nform(t,1,nd.G.F,nd.Nref); } else Nform(nd.G.l[0],1,nd.G.F,nd.Nref); rzero(nd.Ng); Nform(nd.G.l[2],1,nd.G.F,nd.Ng); }
static const M& wmat(int id){ for(size_t i=0;i<nd.cid.size();i++) if(nd.cid[i]==id) return nd.cm[i]; nd.cid.push_back(id); nd.cm.emplace_back(); matrix(words[id].l,nd.cm.back()); return nd.cm.back(); }
static bool noncomm_num(const M&w,const M&x){ const Frame&F=nd.G.F; P d,w0=ent(w,0,F),w1=ent(w,1,F),w2=ent(w,2,F),w3=ent(w,3,F),x1=ent(x,1,F),x2=ent(x,2,F); psub(d,w0,w3,F); if(pinf(d)>0) return true; P u,v,e; pzero(u); addmul(u,w2,x1); bounds(u,F); pzero(v); addmul(v,w1,x2); bounds(v,F); psub(e,u,v,F); return pinf(e)>0; }
static bool nonid_num(const M&w){ const Frame&F=nd.G.F; P w0=ent(w,0,F); if(pinf(ent(w,1,F))>0||pinf(ent(w,2,F))>0) return true; P d,w3=ent(w,3,F); psub(d,w0,w3,F); if(pinf(d)>0) return true; P p=w0; p.c[0]=w0.c[0]-cpt(1,0); bounds(p,F); if(!(pinf(p)>0)) return false; p.c[0]=w0.c[0]+cpt(1,0); bounds(p,F); return pinf(p)>0; }
// case B: does the word represent an element of Gamma (all maximal f-syllables even) ?
static bool inGamma(const vector<signed char>&w){ if(!CB) return true; int run=0; size_t n=w.size(); for(size_t i=0;i<=n;i++){ if(i<n&&w[i]<2) run++; else { if(run%2) return false; run=0; } } return true; }
// root of w inside Gamma = <f,g>: in case B the letters 0,1 are F^+-1 with f=F^2, so the root is taken over the letters f,g
static vector<signed char> rootG(const vector<signed char>&w){ if(!CB) return root(w); if(!inGamma(w)) die("rootG"); vector<signed char> c; for(size_t i=0;i<w.size();i++){ c.push_back(w[i]); if(w[i]<2){ if(i+1>=w.size()||w[i+1]!=w[i]) die("rootG"); i++; } }
  auto r=root(c); vector<signed char> e; for(auto x:r){ e.push_back(x); if(x<2) e.push_back(x); } return e; }
// w in Gamma, w=r^j with r in Gamma, does not commute with letter x (x=0: f, x=2: g): certified on w itself, or on r (Gamma is torsion-free)
static bool root_noncomm(int id,int x){ const auto&w=words[id].l; if(noncomm_num(wmat(id),nd.G.l[x])) return true; auto r=rootG(w); vector<signed char> l(1,(signed char)x); auto c=red(cat(cat(r,l),cat(winv(r),winv(l)))); if(never1(c)) return true; if(r.size()==w.size()) return false; M m; matrix(r,m); return noncomm_num(m,nd.G.l[x]); }
static bool root_nonid(int id){ const auto&w=words[id].l; auto r=root(w); if(never1(r)) return true; if(nonid_num(wmat(id))) return true; if(r.size()==w.size()) return false; M m; matrix(r,m); return nonid_num(m); }
struct Rd { // input
  unsigned char b[1<<16]; size_t n=0,p=0; int get(){ if(p==n){ n=fread(b,1,sizeof b,stdin); p=0; if(n==0) return -1; } return b[p++]; }
  int need(){ int c=get(); if(c<0) die("unexpected end of stream"); return c; } unsigned vi(){ unsigned x=0; int s=0; while(true){ int c=need(); x|=(unsigned)(c&127)<<s; if(!(c&128)) return x; s+=7; if(s>28) die("bad varint"); } }
  double d(){ unsigned char t[8]; for(int i=0;i<8;i++) t[i]=need(); double x; memcpy(&x,t,8); return x; } float f(){ unsigned char t[4]; for(int i=0;i<4;i++) t[i]=need(); float x; memcpy(&x,t,4); return x; } };
static Rd in;

static double absq1(const CI&a,double rho){ return au(cmag(a*a-cpt(1,0)),au(mu_(2,mu_(cmag(a),rho)),mu_(rho,rho))); }   // sup |a^2-1| on |a-centre|<=rho
// largest / smallest admissible base point shift: mu<=(|f12|/|f21|)^2 , mu>=(|g12|/|g21|)^2 on the whole box
static bool mu_hi_ok(double mu){ const Frame&F=nd.G.F; double lo=dn(F.m[6]-F.h[6]); I e=sqr(sqr(exp_i(lo))); if(FT==1){ double s=absq1(cpt(F.m[0],F.m[1]),F.rho[0]); return mu_(mu,mu_(s,s))<=e.lo; } return mu<=e.lo; }
static bool mu_lo_ok(double mu){ const Frame&F=nd.G.F; double lo=dn(F.m[4]-F.h[4]); I e=inv(sqr(sqr(exp_i(lo)))); double r=e.hi; if(GT==1){ double s=absq1(cpt(F.m[2],F.m[3]),F.rho[1]); r=mu_(r,mu_(s,s)); } return r<=mu; }
// add lam * row to acc; the validity of the row on the current box is checked here
static void addrow(R2&S,char t){ nrows++; const Frame&F=nd.G.F;
  if(t=='D'){ int code=in.vi(); double lam=in.f(); if(!(lam>0)||!std::isfinite(lam)) die("bad multiplier"); I L=pt(lam); R2 q; rzero(q);
    auto ent2=[&](const M&m,int e,int ka,double s){ // s*|entry|^2 with its own remainder: entry*e^{ka h xi} , bound by moduli
      addabs2(q,m,e,ka,F,pt(s)); P p=ent(m,e,F); double h=F.h[6],ch=exp_i(h).hi,h2=mu_(h,h),n0=p.n0,n1=au(p.n1,mu_(h,p.n0)),n2=au(p.n2,au(mu_(h,p.n1),mu_(h2/2,p.n0))); double ee=au(mu_(ch,p.r),mu_(ch,au(mu_(h,p.n2),au(mu_(h2/2,au(p.n1,p.n2)),mu_(up(mu_(h2,h)/6),p.n0))))); q.r=au(q.r,au(au(mu_(2,mu_(n1,n2)),mu_(n2,n2)),au(mu_(2,mu_(au(n0,au(n1,n2)),ee)),mu_(ee,ee)))); };
    switch(code){ case 0: radd(q,nd.Nref,pt(-1)); q.c=q.c+c2c; break; case 1: radd(q,nd.Nref,pt(1)); q.c=q.c-c2c0; break; case 2: radd(q,nd.Nref,pt(1)); radd(q,nd.Ng,pt(-1)); break; case 3: if(CB) die("D3 in case B"); radd(q,nd.Ng,pt(1)); radd(q,nd.Nref,pt(-1)); break;
      case 4: if(FT!=1) die("D4"); ent2(nd.G.l[0],1,1,1); ent2(nd.G.l[0],2,-1,-1); break; case 5: if(GT!=1) die("D5"); ent2(nd.G.l[2],2,-1,1); ent2(nd.G.l[2],1,1,-1); break;
      case 6: if(CB) die("D6 in case B"); if(FT==1&&GT==1){ q.c=pt(F.m[0])-pt(F.m[2]); q.g[0]=pt(F.h[0]); q.g[2]=pt(-F.h[2]); } else if(FT==0&&GT==0){ q.c=pt(GS*F.m[3])-pt(F.m[1]); q.g[1]=pt(-F.h[1]); q.g[3]=pt(GS*F.h[3]); } else die("D6 in a mixed chart"); break;
      default: die("unknown domain row"); }
    radd(S,q,L); return; }
  int id=in.vi(); if(id>=(int)words.size()) die("unknown word"); const Wd&W=words[id];
  if(t=='W'){ double mu=in.f(); double lam=in.f(); if(!(lam>0)||!std::isfinite(lam)||!(mu>1e-6)||!(mu<1e6)) die("bad multiplier"); if(!W.inG) die("W row for a word outside Gamma");
    if(mu>1){ if(CB) die("mu>1 in case B"); if(!mu_hi_ok(mu)) die("mu too large"); if(!root_noncomm(id,0)) die("w may commute with f"); }
    else if(mu<1||CB){ if(mu<1&&!mu_lo_ok(mu)) die("mu too small"); if(!root_noncomm(id,2)) die("w may commute with g"); }
    else if(!root_nonid(id)) die("w may be trivial");
    R2 q; rzero(q); Nform(wmat(id),mu,F,q); radd(q,nd.Nref,pt(-1)); radd(S,q,pt(lam)); return; }
  if(t=='H'||t=='G'){ double lam=in.f(); if(!(lam>0)||!std::isfinite(lam)) die("bad multiplier"); if(!CB) die("H/G row in case A"); R2 q; rzero(q); if(t=='H'){ if(W.shape!=1) die("not an H word"); Nform(wmat(id),1,F,q); radd(q,nd.Nref,pt(-1)); } else { if(W.shape!=2) die("not a power of g"); Nform(wmat(id),1,F,q); radd(q,nd.Ng,pt(-1)); } radd(S,q,pt(lam)); return; }
  if(t=='E'){ int code=in.need(); double lam=in.f(); if(!(lam>0)||!std::isfinite(lam)) die("bad multiplier"); int e=code>>2, im=(code>>1)&1; double sg=(code&1)?1:-1; if(e>3) die("bad entry"); if(!W.inG) die("E row for a word outside Gamma");
    { R2 q; rzero(q); Nform(wmat(id),1,F,q); radd(q,nd.Nref,pt(-1)); if(!(rsup(q)<0)) die("E row: word is not short on the box"); }
    M cm; const M*m; if(CB){ vector<signed char> g(1,2); auto c=red(cat(cat(W.l,g),cat(winv(W.l),winv(g)))); if(c.empty()) die("trivial commutator"); matrix(c,cm); m=&cm; } else m=&wmat(id);
    P d=ent(*m,0,F); double s=1;
    /* case B: w commutes with g in Gamma, so [w,g]=+-1 in SL2; -1 would give w g w^-1=-g, tr g=0, g of order 2, impossible: s=+1 */
    if(!CB){ s=(d.c[0].re.lo+d.c[0].re.hi>0)?1:-1; /* exclude m = -s : s*Re m11 > -1 on the box */ I sr=pt(s)*d.c[0].re; if(!(dn(sr.lo-au(d.n1,au(d.n2,d.r)))>-1)) die("E row: sign not determined"); }
    /* D W D^{-1}=s iff W=s */ P p=ent(*m,e,F); R2 q; rzero(q); const CI&c0=p.c[0]; q.c=im?c0.im:c0.re; if(!im&&(e==0||e==3)) q.c=q.c-pt(s);
    for(int i=0;i<7;i++){ int v=i<4?i>>1:2; if(!p.nz[1+v]) continue; const CI&x=p.c[1+v]; I X=pt(F.h[i]); bool y=i==1||i==3||i==5; q.g[i]=!y?(im?x.im:x.re)*X:(im?x.re*X:-(x.im*X)); } q.r=au(p.n2,p.r); radd(S,q,pt(sg*lam)); return; }
  die("unknown row type"); }
static void rows(R2&S){ int n=in.need(); for(int i=0;i<n;i++) addrow(S,(char)in.need()); }

// the root box must contain the parameter domain of the region (CERT2.md)
static void rootcheck(const Box&B){ const double PI2=0x1.921fb54442d19p+0; /* > pi/2 */ I ch=cosh_i(Cc/2),sh=sinh_i(Cc/2),st=sin_i(TH0/2),ct=cos_i(TH0/2); double qf=CB?4:2; bool ok=true; auto need=[&](bool b){ if(!b) ok=false; };
  if(FT==0){ need(B.lo[0]<=(CB?C0/4:0)); need(B.hi[0]>=up(Cc/qf)); need(B.lo[1]<=(CB?0:dn(TH0/2))); need(B.hi[1]>=(CB?PI2/2:PI2)); }
  else { need(!CB); need(B.lo[0]<=ct.lo); need(B.hi[0]>=ch.hi); need(B.lo[1]<=0); need(B.hi[1]>=(sh*st).hi); }
  if(CB){ need(B.lo[6]==0&&B.hi[6]==0); } else if(FT==0){ need(B.lo[6]<=0); need((sinh_i(B.hi[6])*st).lo>=sh.hi); } else { need(exp_i(B.lo[6]).hi<=sinh_i(C0/2).lo); need(B.hi[6]>=up(Cc/2)); }
  if(GT==0){ need(B.lo[2]<=0); need(B.hi[2]>=up(Cc/2)); if(GS>0){ need(B.lo[3]<=dn(TH0/2)); need(B.hi[3]>=PI2); } else { need(B.lo[3]<=-PI2); need(B.hi[3]>=-dn(TH0/2)); } need(B.lo[4]<=0); need((sinh_i(B.hi[4])*st).lo>=sh.hi); }
  else { need(B.lo[2]<=ct.lo); need(B.hi[2]>=ch.hi); need(B.lo[3]<=-(sh*st).hi); need(B.hi[3]>=(sh*st).hi); need(exp_i(B.lo[4]).hi<=(CB?0.03:sinh_i(C0/2).lo)); need(B.hi[4]>=up(Cc/2)); }
  need(B.lo[5]<=-PI2); need(B.hi[5]>=PI2); if(!ok) die("root box"); }

int main(int argc,char**argv){ string mode="tasks",boxes,out,logf; CB=false; Cc=0;C0=0; for(int i=1;i<argc;i++){ string s=argv[i]; auto e=s.find('='); string k=s.substr(0,e),v=s.substr(e+1); if(k=="c") Cc=atof(v.c_str()); else if(k=="c0") C0=atof(v.c_str()); else if(k=="B") CB=atoi(v.c_str()); else if(k=="ft") FT=atoi(v.c_str()); else if(k=="gt") GT=atoi(v.c_str()); else if(k=="gs") GS=atoi(v.c_str()); else if(k=="th0") TH0=atof(v.c_str()); else if(k=="mode") mode=v; else if(k=="boxes") boxes=v; else if(k=="out") out=v; else if(k=="log") logf=v; else die("bad argument"); }
  if(!(Cc>C0&&C0>=0.104&&Cc<=1)) die("cutoffs"); c2c=pt(2)*cosh_i(Cc); c2c0=pt(2)*cosh_i(C0);
  if((FT!=0&&FT!=1)||(GT!=0&&GT!=1)||(GS!=1&&GS!=-1)||!(TH0>=0.05&&TH0<=3)||(CB&&FT==1)) die("chart");
  if(in.need()!='M') die("header"); if((in.need()!=0)!=CB) die("case mismatch"); if(in.d()!=Cc||in.d()!=C0) die("cutoff mismatch"); if(in.need()!='V'||in.need()!=FT||in.need()!=GT||in.need()!=(GS>0?1:0)||in.d()!=TH0) die("chart mismatch");
  vector<Box> bx; if(mode=="tasks"){ FILE*f=fopen(boxes.c_str(),"r"); if(!f) die("boxes file"); char tag[8]; int id; while(fscanf(f,"%7s %d",tag,&id)==2){ Box B; for(int j=0;j<7;j++) if(fscanf(f,"%la %la",&B.lo[j],&B.hi[j])!=2) die("boxes file"); if((int)bx.size()!=id) die("boxes order"); bx.push_back(B); } fclose(f); }
  FILE*fo=nullptr; if(mode=="top"){ fo=fopen(out.c_str(),"w"); if(!fo) die("out"); } FILE*fl=stdout; if(!logf.empty()){ fl=fopen(logf.c_str(),"a"); if(!fl) die("log"); }
  long tn=0,tk=0; int ntask=0,nopen=0;
  while(true){ int c=in.get(); if(c<0||c=='Q') break; if(c!='T') die("expected task"); int id=in.vi(); Box B; for(int j=0;j<7;j++){ B.lo[j]=in.d(); B.hi[j]=in.d(); } words.clear();
    if(mode=="top") rootcheck(B);
    else { if(id>=(int)bx.size()) die("task index"); if(memcmp(&B,&bx[id],sizeof B)!=0) die("task box differs from the frontier"); }
    vector<Box> st; st.push_back(B); nd.ready=false; long nn=1,nk=0,nx=0; char line[64]; string surv; bool aborted=false;
    while(true){ int t=in.need(); if(t=='Z') break; if(t=='!'){ aborted=true; st.clear(); continue; }
      if(t=='N'){ int n=in.need(); Wd w; for(int i=0;i<n;i++){ int l=in.need(); if(l>3) die("letter"); w.l.push_back(l); } if(n==0||red(w.l).size()!=w.l.size()) die("word not reduced");
        // membership in Gamma: case A always; case B every maximal f-syllable even
        w.inG=inGamma(w.l); w.shape=0; if(CB){ bool pg=true; for(auto x:w.l) if(x<2) pg=false; if(pg) w.shape=2; else if(n>=3&&w.l[0]<2&&w.l[n-1]==(w.l[0]^1)){ bool ok=true; for(int i=1;i<n-1;i++) if(w.l[i]<2) ok=false; if(ok) w.shape=1; } }
        words.push_back(w); continue; }
      if(st.empty()) die("record after the end of the tree"); Box&cur=st.back();
      if(t=='K'){ if(!nd.ready) prepare(cur); R2 S; rzero(S); rows(S); if(!(rsup(S)<0)) die("kill inequality"); st.pop_back(); nd.ready=false; nk++; }
      else if(t=='C'){ if(!nd.ready) prepare(cur); int n=in.need(); Box nb=cur; const Frame&F=nd.G.F; for(int i=0;i<n;i++){ int jj=in.need(),j=jj>>1,sd=jj&1; if(j>6) die("face"); double bd=in.d(); R2 S; rzero(S); S.g[j]=pt(sd?1:-1); rows(S); double v=rsup(S); // s*xi_j <= v
            if(sd){ if(!(up(F.m[j]+up(F.h[j]*v))<=bd)) die("contraction"); nb.hi[j]=mn(nb.hi[j],bd); } else { if(!(dn(F.m[j]-up(F.h[j]*v))>=bd)) die("contraction"); nb.lo[j]=mx(nb.lo[j],bd); } }
          for(int j=0;j<7;j++) if(!(nb.lo[j]<=nb.hi[j])) die("contraction to the empty set"); cur=nb; nd.ready=false; }
      else if(t=='S'){ int j=in.need(); if(j>6) die("split variable"); double m=0.5*(cur.lo[j]+cur.hi[j]); if(!(cur.lo[j]<=m&&m<=cur.hi[j])) die("midpoint"); Box a=cur,b=cur; a.hi[j]=m; b.lo[j]=m; st.pop_back(); st.push_back(a); st.push_back(b); nd.ready=false; nn+=2; }
      else if(t=='O'){ if(mode!="top") die("open leaf in a task"); fprintf(fo,"BOX %d",nopen++); for(int j=0;j<7;j++) fprintf(fo," %a %a",cur.lo[j],cur.hi[j]); fprintf(fo,"\n"); st.pop_back(); nd.ready=false; }
      else if(t=='X'){ nx++; surv+="SURVIVOR "+std::to_string(id); for(int j=0;j<7;j++){ snprintf(line,64," %a %a",cur.lo[j],cur.hi[j]); surv+=line; } surv+="\n"; st.pop_back(); nd.ready=false; }
      else die("unknown record"); }
    if(!st.empty()) die("tree incomplete"); if(aborted){ fprintf(fl,"ABORTED %d\n",id); fflush(fl); continue; }
    fputs(surv.c_str(),fl); fprintf(fl,"OK %d nodes %ld kills %ld survivors %ld\n",id,nn,nk,nx); fflush(fl); tn+=nn; tk+=nk; ntask++; }
  if(fo) fclose(fo); fprintf(stderr,"verified: tasks %d nodes %ld kills %ld open %d rows %ld letter-mults %ld\n",ntask,tn,tk,nopen,nrows,nmats); return 0; }
