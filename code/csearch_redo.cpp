// Untrusted certificate-producing search; its output is checked by verify2.cpp.
// Second-order Taylor forms, linear programming over many words. Rounding is only estimated here; the verifier decides.
// real variables x in [-1,1]^7 : a.re a.im b.re b.im k.re k.im beta
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <chrono>
#include <random>
#include <complex>
#include <map>
using namespace std;
typedef double D;
struct C { D re, im; };
static inline C operator+(C x, C y){ return {x.re+y.re, x.im+y.im}; }
static inline C operator-(C x, C y){ return {x.re-y.re, x.im-y.im}; }
static inline C operator*(C x, C y){ return {x.re*y.re-x.im*y.im, x.re*y.im+x.im*y.re}; }
static inline C operator*(D s, C y){ return {s*y.re, s*y.im}; }
static inline D n2(C x){ return x.re*x.re+x.im*x.im; }
static inline D ab(C x){ return sqrt(n2(x)); }
static inline C inv(C x){ D n=n2(x); return {x.re/n, -x.im/n}; }
static const D PAD=1e-12; static bool CB=false; // CB: case B
static D TH0=0.3, KT=0.6; static int FT=0, GT=0; // chart 2, small angles: FT=1: f by (a, ln|f12|), GT=1: g by (b, ln|g21|, arg g21)
static int GS=1, SMALL=0; // SMALL=1 (chart 1): root restricted to smallest rotation angle <= TH0 (A: that of f; B: that of g)
 // chart 2 region: rotation angles >= TH0, sign GS of theta_g; KT: weight of translation type coordinates in the split
static int CH=1;   // chart 1: (a,b,k,beta); chart 2: u=L_f/2 (case B: L_f/4), v=L_g/2, sigma = complex distance, beta=e^{r_f}

struct Box { D lo[7], hi[7]; };
struct Ctx { D m[7], h[7], rho[3], tau; D bm[7], bh[7], la, ka; };  // bm,bh: box centre and half widths; chart 2: m[4],h[4] belong to s=r_g+r_f, m[6]=e^{r_f}, tau=h(r_f), s = la*x4+ka*x6
// coefficient order: 0 | 1 a 2 b 3 k | 4 aa 5 bb 6 kk 7 ab 8 ak 9 bk  (10,11 padding)
static const int NC=12;
// Splitting w = R + T, R=(w+w^)/2, T=(w-w^)/2, w^ = (w*)^-1 = [[conj d,-conj c],[-conj b,conj a]].  R and T (and their real derivatives) are of
// quaternion type, so the operator norm nu is multiplicative and nu(R)=|(a+conj d, b-conj c)|/2, nu(T)=|(a-conj d, b+conj c)|/2; 2cosh d = 2+4 nu(T)^2.
struct Sp { D t0,r0,t1,r1,t2,r2,eT,eR; D supT()const{return t0+t1+t2+eT;} D supR()const{return r0+r1+r2+eR;} };
struct Mat { alignas(64) D re[4][NC], im[4][NC]; Sp n; D S1,S2,E,V; D iw[8]; /* model of the verifier's interval widths of the centre entries (re, im) */ };  // entries 11 12 21 22 ; S1,S2,E,V: operator norm bounds (sup over the box) of degree 1, 2, remainder, centre
struct Let { // letter: constant matrix and sparse parts
  C m0[4]; int type; // 0 f 1 g
  C m1a[4], m2a[4];           // f: d/da, d2 (coefficient)
  C mb[4], mk[4], mbb[4], mkk[4], mbk[4];
  Sp n;
};
struct Gen { Let l[4]; Ctx c; };
static inline D fro(const C*m){ return sqrt(n2(m[0])+n2(m[1])+n2(m[2])+n2(m[3])); }

static inline void split(C a,C b,C c,C d,D&t,D&r){ D p=a.re-d.re,q=a.im+d.im,u=b.re+c.re,v=b.im-c.im; t=0.5*sqrt(p*p+q*q+u*u+v*v); p=a.re+d.re;q=a.im-d.im;u=b.re-c.re;v=b.im+c.im; r=0.5*sqrt(p*p+q*q+u*u+v*v); }
static inline void splitnorms(const C (*m)[4],Sp&n,const Ctx&c){ // m[0..9] coefficients in the order 0 | a b k | aa bb kk ab ak bk
  D t,r; split(m[0][0],m[0][1],m[0][2],m[0][3],n.t0,n.r0); n.t1=n.r1=n.t2=n.r2=0; const D*h=c.h;
  for(int i=0;i<3;i++){ split(m[1+i][0],m[1+i][1],m[1+i][2],m[1+i][3],t,r); D X=h[2*i],Y=h[2*i+1]; n.t1+=X*t+Y*r; n.r1+=X*r+Y*t; }
  static const int A[6]={0,1,2,0,0,1},B[6]={0,1,2,1,2,2};
  for(int q=0;q<6;q++){ const C*z=m[4+q]; if(z[0].re==0&&z[0].im==0&&z[1].re==0&&z[1].im==0&&z[2].re==0&&z[2].im==0&&z[3].re==0&&z[3].im==0) continue; split(z[0],z[1],z[2],z[3],t,r); D X=h[2*A[q]],Y=h[2*A[q]+1],X2=h[2*B[q]],Y2=h[2*B[q]+1]; D e=X*X2+Y*Y2,o=X*Y2+Y*X2; n.t2+=t*e+r*o; n.r2+=r*e+t*o; } }
static bool setup(const Box&B, Gen&G){
  Ctx&c=G.c;
  for(int i=0;i<7;i++){ c.m[i]=0.5*(B.lo[i]+B.hi[i]); c.h[i]=0.5*(B.hi[i]-B.lo[i])*(1+1e-14)+1e-15; }
  memcpy(c.bm,c.m,sizeof c.m); memcpy(c.bh,c.h,sizeof c.h); c.la=1; c.ka=0;
  if(CH==2){ if(c.bh[0]+c.bh[1]>0.7||c.bh[2]+c.bh[3]>0.7||c.bh[4]+c.bh[5]+c.bh[6]>0.9) return false; c.m[4]=c.bm[4]+c.bm[6]; c.h[4]=c.bh[4]+c.bh[6]; c.la=c.bh[4]/c.h[4]; c.ka=c.bh[6]/c.h[4]; c.m[6]=exp(c.bm[6]); c.h[6]=c.bh[6]*c.m[6]; c.tau=c.bh[6]; }
  for(int t=0;t<3;t++) c.rho[t]=sqrt(c.h[2*t]*c.h[2*t]+c.h[2*t+1]*c.h[2*t+1])*(1+1e-14);
  D be=c.m[6]; c.tau=c.h[6]/be; if(!(c.tau<0.7)) return false;
  C one={1,0}, z={0,0}; D ib=1/be; D eT=0,eR=0,fT=0,fR=0;
  C f0[4],f1[4],f2[4],g0[4],gb[4],gk[4],gbb[4],gkk[4],gbk[4];
  if(CH==1){
    C a={c.m[0],c.m[1]}, b={c.m[2],c.m[3]}, k={c.m[4],c.m[5]}; D s=c.rho[2]/ab(k), u=c.rho[1]; if(!(s<0.7)) return false;
    C a2=a*a-one, ik=inv(k), q=(b*b-one)*ik;
    C x0[4]={a,{be,0},ib*a2,a}, x1[4]={one,z,(2*ib)*a,one}, x2[4]={z,z,{ib,0},z}; memcpy(f0,x0,sizeof f0); memcpy(f1,x1,sizeof f0); memcpy(f2,x2,sizeof f0);
    C y0[4]={b,be*q,ib*k,b}, yb[4]={one,(2*be)*(b*ik),z,one}, yk[4]={z,(-be)*(q*ik),{ib,0},z}, ybb[4]={z,be*ik,z,z}, ykk[4]={z,be*(q*ik*ik),z,z}, ybk[4]={z,(-2*be)*(b*ik*ik),z,z};
    memcpy(g0,y0,sizeof f0); memcpy(gb,yb,sizeof f0); memcpy(gk,yk,sizeof f0); memcpy(gbb,ybb,sizeof f0); memcpy(gkk,ykk,sizeof f0); memcpy(gbk,ybk,sizeof f0);
    D aik=ab(ik), inf=1/(1-s); D e3=be*aik*( ab(b*b-one)*s*s*s + 2*ab(b)*u*s*s + u*u*s )*inf*(1+1e-13); eT=eR=0.5*e3;
  } else {
    // f = [[ch u, be sh u],[sh u/be, ch u]],  g = [[ch v, be e^-s sh v],[e^s sh v/be, ch v]]
    auto chsh=[&](D x,D y,C&ch,C&sh){ D cx=cosh(x),sx=sinh(x),cy=cos(y),sy=sin(y); ch={cx*cy,sx*sy}; sh={sx*cy,cx*sy}; };
    D es=exp(c.m[4]); C e1={es*cos(c.m[5]),es*sin(c.m[5])}, e2=inv(e1);   // e^s, e^-s
    if(FT==0){ C cu,su; chsh(c.m[0],c.m[1],cu,su); C x0[4]={cu,be*su,ib*su,cu}, x1[4]={su,be*cu,ib*cu,su}; memcpy(f0,x0,sizeof f0); memcpy(f1,x1,sizeof f0); for(int e=0;e<4;e++) f2[e]=0.5*f0[e];
      // Lagrange bounds of the third order remainders of the pairs (a -+ conj d, b +- conj c)/2, by variables (Re u, Im u) resp. (Re v, Im v, rho=Re s-ln be, Im s)
      D h0=c.h[0],h1=c.h[1],X=fabs(c.m[0])+h0, r0=fabs(c.bm[6]), CX=cosh(X),SX=sinh(X),Cr=cosh(r0),Sr=sinh(r0); D w[4]={h1*h1*h1/6,h0*h1*h1/2,h0*h0*h1/2,h0*h0*h0/6};
      for(int i=0;i<4;i++){ D ev=(i&1)?CX:SX, od=(i&1)?SX:CX; /* i derivatives in Re u */ fT+=w[i]*(ev*sqrt(1+Cr*Cr)+Sr*od); fR+=w[i]*(od+od*Cr+ev*Sr); } }
    else { C a={c.m[0],c.m[1]}; C x0[4]={a,{be,0},ib*(a*a-one),a}, x1[4]={one,z,(2*ib)*a,one}, x2[4]={z,z,{ib,0},z}; memcpy(f0,x0,sizeof f0); memcpy(f1,x1,sizeof f0); memcpy(f2,x2,sizeof f0); }
    if(GT==0){ C cv,sv; chsh(c.m[2],c.m[3],cv,sv);
      C p=be*e2, q=ib*e1; C y0[4]={cv,p*sv,q*sv,cv}, yb[4]={sv,p*cv,q*cv,sv}, yk[4]={z,-1.0*(p*sv),q*sv,z}, ykk[4]={z,0.5*(p*sv),0.5*(q*sv),z}, ybk[4]={z,-1.0*(p*cv),q*cv,z};
      memcpy(g0,y0,sizeof f0); memcpy(gb,yb,sizeof f0); memcpy(gk,yk,sizeof f0); memcpy(gkk,ykk,sizeof f0); memcpy(gbk,ybk,sizeof f0); for(int e=0;e<4;e++) gbb[e]=0.5*g0[e];
      D h[4]={c.h[2],c.h[3],c.h[4],c.h[5]}, X=fabs(c.m[2])+h[0], P=fabs(c.bm[4])+h[2], CX=cosh(X),SX=sinh(X),CP=cosh(P),SP=sinh(P); static const D fac[4]={1,1,2,6};
      for(int i=0;i<=3;i++) for(int j=0;i+j<=3;j++) for(int k=0;i+j+k<=3;k++){ int l=3-i-j-k; D w=1; for(int q=0;q<i;q++) w*=h[0]; for(int q=0;q<j;q++) w*=h[1]; for(int q=0;q<k;q++) w*=h[2]; for(int q=0;q<l;q++) w*=h[3]; w/=fac[i]*fac[j]*fac[k]*fac[l];
        D ev=(i&1)?CX:SX, od=(i&1)?SX:CX, pc=(k&1)?SP:CP, ps=(k&1)?CP:SP; bool diag=(k==0&&l==0);
        eT+=w*((diag?ev:0)+pc*ev+ps*od); eR+=w*((diag?od:0)+pc*od+ps*ev); } }
    else { C b={c.m[2],c.m[3]}, p=be*e2, q=ib*e1, B1=b*b-one; C y0[4]={b,p*B1,q,b}, yb[4]={one,(2.0*p)*b,z,one}, yk[4]={z,-1.0*(p*B1),q,z}, ybb[4]={z,p,z,z}, ykk[4]={z,0.5*(p*B1),0.5*q,z}, ybk[4]={z,(-2.0*p)*b,z,z};
      memcpy(g0,y0,sizeof f0); memcpy(gb,yb,sizeof f0); memcpy(gk,yk,sizeof f0); memcpy(gbb,ybb,sizeof f0); memcpy(gkk,ykk,sizeof f0); memcpy(gbk,ybk,sizeof f0);
      D u=c.rho[1], d=c.rho[2], bs=ab(b)+u, Bs=ab(B1)+2*ab(b)*u+u*u, ex=exp(c.h[4]); eT=eR=0.5*ex*( ab(q)*d*d*d/6 + ab(p)*(d*d*d*Bs/6+d*d*bs*u+d*u*u) ); }
    fT*=1+1e-12; fR*=1+1e-12; eT*=1+1e-12; eR*=1+1e-12;
  }
  C cf[10][4]; C z4[4]={z,z,z,z};
  for(int sg=0;sg<2;sg++){ D e=sg?-1:1; auto cp=[&](C*o,const C*m){ o[0]=m[0]; o[1]=e*m[1]; o[2]=e*m[2]; o[3]=m[3]; };
    Let&f=G.l[sg]; f.type=0; cp(f.m0,f0); cp(f.m1a,f1); cp(f.m2a,f2); for(int t=0;t<10;t++) memcpy(cf[t],z4,sizeof z4); memcpy(cf[0],f.m0,sizeof z4); memcpy(cf[1],f.m1a,sizeof z4); memcpy(cf[4],f.m2a,sizeof z4); splitnorms(cf,f.n,c); f.n.eT=fT+1e-15*(1+be+ib); f.n.eR=fR+1e-15*(1+be+ib);
    Let&g=G.l[2+sg]; g.type=1; cp(g.m0,g0); cp(g.mb,gb); cp(g.mk,gk); cp(g.mbb,gbb); cp(g.mkk,gkk); cp(g.mbk,gbk); for(int t=0;t<10;t++) memcpy(cf[t],z4,sizeof z4); memcpy(cf[0],g.m0,sizeof z4); memcpy(cf[2],g.mb,sizeof z4); memcpy(cf[3],g.mk,sizeof z4); memcpy(cf[5],g.mbb,sizeof z4); memcpy(cf[6],g.mkk,sizeof z4); memcpy(cf[9],g.mbk,sizeof z4); splitnorms(cf,g.n,c); D mg=ab(g0[1])+ab(g0[2])+1; g.n.eT=eT+1e-15*mg; g.n.eR=eR+1e-15*mg;
  }
  return true;
}
// out += x * constant matrix entry handling
static inline void mulconst(const Mat&A,const C*m,Mat&R){
  for(int r=0;r<2;r++) for(int c=0;c<2;c++){
    const D*ar=A.re[2*r],*ai=A.im[2*r],*br=A.re[2*r+1],*bi=A.im[2*r+1]; D xr=m[c].re,xi=m[c].im,yr=m[2+c].re,yi=m[2+c].im;
    D*o=R.re[2*r+c],*p=R.im[2*r+c];
    for(int t=0;t<NC;t++){ o[t]=ar[t]*xr-ai[t]*xi+br[t]*yr-bi[t]*yi; p[t]=ar[t]*xi+ai[t]*xr+br[t]*yi+bi[t]*yr; }
  }
}
// R[to] += A[from]*m
static inline void addterm(const Mat&A,int from,const C*m,Mat&R,int to){
  for(int r=0;r<2;r++) for(int c=0;c<2;c++){
    D ar=A.re[2*r][from],ai=A.im[2*r][from],br=A.re[2*r+1][from],bi=A.im[2*r+1][from]; const C&x=m[c],&y=m[2+c];
    R.re[2*r+c][to]+=ar*x.re-ai*x.im+br*y.re-bi*y.im; R.im[2*r+c][to]+=ar*x.im+ai*x.re+br*y.im+bi*y.re; } }
static inline void norms(Mat&R,const Ctx&c){
  C m[10][4]; for(int t=0;t<10;t++) for(int e=0;e<4;e++) m[t][e]={R.re[e][t],R.im[e][t]}; splitnorms(m,R.n,c);
  const Sp&n=R.n; R.V=n.t0+n.r0; R.S1=n.t1+n.r1; R.S2=n.t2+n.r2; R.E=n.eT+n.eR; }
static inline void mulletter(const Mat&A,const Let&l,Mat&R,const Ctx&c){
  mulconst(A,l.m0,R);
  { D t[8]; for(int i=0;i<2;i++) for(int j=0;j<2;j++){ D wr=0,wi=0; for(int k=0;k<2;k++){ int e=2*i+k; D lr=fabs(l.m0[2*k+j].re),li=fabs(l.m0[2*k+j].im),x=A.iw[2*e],y=A.iw[2*e+1],m=(fabs(A.re[e][0])+fabs(A.im[e][0]))*(lr+li)*3e-15; wr+=x*lr+y*li+m; wi+=x*li+y*lr+m; } t[2*(2*i+j)]=wr; t[2*(2*i+j)+1]=wi; } memcpy(R.iw,t,sizeof t); }
  if(l.type==0){
    addterm(A,0,l.m1a,R,1); addterm(A,1,l.m1a,R,4); addterm(A,2,l.m1a,R,7); addterm(A,3,l.m1a,R,8); addterm(A,0,l.m2a,R,4);
  } else {
    addterm(A,0,l.mb,R,2); addterm(A,1,l.mb,R,7); addterm(A,2,l.mb,R,5); addterm(A,3,l.mb,R,9);
    addterm(A,0,l.mk,R,3); addterm(A,1,l.mk,R,8); addterm(A,2,l.mk,R,9); addterm(A,3,l.mk,R,6);
    addterm(A,0,l.mbb,R,5); addterm(A,0,l.mkk,R,6); addterm(A,0,l.mbk,R,9);
  }
  const Sp&x=A.n,&y=l.n; D yT=y.supT(),yR=y.supR(),xT=x.t0+x.t1+x.t2,xR=x.r0+x.r1+x.r2, ru=2e-15*(xT+xR)*(yT+yR);
  R.n.eT=x.eT*yR+x.eR*yT+xR*y.eT+xT*y.eR + x.r1*y.t2+x.t1*y.r2+x.r2*y.t1+x.t2*y.r1+x.r2*y.t2+x.t2*y.r2+ru;
  R.n.eR=x.eR*yR+x.eT*yT+xR*y.eR+xT*y.eT + x.r1*y.r2+x.t1*y.t2+x.r2*y.r1+x.t2*y.t1+x.r2*y.r2+x.t2*y.t2+ru;
  norms(R,c);
}
static inline void letmat(const Let&l,Mat&R,const Ctx&c){
  memset(R.re,0,sizeof R.re); memset(R.im,0,sizeof R.im);
  for(int e=0;e<4;e++){ auto put=[&](int t,const C*m){ R.re[e][t]=m[e].re; R.im[e][t]=m[e].im; };
    put(0,l.m0); if(l.type==0){ put(1,l.m1a); put(4,l.m2a); } else { put(2,l.mb); put(3,l.mk); put(5,l.mbb); put(6,l.mkk); put(9,l.mbk); } }
  for(int e=0;e<4;e++) R.iw[2*e]=R.iw[2*e+1]=3e-15*(fabs(l.m0[e].re)+fabs(l.m0[e].im));
  R.n.eT=l.n.eT; R.n.eR=l.n.eR; norms(R,c);
}
// quadratic form in x with remainder
struct Q { D c,g[7],H[7][7],e; };
struct Row { D c, g[7]; };
static inline Row upper(const Q&q){ Row r; D s=q.c+q.e; for(int i=0;i<7;i++){ r.g[i]=q.g[i]; if(q.H[i][i]>0) s+=q.H[i][i]; for(int j=i+1;j<7;j++) s+=fabs(q.H[i][j]); } r.c=s; return r; }
static inline D lowconst(const Q&q){ D s=q.c-q.e; for(int i=0;i<7;i++){ if(q.H[i][i]<0) s+=q.H[i][i]; for(int j=i+1;j<7;j++) s-=fabs(q.H[i][j]); } return s; }
static inline D l1(const Row&r){ D s=0; for(int i=0;i<7;i++) s+=fabs(r.g[i]); return s; }
// q += sum of weights w[e] * t^{pe} |W_e|^2 ; w12 multiplies t^2, w21 multiplies t^-2
static inline void addform0(const Mat&W,const D*w,Q&q,const Ctx&c){
  // complex inner products weighted
  C p[4]={{0,0},{0,0},{0,0},{0,0}}, pd[4]={{0,0},{0,0},{0,0},{0,0}}; D G[3]={0,0,0}; C Gx[3]={{0,0},{0,0},{0,0}}; C qq[6]={{0,0},{0,0},{0,0},{0,0},{0,0},{0,0}};
  D c12=0,c21=0,wm=0;
  for(int e=0;e<4;e++){ D ww=w[e]; if(ww==0) continue; wm=max(wm,fabs(ww)); const D*r=W.re[e],*i=W.im[e];
    auto ip=[&](int s,int t)->C{ return { r[s]*r[t]+i[s]*i[t], r[s]*i[t]-i[s]*r[t] }; };
    D v=ww*(r[0]*r[0]+i[0]*i[0]); p[0].re+=v; if(e==1) c12=v; if(e==2) c21=v;
    for(int t=1;t<4;t++){ C x=ww*ip(0,t); p[t]=p[t]+x; if(e==1) pd[t]=pd[t]+x; else if(e==2) pd[t]=pd[t]-x; G[t-1]+=ww*(r[t]*r[t]+i[t]*i[t]); }
    Gx[0]=Gx[0]+ww*ip(1,2); Gx[1]=Gx[1]+ww*ip(1,3); Gx[2]=Gx[2]+ww*ip(2,3);
    for(int t=0;t<6;t++) qq[t]=qq[t]+ww*ip(0,4+t); }
  const D*h=c.h; D tau=c.tau;
  q.c+=p[0].re;
  for(int t=0;t<3;t++){ D X=h[2*t],Y=h[2*t+1];
    q.g[2*t]+=2*p[t+1].re*X; q.g[2*t+1]-=2*p[t+1].im*Y;
    q.H[2*t][2*t]+=(G[t]+2*qq[t].re)*X*X; q.H[2*t+1][2*t+1]+=(G[t]-2*qq[t].re)*Y*Y; q.H[2*t][2*t+1]-=4*qq[t].im*X*Y;
    q.H[2*t][6]+=4*tau*pd[t+1].re*X; q.H[2*t+1][6]-=4*tau*pd[t+1].im*Y; }
  static const int I[3]={0,0,1},K[3]={1,2,2};
  for(int s=0;s<3;s++){ int i=2*I[s],j=2*K[s]; C g=Gx[s],z=qq[3+s];
    q.H[i][j]+=2*(g.re+z.re)*h[i]*h[j]; q.H[i+1][j+1]+=2*(g.re-z.re)*h[i+1]*h[j+1];
    q.H[i][j+1]+=-2*(g.im+z.im)*h[i]*h[j+1]; q.H[i+1][j]+=2*(g.im-z.im)*h[i+1]*h[j]; }
  q.g[6]+=2*tau*(c12-c21); q.H[6][6]+=CH==2?2*tau*tau*(c12+c21):tau*tau*(c12+3*c21);
  { D z=0; for(int e=0;e<4;e++) z+=fabs(w[e])*(fabs(W.re[e][0])*W.iw[2*e]+fabs(W.im[e][0])*W.iw[2*e+1]); q.e+=20*z; }   // rounding in the verifier (constant and linear terms)
  // third order remainder (Frobenius bounds, weight max wm); t-factors on the 12 and 21 entries
  if(w[0]==1&&w[3]==1){ // N-type: 2+|a-conj d|^2+|t b+conj c/t|^2, t=t0(1+tau xi)
    D t0=sqrt(w[1]), it=1/t0; auto pr=[&](int q,D&tt,D&rr,D&bm,D&bp){ C a={W.re[0][q],W.im[0][q]},b={t0*W.re[1][q],t0*W.im[1][q]},cc={it*W.re[2][q],it*W.im[2][q]},d={W.re[3][q],W.im[3][q]}; split(a,b,cc,d,tt,rr); tt*=2; rr*=2; D x=b.re-cc.re,y=b.im+cc.im; bm=sqrt(x*x+y*y); x=b.re+cc.re; y=b.im-cc.im; bp=sqrt(x*x+y*y); };
    static const int AA[6]={0,1,2,0,0,1},BB[6]={0,1,2,1,2,2};
    if(CH==2){ D n0,rr,tt,bm,bp,M0,P0,A1=0,A2=0,M1=0,M2=0,P1=0,P2=0; pr(0,n0,rr,M0,P0);
      for(int i=0;i<3;i++){ pr(1+i,tt,rr,bm,bp); D X=h[2*i],Y=h[2*i+1]; A1+=X*tt+Y*rr; M1+=X*bm+Y*bp; P1+=X*bp+Y*bm; }
      for(int q=0;q<6;q++){ pr(4+q,tt,rr,bm,bp); D X=h[2*AA[q]],Y=h[2*AA[q]+1],X2=h[2*BB[q]],Y2=h[2*BB[q]+1],ev=X*X2+Y*Y2,od=X*Y2+Y*X2; A2+=tt*ev+rr*od; M2+=bm*ev+bp*od; P2+=bp*ev+bm*od; }
      D ch=cosh(tau),c1=tau*tau/2*ch,s1=tau*tau*tau/6*ch,ta=t0*exp(tau),tb=t0*exp(-tau),cx=0.5*max(ta+1/ta,tb+1/tb),sx=0.5*max(fabs(ta-1/ta),fabs(tb-1/tb));
      D n1=A1+tau*M0,n2=A2+tau*M1+tau*tau/2*P0, e=2*(cx*W.n.eT+sx*W.n.eR)+tau*M2+c1*(P1+P2)+s1*(M0+M1+M2)+tau*tau/12*c1*P0;
      q.e+=2*n1*n2+n2*n2+2*(n0+n1+n2)*e+e*e + PAD*(1+(W.V+W.S1+W.S2)*(W.V+W.S1+W.S2)*(t0*t0+it*it)); return; }
    D n0,n1=0,n2=0,rr,bm,bp,tt,m1=0,m2=0,c1=0,c2=0; pr(0,n0,rr,bm,bp); n1=tau*bm; D C0=it*sqrt(W.re[2][0]*W.re[2][0]+W.im[2][0]*W.im[2][0]);
    for(int i=0;i<3;i++){ pr(1+i,tt,rr,bm,bp); n1+=h[2*i]*tt+h[2*i+1]*rr; m1+=h[2*i]*bm+h[2*i+1]*bp; c1+=c.rho[i]*it*sqrt(W.re[2][1+i]*W.re[2][1+i]+W.im[2][1+i]*W.im[2][1+i]); }
    for(int q=0;q<6;q++){ pr(4+q,tt,rr,bm,bp); D X=h[2*AA[q]],Y=h[2*AA[q]+1],X2=h[2*BB[q]],Y2=h[2*BB[q]+1],ev=X*X2+Y*Y2,od=X*Y2+Y*X2; n2+=tt*ev+rr*od; m2+=bm*ev+bp*od; c2+=c.rho[AA[q]]*c.rho[BB[q]]*it*sqrt(W.re[2][4+q]*W.re[2][4+q]+W.im[2][4+q]*W.im[2][4+q]); }
    n2+=tau*m1+tau*tau*C0; D ta=t0*(1+tau),tb=t0*(1-tau); D cx=0.5*max(ta+1/ta,tb+1/tb), sx=0.5*max(fabs(ta-1/ta),fabs(tb-1/tb));
    D e=2*(cx*W.n.eT+sx*W.n.eR)+tau*m2+(tau*tau*(c1+c2)+tau*tau*tau*C0)/(1-tau);
    q.e+=2*n1*n2+n2*n2+2*(n0+n1+n2)*e+e*e + PAD*(1+(W.V+W.S1+W.S2)*(W.V+W.S1+W.S2)*(t0*t0+it*it)); return; }
  wm*=2; // the bounds below are for operator norms; |entries|_F^2 <= 2 nu^2
  D V=W.V,S1=W.S1,S2=W.S2,E=W.E, A1=2*V*S1, A2=S1*S1+2*V*S2, A3=2*S1*S2+S2*S2+2*(V+S1+S2)*E+E*E;
  D t1=2*tau, t2=CH==2?2*tau*tau:3*tau*tau, t3=CH==2?tau*tau*tau*4/3.0*exp(2*tau):tau*tau*tau*(4-3*tau)/((1-tau)*(1-tau)), tt=1+t1+t2+t3;
  q.e+=wm*( A3*tt + A2*(t1+t2+t3) + A1*(t2+t3) + V*V*t3 ) + PAD*wm*(V*V+A1+A2);
}
static inline void addform(const Mat&W,const D*w,Q&q,const Ctx&c){
  if(CH==1){ addform0(W,w,q,c); return; }
  Q z; memset(&z,0,sizeof z); addform0(W,w,z,c); D l=c.la,k=c.ka;   // y4 = l x4 + k x6
  q.c+=z.c; q.e+=z.e; for(int i=0;i<7;i++) q.g[i]+=i==4?l*z.g[4]:z.g[i]; q.g[6]+=k*z.g[4];
  for(int i=0;i<4;i++){ for(int j=i;j<7;j++) q.H[i][j]+=j==4?l*z.H[i][4]:z.H[i][j]; q.H[i][6]+=k*z.H[i][4]; }
  q.H[4][4]+=l*l*z.H[4][4]; q.H[4][6]+=2*l*k*z.H[4][4]+l*z.H[4][6]; q.H[6][6]+=k*k*z.H[4][4]+k*z.H[4][6]+z.H[6][6];
  q.H[4][5]+=l*z.H[4][5]; q.H[5][6]+=k*z.H[4][5]+z.H[5][6]; q.H[5][5]+=z.H[5][5]; }
static inline void qzero(Q&q){ memset(&q,0,sizeof q); }
static inline void qsub(Q&x,const Q&y){ x.c-=y.c; for(int i=0;i<7;i++){ x.g[i]-=y.g[i]; for(int j=i;j<7;j++) x.H[i][j]-=y.H[i][j]; } x.e+=y.e; }

// ---------- words ----------
typedef string W;
static inline int Lx(char ch){ return ch=='f'?0: ch=='F'?1: ch=='g'?2:3; }
static const char LET[5]="fFgG";
static inline char invl(char c){ return c=='f'?'F':c=='F'?'f':c=='g'?'G':'g'; }
static W winv(const W&w){ W r; for(int i=(int)w.size()-1;i>=0;i--) r+=invl(w[i]); return r; }
struct Info { W w, root; bool alg, comf, comg; int typ; int len; signed char l[48]; };
static vector<Info> WL; static unordered_map<W,int> WI;
static W reduce(const W&w){ W r; for(char c:w){ if(!r.empty()&&r.back()==invl(c)) r.pop_back(); else r+=c; } return r; }
static void cyc(const W&w, W&u, W&c){ size_t i=0,j=w.size(); while(j-i>=2 && w[i]==invl(w[j-1])){ i++; j--; } u=w.substr(0,i); c=w.substr(i,j-i); }
// true if w=1 is impossible in a torsion-free discrete group in which f,g do not commute (elementary algebra)
static bool algnonid(const W&w){
  W u,c; cyc(w,u,c); int n=c.size(); if(n==0) return false;
  bool hf=false,hg=false; for(char x:c){ if(x=='f'||x=='F') hf=true; else hg=true; }
  if(!hf||!hg) return true;
  int st=0; while(!( (Lx(c[st])<2) != (Lx(c[(st+n-1)%n])<2) )) st++;
  W r=c.substr(st)+c.substr(0,st);
  vector<pair<int,int>> sy; for(char x:r){ int t=Lx(x)>>1, s=(Lx(x)&1)?-1:1; if(!sy.empty()&&sy.back().first==t) sy.back().second+=s; else sy.push_back({t,s}); }
  if(sy.size()<=2) return true;
  if(sy.size()==4){ int i=sy[0].second,j=sy[1].second,k=sy[2].second,l=sy[3].second;
    if(i==-k && (j==l||j==-l)) return true;
    if(j==-l && (i==k||i==-k)) return true;
    if(i==k && j==l) return true; }
  return false;
}
static int addword(const W&w0){
  W w=w0, wi=winv(w0); if(wi<w) w=wi;
  auto it=WI.find(w); if(it!=WI.end()) return it->second;
  Info I; I.w=w; W u,c; cyc(w,u,c); int n=c.size(), per=n;
  for(int p=1;p<n;p++) if(n%p==0){ bool ok=true; for(int i=p;i<n&&ok;i++) if(c[i]!=c[i-p]) ok=false; if(ok){per=p;break;} }
  I.root = u+c.substr(0,per)+winv(u); I.alg=algnonid(I.root); I.len=w.size(); for(int i=0;i<I.len;i++) I.l[i]=Lx(w[i]);
  I.comf=algnonid(reduce(I.root+"f"+winv(I.root)+"F")); I.comg=algnonid(reduce(I.root+"g"+winv(I.root)+"G"));
  I.typ=0; if(CB){ bool hf=false; int nf=0; for(char x:I.w) if(x=='f'||x=='F'){hf=true;nf++;} if(!hf) I.typ=2; else { size_t q=1; while(q<I.w.size()&&(I.w[q]=='g'||I.w[q]=='G')) q++; if(nf==2&&q==I.w.size()-1&&q>1) I.typ=1; } }
  int id=WL.size(); WL.push_back(I); WI[w]=id; return id;
}
// ---------- LP (dictionary simplex) ----------
static const int MAXR=80;
struct LP {
  int m; alignas(64) D T[MAXR][8]; int rv[MAXR]; int cv[7]; bool flip[7]; const vector<Row>*rows; int infrow;
  void init(const vector<Row>&r){ rows=&r; m=r.size(); for(int i=0;i<m;i++){ D s=r[i].c; for(int j=0;j<7;j++){ T[i][j]=r[i].g[j]; s-=r[i].g[j]; } T[i][7]=s; rv[i]=7+i; } for(int j=0;j<7;j++){cv[j]=j;flip[j]=false;} }
  void pivot(int r,int c,D*obj){ D p=T[r][c], ip=1/p; for(int j=0;j<8;j++) T[r][j]*=-ip; T[r][c]=ip; D tr[8]; memcpy(tr,T[r],sizeof tr);
    for(int i=0;i<m;i++) if(i!=r){ D q=T[i][c]; T[i][c]=0; for(int j=0;j<8;j++) T[i][j]+=q*tr[j]; }
    if(obj){ D q=obj[c]; obj[c]=0; for(int j=0;j<8;j++) obj[j]+=q*tr[j]; } swap(rv[r],cv[c]); }
  void flipcol(int c,D*obj){ for(int i=0;i<m;i++){ T[i][7]+=2*T[i][c]; T[i][c]=-T[i][c]; } if(obj){ obj[7]+=2*obj[c]; obj[c]=-obj[c]; } flip[cv[c]]^=1; }
  void fliprow(int r){ for(int j=0;j<8;j++) T[r][j]=-T[r][j]; T[r][7]+=2; flip[rv[r]]^=1; }
  int feas(){
    for(int it=0;it<100;it++){
      int r=-1; D worst=-1e-11; for(int i=0;i<m;i++){ if(T[i][7]<worst){worst=T[i][7]; r=i;} if(rv[i]<7 && 2-T[i][7]<worst){ worst=2-T[i][7]; r=i; } }
      if(r<0) return 1;
      if(T[r][7]>0) fliprow(r);
      int c=-1; D best=1e-12; for(int j=0;j<7;j++) if(T[r][j]>best){ best=T[r][j]; c=j; }
      if(c<0){ infrow=r; return 0; }
      D need=-T[r][7]/T[r][c];
      if(cv[c]<7 && need>2){ flipcol(c,nullptr); continue; }
      pivot(r,c,nullptr);
    }
    return 2; }
  void maximise(D*obj){
    for(int it=0;it<40;it++){
      int c=-1; D best=1e-10; for(int j=0;j<7;j++) if(obj[j]>best){best=obj[j]; c=j;}
      if(c<0) return;
      D t=cv[c]<7?2:1e300; int r=-1; bool up=false;
      for(int i=0;i<m;i++){ D q=T[i][c]; if(q<-1e-11){ D s=max(0.0,T[i][7])/(-q); if(s<t){t=s;r=i;up=false;} } else if(q>1e-11 && rv[i]<7){ D s=max(0.0,2-T[i][7])/q; if(s<t){t=s;r=i;up=true;} } }
      if(t>1e299) return;
      if(r<0){ flipcol(c,obj); continue; }
      if(up) fliprow(r);
      pivot(r,c,obj); } }
};
static D farkas(const vector<Row>&rows,const pair<int,D>*lam,int n,int j,D sgn){
  D c=0,g[7]={0},mag=0,sl=0; if(j>=0) g[j]=sgn;
  for(int q=0;q<n;q++){ D l=lam[q].second; if(!(l>0)) continue; sl+=l; const Row&r=rows[lam[q].first]; c+=l*r.c; D s=fabs(r.c); for(int t=0;t<7;t++){ g[t]+=l*r.g[t]; s+=fabs(r.g[t]); } mag+=l*s; }
  D s=c; for(int t=0;t<7;t++) s+=fabs(g[t]); return s+1e-9*(1+mag)+4e-11*sl; }

// ---------- search ----------
static D Ccut=0.5, C0=0.104; static int Lmax=4; static int K1=14, SEARCHEVERY=3, NEWMAX=40, KEEP=48; static D ALPHA=0.3; static bool SHIFT=true; static D ADOPT=0.85; static int SCL=1, DBG=1000; static int XR=0; static int SB=0, SBN=16; static D RW=0; static D SBP=1.0, SBW=0.1; static D THIN=0.12;
struct Stat { long nodes=0,kd=0,k1=0,klp=0,ke=0,stuck=0,mults=0,forms=0,searches=0,eqs=0,contr=0,iters=0,noset=0; };
static Stat st; static vector<long> use; static int recent[256]; static int nrec=0; static int RECENT=0; static inline void killer(int id){ if(id<0) return; int n=min(nrec,256); for(int i=0;i<n&&i<32;i++) if(recent[(nrec-1-i)&255]==id) return; recent[nrec&255]=id; nrec++; }
struct Cut { int id; float c,g[7],e; float pr; float rd[7]; float qe; };   // rd[j]: decrease of e when variable j is halved  // affine form on the node's box: c (upper const incl. remainder e), g
struct Node { Box B; vector<Cut> act; int depth, since; };
struct Ev { Mat stk[48]; int cur[48]; int n=0; Gen G;
  const Mat& get(const signed char*l,int len){ int k=0; while(k<n&&k<len&&cur[k]==l[k]) k++; for(int i=k;i<len;i++){ if(i==0) letmat(G.l[l[0]],stk[0],G.c); else mulletter(stk[i-1],G.l[l[i]],stk[i],G.c); cur[i]=l[i]; st.mults++; } n=len; return stk[len-1]; } };

static inline void cm(const C*A,const C*B,C*R){ R[0]=A[0]*B[0]+A[1]*B[2]; R[1]=A[0]*B[1]+A[1]*B[3]; R[2]=A[2]*B[0]+A[3]*B[2]; R[3]=A[2]*B[1]+A[3]*B[3]; }
struct Cand { D score; int n; signed char l[48]; };
struct Srch { C gm[4][4]; D Nf,slack; int maxlen; vector<Cand>*out; C stk[32][4]; signed char cur[48]; D w12lo,w12hi; // range of mu
  static inline D N(const C*m,D lo,D hi){ D x=n2(m[1]),y=n2(m[2]); // min over mu in [lo,hi] of x/mu + y*mu
    D mu=sqrt(x/(y+1e-300)); if(mu<lo) mu=lo; if(mu>hi) mu=hi; return n2(m[0])+n2(m[3])+x/mu+y*mu; }
  void push(D sc,int len,int p){ Cand c; c.score=sc; int n=0; for(int i=0;i<len*p;i++){ int x=cur[i%len]; if(CB&&x<2){ if(n+2>46) return; c.l[n++]=x; c.l[n++]=x; } else { if(n+1>46) return; c.l[n++]=x; } } c.n=n; out->push_back(c); }
  bool prim(int len)const{ for(int p=1;p<len;p++) if(len%p==0){ bool ok=true; for(int i=p;i<len&&ok;i++) if(cur[i]!=cur[i-p]) ok=false; if(ok) return false; } return true; }
  void go(int d){
    for(int l=0;l<4;l++){ if(d>0 && (cur[d-1]^1)==l) continue; cur[d]=l; if(d==0) memcpy(stk[0],gm[l],sizeof(C)*4); else cm(stk[d-1],gm[l],stk[d]);
      const C*m=stk[d]; int len=d+1; bool pf=true,pg=true; for(int i=0;i<len;i++){ if(cur[i]>1) pf=false; else pg=false; }
      D lo=pg&&!CB?1:w12lo, hi=pf?1:w12hi; if(pg&&CB) lo=1; D n=N(m,lo,hi);
      if(len>=2 || true){ D sc=(n-Nf)/len; if(len>=2 && sc<slack){ // canonical direction: first letter code <= inverse of last
            int i=0,j=len-1,cmp=0; while(i<len&&cmp==0){ cmp=(cur[i])-(cur[j]^1); i++; j--; } if(cmp<=0) push(sc,len,1); }
        if((cur[0]^1)!=l && prim(len)){ C tr=m[0]+m[3], up=tr, um={1,0}; for(int p=2;p<=12&&p*len<=40;p++){ C x[4]={up*m[0]-um,up*m[1],up*m[2],up*m[3]-um}; D np=N(x,lo,hi); D s2=(np-Nf)/(len*p); if(s2<slack) push(s2,len,p); C nu=tr*up-um; um=up; up=nu; if(n2(up)>400) break; } } }
      if(len<maxlen && n<40) go(d+1); } }
};
// meet in the middle: all words u^-1 v with |v|-|u| in {0,1}, |v|<=h, displacement at the points q_i = height mu_i relative to p
struct Mitm { static const int MX=2000; C m[MX][4]; int par[MX]; signed char let[MX]; signed char first[MX]; bool pf[MX],pg[MX]; int st[9]; float X[4][MX+16]; 
  void word(int i,signed char*o,int&n)const{ signed char t[16]; int k=0; while(i>=0){ t[k++]=let[i]; i=par[i]; } for(int q=k-1;q>=0;q--) o[n++]=t[q]; }
  void run(const C (*gm)[4],int h,const D*mus,int nmu,D b,D Nf,D slack,vector<Cand>&out,size_t maxout){
    int n=0; st[0]=0; st[1]=0; for(int l=0;l<4;l++){ memcpy(m[n],gm[l],sizeof(C)*4); par[n]=-1; let[n]=l; first[n]=l; pf[n]=l<2; pg[n]=l>1; n++; } st[2]=n;
    for(int d=2;d<=h;d++){ for(int i=st[d-1];i<st[d];i++) for(int l=0;l<4;l++){ if((let[i]^1)==l) continue; cm(m[i],gm[l],m[n]); par[n]=i; let[n]=l; first[n]=first[i]; pf[n]=pf[i]&&l<2; pg[n]=pg[i]&&l>1; n++; } st[d+1]=n; }
    (void)b; static thread_local float val[MX+16];
    for(int q=0;q<nmu;q++){ D r=sqrt(mus[q]), ir=1/r; // conjugate by diag so that q becomes the base point: 12 entry / r, 21 entry * r
      for(int i=0;i<n;i++){ C a=m[i][0],bb=ir*m[i][1],cc=r*m[i][2],d=m[i][3]; X[0][i]=n2(a)+n2(bb); X[1][i]=n2(cc)+n2(d); X[2][i]=a.re*cc.re+a.im*cc.im+bb.re*d.re+bb.im*d.im; X[3][i]=a.im*cc.re-a.re*cc.im+bb.im*d.re-bb.re*d.im; }
      for(int dv=1;dv<=h;dv++) for(int du=dv-1;du<=dv;du++){ if(du<1) continue; int len=du+dv; float thr=Nf+slack*len; int s0=st[dv],e0=st[dv+1];
        for(int u=st[du];u<st[du+1];u++){ float a0=X[1][u],a1=X[0][u],a2=-2*X[2][u],a3=-2*X[3][u]; int s1=du==dv?u+1:s0; int cnt=0;
          for(int v=s1;v<e0;v++){ float z=a0*X[0][v]+a1*X[1][v]+a2*X[2][v]+a3*X[3][v]; val[v]=z; cnt+=z<thr; } if(!cnt) continue;
          for(int v=s1;v<e0;v++) if(val[v]<thr && first[v]!=first[u]){ if(pf[u]&&pf[v]&&mus[q]>1) continue; if(pg[u]&&pg[v]&&(mus[q]<1)) continue; if(out.size()>=maxout) return; Cand c; c.score=(val[v]-Nf)/len; signed char t[16]; int k=0,z=0; word(u,t,k); for(int i=k-1;i>=0;i--){ int x=t[i]^1; c.l[z++]=x; if(CB&&x<2) c.l[z++]=x; } k=0; word(v,t,k); for(int i=0;i<k;i++){ c.l[z++]=t[i]; if(CB&&t[i]<2) c.l[z++]=t[i]; } c.n=z; out.push_back(c); } } } }
  } };
static int HM=4, HDEEP=6, DDEEP=44, D5=28;
static bool nonid(const Mat&w){ // certified != +-1 on the box
  auto lb=[&](int e){ return sqrt(w.re[e][0]*w.re[e][0]+w.im[e][0]*w.im[e][0])-w.S1-w.S2-w.E-1e-11; };
  if(lb(1)>0||lb(2)>0) return true;
  D dr=w.re[0][0]-w.re[3][0], di=w.im[0][0]-w.im[3][0], r=w.S1+w.S2+w.E+1e-11;
  if(sqrt(dr*dr+di*di)>2.0001*r) return true;
  D x=w.re[0][0], y=w.im[0][0]; if(sqrt((x-1)*(x-1)+y*y)>r && sqrt((x+1)*(x+1)+y*y)>r) return true;
  return false; }
// certified: w does not commute with letter matrix (f: w11=w22, w21*f12=w12*f21)
static bool noncomm(const Mat&w,const Mat&x){
  D r=w.S1+w.S2+w.E+1e-11; D dr=w.re[0][0]-w.re[3][0], di=w.im[0][0]-w.im[3][0]; if(sqrt(dr*dr+di*di)>2.0001*r) return true;
  C w12={w.re[1][0],w.im[1][0]},w21={w.re[2][0],w.im[2][0]},x12={x.re[1][0],x.im[1][0]},x21={x.re[2][0],x.im[2][0]}; C d=w21*x12-w12*x21; D rx=x.S1+x.S2+x.E;
  D e=r*(ab(x12)+ab(x21)+2*rx)+rx*(ab(w12)+ab(w21)); return ab(d)>e+1e-11; }

enum { OPEN=0, KILLED=1 }; static double maxw_stop=1e-5;
struct Spec { char t; int id; float mu; signed char e,im,sg; };   // t: D domain row (id=code), W,H,G word rows, E identity rows
static bool CERT=false; static FILE*CO=stdout; static unordered_map<int,int> cw; 
static inline void pb(unsigned char c){ putc_unlocked(c,CO); }
static inline void pv(unsigned x){ while(x>=128){ pb(x|128); x>>=7; } pb(x); }
static inline void pf(float f){ fwrite(&f,4,1,CO); }
static inline void pd(double f){ fwrite(&f,8,1,CO); }
static int cword(int id){ auto it=cw.find(id); if(it!=cw.end()) return it->second; int k=cw.size(); cw[id]=k; pb('N'); const Info&I=WL[id]; pb(I.len); for(int q=0;q<I.len;q++) pb(I.l[q]); return k; }
static void plam(const vector<Spec>&sp,const pair<int,D>*lam,int n){ int c=0; for(int i=0;i<n;i++) if(lam[i].second>0) c++; pb(c);
  for(int i=0;i<n;i++) if(lam[i].second>0){ const Spec&x=sp[lam[i].first]; pb(x.t); pv(x.t=='D'?x.id:cw[x.id]); if(x.t=='W') pf(x.mu); if(x.t=='E') pb(x.e*4+x.im*2+(x.sg>0)); pf((float)lam[i].second); } }
static void defwords(const vector<Spec>&sp,const pair<int,D>*lam,int n){ for(int i=0;i<n;i++) if(lam[i].second>0&&sp[lam[i].first].t!='D') cword(sp[lam[i].first].id); }
static void ckill(const vector<Spec>&sp,const pair<int,D>*lam,int n){ if(!CERT) return; defwords(sp,lam,n); pb('K'); plam(sp,lam,n); }
struct Work { Ev ev; vector<Row> rows; vector<int> rid; vector<Spec> sp; vector<Cut> cuts; vector<Row> crow; vector<int> cid; vector<Cand> cand; LP lp; Srch sr; Mitm mm; };
static int process(Node&nd,int&sv,Work&wk){
  bool searched=false;
  for(int iter=0;;iter++){
    st.iters++;
    Ev&ev=wk.ev; Gen&G=ev.G; ev.n=0;
    if(CH==1){ // crude interval test: N_g <= N_f <= 2cosh c with N_g >= 2|b|^2+|k|^2/beta^2 ; also a-ellipse bound |a|^2+|a^2-1| = cosh(length)
      auto mn=[](D l,D h){ return l>0?l:h<0?-h:0.0; }; auto mx=[](D l,D h){ return max(fabs(l),fabs(h)); }; const D*l=nd.B.lo,*h=nd.B.hi;
      D b2=mn(l[2],h[2])*mn(l[2],h[2])+mn(l[3],h[3])*mn(l[3],h[3]), k2=mn(l[4],h[4])*mn(l[4],h[4])+mn(l[5],h[5])*mn(l[5],h[5]), K2=mx(l[4],h[4])*mx(l[4],h[4])+mx(l[5],h[5])*mx(l[5],h[5]);
      D top=2*cosh(Ccut); if(!CB){ D a2=mx(l[0],h[0])*mx(l[0],h[0])+mx(l[1],h[1])*mx(l[1],h[1]); D X=max(fabs(l[0]*l[0]-h[1]*h[1]-1),fabs(h[0]*h[0]-l[1]*l[1]-1)), Y=2*mx(l[0],h[0])*mx(l[1],h[1]); top=min(top,2*a2+h[6]*h[6]+(X*X+Y*Y)/(l[6]*l[6])); }
      if((2*b2+k2/(h[6]*h[6]))*(1-1e-12)>top){ st.kd++; if(CERT) pb('P'); return KILLED; }
      if(CB){ if(sqrt(K2)<0.0299*l[6]){ st.kd++; if(CERT) pb('P'); return KILLED; } } else if(K2/(l[6]*l[6])<sinh(C0/2)*sinh(C0/2)*(1-1e-9)){ st.kd++; if(CERT) pb('P'); return KILLED; } }
    if(!setup(nd.B,G)){ st.noset++; // k or beta box too wide
      if(CH==2){ sv=0; for(int j=1;j<7;j++) if(nd.B.hi[j]-nd.B.lo[j]>nd.B.hi[sv]-nd.B.lo[sv]) sv=j; return OPEN; }
      D rk=max(nd.B.hi[4]-nd.B.lo[4],nd.B.hi[5]-nd.B.lo[5]); sv=(nd.B.hi[4]-nd.B.lo[4]>=nd.B.hi[5]-nd.B.lo[5])?4:5; if((nd.B.hi[6]-nd.B.lo[6])/(nd.B.hi[6]+nd.B.lo[6])>=0.69) sv=6;
      (void)rk; return OPEN; }
    const Ctx&c=G.c; Mat F,g; letmat(G.l[0],F,c); letmat(G.l[2],g,c);
    vector<Row>&rows=wk.rows; vector<int>&rid=wk.rid; vector<Spec>&sp=wk.sp; rows.clear(); rid.clear(); sp.clear();
    static const D W1[4]={1,1,1,1}; Q nf,ng; qzero(nf); if(CB){ Mat F2; mulletter(F,G.l[0],F2,c); addform(F2,W1,nf,c); } else addform(F,W1,nf,c); qzero(ng); addform(g,W1,ng,c);
    auto push=[&](const Q&q,int code){ rows.push_back(upper(q)); rid.push_back(-1); sp.push_back({'D',code,1,0,0,0}); };
    { Q q; qzero(q); qsub(q,nf); q.c+=2*cosh(Ccut); push(q,0); q=nf; q.c-=2*cosh(C0); push(q,1);
      q=nf; qsub(q,ng); push(q,2); if(!CB){ q=ng; qsub(q,nf); push(q,3); }
      if(CH==2){ if(FT==1){ D w1[4]={0,1,-1,0}; qzero(q); addform(F,w1,q,c); push(q,4); } if(GT==1){ D w2[4]={0,-1,1,0}; qzero(q); addform(g,w2,q,c); push(q,5); }
        if(!CB&&FT==1&&GT==1){ Row r; memset(&r,0,sizeof r); r.c=c.m[0]-c.m[2]+1e-13; r.g[0]=c.h[0]; r.g[2]=-c.h[2]; rows.push_back(r); rid.push_back(-1); sp.push_back({'D',6,1,0,0,0}); }
        if(!CB&&FT==0&&GT==0){ Row r; memset(&r,0,sizeof r); r.c=GS*c.bm[3]-c.bm[1]+1e-13; r.g[1]=-c.bh[1]; r.g[3]=GS*c.bh[3]; rows.push_back(r); rid.push_back(-1); sp.push_back({'D',6,1,0,0,0}); } } else {
      D w1[4]={0,1,-1,0}; qzero(q); addform(F,w1,q,c); push(q,4); if(CB){ D w1n[4]={0,-1,1,0}; qzero(q); addform(F,w1n,q,c); push(q,8); /* |a|^2 - beta^2 >=0 : (|a|^2+|a|^2)/2 - |f12|^2 */ D w3[4]={0.5,-1,0,0.5}; qzero(q); addform(F,w3,q,c); push(q,7); } D w2[4]={0,-1,1,0}; qzero(q); addform(g,w2,q,c); push(q,5);
      if(!CB){ Row r; memset(&r,0,sizeof r); r.c=c.m[0]-c.m[2]+1e-13; r.g[0]=c.h[0]; r.g[2]=-c.h[2]; rows.push_back(r); rid.push_back(-1); sp.push_back({'D',6,1,0,0,0}); } } }
    for(size_t i=0;i<rows.size();i++) if(rows[i].c+l1(rows[i])<-1e-9){ st.kd++; pair<int,D> one((int)i,1.0); ckill(sp,&one,1); return KILLED; }
    // allowed shifts mu: heights Y'=mu*Y ; mu in [ (Yg/Y)^2 , (Yf/Y)^2 ],  Yf/Y = |f12|/|f21| (normalised), Yg/Y=|g12|/|g21|
    D mulo=1,muhi=1;
    if(CH==2){ if(SHIFT){ muhi=CB?1:exp(4*(c.bm[6]-c.bh[6]))*(1-1e-9); mulo=exp(-4*(c.bm[4]-c.bh[4]))*(1+1e-9);
        if(FT==1){ C a={c.m[0],c.m[1]}; D x=ab(a*a-C{1,0})+2*ab(a)*c.rho[0]+c.rho[0]*c.rho[0]; muhi*=1/(x*x); } if(GT==1){ C a={c.m[2],c.m[3]}; D x=ab(a*a-C{1,0})+2*ab(a)*c.rho[1]+c.rho[1]*c.rho[1]; mulo*=x*x; } if(muhi<1) muhi=1; if(mulo>1) mulo=1; } }
    else if(SHIFT){ D t=1+c.tau, tl=1-c.tau; D f21=sqrt(F.re[2][0]*F.re[2][0]+F.im[2][0]*F.im[2][0])+F.S1+F.S2+F.E; D r=c.m[6]*tl*tl/f21; muhi=max(1.0,r*r*(1-1e-9));
      D g12=sqrt(g.re[1][0]*g.re[1][0]+g.im[1][0]*g.im[1][0])+g.S1+g.S2+g.E, g21=sqrt(g.re[2][0]*g.re[2][0]+g.im[2][0]*g.im[2][0])-g.S1-g.S2-g.E; if(g21>0){ D q=g12*t*t/g21; mulo=min(1.0,q*q*(1+1e-9)); } if(CB) muhi=1; }
    if(XR){ auto ext=[&](const Mat&X,bool up)->D{ D x12=X.re[1][0]*X.re[1][0]+X.im[1][0]*X.im[1][0],x21=X.re[2][0]*X.re[2][0]+X.im[2][0]*X.im[2][0],B0=nf.c-2*(X.re[0][0]*X.re[0][0]+X.im[0][0]*X.im[0][0]); D ds=B0*B0-4*x12*x21; if(!(ds>0)||!(x21>0)) return 1; D r=up?(B0+sqrt(ds))/(2*x21):2*x12/(B0+sqrt(ds)); if(up?r<1.02:r>0.98) return 1; for(D t:{0.96,0.85,0.7,0.5,0.25}){ D mu=exp(t*log(max(r,1e-6))); D w[4]={1,1/mu,mu,1}; Q q; qzero(q); addform(X,w,q,c); qsub(q,nf); Row rr=upper(q); if(rr.c+l1(rr)<-1e-6) return mu; } return 1; };
      if(CB){ muhi=ext(g,true); mulo=min(mulo,ext(g,false)); } }
    vector<Cut>&cuts=wk.cuts; cuts.clear();
    size_t nfix=rows.size();
    auto eqrows=[&](const Mat&m,int id){ // m = +-1 on the box is forced
        D s=(CB||m.re[0][0]>0)?1:-1; if(!CB && !(s*m.re[0][0]-(m.S1+m.S2+m.E)>-1+1e-9)) return; D iwm=0; for(int e=0;e<8;e++) iwm=max(iwm,m.iw[e]); D rem=m.S2+m.E+1e-12+10*iwm;
        for(int e=0;e<4;e++) for(int im=0;im<2;im++){ Row o; D v=im?m.im[e][0]:m.re[e][0]; if(!im&&(e==0||e==3)) v-=s; o.c=v+rem; for(int t=0;t<3;t++){ D dr=m.re[e][1+t],di=m.im[e][1+t]; if(!im){ o.g[2*t]=dr*c.h[2*t]; o.g[2*t+1]=-di*c.h[2*t+1]; } else { o.g[2*t]=di*c.h[2*t]; o.g[2*t+1]=dr*c.h[2*t+1]; } } o.g[6]=0; if(CH==2){ o.g[6]=c.ka*o.g[4]; o.g[4]*=c.la; }
          if((int)rows.size()+2<MAXR){ rows.push_back(o); rid.push_back(id); sp.push_back({'E',id,1,(signed char)e,(signed char)im,1}); o.c=-v+rem; for(int j=0;j<7;j++) o.g[j]=-o.g[j]; rows.push_back(o); rid.push_back(id); sp.push_back({'E',id,1,(signed char)e,(signed char)im,-1}); } } };
    auto useword=[&](int id)->int{
      const Info&I=WL[id]; const Mat&m=ev.get(I.l,I.len); st.forms++;
      D mu=1; bool okc=false; if(CB){ if(I.typ==0){ okc=I.comg||noncomm(m,g); if(okc&&SHIFT){ D x=m.re[1][0]*m.re[1][0]+m.im[1][0]*m.im[1][0],y=m.re[2][0]*m.re[2][0]+m.im[2][0]*m.im[2][0]; mu=sqrt(x/(y+1e-300)); mu=min(CB?muhi:1.0,max(mulo,mu)); } } else okc=true; } else if(SHIFT){ D x=m.re[1][0]*m.re[1][0]+m.im[1][0]*m.im[1][0],y=m.re[2][0]*m.re[2][0]+m.im[2][0]*m.im[2][0]; mu=sqrt(x/(y+1e-300)); mu=min(muhi,max(mulo,mu)); if(mu>1 && !I.comf && !noncomm(m,F)) mu=1; if(mu<1 && !I.comg && !noncomm(m,g)) mu=1; }
      if(mu!=1){ float fm=(float)mu; if(fm>muhi*(1-1e-7)) fm=(float)(muhi*(1-3e-7)); if(fm<mulo*(1+1e-7)) fm=(float)(mulo*(1+3e-7)); if(fabs(fm-1)<1e-5||fm>muhi||fm<mulo) fm=1; mu=fm; } D w[4]={1,1/mu,mu,1}; Q q; qzero(q); addform(m,w,q,c); qsub(q,(CB&&I.typ==2)?ng:nf); Row r=upper(q); D l=l1(r);
      D lowc=lowconst(q);
      Cut ct; ct.id=id; ct.c=r.c; for(int j=0;j<7;j++) ct.g[j]=r.g[j]; ct.e=r.c-q.c; ct.qe=q.e; ct.pr=r.c/(l+1e-300); for(int j=0;j<7;j++){ D z=0.75*max(0.0,q.H[j][j]); for(int k=0;k<7;k++) if(k!=j) z+=0.5*fabs(k<j?q.H[k][j]:q.H[j][k]); ct.rd[j]=z; }
      if(lowc-l>0) return 0;
      cuts.push_back(ct);
      if(r.c-l>=0) return 1;   // no cut
      auto isni=[&]()->bool{ if(CB){ if(okc) return true; if(I.root.size()==I.w.size()) return false; Mat a,x; signed char rl[48]; int n=I.root.size(); for(int i=0;i<n;i++) rl[i]=Lx(I.root[i]); letmat(G.l[rl[0]],a,c); for(int i=1;i<n;i++){ mulletter(a,G.l[rl[i]],x,c); a=x; } return noncomm(a,g); } if(I.alg) return true; if(mu!=1) return true; if(I.root.size()==I.w.size()) return nonid(m); Mat x; // root
          signed char rl[48]; int n=I.root.size(); for(int i=0;i<n;i++) rl[i]=Lx(I.root[i]); Mat a; letmat(G.l[rl[0]],a,c); for(int i=1;i<n;i++){ mulletter(a,G.l[rl[i]],x,c); a=x; } return nonid(a); };
      bool ni=isni();
      if(ni){ Spec S={(char)((CB&&I.typ==1)?'H':(CB&&I.typ==2)?'G':'W'),id,(float)mu,0,0,0}; rows.push_back(r); rid.push_back(id); sp.push_back(S); if(r.c+l<-1e-9){ use[id]++; killer(id); pair<int,D> one((int)rows.size()-1,1.0); ckill(sp,&one,1); return 2; } return 1; }
      if(CB && r.c+l<-1e-9){ st.eqs++; W cw=reduce(I.w+"g"+winv(I.w)+"G"); int cl=cw.size(); if(cl>0&&cl<=60){ Mat a,x; letmat(G.l[Lx(cw[0])],a,c); for(int q=1;q<cl;q++){ mulletter(a,G.l[Lx(cw[q])],x,c); a=x; } eqrows(a,id); } }
      if(!CB && mu==1 && r.c+l<-1e-9){ st.eqs++; eqrows(m,id); }
      return 1; };
    if(use.size()<WL.size()+4096) use.resize(WL.size()+8192);
    LP&lp=wk.lp; pair<int,D> lam[16];
    auto duals=[&](const D*row,D sgn){ int n=0; for(int j=0;j<7;j++) if(lp.cv[j]>=7) lam[n++]={lp.cv[j]-7,(D)(float)(sgn*row[j])}; return n; };
    auto solve=[&]()->int{ if((int)rows.size()>MAXR){ rows.resize(MAXR); rid.resize(MAXR); sp.resize(MAXR); } lp.init(rows); int f=lp.feas(); if(f==0){ int n=duals(lp.T[lp.infrow],-1); if(lp.rv[lp.infrow]>=7) lam[n++]={lp.rv[lp.infrow]-7,1}; if(farkas(rows,lam,n,-1,0)<0){ ckill(sp,lam,n); for(int i=0;i<n;i++) if(lam[i].second>1e-9&&rid[lam[i].first]>=0){ use[rid[lam[i].first]]++; killer(rid[lam[i].first]); } return 0; } return 2; } return f; };
    // inherited cuts in order of predicted usefulness
    size_t pos=0, na=nd.act.size(); int f=1;
    sort(nd.act.begin(),nd.act.end(),[](const Cut&x,const Cut&y){return x.pr<y.pr;});
    size_t stop=min(na,(size_t)K1);
    for(;pos<stop;pos++){ if(useword(nd.act[pos].id)==2){ st.k1++; return KILLED; } }
    f=solve(); if(f==0){ st.klp++; return KILLED; }
    if(pos<na){ size_t before=rows.size(); for(;pos<na;pos++){ if(nd.act[pos].pr>1.0 && iter>0){ cuts.push_back(nd.act[pos]); continue; } if(useword(nd.act[pos].id)==2){ st.k1++; return KILLED; } } if(rows.size()>before){ f=solve(); if(f==0){ st.klp++; return KILLED; } } }
    if(!searched && nd.since<=0){
      searched=true; nd.since=SEARCHEVERY; st.searches++;
      D wid=0; for(int i=0;i<6;i++) wid+=c.h[i]; wid/=6;
      wk.cand.clear(); Srch&sr=wk.sr; for(int l=0;l<4;l++){ if(CB&&l<2) cm(G.l[l].m0,G.l[l].m0,sr.gm[l]); else memcpy(sr.gm[l],G.l[l].m0,sizeof(C)*4); } sr.Nf=nf.c; sr.slack=min(1.5,5*wid); sr.maxlen=Lmax; sr.out=&wk.cand; sr.w12lo=mulo; sr.w12hi=muhi; sr.go(0);
      { D mus[3]; int nm=0; mus[nm++]=1; if(mulo<0.98) mus[nm++]=sqrt(mulo); if(muhi>1.02) mus[nm++]=sqrt(muhi); wk.mm.run(sr.gm,(nd.depth>=DDEEP?HDEEP:nd.depth>=D5?5:HM),mus,nm,c.m[6],nf.c,sr.slack,wk.cand,20000); }
      size_t lim=min(wk.cand.size(),(size_t)(3*NEWMAX)); int newc=0; partial_sort(wk.cand.begin(),wk.cand.begin()+lim,wk.cand.end(),[](const Cand&x,const Cand&y){return x.score<y.score;});
      size_t before=rows.size();
      if(RECENT>0){ int n=min(nrec,RECENT); C mm[4],nn[4]; vector<pair<D,int>> rs; for(int i=0;i<n;i++){ int id=recent[(nrec-1-i)&255]; const Info&I=WL[id]; if(I.len<=Lmax) continue; memcpy(mm,G.l[I.l[0]].m0,sizeof mm); for(int q=1;q<I.len;q++){ cm(mm,G.l[I.l[q]].m0,nn); memcpy(mm,nn,sizeof mm); } D nv=n2(mm[0])+n2(mm[1])+n2(mm[2])+n2(mm[3]); if(nv-nf.c<sr.slack*I.len*0.5) rs.push_back({(nv-nf.c)/I.len,id}); }
        sort(rs.begin(),rs.end()); for(size_t i=0;i<rs.size()&&i<12;i++){ int id=rs[i].second; bool have=false; for(auto&ct:cuts) if(ct.id==id) have=true; if(have) continue; if(useword(id)==2){ st.k1++; return KILLED; } } }
      if(CB) for(int k=1;k<=7;k++) for(int v=0;v<3;v++){ W w(k,'g'); if(v==0) w="F"+w+"f"; else if(v==1) w="f"+w+"F"; else if(k==1) continue; int id=addword(w); if((size_t)id>=use.size()) use.resize(id+8192); bool have=false; for(auto&ct:cuts) if(ct.id==id) have=true; if(have) continue; if(useword(id)==2){ st.k1++; return KILLED; } }
      for(size_t i=0;i<lim&&newc<NEWMAX;i++){ const Cand&cd=wk.cand[i]; W w; for(int q=0;q<cd.n;q++) w+=LET[cd.l[q]]; int id=addword(w); if((size_t)id>=use.size()) use.resize(id+8192); bool have=false; for(auto&ct:cuts) if(ct.id==id){have=true;break;} if(have) continue; newc++; if(useword(id)==2){ st.k1++; return KILLED; } }
      if(rows.size()>before){ f=solve(); if(f==0){ st.klp++; return KILLED; } }
    }
    // contraction
    D shrink=1; Box nb=nd.B; struct Face{int j,sd,n; D bd; pair<int,D> lam[9];}; Face fc[14]; int nfc=0;
    if(f==1){
      for(int j=0;j<7;j++) for(int sd=0;sd<2;sd++){ if(c.bh[j]<1e-13) continue;
        D obj[8]={0}; D s=sd?1:-1; int cc=-1,rr=-1; for(int q=0;q<7;q++) if(lp.cv[q]==j) cc=q; if(cc<0) for(int i=0;i<lp.m;i++) if(lp.rv[i]==j) rr=i;
        D fl=lp.flip[j]?-1:1; if(cc>=0){ if(s*fl<0) continue; obj[cc]=s*fl; } else for(int q=0;q<8;q++) obj[q]=s*fl*lp.T[rr][q];
        lp.maximise(obj); int n=duals(obj,-1); D v=farkas(rows,lam,n,j,s);
        if(v<0.97){ Face&ff=fc[nfc++]; ff.j=j; ff.sd=sd; ff.n=n; for(int q=0;q<n;q++) ff.lam[q]=lam[q]; if(sd) nb.hi[j]=ff.bd=min(nb.hi[j],c.bm[j]+c.bh[j]*v+1e-14); else nb.lo[j]=ff.bd=max(nb.lo[j],c.bm[j]-c.bh[j]*v-1e-14); }
        if(nb.lo[j]>nb.hi[j]){ if(sd!=1||nfc<2||fc[nfc-2].j!=j||fc[nfc-1].j!=j){ nb=nd.B; nfc=0; break; } st.ke++; pair<int,D> two[18]; int k=0; for(int z=nfc-2;z<nfc;z++) for(int q=0;q<fc[z].n;q++) if(fc[z].lam[q].second>0) two[k++]=fc[z].lam[q]; ckill(sp,two,k); return KILLED; } }
      for(int j=0;j<7;j++) shrink*=(nb.hi[j]-nb.lo[j]+1e-300)/(nd.B.hi[j]-nd.B.lo[j]+1e-300);
      if(shrink<ADOPT){ st.contr++; if(CERT){ for(int z=0;z<nfc;z++) defwords(sp,fc[z].lam,fc[z].n); pb('C'); pb(nfc); for(int z=0;z<nfc;z++){ pb(fc[z].j*2+fc[z].sd); pd(fc[z].bd); plam(sp,fc[z].lam,fc[z].n); } } } else { nb=nd.B; shrink=1; }
    }
    // re-base the cut list to the new box
    D nc[7],ns[7]; D sm=0; for(int j=0;j<7;j++){ nc[j]=(0.5*(nb.lo[j]+nb.hi[j])-c.bm[j])/c.bh[j]; ns[j]=0.5*(nb.hi[j]-nb.lo[j])/c.bh[j]; sm+=ns[j]; } sm/=7;
    for(auto&t:cuts){ D cc=t.c-t.e, l=1e-30; for(int j=0;j<7;j++){ cc+=t.g[j]*nc[j]; t.g[j]*=ns[j]; l+=fabs(t.g[j]); } t.e*=sm*sm; for(int j=0;j<7;j++) t.rd[j]*=sm*ns[j]; t.c=cc+t.e; t.pr=t.c/l; }
    sort(cuts.begin(),cuts.end(),[](const Cut&x,const Cut&y){return x.pr<y.pr;}); if((int)cuts.size()>KEEP) cuts.resize(KEEP);
    nd.act=cuts; nd.B=nb;
    { D mw=0,m0=0; for(int j=0;j<7;j++){ mw=max(mw,nb.hi[j]-nb.lo[j]); m0=max(m0,2*c.bh[j]); } if(m0<maxw_stop && searched && nd.depth>=DDEEP) return OPEN; if(mw<maxw_stop && iter<20){ searched=false; nd.since=0; nd.depth=max(nd.depth,DDEEP); continue; } }   // re-examine a box once after it became tiny
    if(shrink<0.5 && iter<10) continue;
    // split
    { // scaled widths: derivative norms of the normalised letters
      D be=c.m[6], sw[7]={1,1,1,1,1/be,1/be,1/be}, hm=0; if(SCL){ sw[0]=sw[1]=fro(G.l[0].m1a)/1.41422; sw[2]=sw[3]=fro(G.l[2].mb)/1.41422; sw[4]=sw[5]=fro(G.l[2].mk)/1.41422; }
      if(CH==2){ D mm=acosh(max(1.0000001,nf.c/2)), w=max(1.0,KT/mm); auto pn=[&](const C*m){ return max(ab(m[1]),ab(m[2])); }; sw[0]=sw[1]=fro(G.l[0].m1a)/1.41422; sw[2]=sw[3]=fro(G.l[2].mb)/1.41422; sw[4]=sw[5]=pn(G.l[2].mk); sw[6]=pn(G.l[0].m0); if(FT==0){ sw[0]*=w; sw[6]*=w; } if(GT==0){ sw[2]*=w; sw[4]*=w; } }
      for(int j=0;j<7;j++){ sw[j]*=ns[j]*c.bh[j]; hm=max(hm,sw[j]); }
      D sc[7]={0}; int n=0; for(size_t i=0;i<cuts.size()&&i<16;i++){ if(cuts[i].pr>3&&n>=4) break; D l=1e-30; for(int j=0;j<7;j++) l+=fabs(cuts[i].g[j])+RW*cuts[i].rd[j]; for(int j=0;j<7;j++) sc[j]+=(fabs(cuts[i].g[j])+RW*cuts[i].rd[j])/l; n++; }
      D hs=1e-30; for(int j=0;j<7;j++) hs+=SCL?sw[j]:ns[j]*c.bh[j]; for(int j=0;j<7;j++) sc[j]=(n?sc[j]/n:0)+ALPHA*(SCL?sw[j]:ns[j]*c.bh[j])/hs; if(CH==1) sc[6]*=0.7;
      sv=-1;   // never split a direction that is already much thinner than the widest
      if(SB){ D bs=1e300; int nc2=min((int)cuts.size(),SBN); for(int j=0;j<7;j++) if(sw[j]>=THIN*hm){ D tot=0; for(int sd=0;sd<2;sd++){ D lg=0; for(int i=0;i<nc2;i++){ const Cut&t=cuts[i]; D v=0; for(int q=0;q<7;q++) v+=(q==j?0.25:1.0)*t.g[q]*t.g[q]; D cc=t.c-t.rd[j]+(sd?0.5:-0.5)*t.g[j]; D z=cc/sqrt(v/3+1e-300); if(z>3) continue; if(z<-3) z=-3; D f=1/(1+exp(1.7*z)); lg+=log(1-f+1e-9); } tot+=exp(SBP*lg); } tot*=1-SBW*sw[j]/hm; if(tot<bs){ bs=tot; sv=j; } } }
      else for(int j=0;j<7;j++) if(sw[j]>=THIN*hm && (sv<0||sc[j]>sc[sv])) sv=j; }
    nd.since--; return OPEN;
  }
}
static void halve(const Node&nd,int sv,int side,Node&o){ o.B=nd.B; D mid=0.5*(nd.B.lo[sv]+nd.B.hi[sv]); if(side) o.B.lo[sv]=mid; else o.B.hi[sv]=mid; o.depth=nd.depth+1; o.since=nd.since; o.act=nd.act;
  for(auto&t:o.act){ D cc=t.c-t.e, l=1e-30; cc+=(side?0.5:-0.5)*t.g[sv]; t.g[sv]*=0.5; for(int j=0;j<7;j++) l+=fabs(t.g[j]); if(SB||RW>0){ t.e-=t.rd[sv]; for(int j=0;j<7;j++) t.rd[j]*=(j==sv?0.4:0.9); } else t.e*=0.857; t.c=cc+t.e; t.pr=t.c/l; } }

static long budget=1L<<60; static int OPENDEPTH=1<<30; static long nopen=0, nstuck=0;
static long run(const Node&root,Work&wk){ vector<Node> stack; stack.push_back(root); long n0=st.nodes;
  while(!stack.empty()){ Node nd=std::move(stack.back()); stack.pop_back(); st.nodes++;
    if(nd.depth>=OPENDEPTH){ if(CERT) pb('O'); nopen++; continue; }
    if(st.nodes-n0>budget) return -1;
    int sv=0; if(process(nd,sv,wk)==KILLED) continue;
    D mw=0; for(int j=0;j<7;j++) mw=max(mw,nd.B.hi[j]-nd.B.lo[j]);
    if(mw<maxw_stop){ nstuck++; if(CERT) pb('X'); else { printf("stuck"); for(int j=0;j<7;j++) printf(" %.10f",0.5*(nd.B.lo[j]+nd.B.hi[j])); printf("\n"); } continue; }
    if(CERT){ pb('S'); pb(sv); }
    stack.emplace_back(); halve(nd,sv,0,stack.back()); stack.emplace_back(); halve(nd,sv,1,stack.back()); }
  return st.nodes-n0; }
static Box rootbox(){ Box B; const D U=1+1e-9, Lw=1-1e-9;
  if(CH==2){ const D P2=1.5707963267948968, R0=asinh(sinh(Ccut/2)/sin(TH0/2))*U; // rotation angles in [TH0,pi], l>=0, theta_f>=0, phi in [-pi/2,pi/2], r>=0; case B: u=L_f/4
    D lo[7]={CB?C0/4*Lw:0,CB?0:TH0/2*Lw,0,GS>0?TH0/2*Lw:-P2,0,-P2,0}, hi[7]={(CB?Ccut/4:Ccut/2)*U,CB?P2/2:P2,Ccut/2*U,GS>0?P2:-TH0/2*Lw,R0,P2,CB?0:R0}; memcpy(B.lo,lo,sizeof lo); memcpy(B.hi,hi,sizeof hi);
    D ct=cos(TH0/2)*Lw, st=sinh(Ccut/2)*sin(TH0/2)*U, ch=cosh(Ccut/2)*U; if(FT==1){ B.lo[0]=ct; B.hi[0]=ch; B.lo[1]=0; B.hi[1]=st; B.lo[6]=log(sinh(C0/2))-1e-9; B.hi[6]=Ccut/2*U; } if(GT==1){ B.lo[2]=ct; B.hi[2]=ch; B.lo[3]=-st; B.hi[3]=st; B.lo[4]=log(CB?0.0299:sinh(C0/2))-1e-9; B.hi[4]=Ccut/2*U; } return B; }
  if(CB){ D e=exp(Ccut/2)*U, bh=sqrt(cosh(Ccut/2)/2)*U, bl=sinh(C0/4)*Lw; D lo[7]={0.7,0,0,-sinh(Ccut/2)*U,0,-e*bh,bl}, hi[7]={cosh(Ccut/4)*U,sinh(Ccut/4)*U,cosh(Ccut/2)*U,sinh(Ccut/2)*U,e*bh,e*bh,bh}; if(SMALL) lo[2]=cos(TH0/2)*Lw; memcpy(B.lo,lo,sizeof lo); memcpy(B.hi,hi,sizeof hi); return B; }
  D sh=sinh(Ccut/2)*U, chh=cosh(Ccut/2)*U, eh=exp(Ccut/2)*U, s0=sinh(C0/2)*Lw; D lo[7]={0,0,0,-sh,0,-eh*eh,s0}, hi[7]={chh,sh,chh,sh,eh*eh,eh*eh,eh}; if(SMALL) lo[0]=cos(TH0/2)*Lw; memcpy(B.lo,lo,sizeof lo); memcpy(B.hi,hi,sizeof hi); return B; }
static void direct(const D*x,C*f,C*g){ // exact letters at a point, normalised at p (chart 1 or 2)
  C one={1,0}; if(CH==1){ C a={x[0],x[1]},b={x[2],x[3]},k={x[4],x[5]}; D be=x[6]; f[0]=f[3]=a; f[1]={be,0}; f[2]=(1/be)*(a*a-one); g[0]=g[3]=b; g[1]=be*((b*b-one)*inv(k)); g[2]=(1/be)*k; return; }
  auto chsh=[&](D x,D y,C&ch,C&sh){ D cx=cosh(x),sx=sinh(x),cy=cos(y),sy=sin(y); ch={cx*cy,sx*sy}; sh={sx*cy,cx*sy}; }; C cu,su,cv,sv; chsh(x[0],x[1],cu,su); chsh(x[2],x[3],cv,sv); C ea={exp(-x[4])*cos(x[5]),-exp(-x[4])*sin(x[5])};
  if(GT==1){ C b={x[2],x[3]}; g[0]=g[3]=b; g[1]=ea*(b*b-one); g[2]=inv(ea); } if(FT==1){ C a={x[0],x[1]}; f[0]=f[3]=a; f[1]={exp(x[6]),0}; f[2]=exp(-x[6])*(a*a-one); } if(FT==0){
  f[0]=f[3]=cu; f[1]=exp(x[6])*su; f[2]=exp(-x[6])*su; } if(GT==0){ C e={exp(x[4])*cos(x[5]),exp(x[4])*sin(x[5])}; g[0]=g[3]=cv; g[1]=inv(e)*sv; g[2]=e*sv; } }
static int ttest(int nmax,int seed){ mt19937_64 rng(seed+5); auto U=[&](D a,D b){ return a+(b-a)*(rng()>>11)*0x1p-53; }; static Ev ev; long bad=0,ev_=0; D worst=0,sumr=0; long nr=0; Box R=rootbox();
  for(int t=0;t<nmax;t++){ Box B; D sc=pow(10,U(-3.5,-0.7)); for(int j=0;j<7;j++){ D c=U(R.lo[j],R.hi[j]), w=sc*pow(10,U(-1,0)); if(CH==1&&j==6) c=max(c,3*w); B.lo[j]=c-w; B.hi[j]=c+w; if(R.lo[j]==R.hi[j]) B.lo[j]=B.hi[j]=0; } ev.n=0; if(!setup(B,ev.G)) continue;
    int len=1+rng()%9; signed char l[16]; for(int i=0;i<len;i++) do l[i]=rng()%4; while(i&&(l[i]^1)==l[i-1]); const Mat&m=ev.get(l,len); D mu=rng()%2?1:exp(U(-2,2)); D w[4]={1,1/mu,mu,1}; Q q; qzero(q); addform(m,w,q,ev.G.c); D mx=0;
    for(int z=0;z<40;z++){ D xi[7],x[7]; for(int j=0;j<7;j++){ xi[j]=z<30?(rng()%2?1:-1):U(-1,1); x[j]=ev.G.c.bm[j]+ev.G.c.bh[j]*xi[j]; } C L[4][4]; direct(x,L[0],L[2]); for(int s=0;s<4;s+=2){ L[s+1][0]=L[s][3]; L[s+1][3]=L[s][0]; L[s+1][1]=-1.0*L[s][1]; L[s+1][2]=-1.0*L[s][2]; }
      C a[4],b[4]; memcpy(a,L[l[0]],sizeof a); for(int i=1;i<len;i++){ cm(a,L[l[i]],b); memcpy(a,b,sizeof a); } D N=n2(a[0])+n2(a[3])+n2(a[1])/mu+n2(a[2])*mu; D v=q.c; for(int i=0;i<7;i++){ v+=q.g[i]*xi[i]; for(int j=i;j<7;j++) v+=q.H[i][j]*xi[i]*xi[j]; }
      D rr=fabs(N-v)/(q.e+1e-13*(1+fabs(N))*len); mx=max(mx,rr); ev_++; if(rr>1) bad++; } if(q.e>1e-6){ sumr+=mx; nr++; } worst=max(worst,mx); }
  printf("ttest chart %d B %d: evaluations %ld violations %ld worst ratio %.3f mean ratio %.3f\n",CH,(int)CB,ev_,bad,worst,sumr/max(1L,nr)); return bad>0; }
// modes: top depth=D  -> certificate of the top tree on stdout ('O' leaves are tasks)
//        tasks boxes=FILE log=FILE P= r=  -> certificates of the tasks whose index is = r mod P and which are not "OK" in the log
int main(int argc,char**argv){
  string mode="top",boxes,logf; int P=1,r=0,depth=16,only=-1,nmax=1<<30; SEARCHEVERY=2; D5=32; RECENT=100;
  for(int i=1;i<argc;i++){ string s=argv[i]; auto e=s.find('='); string k=s.substr(0,e),v=e==string::npos?"":s.substr(e+1);
    if(k=="mode") mode=v; else if(k=="c") Ccut=atof(v.c_str()); else if(k=="c0") C0=atof(v.c_str()); else if(k=="B") CB=atoi(v.c_str()); else if(k=="cert") CERT=atoi(v.c_str()); else if(k=="ch") CH=atoi(v.c_str()); else if(k=="th0") TH0=atof(v.c_str()); else if(k=="small") SMALL=atoi(v.c_str()); else if(k=="ft") FT=atoi(v.c_str()); else if(k=="gt") GT=atoi(v.c_str()); else if(k=="gs") GS=atoi(v.c_str()); else if(k=="kt") KT=atof(v.c_str()); else if(k=="depth") depth=atoi(v.c_str());
    else if(k=="boxes") boxes=v; else if(k=="log") logf=v; else if(k=="P") P=atoi(v.c_str()); else if(k=="r") r=atoi(v.c_str()); else if(k=="only") only=atoi(v.c_str()); else if(k=="nmax") nmax=atoi(v.c_str()); else if(k=="budget") budget=atol(v.c_str());
    else if(k=="L") Lmax=atoi(v.c_str()); else if(k=="K1") K1=atoi(v.c_str()); else if(k=="se") SEARCHEVERY=atoi(v.c_str()); else if(k=="new") NEWMAX=atoi(v.c_str()); else if(k=="keep") KEEP=atoi(v.c_str()); else if(k=="alpha") ALPHA=atof(v.c_str()); else if(k=="thin") THIN=atof(v.c_str()); else if(k=="hm") HM=atoi(v.c_str()); else if(k=="hdeep") HDEEP=atoi(v.c_str()); else if(k=="ddeep") DDEEP=atoi(v.c_str()); else if(k=="d5") D5=atoi(v.c_str()); else if(k=="rec") RECENT=atoi(v.c_str()); else if(k=="sb") SB=atoi(v.c_str()); else if(k=="sbn") SBN=atoi(v.c_str()); else if(k=="sbp") SBP=atof(v.c_str()); else if(k=="sbw") SBW=atof(v.c_str()); else if(k=="rw") RW=atof(v.c_str()); else if(k=="xr") XR=atoi(v.c_str()); else if(k=="scl") SCL=atoi(v.c_str()); else if(k=="dbg") DBG=atoi(v.c_str()); else if(k=="adopt") ADOPT=atof(v.c_str()); else { fprintf(stderr,"bad arg %s\n",s.c_str()); return 1; } }
  auto t0=chrono::steady_clock::now(); auto el=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  use.resize(8192); static Work wk; static char obuf[1<<20]; setvbuf(stdout,obuf,_IOFBF,sizeof obuf);
  if(CERT){ pb('M'); pb(CB?1:0); pd(Ccut); pd(C0); if(CH==2){ pb('V'); pb(FT); pb(GT); pb(GS>0?1:0); pd(TH0); } }
  Node root; root.depth=0; root.since=0;
  if(mode=="top"){ root.B=rootbox(); OPENDEPTH=depth; if(CERT){ pb('T'); pv(0); for(int j=0;j<7;j++){ pd(root.B.lo[j]); pd(root.B.hi[j]); } } run(root,wk); if(CERT) pb('Z'); fprintf(stderr,"top: nodes %ld open %ld stuck %ld time %.1f\n",st.nodes,nopen,nstuck,el()); fflush(stdout); return 0; }
  vector<char> done; FILE*f; if(!logf.empty()&&(f=fopen(logf.c_str(),"r"))){ char l[4096]; int id; while(fgets(l,4096,f)) if(sscanf(l,"OK %d",&id)==1||sscanf(l,"SKIP %d",&id)==1){ if((int)done.size()<=id) done.resize(id+1,0); done[id]=1; } fclose(f); }
  vector<Box> bx; f=fopen(boxes.c_str(),"r"); if(!f&&!boxes.empty()) return 2; if(f){ char tag[8]; int id; while(fscanf(f,"%7s %d",tag,&id)==2){ Box B; for(int j=0;j<7;j++) if(fscanf(f,"%la %la",&B.lo[j],&B.hi[j])!=2) return 3; if((int)bx.size()!=id) return 4; bx.push_back(B); } fclose(f); }
  if(mode=="ttest"){ return ttest(nmax,r); }
  if(mode=="knuth"){ // tree-size estimate of task `only` by nmax random descents
    mt19937_64 rng(r+1); D sum=0,s2=0; map<int,D> byd,bym,byk; for(int t=0;t<nmax;t++){ Node n0; if(only>=0) n0.B=bx[only]; else n0.B=rootbox(); n0.depth=only>=0?depth:0; n0.since=0; D w=1,tot=0; while(true){ tot+=w; st.nodes++; D m0=0; { const D*l=n0.B.lo,*h=n0.B.hi; D a=0.5*(l[0]+h[0]),ai=0.5*(l[1]+h[1]),be=0.5*(l[6]+h[6]); C A={a,ai},A2=A*A-C{1,0}; m0=acosh(max(1.0,(2*n2(A)+be*be+n2(A2)/(be*be))/2)); if(CH==2){ D S=sinh(CB?2*a:a)*cosh(be),T=sinh(be)*sin(ai); m0=2*asinh(sqrt(S*S+T*T)); } }
        int sv=0; Box pb0=n0.B; bool k=process(n0,sv,wk)==KILLED; if(!k&&n0.depth>=DBG&&rng()%8==0){ const Box&B=n0.B; fprintf(stderr,"d%d m %.3f | c",n0.depth,m0); for(int j=0;j<7;j++) fprintf(stderr," %.4f",0.5*(B.lo[j]+B.hi[j])); fprintf(stderr," | w"); for(int j=0;j<7;j++) fprintf(stderr," %.4f",B.hi[j]-B.lo[j]); fprintf(stderr," | split %d | cuts",sv); for(size_t i=0;i<n0.act.size()&&i<7;i++) fprintf(stderr," %s:%.2f(q%.0f%% e%.2f)",WL[n0.act[i].id].w.c_str(),n0.act[i].pr,100*n0.act[i].qe/(n0.act[i].e+1e-30),n0.act[i].e/max(1e-12f,(n0.act[i].c-n0.act[i].e)/max(0.01f,n0.act[i].pr)*0+[&]{float l=0;for(int j=0;j<7;j++) l+=fabs(n0.act[i].g[j]);return l;}())); fprintf(stderr,"\n"); } byd[n0.depth/4*4]+=w; bym[(int)(m0*20)]+=w; if(k){ byk[n0.depth/4*4]+=w; break; } D mw=0; for(int j=0;j<7;j++) mw=max(mw,n0.B.hi[j]-n0.B.lo[j]); if(mw<maxw_stop) break; Node o; halve(n0,sv,rng()&1,o); n0=o; w*=2; } sum+=tot; s2+=tot*tot; }
    fprintf(stderr,"task %d estimate %.3g +- %.2g  (%.1f us/node)\n depth:",only,sum/nmax,sqrt(s2/nmax-sum/nmax*sum/nmax)/sqrt((double)nmax),1e6*el()/st.nodes); for(auto&p:byd) fprintf(stderr," %d:%.2g",p.first,p.second/nmax); fprintf(stderr,"\n m:"); for(auto&p:bym) fprintf(stderr," %.2f:%.2g",p.first/20.0,p.second/nmax); fprintf(stderr,"\n"); return 0; }
  long tot=0,over=0; vector<long> v; int cnt=0; vector<int> ord(bx.size()); for(size_t i=0;i<ord.size();i++) ord[i]=i; mt19937 g0(12345); for(size_t i=ord.size();i>1;i--) swap(ord[i-1],ord[g0()%i]);
  for(size_t q=r;q<ord.size()&&cnt<nmax;q+=P){ int id=ord[q]; if(only>=0&&id!=only) continue; if(id<(int)done.size()&&done[id]) continue; if(mode=="next"){ printf("%d\n",id); return 0; } cnt++; root.B=bx[id]; root.depth=depth; root.act.clear(); root.since=0; cw.clear(); nrec=0;
    if(CERT){ pb('T'); pv(id); for(int j=0;j<7;j++){ pd(root.B.lo[j]); pd(root.B.hi[j]); } } long n=run(root,wk); if(n<0){ over++; n=budget; if(CERT) pb('!'); } if(CERT) pb('Z'); tot+=n; v.push_back(n); if(WL.size()>200000){ WL.clear(); WI.clear(); use.assign(8192,0); } }
  if(CERT) pb('Q'); fflush(stdout); sort(v.rbegin(),v.rend()); fprintf(stderr,"tasks %d nodes %ld over %ld stuck %ld time %.1f (%.1f us/node) iters %ld contr %ld top",cnt,tot,over,nstuck,el(),1e6*el()/max(1L,tot),st.iters,st.contr); for(size_t i=0;i<v.size()&&i<6;i++) fprintf(stderr," %ld",v[i]); fprintf(stderr,"\n");
}
