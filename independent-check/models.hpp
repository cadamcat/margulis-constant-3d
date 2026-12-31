#pragma once
#include "interval.hpp"
#include <vector>

using Box=std::array<std::array<D,2>,7>;
constexpr int triplets=10;
constexpr int left_var[6]={0,1,2,0,0,1};
constexpr int right_var[6]={0,1,2,1,2,2};
constexpr int quadratic[3][3]={{4,7,8},{7,5,9},{8,9,6}};

struct Region {
    bool B,ft,gt;
    int sign;
};
struct Context {
    std::array<D,7> c{}, h{};
    D xr[3], xi[3], radius[3];
    explicit Context(const Box& box) {
        for (int j=0;j<7;++j) {
            c[j]=(box[j][0]+box[j][1])*0.5;
            if (box[j][0]!=box[j][1]) h[j]=up(std::max(c[j]-box[j][0],box[j][1]-c[j]));
        }
        xr[0]=h[0]; xr[1]=h[2]; xr[2]=add(h[4],h[6]);
        for (int j=0;j<3;++j) { xi[j]=h[2*j+1]; radius[j]=norm(xr[j],xi[j]); }
    }
};

using Matrix=std::array<Ball,4>;
inline Matrix matrix_inverse(const Matrix& a) { return {a[3],-a[1],-a[2],a[0]}; }
inline void madd(Matrix& out,const Matrix& a,const Matrix& b) {
    for(int j=0;j<2;++j) for(int k=0;k<2;++k)
        out[2*j+k]=out[2*j+k]+(a[2*j]*b[k]+a[2*j+1]*b[k+2]);
}

struct Parts { D unit=0, nonunit=0; };
inline Parts operator+(Parts a, Parts b) { return {add(a.unit,b.unit),add(a.nonunit,b.nonunit)}; }
inline Parts operator*(Parts a, Parts b) {
    return {add(times(a.unit,b.unit),times(a.nonunit,b.nonunit)),
            add(times(a.unit,b.nonunit),times(a.nonunit,b.unit))};
}
inline Parts scale(Parts a,D re,D im) {
    return {add(times(a.unit,re),times(a.nonunit,im)),
            add(times(a.nonunit,re),times(a.unit,im))};
}
inline Parts parts(const Matrix& a) {
    return {times(0.5,norm((a[0]+conj(a[3])).size(),(a[1]-conj(a[2])).size())),
            times(0.5,norm((a[0]-conj(a[3])).size(),(a[1]+conj(a[2])).size()))};
}
struct Model {
    Matrix p[triplets]{};
    Parts n[3]{}, tail{};
    void bound_parts(const Context& c) {
        n[0]=parts(p[0]); n[1]={}; n[2]={};
        for(int i=0;i<3;++i) n[1]=n[1]+scale(parts(p[i+1]),c.xr[i],c.xi[i]);
        for(int k=0;k<6;++k) {
            int i=left_var[k],j=right_var[k];
            D re=add(times(c.xr[i],c.xr[j]),times(c.xi[i],c.xi[j]));
            D im=add(times(c.xr[i],c.xi[j]),times(c.xi[i],c.xr[j]));
            n[2]=n[2]+scale(parts(p[4+k]),re,im);
        }
    }
};
inline Model multiply(const Model& a,const Model& b,const Context& c) {
    Model o;
    for(int k=0;k<triplets;++k) {
        madd(o.p[k],a.p[k],b.p[0]);
        if(k!=0) madd(o.p[k],a.p[0],b.p[k]);
    }
    for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        madd(o.p[quadratic[i][j]],a.p[1+i],b.p[1+j]);
    const Parts* x=a.n; const Parts* y=b.n;
    o.tail=a.tail*(y[0]+y[1]+y[2]+b.tail)+(x[0]+x[1]+x[2])*b.tail+
           x[1]*y[2]+x[2]*y[1]+x[2]*y[2];
    o.bound_parts(c);
    return o;
}
inline Model inverse(Model a) {
    for(auto& m:a.p) m=matrix_inverse(m);
    // Adjugation preserves both the R and T norms.
    return a;
}

// The normalized generators at the centre, after removing conjugation by
// diag(exp((x6-c6)/2), exp(-(x6-c6)/2)). The variables are dz_f, dz_g, dz_s,
// with dz_s=(x4-c4)+(x6-c6)+i(x5-c5).
inline std::array<Model,4> letters(const Context& c,Region region) {
    Model f,g;
    Ball z(c.c[0],c.c[1]), v(c.c[2],c.c[3]), s(c.c[4],c.c[5]);
    Ball one(1), half(0.5), ef=exp_ball(Ball(c.c[6])), emf=exp_ball(Ball(-c.c[6]));
    Ball eg=exp_ball(s), emg=exp_ball(-s);
    if(!region.ft) {
        Ball ep=exp_ball(z), em=exp_ball(-z);
        Ball a=half*(ep+em), b=half*(ep-em);
        f.p[0]={a,ef*b,emf*b,a}; f.p[1]={b,ef*a,emf*a,b};
        for(int j=0;j<4;++j) f.p[4][j]=half*f.p[0][j];
        // f's even and odd degree coefficients are exactly f.p[0]/n! and
        // f.p[1]/n!. Use separate tails to preserve near-unitarity.
        D x=c.xr[0],y=c.xi[0],r=c.radius[0];
        Parts d0=parts(f.p[0]), d1=parts(f.p[1]);
        D re3=times(x,add(times(x,x),times(3,times(y,y))));
        D im3=times(y,add(times(y,y),times(3,times(x,x))));
        f.tail=scale(d1,times(re3,hi(reciprocal_real(6))),times(im3,hi(reciprocal_real(6))))+
               scale(d0+d1,exp_tail(r,3),exp_tail(r,3));
    } else {
        f.p[0]={z,ef,emf*(z*z-one),z};
        f.p[1]={one,{},emf*Ball(2)*z,one};
        f.p[4]={{Ball(),Ball(),emf,Ball()}};
    }
    if(!region.gt) {
        Ball ep=exp_ball(v), em=exp_ball(-v);
        Ball a=half*(ep+em), b=half*(ep-em);
        g.p[0]={a,emg*b,eg*b,a}; g.p[2]={b,emg*a,eg*a,b};
        g.p[3]={{Ball(),-emg*b,eg*b,Ball()}};
        for(int j=0;j<4;++j) g.p[5][j]=half*g.p[0][j];
        g.p[6]={{Ball(),half*emg*b,half*eg*b,Ball()}};
        g.p[9]={{Ball(),-emg*a,eg*a,Ball()}};
        // Taylor bound by grouping equal total degrees of the scalar exponentials.
        // The paired off-diagonals have separate even/odd s-coefficients.
        D r=c.radius[1], t=c.radius[2];
        for(int i=0;i<=3;++i) {
            int j=3-i;
            Ball d=i%2==0?a:b, e=i%2==0?b:a;
            Matrix m={j==0?d:Ball(),(j%2?-emg:emg)*e,eg*e,j==0?d:Ball()};
            D w=1;
            for(int k=1;k<=i;++k) w=times(w,times(r,hi(reciprocal_real(k))));
            for(int k=1;k<=j;++k) w=times(w,times(t,hi(reciprocal_real(k))));
            g.tail=g.tail+scale(parts(m),w,w);
        }
        D total=times(add(a.size(),b.size()),add(1,times(0.5,add(eg.size(),emg.size()))));
        D extra=times(total,exp_tail(add(r,t),3));
        g.tail=g.tail+Parts{extra,extra};
    } else {
        Ball q=v*v-one, q1=Ball(2)*v;
        g.p[0]={v,emg*q,eg,v}; g.p[2]={one,emg*q1,{},one};
        g.p[3]={{Ball(),-emg*q,eg,Ball()}};
        g.p[5]={{Ball(),emg,Ball(),Ball()}};
        g.p[6]={{Ball(),half*emg*q,half*eg,Ball()}};
        g.p[9]={{Ball(),-emg*q1,Ball(),Ball()}};
        D r=c.radius[1], t=c.radius[2], t3=exp_tail(t,2);
        D top=times(emg.size(),add(times(q.size(),t3),
                      add(times(times(q1.size(),r),exp_tail(t,1)),times(times(r,r),exp_tail(t,0)))));
        D bottom=times(eg.size(),t3);
        D e=times(0.5,add(top,bottom));
        g.tail={e,e};
    }
    f.bound_parts(c); g.bound_parts(c);
    return {f,inverse(f),g,inverse(g)};
}

constexpr int coords=7;
constexpr int qq=36;
constexpr int qi(int i,int j) {
    if(i>j) { int k=i; i=j; j=k; }
    return 8+7*i-(i*(i-1))/2+j-i;
}
using Poly=std::array<Ball,qq>;
inline void accumulate(Poly& p,const Poly& q,Ball s) {
    for(int j=0;j<qq;++j) p[j]=p[j]+s*q[j];
}
inline Poly export_entry(const Model& m,int entry,const Context& c) {
    constexpr int idx[3][3]={{0,1,-1},{2,3,-1},{4,5,6}};
    Ball x[3][3]={{Ball(c.h[0]),Ball(0,c.h[1]),{}},
                  {Ball(c.h[2]),Ball(0,c.h[3]),{}},
                  {Ball(c.h[4]),Ball(0,c.h[5]),Ball(c.h[6])}};
    Poly p{};
    p[0]=m.p[0][entry];
    for(int i=0;i<3;++i) for(int a=0;a<3 && idx[i][a]!=-1;++a) p[1+idx[i][a]]=m.p[i+1][entry]*x[i][a];
    for(int k=0;k<6;++k) {
        int i=left_var[k],j=right_var[k];
        for(int a=0;a<3 && idx[i][a]!=-1;++a) for(int b=0;b<3 && idx[j][b]!=-1;++b) {
            auto& out=p[qi(idx[i][a],idx[j][b])];
            out=out+(m.p[k+4][entry]*x[i][a])*x[j][b];
        }
    }
    return p;
}
struct Series { Poly p{}; D tail=0; };
inline D mag(const Poly& p,int begin,int end) {
    D a=0;
    for(int i=begin;i<end;++i) if(!p[i].zero()) a=add(a,p[i].size());
    return a;
}
inline D sup(const Poly& p) {
    Ball center=p[0];
    D d=mag(p,1,8);
    for(int i=0;i<7;++i) for(int j=i;j<7;++j) {
        Ball a=p[qi(i,j)];
        if(a.zero()) continue;
        d=add(d,i==j?std::max(0.0,hi(a)):a.size());
    }
    return add(hi(center),d);
}
inline Poly norm_square(const Series& a) {
    Poly p{};
    p[0]=real_part(conj(a.p[0])*a.p[0]);
    for(int i=1;i<qq;++i) p[i]=Ball(2)*real_part(conj(a.p[0])*a.p[i]);
    for(int i=0;i<7;++i) for(int j=i;j<7;++j)
        p[qi(i,j)]=p[qi(i,j)]+Ball(i==j?1:2)*real_part(conj(a.p[1+i])*a.p[1+j]);
    D n0=a.p[0].size(),n1=mag(a.p,1,8),n2=mag(a.p,8,qq),e=a.tail;
    D tail=add(times(n2,add(times(2,n1),n2)),times(e,add(times(2,add(add(n0,n1),n2)),e)));
    p[0].err=add(p[0].err,tail);
    return p;
}
inline Series scale_exp(Series a,Ball factor,D s) {
    D w=std::abs(s);
    D n0=a.p[0].size(),n1=mag(a.p,1,8),n2=mag(a.p,8,qq);
    D tend=add(times(a.tail,exp_upper(w)),add(times(n0,exp_tail(w,2)),
             add(times(n1,exp_tail(w,1)),times(n2,exp_tail(w,0)))));
    a.tail=times(tend,factor.size());
    for(int i=0;i<7;++i) a.p[qi(i,6)]=a.p[qi(i,6)]+Ball(s)*a.p[1+i];
    a.p[qi(6,6)]=a.p[qi(6,6)]+Ball(s)*Ball(s)*Ball(0.5)*a.p[0];
    a.p[7]=a.p[7]+Ball(s)*a.p[0];
    for(auto& p:a.p) p=p*factor;
    return a;
}
inline Series entry(const Model& m,int k,const Context& c) {
    return {export_entry(m,k,c),add(m.tail.unit,m.tail.nonunit)};
}
inline Poly displacement(const Model& m,const Context& c,D mu) {
    Ball s=root_real(mu), invroot=reciprocal_real(mu)*s;
    Series diag{export_entry(m,0,c),times(2,m.tail.nonunit)};
    Poly d=export_entry(m,3,c);
    for(int i=0;i<qq;++i) diag.p[i]=diag.p[i]-conj(d[i]);
    Series upper=scale_exp({export_entry(m,1,c),0},invroot,c.h[6]);
    Series lower=scale_exp({export_entry(m,2,c),0},s,-c.h[6]);
    for(int i=0;i<qq;++i) upper.p[i]=upper.p[i]+conj(lower.p[i]);
    // Tail in t B + conj(C)/t. R cancels for t=1, and T adds.
    D r=c.h[6];
    Ball tp=invroot*exp_ball(Ball(r)), tm=invroot*exp_ball(Ball(-r));
    Ball ip=s*exp_ball(Ball(r)), im=s*exp_ball(Ball(-r));
    D sum=std::max(hi(tp+im),hi(tm+ip)),diff=std::max((tp-im).size(),(tm-ip).size());
    upper.tail=add(add(upper.tail,lower.tail),add(times(sum,m.tail.nonunit),times(diff,m.tail.unit)));
    Poly out=norm_square(diag);
    accumulate(out,norm_square(upper),Ball(1));
    return out; // N-2
}
