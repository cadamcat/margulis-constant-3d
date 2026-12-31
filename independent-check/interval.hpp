#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

using D = double;
constexpr D roundoff = 0x1p-49;
constexpr D tiny = 0x1p-995;
inline D up(D x) { return x + (std::abs(x)*roundoff + tiny); }
inline D add(D x, D y) { return up(x+y); }
inline D times(D x, D y) { return up(x*y); }
inline D root_up(D x) { return up(std::sqrt(x)); }
inline D norm(D x, D y) { return root_up(add(times(x,x),times(y,y))); }
inline D cube(D x) { return times(times(x,x),x); }

// Complex disc, with arithmetic rounded independently of the proposer.
struct Ball {
    D re=0, im=0, err=0;
    Ball() = default;
    Ball(D a, D b=0, D e=0): re(a), im(b), err(e) {}
    bool zero() const { return re==0 && im==0 && err==0; }
    D size() const { return zero()?0:add(norm(re,im),err); }
    D l1() const { return add(std::abs(re),std::abs(im)); }
};
inline Ball conj(Ball a) { return {a.re,-a.im,a.err}; }
inline Ball operator-(Ball a) { return {-a.re,-a.im,a.err}; }
inline Ball operator+(Ball a, Ball b) {
    if (a.zero()) return b;
    if (b.zero()) return a;
    D x=a.re+b.re, y=a.im+b.im;
    return {x,y,add(add(a.err,b.err),times(roundoff,add(std::abs(x),std::abs(y))))};
}
inline Ball operator-(Ball a, Ball b) { return a+(-b); }
inline Ball operator*(Ball a, Ball b) {
    if (a.zero() || b.zero()) return {};
    D rr=a.re*b.re, ii=a.im*b.im, ri=a.re*b.im, ir=a.im*b.re;
    D e=times(roundoff,add(add(std::abs(rr),std::abs(ii)),add(std::abs(ri),std::abs(ir))));
    e=add(e,add(times(a.err,add(b.l1(),b.err)),times(b.err,a.l1())));
    return {rr-ii,ri+ir,e};
}
inline Ball real_part(Ball a) { return {a.re,0,a.err}; }
inline Ball imag_part(Ball a) { return {a.im,0,a.err}; }
inline D hi(Ball a) { return up(a.re+a.err); }
inline D lo(Ball a) { return -hi(-a); }
inline Ball reciprocal_real(D x) {
    if (!(x>0)) throw std::runtime_error("nonpositive reciprocal");
    D v=1/x;
    return {v,0,times(v,roundoff)};
}
inline Ball root_real(D x) {
    if (!(x>0)) throw std::runtime_error("nonpositive square root");
    D v=std::sqrt(x);
    return {v,0,times(v,roundoff)};
}

// Taylor of exp at z/32, then five squarings. The Lagrange tail
// at reduced radius <= 1/2 is bounded by 2*(1/2)^19/19! < 1e-22.
inline Ball exp_ball(Ball z) {
    if (z.zero()) return Ball(1);
    z=z*Ball(0.03125);
    if (!(z.size()<=0.5)) throw std::runtime_error("exp outside its proved range");
    Ball p(1);
    for (int j=18;j>=1;--j) p=Ball(1)+p*z*reciprocal_real(j);
    p.err=add(p.err,1e-22);
    for (int j=0;j<5;++j) p=p*p;
    return p;
}
inline D exp_upper(D x) { return hi(exp_ball(Ball(x))); }
inline D exp_tail(D r, int degree) {
    if (r==0) return 0;
    D m=1;
    for (int j=1;j<=degree+1;++j) m=times(m,times(r,hi(reciprocal_real(j))));
    return times(m, exp_upper(r));
}
