# Remark on orientability: the Gieseking manifold (one regular ideal tetrahedron) has two non-commuting elements moving a point by exactly log 2 < 0.7744.
# Exact arithmetic over Q(w), w=exp(i pi/3).  T has vertices 0,1,oo,w; face pairings A:(p0,p1,p2)->(p3,p1,p0), B:(p0,p2,p3)->(p3,p2,p1), both orientation-reversing.
# Claim: at the barycentre q of T, d(q,Aq)=d(q,Bq)=log 2 exactly (twice the inradius artanh(1/3)), and <A,B> is not elementary.
from fractions import Fraction as Q
class W:      # x+y w, w^2=w-1, conj w=1-w
    def __init__(s,x,y=0): s.x,s.y=Q(x),Q(y)
    def __add__(s,o): return W(s.x+o.x,s.y+o.y)
    def __sub__(s,o): return W(s.x-o.x,s.y-o.y)
    def __neg__(s): return W(-s.x,-s.y)
    def __mul__(s,o): return W(s.x*o.x-s.y*o.y,s.x*o.y+s.y*o.x+s.y*o.y)
    def c(s): return W(s.x+s.y,-s.y)
    def n(s): return s.x*s.x+s.x*s.y+s.y*s.y
    def inv(s): c=s.c(); return W(c.x/s.n(),c.y/s.n())
    def __eq__(s,o): return s.x==o.x and s.y==o.y
    def __repr__(s): return f'({s.x}+{s.y}w)'
O,Z,w=W(1),W(0),W(0,1)
def mul(a,b): return (a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3])
def det(p,q): return p[0]*q[1]-p[1]*q[0]
def to(A,B,C): s,t=det(B,A),det(C,B); return (s*C[0],t*A[0],s*C[1],t*A[1])       # 0,1,oo -> A,B,C
def adj(m): return (m[3],-m[1],-m[2],m[0])
def conj(m): return tuple(x.c() for x in m)
def cp(p): return (p[0].c(),p[1].c())
P=[(Z,O),(O,O),(O,Z),(w,O)]                                                        # p0=0, p1=1, p2=oo, p3=w
def anti(src,dst): return mul(to(*dst),adj(to(*[cp(p) for p in src])))             # z -> M(conj z)
def app(m,p): q=cp(p); return (m[0]*q[0]+m[1]*q[1],m[2]*q[0]+m[3]*q[1])
same=lambda p,q: det(p,q)==Z
A=anti((P[0],P[1],P[2]),(P[3],P[1],P[0])); B=anti((P[0],P[2],P[3]),(P[3],P[2],P[1]))
assert all(same(app(A,P[i]),P[j]) for i,j in ((0,3),(1,1),(2,0))) and all(same(app(B,P[i]),P[j]) for i,j in ((0,3),(2,2),(3,1)))
z0=(O+w)*W(Q(1,3)); t2=Q(2,3)                                                      # barycentre q=(z0,t), t^2=2/3
def coshd(m,z,t2):
    a,b,c,d=m; k=a*d-b*c; zb=z.c(); D=(c*zb+d).n()+c.n()*t2; z1=((a*zb+b)*(c*zb+d).c()+a*c.c()*W(t2))*W(1/D); r2=k.n()/D**2     # image height = t*|k|/D ; |k|^2=k.n()
    # cosh d=1+(|z-z1|^2+(t-t1)^2)/(2 t t1)=( |z-z1|^2+t^2+t1^2 )/(2 t t1), and t1/t=|k|/D with |k|^2 a square of a rational here
    s=k.n(); import math; rt=Q(math.isqrt(s.numerator),math.isqrt(s.denominator)); assert rt*rt==s; r=rt/D; return ((z-z1).n()+t2+t2*r*r)/(2*t2*r)
print('cosh d(q,Aq) =',coshd(A,z0,t2),' cosh d(q,Bq) =',coshd(B,z0,t2),' ; cosh(log 2) = 5/4'); assert coshd(A,z0,t2)==coshd(B,z0,t2)==Q(5,4)
print('control, point 1/3 higher in t^2:',coshd(A,z0,Q(1)),coshd(B,z0,Q(1))); assert max(coshd(A,z0,Q(1)),coshd(B,z0,Q(1)))>Q(5,4)
def comp(m,n): return mul(m,conj(n))                                               # (z->M conj z) o (z->N conj z) = z-> M conj(N) z
def par(m): t=m[0]+m[3]; return t*t==(m[0]*m[3]-m[1]*m[2])*W(4)
A2,B2=comp(A,A),comp(B,B); prop=lambda m,n: all(m[i]*n[j]==m[j]*n[i] for i in range(4) for j in range(4))
fix=lambda m,p: same((m[0]*p[0]+m[1]*p[1],m[2]*p[0]+m[3]*p[1]),p)
print('A^2,B^2 parabolic:',par(A2),par(B2),' fixed points p1, p2 resp.:',fix(A2,P[1]),fix(B2,P[2]),' A^2 fixes p2:',fix(A2,P[2]))
assert par(A2) and par(B2) and fix(A2,P[1]) and fix(B2,P[2]) and not fix(A2,P[2])  # two parabolics with different fixed points: non-elementary
# Gieseking relation (one edge cycle of length 6): look for a^2 b^2 = b a up to renaming
gens={'A':(A,1),'B':(B,1)}; ia=lambda m: conj(adj(m)); gens['a']=(ia(A),1); gens['b']=(ia(B),1)
def word(s):
    m=(O,Z,Z,O); e=0
    for ch in s: g=gens[ch][0]; m=mul(m,conj(g) if e else g); e^=1
    return m,e
import itertools
rel=[''.join(r) for r in itertools.product('ABab',repeat=6) if all(r[i]!=r[(i+1)%6].swapcase() for i in range(6)) and word(r)[1]==0 and prop(word(r)[0],(O,Z,Z,O))]
print('cyclically reduced relations of length 6:',len(rel),rel[:4])
import math; print('log 2 = %.7f < 0.7744266'%math.log(2))
