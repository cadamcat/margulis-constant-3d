# The surviving pair, exactly.  Run in this directory (needs python-flint).
# 1. Over K=Q(t), t^3-t+1=0: every pair f,g in SL2 with tr f=tr g=t, tr fg=-t satisfies R1=R2=-1 (exact arithmetic in the algebra spanned by 1,f,g,fg).
# 2. For the root t with Im t>0 the normalised parameters u=v=arccosh(t/2), sigma=arccosh(t/(2-t)) lie in the hull of the surviving boxes (ball arithmetic).
# 3. The displacement of this pair at p: closed form  cosh m = (1/rho+(1+rho^(-3/2))*sqrt(5/(2-rho)))/4 , rho^3=rho+1.
from fractions import Fraction as Q
from flint import acb,arb,ctx
ctx.prec=300
class E:                       # a+b t+c t^2, t^3=t-1
    def __init__(s,*c): c=list(c)+[0]*(3-len(c)); s.c=tuple(Q(x) for x in c)
    def __add__(s,o): return E(*[x+y for x,y in zip(s.c,o.c)])
    def __sub__(s,o): return E(*[x-y for x,y in zip(s.c,o.c)])
    def __neg__(s): return E(*[-x for x in s.c])
    def __mul__(s,o):
        p=[Q(0)]*5
        for i,x in enumerate(s.c):
            for j,y in enumerate(o.c): p[i+j]+=x*y
        for k in (4,3): p[k-2]+=p[k]; p[k-3]-=p[k]; p[k]=Q(0)
        return E(*p[:3])
    def __eq__(s,o): return s.c==o.c
O,Z,t=E(1),E(0),E(0,1)
def ev(w,x,y,z):               # left multiplication on the basis 1,f,g,fg ; f^2=xf-1, g^2=yg-1, gf=(z-xy)+y f+x g-fg
    lf=lambda v:(-v[1], v[0]+x*v[1], -v[3], v[2]+x*v[3]); lg=lambda v:(v[1]*(z-x*y)-v[2]-x*v[3], y*v[1]+v[3], v[0]+x*v[1]+y*v[2]+z*v[3], -v[1])
    v=(O,Z,Z,Z)
    for ch in reversed(w):
        if ch=='f': v=lf(v)
        if ch=='g': v=lg(v)
        if ch=='F': v=tuple(x*a-b for a,b in zip(v,lf(v)))
        if ch=='G': v=tuple(y*a-b for a,b in zip(v,lg(v)))
    return v
scalar=lambda v:[s for s in (1,-1) if v==(E(s),Z,Z,Z)]
R=('FFggFFGFG','FFggfgfgg')
for w in ('f','g','fgfGfgg','GGfgFFg'): assert scalar(ev(w+w[::-1].swapcase(),t,t,-t))==[1]
for r in R: print('relator',r,'=',scalar(ev(r,t,t,-t)),'exactly'); assert scalar(ev(r,t,t,-t))==[-1]
c1=[scalar(ev(r,t,t,O-t)) for r in R]; c2=scalar(ev('FFggFFGFg',t,t,-t)); print('controls (tr fg changed; one letter changed), must be empty:',c1,c2); assert c1==[[],[]] and c2==[]
# 2. enclosures
def newton(f,d,x):             # enclosure of a simple zero near x: interval Newton on a small ball
    for _ in range(12): x=x-f(x)/d(x); x=type(x)(x.mid()) if isinstance(x,arb) else acb(x.real.mid(),x.imag.mid())
    e=arb(0,arb(2)**-200); X=x+e if isinstance(x,arb) else acb(x.real+e,x.imag+e); N=x-f(x)/d(X); assert X.contains_interior(N); return N
T=newton(lambda x:x**3-x+1,lambda x:3*x**2-1,acb('0.66','0.56')); rho=newton(lambda x:x**3-x-1,lambda x:3*x**2-1,arb('1.3247'))
ach=lambda z:(z+(z-1).sqrt()*(z+1).sqrt()).log()
u=ach(T/2); s=ach(T/(2-T)); assert (u.cosh()-T/2).contains(0) and (s.cosh()-T/(2-T)).contains(0)
S=[[float.fromhex(x) for x in l.split()[2:16]] for l in open('logs/redo/A1.744.c0.775.log') if l.startswith('SURV')]
lo=[min(b[2*j] for b in S) for j in range(7)]; hi=[max(b[2*j+1] for b in S) for j in range(7)]
chk=[(u.real,lo[0],hi[0]),(u.imag,lo[1],hi[1]),(u.real,lo[2],hi[2]),(u.imag,lo[3],hi[3]),(s.real,lo[4]+lo[6],hi[4]+hi[6]),(s.imag,lo[5],hi[5])]
ok=all(bool(x>arb(a)) and bool(x<arb(b)) for x,a,b in chk); print('u=v =',str(u)[:50],'...  sigma =',str(s)[:50],'...  inside the hull:',ok); assert ok
# trace of fg for the normalised letters: 2cosh^2 u+2 sinh^2 u cosh sigma
tr=2*u.cosh()**2+2*u.sinh()**2*s.cosh(); assert (tr+T).contains(0) and abs(tr+T)<arb(10)**-50
# 3. value
r=s.real/2; m=2*((r.cosh()*u.real.sinh())**2+(r.sinh()*u.imag.sin())**2).sqrt().asinh()
cl=((1/rho+(1+1/(rho*rho.sqrt()))*(5/(2-rho)).sqrt())/4); print('m from the parameters',str(m)[:60]); print('arccosh of closed form',str(cl.acosh())[:60]); print('cosh m',str(cl)[:60])
assert (m-cl.acosh()).contains(0) and abs(m-cl.acosh())<arb(10)**-50 and bool(m<arb('0.775'))
print('OK')
