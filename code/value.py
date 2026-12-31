# Certified value of mu_3 from the survivor hull (Arb), without the closed form.  Run in this directory.  The Weeks minimal triple y lies in the hull and satisfies R1=R2=+-1 there; the Krawczyk operator of three
# of these equations maps the hull into a tiny ball, which therefore contains (u,v,sigma) of y.  Then |f|_p=|g|_p fixes r_f, and m=|f|_p.
import sys,itertools,io,contextlib
src=open('endgame.py').read(); src=src[:src.index("reg={}")]; exec(src)
ctx.prec=300
S=[[float.fromhex(x) for x in l.split()[2:16]] for l in open('logs/redo/A1.744.c0.775.log') if l.startswith('SURV')]
hull=[min(s[i] for s in S) if i%2==0 else max(s[i] for s in S) for i in range(14)]
z0,z1,sg,x6=box(hull); X=[z0,z1,sg]; R=('FFggFFGFG','FFggfgfgg')
def ents(X):
    G=gens(X[0],X[1],X[2],0,0); m=[word(w,G) for w in R]; return [m[k][e] for k in (0,1) for e in (0,1,2)]
E=ents(X); sgn=[1 if float(E[3*k].v.real)>0 else -1 for k in (0,1)]; target=[sgn[0],0,0,sgn[1],0,0]
assert all(abs(E[3*k].v.real)>0.5 for k in (0,1))
c0=[acb(z.real.mid(),z.imag.mid()) for z in X]; Ec=ents(c0); best=None
for q in itertools.combinations(range(6),3):
    try: P=acb_mat([[Ec[i].d[t].mid() for t in range(3)] for i in q]).inv()
    except ZeroDivisionError: continue
    P=acb_mat([[P[i,j].mid() for j in range(3)] for i in range(3)]); D=P*acb_mat([[E[i].d[t] for t in range(3)] for i in q]); nrm=max(float(sum((abs(D[i,j]-(1 if i==j else 0)) for j in range(3)),arb(0)).abs_upper()) for i in range(3))
    if best is None or nrm<best[0]: best=(nrm,q)
q=best[1]; print('equations',q,'signs',sgn,'||PJ-1||<',best[0])
for it in range(12):      # every zero in X lies in K(X) : intersect
    c=[acb(z.real.mid(),z.imag.mid()) for z in X]; Ec=ents(c); E=ents(X)
    P=acb_mat([[Ec[i].d[t].mid() for t in range(3)] for i in q]).inv(); P=acb_mat([[P[i,j].mid() for j in range(3)] for i in range(3)])
    J_=P*acb_mat([[E[i].d[t] for t in range(3)] for i in q]); F=P*acb_mat([[Ec[i].v-target[i]] for i in q])
    K=[c[i]-F[i,0]+sum((((1 if i==j else 0)-J_[i,j])*(X[j]-c[j]) for j in range(3)),acb(0)) for i in range(3)]
    if it==0: print('Krawczyk image inside the hull:',all(X[i].contains_interior(K[i]) for i in range(3)),'(existence of the solution; uniqueness as in endgame)')
    X=[acb(X[i].real.intersection(K[i].real),X[i].imag.intersection(K[i].imag)) for i in range(3)]
u,v,s=X; print('u',str(u)[:120]); print('v',str(v)[:120]); print('sigma',str(s)[:120])
sh=lambda u,r:(r.cosh()*u.real.sinh())**2+(r.sinh()*u.imag.sin())**2        # sinh^2(|.|/2)
lo,hi=arb(0.25),arb(0.28)     # bisection for sh(u,r)=sh(v,Re sigma-r); left side increasing, right side decreasing in r
for _ in range(200):
    m=((lo+hi)/2).mid(); d=sh(u,m)-sh(v,s.real-m)
    if d<0: lo=m
    elif d>0: hi=m
    else: break
assert sh(u,lo)<sh(v,s.real-lo) and sh(u,hi)>sh(v,s.real-hi)
r=lo.union(hi); val=2*sh(u,r).sqrt().asinh(); print('r_f',str(r)[:60]); print('mu_3 = mu(Weeks) in',str(val)[:70])
print('agrees with the conjectured 0.77442660700998...:',bool(abs(val-arb('0.77442660700998'))<arb(10)**-14))
