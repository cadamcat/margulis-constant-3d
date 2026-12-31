# The Weeks manifold M_W=m003(-3,1): (a) mu(M_W)<0.775, (b) the surviving pair generates pi_1(M_W).  Needs snappy and python-flint; run in this directory.
# Taken from SnapPy: the face gluings of the 2-tetrahedron triangulation of m003 and the exponents of its gluing equations with the (-3,1) filling.
# 1. Krawczyk test: the logarithmic gluing and filling equations have a solution with Im z>0 in a small ball.   2. Face pairings as balls.
# 3. f,g = words in the face pairings; their normalised parameters lie in the hull of the surviving boxes; displacement at p < 0.775.
# 4. Jorgensen: if |tr^2 h-4|+|tr[h,k]-2|<1 then h commutes with k in a torsion-free discrete non-elementary group; if this holds for all generators k, then h=1.
import snappy,itertools
from snappy.snap import t3mlite
from flint import acb,arb,acb_mat,ctx
ctx.prec=300
M=snappy.Manifold('m003(-3,1)'); T=t3mlite.Mcomplex(M); E_=M.gluing_equations(); eqs=[[int(E_[i,j]) for j in range(6)] for i in range(3)]; Z,I1=acb(0),acb(1)
def F(z,row): return sum((row[3*i]*z[i].log()-row[3*i+1]*(1-z[i]).log()+row[3*i+2]*((z[i]-1)/z[i]).log() for i in range(2)),Z)-2*acb.pi()*acb(0,1)
def dF(z,row): return [row[3*i]/z[i]+row[3*i+1]/(1-z[i])+row[3*i+2]*(1/(z[i]-1)-1/z[i]) for i in range(2)]
z0=[acb(complex(z).real,complex(z).imag) for z in M.tetrahedra_shapes('rect')]; rows=[eqs[0],eqs[2]]
for _ in range(8):
    d=acb_mat([dF(z0,r) for r in rows]).solve(acb_mat([[F(z0,r)] for r in rows])); z0=[acb((z0[i]-d[i,0]).real.mid(),(z0[i]-d[i,0]).imag.mid()) for i in range(2)]
R0=arb(0,arb(2)**-150); X=[acb(z.real+R0,z.imag+R0) for z in z0]
Y=acb_mat([dF(z0,r) for r in rows]).inv(); Y=acb_mat([[Y[i,j].mid() for j in range(2)] for i in range(2)]); D=Y*acb_mat([dF(X,r) for r in rows]); v=Y*acb_mat([[F(z0,r)] for r in rows])
K=[z0[i]-v[i,0]+sum(((1 if i==j else 0)-D[i,j])*(X[j]-z0[j]) for j in range(2)) for i in range(2)]
assert all(X[i].contains_interior(K[i]) for i in range(2)); z=K; assert all(w.imag>0 for w in z); assert [a+b for a,b in zip(eqs[0],eqs[1])]==[2]*6     # the second edge equation follows
print('1. shapes',[str(w)[:45] for w in z])
det=lambda p,q:p[0]*q[1]-p[1]*q[0]; app=lambda m,p:(m[0]*p[0]+m[1]*p[1],m[2]*p[0]+m[3]*p[1]); inv=lambda m:(m[3],-m[1],-m[2],m[0]); tr=lambda m:m[0]+m[3]
def to(a,b,c): s,t=det(b,a),det(c,b); return (s*c[0],t*a[0],s*c[1],t*a[1])          # Moebius map 0,1,oo -> a,b,c
def mul(a,b): return (a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3])
def unit(m): s=(m[0]*m[3]-m[1]*m[2]).sqrt(); return tuple(x/s for x in m)
FC={0:14,1:13,2:11,3:7}
def model(z,o): return [(I1,Z),(Z,I1),(I1,I1),(z,I1)] if o==0 else [(I1,Z),(Z,I1),(z,I1),(I1,I1)]     # the two possible orientation conventions
def holonomy(o):
    t0=T.Tetrahedra[0]; p=model(z[0],o); g=t0.Gluing[FC[0]].tuple(); m1=model(z[1],o); A=mul(to(*[p[i] for i in (1,2,3)]),inv(to(*[m1[g[i]] for i in (1,2,3)]))); q=[app(A,m1[j]) for j in range(4)]; out=[]
    for f in (1,2,3):
        assert t0.Neighbor[FC[f]].Index==1; g=t0.Gluing[FC[f]].tuple(); vs=[i for i in range(4) if i!=f]; out.append(unit(mul(to(*[p[i] for i in vs]),inv(to(*[q[g[i]] for i in vs])))))
    return out
def word(w,L):
    m=L[w[0]]
    for i in w[1:]: m=mul(m,L[i])
    return m
dev=lambda m:max(abs(m[1]),abs(m[2]),abs(m[0]-m[3]),key=float)
ED=((0,5,4,5),(1,2,3,2))       # edge cycles; letters 0,1,2 = face pairings, 3,4,5 = their inverses
e=[[dev(word(w,H+[inv(h) for h in H])) for w in ED] for H in (holonomy(0),holonomy(1))]; print('2. edge relations: convention 0 deviates by',[str(x)[:14] for x in e[0]],'; control, convention 1:',[str(x)[:8] for x in e[1]]); assert all(x<arb(10)**-60 for x in e[0]) and any(x>arb('0.1') for x in e[1])
FP=holonomy(0); L6=FP+[inv(h) for h in FP]; f,g=word((0,),L6),word((2,4),L6)
S=[[float.fromhex(x) for x in l.split()[2:16]] for l in open('logs/redo/A1.744.c0.775.log') if l.startswith('SURV')]; lo=[min(s[2*j] for s in S) for j in range(7)]; hi=[max(s[2*j+1] for s in S) for j in range(7)]
ach=lambda z:(z+(z-1).sqrt()*(z+1).sqrt()).log(); neg=lambda m:tuple(-x for x in m)
if tr(f).real<0: f=neg(f)
if tr(g).real<0: g=neg(g)
if tr(f).imag<0: f=tuple(x.conjugate() for x in f); g=tuple(x.conjugate() for x in g); FP=[tuple(x.conjugate() for x in h) for h in FP]
pos=lambda w:-w if w.real<0 else w
u,v=pos(ach(tr(f)/2)),pos(ach(tr(g)/2))
for h in (g,inv(g)):
    s=pos(ach((tr(mul(f,h))-2*u.cosh()*v.cosh())/(2*u.sinh()*v.sinh())))
    if abs(s.imag)<arb.pi()/2: g=h; break
else: raise SystemExit('normalisation')
ok=all(bool(x>arb(a)) and bool(x<arb(b)) for x,a,b in [(u.real,lo[0],hi[0]),(u.imag,lo[1],hi[1]),(v.real,lo[2],hi[2]),(v.imag,lo[3],hi[3]),(s.real,lo[4]+lo[6],hi[4]+hi[6]),(s.imag,lo[5],hi[5])]); print('3. parameters of the pair inside the hull:',ok); assert ok
r=s.real/2; dis=lambda w:2*((r.cosh()*w.real.sinh())**2+(r.sinh()*w.imag.sin())**2).sqrt().asinh(); a,b=dis(u),dis(v); print('   displacements at p:',str(a)[:40],str(b)[:40]); assert a<arb('0.775') and b<arb('0.775')
D_={'f':f,'F':inv(f),'g':g,'G':inv(g)}
def jorg(m):
    out=arb(0)
    for h in FP+[f,g]: out=max(out,abs(tr(m)**2-4)+abs(tr(mul(mul(m,h),mul(inv(m),inv(h))))-2),key=float)
    return out
for w in ('FFggFFGFG','FFggfgfgg'): q=jorg(word(w,D_)); print('4. relator',w,'Jorgensen quantity',str(q)[:14]); assert q<1
q=jorg(word('FFggFFGFg',D_)); print('   control, one letter changed:',str(q)[:8]); assert q>1
q=jorg(mul(f,mul(g,mul(inv(f),inv(g))))); print('   [f,g]: ',str(q)[:8]); nc=mul(f,g),mul(g,f); assert any(not (x-y).contains(0) for x,y in zip(*nc)) and any(not (x+y).contains(0) for x,y in zip(*nc))
for i,w in enumerate(('f','Gff','GGff')): q=jorg(mul(word(w,D_),inv(FP[i]))); print('   face pairing',i,'=',w,' Jorgensen quantity',str(q)[:14]); assert q<1
print('OK')
