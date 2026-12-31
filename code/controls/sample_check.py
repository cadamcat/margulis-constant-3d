# Independent pointwise re-check of certificate records: parses a chart 2 certificate stream (csearch cert=1) and evaluates every kill / contraction inequality
# directly from the definitions (no Taylor models, no verifier code) at random points and corners of the box, in Arb.  usage: sample_check.py CERT [maxrecords] < /dev/null
import sys,struct,random
from flint import acb,arb,ctx
ctx.prec=100
D=open(sys.argv[1],'rb').read(); MAX=int(sys.argv[2]) if len(sys.argv)>2 else 10**9; p=0; random.seed(5); sab=len(sys.argv)>3   # third argument: sabotage control (multipliers of the first row dropped)
def by():
    global p; p+=1; return D[p-1]
def vi():
    x=s=0
    while True:
        c=by(); x|=(c&127)<<s; s+=7
        if not c&128: return x
def dd():
    global p; p+=8; return struct.unpack('<d',D[p-8:p])[0]
def ff():
    global p; p+=4; return struct.unpack('<f',D[p-4:p])[0]
assert chr(by())=='M'; CB=by(); C=dd(); C0=dd(); assert chr(by())=='V'; FT=by(); GT=by(); GS=1 if by() else -1; TH=dd()
def mul(m,h): return (m[0]*h[0]+m[1]*h[2],m[0]*h[1]+m[1]*h[3],m[2]*h[0]+m[3]*h[2],m[2]*h[1]+m[3]*h[3])
def sq(z): return z.real*z.real+z.imag*z.imag
class Pt:
    def __init__(s,x):
        s.x=x; z0,z1,w,r=acb(x[0],x[1]),acb(x[2],x[3]),acb(x[4],x[5]),arb(x[6]); e=acb(r.exp()); q=w.exp(); s.c={}
        f=(z0.cosh(),e*z0.sinh(),z0.sinh()/e,z0.cosh()) if FT==0 else (z0,e,(z0*z0-1)/e,z0)
        g=(z1.cosh(),z1.sinh()/q,q*z1.sinh(),z1.cosh()) if GT==0 else (z1,(z1*z1-1)/q,q,z1)
        s.L=[f,(f[3],-f[1],-f[2],f[0]),g,(g[3],-g[1],-g[2],g[0])]; s.Nf=s.N(mul(f,f) if CB else f); s.Ng=s.N(g); s.f=f; s.g=g
    def N(s,m,mu=1): return sq(m[0])+sq(m[3])+sq(m[1])/mu+sq(m[2])*mu
    def W(s,w):
        k=tuple(w)
        if k not in s.c:
            m=s.L[k[0]]
            for c in k[1:]: m=mul(m,s.L[c])
            s.c[k]=m
        return s.c[k]
    def row(s,r):
        t=r[0]
        if t=='D':
            c=r[1]; x=s.x
            return [lambda:2*arb(C).cosh()-s.Nf,lambda:s.Nf-2*arb(C0).cosh(),lambda:s.Nf-s.Ng,lambda:s.Ng-s.Nf,lambda:sq(s.f[1])-sq(s.f[2]),lambda:sq(s.g[2])-sq(s.g[1]),lambda:arb(x[0])-x[2] if FT else GS*arb(x[3])-x[1]][c]()
        w=words[r[1]]
        if t=='W': return s.N(s.W(w),arb(r[2]))-s.Nf
        if t=='H': return s.N(s.W(w))-s.Nf
        if t=='G': return s.N(s.W(w))-s.Ng
        if t=='E':  # entry of m -+ 1 (m=w, case B: [w,g]) ; scaling e^{+-(x6-c6)} of the 12/21 entries is handled by using the centre normalisation
            code=r[2]; e=code>>2; im=(code>>1)&1; sg=1 if code&1 else -1; ww=w if not CB else w+[2]+[c^1 for c in reversed(w)]+[3]; m=s.W(ww); z=m[e]; h=(arb(s.x[6])-s.c6).exp()
            if e==1: z=z/h
            if e==2: z=z*h
            si=1
            if not CB: si=1 if float(m[0].real)>0 else -1
            v=z.imag if im else z.real-(si if e in(0,3) else 0); return sg*v
side=dict(W=0,E=0,bad=0)
def root(w):   # w = c r^k c^-1 as a reduced word; returns c r c^-1.  In a torsion-free group w=1 iff the root is 1, and w commutes with x iff the root does
    i,j=0,len(w)
    while j>=i+2 and w[i]==w[j-1]^1: i+=1; j-=1
    n=j-i
    for p in range(1,n+1):
        if n%p==0 and all(w[q]==w[q-p] for q in range(i+p,j)): return w[:i+p]+w[j:]
def sidecond(q,r):   # necessary side conditions of a row, evaluated at a point (on the root of w, see root()): shift range, w not commuting with the relevant generator / not trivial, w short for E rows
    t=r[0]
    if t not in 'WE': return
    w=words[r[1]]; m=q.W(w if CB or t=='E' else root(w)); comm=lambda a,b:abs(a[1]*b[2]-a[2]*b[1])<1e-18 and abs((a[0]-a[3])*b[1])<1e-18 and abs((a[0]-a[3])*b[2])<1e-18
    if t=='W':
        mu=arb(r[2]); side['W']+=1; ok=True
        if mu>1: ok=not CB and mu*mu*sq(q.f[2])**2<=sq(q.f[1])**2*(1+arb(10)**-12)*mu and not comm(m,q.f)
        elif mu<1: ok=mu*sq(q.g[2])**2*(1+arb(10)**-12)>=sq(q.g[1])**2 and not comm(m,q.g)
        elif CB: ok=not comm(m,q.g)
        else: ok=not (abs(m[1])<1e-15 and abs(m[2])<1e-15 and abs(abs(m[0].real)-1)<1e-15)
        if CB:   # maximal f-syllables even
            z=''.join('F' if c<2 else 'g' for c in w).split('g'); ok=ok and all(len(y)%2==0 for y in z)
        if not ok: side['bad']+=1
    else:
        side['E']+=1
        if not q.N(m)<q.Nf: side['bad']+=1
def rows():
    n=by(); out=[]
    for _ in range(n):
        t=chr(by()); i=vi(); a=0
        if t=='W': a=ff()
        if t=='E': a=by()
        out.append(((t,i,a),ff()))
    return out
cnt=dict(K=0,C=0,S=0,X=0,tasks=0); bad=0; ev=0; clos=None
def pts(B):
    o=[]
    for k in range(4):
        x=[(lo if random.random()<.5 else hi) if k<2 else lo+(hi-lo)*random.random() for lo,hi in B]; q=Pt([arb(v) for v in x]); q.c6=arb((B[6][0]+B[6][1])/2); q.xf=x; o.append(q)
    return o
while p<len(D) and cnt['K']<MAX:
    t=chr(by())
    if t=='Q': break
    assert t=='T'; vi(); B=[(dd(),dd()) for _ in range(7)]; st=[B]; words=[]; cnt['tasks']+=1
    while True:
        t=chr(by())
        if t=='Z': assert not st; break
        if t=='N': n=by(); words.append([by() for _ in range(n)]); continue
        if t=='!': st=[]; continue
        B=st[-1]
        if t=='K':
            R=rows(); st.pop(); cnt['K']+=1; R=R[1:] if sab else R
            for q in pts(B):
                v=sum((l*q.row(r) for r,l in R),arb(0)); ev+=1; [sidecond(q,r) for r,l in R]
                if not v<0: bad+=1
        elif t=='C':
            n=by(); nb=list(B); P=pts(B); cnt['C']+=1
            for _ in range(n):
                jj=by(); j,sd=jj>>1,jj&1; bd=dd(); R=rows(); m=(B[j][0]+B[j][1])/2; h=(B[j][1]-B[j][0])/2; R=R[1:] if sab else R
                for q in P:     # +-x_j + h*sum lam R <= +-bd
                    v=(1 if sd else -1)*(arb(q.xf[j])-m)+h*sum((l*q.row(r) for r,l in R),arb(0))-(1 if sd else -1)*(arb(bd)-m); ev+=1
                    if not v<1e-14: bad+=1
                nb[j]=(nb[j][0],min(nb[j][1],bd)) if sd else (max(nb[j][0],bd),nb[j][1])
            st[-1]=nb
        elif t=='S':
            j=by(); lo,hi=B[j]; m=0.5*(lo+hi); st.pop(); a=list(B); b=list(B); a[j]=(lo,m); b[j]=(m,hi); st+= [a,b]; cnt['S']+=1
        elif t=='X': st.pop(); cnt['X']+=1
        elif t=='O': st.pop()
        else: raise SystemExit('unknown record '+repr(t))
        if cnt['K']>=MAX: break
print('chart ft,gt',FT,GT,'case','AB'[CB],cnt,'pointwise evaluations',ev,'violations',bad,'| side conditions',side)
