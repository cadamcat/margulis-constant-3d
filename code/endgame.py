# Endgame: cluster the survivor boxes; on every cluster show that the Weeks relators are forced and that the relator equations
# have at most one solution in the hull.  Ball arithmetic: python-flint (Arb).   usage: endgame.py REGIONS.txt LOGFILES...  (log names start with the region)
import sys,os,itertools
from flint import acb, arb, acb_mat, ctx
ctx.prec=160
RP=[('FFGGFFgFg','FFGGfGfGG')]      # a=F,b=G : aabbaaBaB, aabbAbAbb (SnapPy's presentation of m003(-3,1)); images under f->f^-1, g->g^-1, f<->g are tried too
def images(p):
    out=[]
    for sw in (0,1):
        for i in (0,1):
            for j in (0,1):
                T={'f':'f','F':'F','g':'g','G':'G'}
                if i: T['f'],T['F']='F','f'
                if j: T['g'],T['G']='G','g'
                if sw: T={k:{'f':'g','F':'G','g':'f','G':'F'}[v] for k,v in T.items()}
                out.append(tuple(''.join(T[c] for c in w) for w in p))
    return out
class J:
    def __init__(s,v,d): s.v=v; s.d=d
    def __add__(s,o): return J(s.v+o.v,[x+y for x,y in zip(s.d,o.d)])
    def __mul__(s,o): return J(s.v*o.v,[s.v*y+x*o.v for x,y in zip(s.d,o.d)])
    def neg(s): return J(-s.v,[-x for x in s.d])
Z=acb(0); O=acb(1)
def gens(z0,z1,s,ft,gt):   # letters W at c6=0: derivatives with respect to z0,z1,z2=s  (s=x4+x6+i x5); D W D^-1 with D=diag(e^{x6/2},..) is the normalised letter
    if ft==0: C,S=z0.cosh(),z0.sinh(); ja=J(C,[S,Z,Z]); f12=J(S,[C,Z,Z]); f21=f12
    else: ja=J(z0,[O,Z,Z]); f12=J(O,[Z,Z,Z]); f21=J(z0*z0-1,[2*z0,Z,Z])
    e=J(s.exp(),[Z,Z,s.exp()]); ei=J((-s).exp(),[Z,Z,-(-s).exp()])
    if gt==0: C,S=z1.cosh(),z1.sinh(); jb=J(C,[Z,S,Z]); q=J(S,[Z,C,Z]); g12=q*ei; g21=q*e
    else: jb=J(z1,[Z,O,Z]); g21=e; g12=J(z1*z1-1,[Z,2*z1,Z])*ei
    return {'f':[ja,f12,f21,ja],'F':[ja,f12.neg(),f21.neg(),ja],'g':[jb,g12,g21,jb],'G':[jb,g12.neg(),g21.neg(),jb]}
def word(w,G):
    m=G[w[0]]
    for c in w[1:]:
        h=G[c]; m=[m[0]*h[0]+m[1]*h[2],m[0]*h[1]+m[1]*h[3],m[2]*h[0]+m[3]*h[2],m[2]*h[1]+m[3]*h[3]]
    return m
def box(v):
    r=[arb(v[2*j]).union(arb(v[2*j+1])) for j in range(7)]; return acb(r[0],r[1]),acb(r[2],r[3]),acb(r[4]+r[6],r[5]),r[6]
def sq(z): return z.real*z.real+z.imag*z.imag
def N(m,x6): b=(2*x6).exp(); return sq(m[0].v)+sq(m[3].v)+b*sq(m[1].v)+sq(m[2].v)/b
reg={}
for l in open(sys.argv[1]): t=l.split(); reg[t[0]]={k:int(v) for k,v in (z.split('=') for z in t[1:])}
surv={}; redo={}
# logs named REGION.TASK.cCUTOFF.log are reruns of single tasks; their result replaces that of the main run
for fn in sys.argv[2:]:
    b=os.path.basename(fn)
    if '.c0.' in b: redo[(b.split('.')[0],b.split('.')[1])]=fn
print('tasks redone, with cutoff:',{'/'.join(k):os.path.basename(v).split('.c')[1][:-4] for k,v in redo.items()})
for fn in sys.argv[2:]:
    n=os.path.basename(fn).split('.')[0]
    for l in open(fn):
        t=l.split()
        if t and t[0]=='SURVIVOR' and ((n,t[1]) not in redo or redo[(n,t[1])]==fn): surv.setdefault(n,[]).append([float.fromhex(x) for x in t[2:16]])
allok=True
for n,L in sorted(surv.items()):
    # clusters: boxes whose 1e-3 neighbourhoods touch
    cl=[]
    for s in L:
        hit=[c for c in cl if any(all(s[2*j]-1e-3<=q[2*j+1] and q[2*j]-1e-3<=s[2*j+1] for j in range(7)) for q in c)]
        m=[s]
        for c in hit: m+=c; cl.remove(c)
        cl.append(m)
    B,ft,gt=reg[n]['B'],reg[n]['ft'],reg[n]['gt']
    for c in cl:
        hull=[min(s[i] for s in c) if i%2==0 else max(s[i] for s in c) for i in range(14)]
        print('region',n,'cluster of',len(c),'boxes, centre',['%.9f'%((hull[2*j]+hull[2*j+1])/2) for j in range(7)],'widths',['%.1e'%(hull[2*j+1]-hull[2*j]) for j in range(7)])
        found=False
        for r in images(RP[0]):
            if B: r=tuple(''.join(ch*2 if ch in 'fF' else ch for ch in w) for w in r)
            ok=0
            for s in c:
                z0,z1,sg,x6=box(s); G=gens(z0,z1,sg,ft,gt); ref=N(word('ff',G) if B else G['f'],x6)
                if all((N(word(w,G),x6)-ref)<0 for w in r): ok+=1
                else: break
            if ok<len(c): continue
            z0,z1,sg,x6=box(hull); G=gens(z0,z1,sg,ft,gt); m1,m2=word(r[0],G),word(r[1],G); sgn=all(abs(m[0].v.real)>0.5 for m in (m1,m2));   # the sign of m=+-1 is the same on the whole hull
            ents=[m1[0],m1[1],m1[2],m2[0],m2[1],m2[2]]; best=None
            for q in itertools.combinations(range(6),3):
                JJ=[[ents[i].d[t] for t in range(3)] for i in q]
                try: P=acb_mat([[x.mid() for x in row] for row in JJ]).inv()
                except ZeroDivisionError: continue
                P=acb_mat([[P[i,j].mid() for j in range(3)] for i in range(3)]); D=P*acb_mat(JJ)-acb_mat([[1 if i==j else 0 for j in range(3)] for i in range(3)])
                nrm=max((sum((D[i,j].abs_upper() for j in range(3)),arb(0)) for i in range(3)),key=float)
                if best is None or nrm<best: best=nrm
            print('  relators',r,'forced on all',ok,'boxes; ||PJ-1|| <=',best,'=> at most one solution in the hull:',bool(best<1)); found=bool(best<1) and sgn
            if found: break
        if not found: print('  NOT RESOLVED'); allok=False
allok=allok and len(surv)>0      # the Weeks point itself must survive
print('survivor boxes',sum(map(len,surv.values())),'ALL CLUSTERS RESOLVED' if allok else 'UNRESOLVED CLUSTERS'); sys.exit(not allok)
