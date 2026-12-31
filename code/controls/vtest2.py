import sys
from flint import acb, arb, ctx
ctx.prec=200
bad=n=0; tight=[]; wid=[]; ch={}
for l in sys.stdin:
    t=l.split(); w=t[0]; FT,GT=int(t[1]),int(t[2]); x=[arb(float.fromhex(s)) for s in t[3:]]; mu=x[0]; z0=acb(x[1],x[2]); z1=acb(x[3],x[4]); s=acb(x[5],x[6]); r=x[7]; vl,vh,lo,hi,cr,ci,er=x[8:15]
    er2=acb(r).exp(); es=s.exp()
    if FT==0: c,q=z0.cosh(),z0.sinh(); f=(c,er2*q,q/er2,c)
    else: f=(z0,er2,(z0*z0-1)/er2,z0)
    if GT==0: c,q=z1.cosh(),z1.sinh(); g=(c,q/es,q*es,c)
    else: g=(z1,(z1*z1-1)/es,es,z1)
    L={'f':f,'F':(f[3],-f[1],-f[2],f[0]),'g':g,'G':(g[3],-g[1],-g[2],g[0])}
    m=L[w[0]]
    for c in w[1:]: h=L[c]; m=(m[0]*h[0]+m[1]*h[2],m[0]*h[1]+m[1]*h[3],m[2]*h[0]+m[3]*h[2],m[2]*h[1]+m[3]*h[3])
    sq=lambda z:z.real*z.real+z.imag*z.imag
    N=sq(m[0])+sq(m[3])+sq(m[1])/mu+mu*sq(m[2]); n+=1; ch[(FT,GT)]=ch.get((FT,GT),0)+1
    if not (vl<=N and N<=vh and lo<=N and N<=hi) or not (abs(m[0]-acb(cr,ci))<=er): bad+=1; print('BAD',l[:100],N)
    wid.append(float((vh-vl)/N)); tight.append(float((hi-N)/(hi-lo+arb(1e-300))))
wid.sort(); print('points',n,ch,'violations',bad,'relative width of pointwise enclosure: min %.1e median %.1e'%(wid[0],wid[len(wid)//2]),'closest approach to upper bound %.3g'%min(tight))
