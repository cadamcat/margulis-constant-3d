# Failing controls for the verifier: four sabotaged searches whose certificates must be rejected at the Weeks box, the Weeks box at two cutoffs, random bit flips.
# usage: sabotage.py WORKDIR   (run in this directory)
import subprocess,random,sys,os
W=sys.argv[1]; what=['sabotage']; OPT='th0=0.8 kt=0.2 adopt=0.92 d5=42 ddeep=54 rec=200 rw=3 thin=0.25'.split()
CC='c++ -O3 -march=native -fno-math-errno -fno-trapping-math -ffp-contract=fast -std=c++17 -w -o'.split()
src=open('../csearch_redo.cpp').read()
def build(name,reps):
    s=src
    for a,b in reps:
        assert s.count(a)>=1,a; s=s.replace(a,b,1)
    open('%s/%s.cpp'%(W,name),'w').write(s); subprocess.check_call(CC+['%s/%s'%(W,name),'%s/%s.cpp'%(W,name)])
def box(P,h,fn): open(fn,'w').write('BOX 0 '+' '.join('%s %s'%((x-(h if not z else 0)).hex(),(x+(h if not z else 0)).hex()) for x,z in P)+'\n')
def run(name,c,boxes,ch,extra=[],budget=200000):
    p=subprocess.run(['%s/%s'%(W,name),'mode=tasks','ch=2','c='+c,'cert=1','boxes='+boxes,'budget=%d'%budget]+OPT+ch+extra,capture_output=True)
    q=subprocess.run([W+'/verify2','mode=tasks','c='+c,'c0=0.104','th0=0.8','boxes='+boxes]+ch,input=p.stdout,capture_output=True); o=q.stdout.decode().strip().split('\n')
    return p.stdout,q.returncode,o
subprocess.check_call('c++ -O3 -march=native -ffp-contract=off -std=c++17 -w -o'.split()+[W+'/verify2','../verify2.cpp'])
build('good',[])
if 'sabotage' in what:
    P=None
    for l in open('pts2.txt'):
        t=l.split()
        if t[0]=='m003(-3,1):A' and t[12]=='1': P=[(float(v),False) for v in t[2:9]]
    fn=W+'/w2.txt'; box(P,0.02,fn); ch='B=0 ft=0 gt=0 gs=1'.split()
    build('bad_nonid',[("bool ni=isni();","bool ni=true;")])
    build('bad_shift',[("muhi=CB?1:exp(4*(c.bm[6]-c.bh[6]))*(1-1e-9);","muhi=CB?1:exp(4*(c.bm[6]-c.bh[6]))*2;")])
    build('bad_far',[("return s+1e-9*(1+mag)+4e-11*sl; }","return s-0.05*fabs(s)-0.001; }")])
    build('bad_taylor',[("D n1=A1+tau*M0,n2=A2+tau*M1+tau*tau/2*P0,","W.n.eT; D n1=A1+tau*M0,n2=0.2*(A2+tau*M1+tau*tau/2*P0),")])
    for n in ('good','bad_nonid','bad_shift','bad_far','bad_taylor'):
        _,rc,o=run(n,'0.775',fn,ch); print('Weeks box +-0.02, c=0.775',n,'rc',rc,o[-1][:90],'survivors',sum(x.startswith('SURV') for x in o))
    _,rc,o=run('good','0.7744',fn,ch); print('Weeks box +-0.02, c=0.7744 good rc',rc,o[-1][:90])
    for n in ('good','bad_shift','bad_far','bad_taylor','bad_nonid'):
        _,rc,o=run(n,'0.775','../A1.fr',ch,['P=2000','r=3']); print('18 frontier tasks',n,'rc',rc,o[-1][:90])
    data,rc,o=run('good','0.775','../A1.fr',ch,['P=20000','r=5']); print('base',rc,len(data)); random.seed(1); rej=acc=0
    for t in range(300):
        d=bytearray(data); i=random.randrange(120,len(d)); d[i]^=1<<random.randrange(8)
        q=subprocess.run([W+'/verify2','mode=tasks','c=0.775','c0=0.104','th0=0.8','boxes='+'../A1.fr']+ch,input=bytes(d),capture_output=True)
        if q.returncode: rej+=1
        else: acc+=1
    print('random bit flips: rejected',rej,'accepted',acc,'(a flip in a multiplier or word can leave a valid proof; the verifier rechecks what it accepts)')
