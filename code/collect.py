# usage: collect.py REGION FRONTIER LOG... : every frontier task was accepted by the verifier (OK line) and no log contains a failure.
# Logs in a directory "redo" are read last: they replace the main result of the same task.
import sys,os
reg,fr=sys.argv[1:3]; n=sum(1 for l in open(fr) if l.startswith('BOX')); ok={}; aborted=set(); fail=0
logs=sorted(sys.argv[3:],key=lambda f:os.path.basename(os.path.dirname(f))=='redo')
for fn in logs:
    for l in open(fn):
        t=l.split()
        if not t: continue
        if t[0]=='OK': ok[int(t[1])]=(int(t[3]),int(t[5]),int(t[7]))
        elif t[0]=='ABORTED': aborted.add(int(t[1]))
        elif t[0]=='FAIL': fail+=1
miss=[i for i in range(n) if i not in ok]; good=not miss and not fail and not (aborted-set(ok))
print('region',reg,'tasks',n,'accepted',len(ok),'missing',len(miss),miss[:20],'boxes',sum(v[0] for v in ok.values()),'excluded leaves',sum(v[1] for v in ok.values()),'surviving boxes',sum(v[2] for v in ok.values()),'COMPLETE' if good else 'INCOMPLETE')
sys.exit(not good)
