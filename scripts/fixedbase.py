#!/usr/bin/env python3
"""For every array: is there a near-INVARIANT base at a fixed phase of some period?
That is the crispest physical reading of a periodic grammar."""
import json, glob
import numpy as np
def blocks(lab,tag):
    r=[];cur=None
    for i,c in enumerate(lab+"X"):
        if c==tag:
            if cur is None: cur=i
        elif cur is not None: r.append((cur,i)); cur=None
    return r
out=open("fixedbase.jsonl","w"); n=0
B="ACGT"
for f,src in (("windows.jsonl","CCDB"),("imgvr_windows.jsonl","IMGVR"),("imgpr_windows.jsonl","IMGPR")):
    for line in open(f):
        d=json.loads(line); s=d["seq"]; lab=d["lab"]
        bs=blocks(lab,"S"); sp=[s[i:j] for i,j in bs]
        if len(sp)<3: continue
        bases=[];loc=[]
        for x in sp:
            bases+=list(x); loc+=list(range(len(x)))
        bases=np.array(bases); loc=np.array(loc)
        if len(bases)<80: continue
        bg=np.array([np.mean(bases==c) for c in B])
        best=(0.0,0,0,"N",0.0)
        nfix=0
        for p in range(2,13):
            for ph in range(p):
                m=loc%p==ph; k=m.sum()
                if k<12: continue
                fr=np.array([np.mean(bases[m]==c) for c in B])
                j=int(fr.argmax())
                if fr[j]>=0.85 and bg[j]<0.6: nfix+=1
                sc=fr[j]-bg[j]
                if sc>best[0]: best=(sc,p,ph,B[j],fr[j])
        sc,p,ph,base,fr=best
        out.write(json.dumps({"id":d["id"],"src":src,"nsp":len(sp),"nbase":int(len(bases)),
            "best_gain":round(sc,3),"period":p,"phase":ph,"base":base,"freq":round(fr,3),
            "bg":round(float(bg[B.index(base)]),3),"n_fixed_slots":nfix})+"\n"); n+=1
out.close(); print("scored",n)
