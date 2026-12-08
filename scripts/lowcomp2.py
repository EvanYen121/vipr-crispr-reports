#!/usr/bin/env python3
"""Internal tandem-repeat score, normalised against within-spacer shuffles so it is
length- and composition-fair. Positive z = the spacer self-matches more than chance."""
import json, sys
import numpy as np
rng=np.random.default_rng(31)
SH=int(sys.argv[1]); NSH=int(sys.argv[2]); NS=24
def blocks(lab,tag):
    r=[];cur=None
    for i,c in enumerate(lab+"X"):
        if c==tag:
            if cur is None: cur=i
        elif cur is not None: r.append((cur,i)); cur=None
    return r
def maxsr(a,maxk):
    best=0.0
    for k in range(1,min(maxk,len(a)-12)+1):
        f=float(np.mean(a[:-k]==a[k:]))
        if f>best: best=f
    return best
def srz(x,maxk):
    a=np.frombuffer(x.encode(),dtype=np.uint8)
    o=maxsr(a,maxk)
    nul=[]
    for _ in range(NS):
        b=a.copy(); rng.shuffle(b); nul.append(maxsr(b,maxk))
    nul=np.array(nul)
    return (o-nul.mean())/(nul.std()+1e-9), o
out=open("lowcomp2_%02d.jsonl"%SH,"w"); n=0; li=0
for f,src in (("windows.jsonl","CCDB"),("imgvr_windows.jsonl","IMGVR"),("imgpr_windows.jsonl","IMGPR")):
    for line in open(f):
        li+=1
        if li%NSH!=SH: continue
        d=json.loads(line); s=d["seq"]; lab=d["lab"]
        sp=[s[i:j] for i,j in blocks(lab,"S") if j-i>=20]
        if len(sp)<3: continue
        zs=[srz(x,24) for x in sp]
        cat="".join(sp); cz,co=srz(cat,80)
        out.write(json.dumps({"id":d["id"],"src":src,
            "srz_mean":round(float(np.mean([z for z,_ in zs])),2),
            "srz_max":round(float(np.max([z for z,_ in zs])),2),
            "cat_srz":round(float(cz),2)})+"\n"); n+=1
out.close(); print("shard %d: %d"%(SH,n))
