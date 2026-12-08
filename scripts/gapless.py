#!/usr/bin/env python3
"""Profile-free, census-free predictor of a pentameric guide array: GAPLESS alignment.
Slide the array against itself and against its own other units with no gaps, and ask
whether identity peaks specifically at offsets that are multiples of 5.
Nothing here uses vipr_lib, the 2,735-effector census, or any prior scaffold."""
import json, sys, itertools
import numpy as np
rng=np.random.default_rng(17)
SH=int(sys.argv[1]); NSH=int(sys.argv[2]); NS=30
def blocks(lab,tag):
    r=[];cur=None
    for i,c in enumerate(lab+"X"):
        if c==tag:
            if cur is None: cur=i
        elif cur is not None: r.append((cur,i)); cur=None
    return r
def selfprofile(a, kmax=60):
    """identity vs offset, gapless"""
    out=np.full(kmax+1, np.nan)
    for k in range(1,min(kmax,len(a)-25)+1):
        out[k]=float(np.mean(a[:-k]==a[k:]))
    return out
def pentascore(a, kmax=60):
    p=selfprofile(a,kmax)
    k=np.arange(len(p))
    m5=np.isfinite(p)&(k>0)&(k%5==0)
    mo=np.isfinite(p)&(k>0)&(k%5!=0)
    if m5.sum()<4 or mo.sum()<10: return None
    return float(p[m5].mean()-p[mo].mean())
def pairwise_offsets(units):
    """best gapless offset between every pair of units; is it a multiple of 5?"""
    best=[]
    for x,y in itertools.combinations(units,2):
        a=np.frombuffer(x.encode(),dtype=np.uint8); b=np.frombuffer(y.encode(),dtype=np.uint8)
        bo=None;bs=-1
        for off in range(-20,21):
            if off>=0: u,v=a[off:],b[:len(a)-off]
            else: u,v=a[:len(a)+off],b[-off:]
            n=min(len(u),len(v))
            if n<20: continue
            s=float(np.mean(u[:n]==v[:n]))
            if s>bs: bs=s; bo=off
        if bo is not None: best.append((bo,bs))
    if len(best)<3: return None,None
    fr5=float(np.mean([abs(o)%5==0 for o,_ in best]))
    return fr5, float(np.mean([s for _,s in best]))
out=open("gapless_%02d.jsonl"%SH,"w"); n=0; li=0
for f,src in (("windows.jsonl","CCDB"),("imgvr_windows.jsonl","IMGVR"),
              ("imgpr_windows.jsonl","IMGPR"),("perm_windows.jsonl","PERM")):
    try: fh=open(f)
    except FileNotFoundError: continue
    for line in fh:
        li+=1
        if li%NSH!=SH: continue
        d=json.loads(line); s=d["seq"]; lab=d["lab"]
        sp=[s[i:j] for i,j in blocks(lab,"S") if j-i>=25]
        if len(sp)<3: continue
        cat="".join(sp)
        a=np.frombuffer(cat.encode(),dtype=np.uint8)
        obs=pentascore(a)
        if obs is None: continue
        nul=[]
        for _ in range(NS):
            b=a.copy(); rng.shuffle(b)
            v=pentascore(b)
            if v is not None: nul.append(v)
        if len(nul)<10: continue
        nul=np.array(nul)
        z=float((obs-nul.mean())/(nul.std()+1e-9))
        fr5,mid=pairwise_offsets(sp)
        out.write(json.dumps({"id":d["id"],"src":src,"nsp":len(sp),
            "penta_gain":round(obs,4),"penta_z":round(z,2),
            "pair_frac_off5":round(fr5,3) if fr5 is not None else None,
            "pair_id":round(mid,3) if mid is not None else None})+"\n"); n+=1
out.close(); print("shard %d: %d"%(SH,n))
