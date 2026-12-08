#!/usr/bin/env python3
"""Complete-coverage, Evo2-free oddity scan over every array window.
Positional-composition periodicity (permutation-tested), spacer redundancy,
repeat conservation, length regularity, GC skew between spacers and flank."""
import json, math, sys, itertools, glob
import numpy as np
SH=int(sys.argv[1]); NSH=int(sys.argv[2]); NP=500
rng=np.random.default_rng(500+SH); PER=list(range(2,13)); B2I={b:k for k,b in enumerate("ACGT")}
def Gvec(codes,loc,p):
    R,N=codes.shape; ph=(loc%p).astype(np.int64)
    key=(np.arange(R)[:,None]*(p*4))+ph[None,:]*4+codes
    c=np.bincount(key.ravel(),minlength=R*p*4).reshape(R,p,4).astype(np.float64)
    tot=c.sum(axis=(1,2),keepdims=True); f=c.sum(axis=1,keepdims=True)/tot
    e=f*c.sum(axis=2,keepdims=True); ok=(c>0)&(e>0)
    return 2*np.where(ok,c*np.log(np.where(ok,c/np.maximum(e,1e-12),1)),0).sum(axis=(1,2))
def blocks(lab,tag):
    r=[];cur=None
    for i,c in enumerate(lab+"X"):
        if c==tag:
            if cur is None: cur=i
        elif cur is not None: r.append((cur,i)); cur=None
    return r
def mid(xs):
    b=0.0
    for a,c in itertools.combinations(xs,2):
        L=min(len(a),len(c))
        if L<15: continue
        b=max(b,sum(x==y for x,y in zip(a[:L],c[:L]))/L)
    return b
out=open("seqscan_%02d.jsonl"%SH,"w"); n=0; li=0
for f in ("ccdb/windows.jsonl","imgvr_windows.jsonl","imgpr_windows.jsonl"):
    src={"ccdb/windows.jsonl":"CCDB","imgvr_windows.jsonl":"IMGVR","imgpr_windows.jsonl":"IMGPR"}[f]
    for line in open(f):
        li+=1
        if li%NSH!=SH: continue
        d=json.loads(line); s=d["seq"]; lab=d["lab"]
        sp=[s[i:j] for i,j in blocks(lab,"S")]; rp=[s[i:j] for i,j in blocks(lab,"R")]
        fl=[s[i:j] for i,j in blocks(lab,"F")]
        if len(sp)<3: continue
        b=[];loc=[];spid=[]
        for k,x in enumerate(sp):
            for jj,c in enumerate(x):
                v=B2I.get(c,-1)
                if v>=0: b.append(v); loc.append(jj); spid.append(k)
        b=np.array(b); loc=np.array(loc); spid=np.array(spid)
        if len(b)<60: continue
        perms=np.tile(b,(NP,1))
        for u in np.unique(spid):
            g=np.flatnonzero(spid==u)
            perms[:,g]=b[rng.permuted(np.tile(g,(NP,1)),axis=1)]
        codes=np.vstack([b[None,:],perms])
        gc=lambda x:(x.count("G")+x.count("C"))/max(len(x),1)
        r={"id":d["id"],"src":src,"nsp":len(sp),"npos":int(len(b)),
           "sp_maxid":round(mid(sp),3),"rp_maxid":round(mid(rp),3) if len(rp)>1 else None,
           "sp_len":round(float(np.mean([len(x) for x in sp])),1),
           "sp_len_sd":round(float(np.std([len(x) for x in sp])),2),
           "rp_len":round(float(np.mean([len(x) for x in rp])),1) if rp else None,
           "gc_sp":round(float(np.mean([gc(x) for x in sp])),3),
           "gc_fl":round(float(np.mean([gc(x) for x in fl])),3) if fl else None}
        for p in PER:
            g=Gvec(codes,loc,p)
            r["z%d"%p]=round(float((g[0]-g[1:].mean())/(g[1:].std()+1e-9)),3)
            r["p%d"%p]=round(float((1+(g[1:]>=g[0]).sum())/(NP+1)),5)
        r["nsig"]=sum(r["p%d"%p]<0.01 for p in PER)
        bp=max(PER,key=lambda p:r["z%d"%p]); r["bestP"]=bp; r["bestz"]=r["z%d"%bp]
        r["spec"]=round(r["bestz"]-sorted([r["z%d"%p] for p in PER])[-2],3)
        out.write(json.dumps(r)+"\n"); n+=1
out.close(); print("shard %d: %d"%(SH,n))
