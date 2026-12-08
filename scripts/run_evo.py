#!/usr/bin/env python3
"""Evo 2 forward pass over CRISPR array windows. No hypothesis -- extract a broad
feature vector per window from the per-base distribution and write it out."""
import os,json,base64,io,time,urllib.request,sys,math,threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np
KEY=open(os.path.expanduser("~/.evo2_key")).read().strip()
URL="https://health.api.nvidia.com/v1/biology/arc/evo2-40b/forward"
IDX=[65,67,71,84]; B2I={b:k for k,b in enumerate("ACGT")}
OUT=sys.argv[1]; LIM=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
done=set()
if os.path.exists(OUT):
    for l in open(OUT):
        try: done.add(json.loads(l)["id"])
        except: pass
print("resuming, already have", len(done), flush=True)
lock=threading.Lock(); fh=open(OUT,"a")
def fwd(seq,tries=6):
    body=json.dumps({"sequence":seq,"output_layers":["unembed"]}).encode()
    for k in range(tries):
        try:
            req=urllib.request.Request(URL,data=body,method="POST",headers={
              "Authorization":"Bearer "+KEY,"Content-Type":"application/json","Accept":"application/json"})
            with urllib.request.urlopen(req,timeout=600) as r: resp=json.loads(r.read())
            z=np.load(io.BytesIO(base64.b64decode(resp["data"])))
            return np.squeeze(z[z.files[0]]).astype(np.float32)
        except Exception as e:
            if k==tries-1: raise
            time.sleep(1.5*(k+1)+np.random.rand()*2)
PER=list(range(2,13))
def feats(seq,lab,L):
    P=L[:,IDX]; P=P-P.max(1,keepdims=True); e=np.exp(P); P=e/e.sum(1,keepdims=True)
    H=-(P*np.log2(np.clip(P,1e-12,None))).sum(1)
    ic=np.concatenate([[np.nan],(2.0-H)[:-1]])            # ic[j] for base j
    lp=np.full(len(seq),np.nan)
    for j in range(1,len(seq)):
        b=B2I.get(seq[j],-1)
        if b>=0: lp[j]=math.log2(max(float(P[j-1,b]),1e-12))
    lab=np.array(list(lab)); ok=np.isfinite(lp)
    f={}
    for tag in "FRS":
        m=(lab==tag)&ok
        f["lp_"+tag]=float(lp[m].mean()) if m.sum()>5 else None
        f["ic_"+tag]=float(ic[m].mean()) if m.sum()>5 else None
        f["sd_"+tag]=float(lp[m].std()) if m.sum()>5 else None
    # per-unit trends: does the model learn the repeat? do spacers get predictable?
    def blocks(tag):
        idx=np.flatnonzero(lab==tag); out=[]
        if len(idx)==0: return out
        s=idx[0]; prev=idx[0]
        for i in idx[1:]:
            if i!=prev+1: out.append((s,prev)); s=i
            prev=i
        out.append((s,prev)); return out
    for tag in "RS":
        bs=blocks(tag); ys=[]
        for a,b in bs:
            m=ok[a:b+1]
            if m.sum()>5: ys.append(float(lp[a:b+1][m].mean()))
        f["n"+tag]=len(ys)
        if len(ys)>=3:
            x=np.arange(len(ys),dtype=float)
            f["slope_"+tag]=float(np.polyfit(x,ys,1)[0])
            f["first_"+tag]=ys[0]; f["last_"+tag]=ys[-1]
            f["range_"+tag]=float(max(ys)-min(ys))
        else:
            f["slope_"+tag]=None; f["first_"+tag]=None; f["last_"+tag]=None; f["range_"+tag]=None
    # periodicity of the IC track inside spacers, spacer-local coordinate, incoherent over spacers
    bs=blocks("S"); tot=0.0; spec={p:0.0 for p in PER}
    for a,b in bs:
        w=np.nan_to_num(np.clip(ic[a:b+1],0,None)); n=len(w)
        if n<15: continue
        tot+=float((w**2).sum())
        for p in PER:
            th=2*math.pi*(np.arange(n)%p)/p
            spec[p]+=float(abs((w*np.exp(1j*th)).sum())**2)
    for p in PER: f["per%d"%p]=(spec[p]/tot) if tot>0 else None
    return f
def one(d):
    if d["id"] in done: return None
    try:
        L=fwd(d["seq"])
        f=feats(d["seq"],d["lab"],L)
        f.update({"id":d["id"],"ev":d["ev"],"nsp":d["nsp"],"cast":d["cast"],
                  "casd":d["casd"],"len":len(d["seq"])})
        with lock: fh.write(json.dumps(f)+"\n"); fh.flush()
        return 1
    except Exception as ex:
        with lock: fh.write(json.dumps({"id":d["id"],"err":repr(ex)[:120]})+"\n"); fh.flush()
        return 0
recs=[]
for l in open("windows_shuf.jsonl"):
    d=json.loads(l)
    if d["id"] not in done: recs.append(d)
    if len(recs)>=LIM: break
print("to do:",len(recs),flush=True)
t0=time.time(); c=0
with ThreadPoolExecutor(max_workers=16) as ex:
    for r in ex.map(one,recs):
        c+=1
        if c%250==0:
            el=time.time()-t0
            print("  %d/%d  %.0fs  %.2f/s  eta %.0f min"%(c,len(recs),el,c/el,(len(recs)-c)/(c/el)/60),flush=True)
print("done %d in %.0f s"%(c,time.time()-t0))
