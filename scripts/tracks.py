#!/usr/bin/env python3
"""Full per-base Evo 2 track for a handful of loci, with repeat/spacer labelling kept."""
import os,json,base64,io,time,urllib.request,math
from concurrent.futures import ThreadPoolExecutor
import numpy as np
KEY=open(os.path.expanduser("~/.evo2_key")).read().strip()
URL="https://health.api.nvidia.com/v1/biology/arc/evo2-7b/forward"
IDX=[65,67,71,84]; B2I={b:k for k,b in enumerate("ACGT")}
def fwd(seq,tries=4):
    body=json.dumps({"sequence":seq,"output_layers":["unembed"]}).encode()
    for k in range(tries):
        try:
            r=urllib.request.Request(URL,data=body,method="POST",headers={"Authorization":"Bearer "+KEY,
                "Content-Type":"application/json","Accept":"application/json"})
            with urllib.request.urlopen(r,timeout=120) as z: resp=json.loads(z.read())
            a=np.load(io.BytesIO(base64.b64decode(resp["data"])))
            return np.squeeze(a[a.files[0]]).astype(np.float32)
        except Exception:
            if k==tries-1: raise
            time.sleep(2*(k+1))
sel=json.load(open("showcase.json")); want=set(sel["candidates"])|set(sel["reference"])
W={}
for f in ("windows.jsonl","imgvr_windows.jsonl","imgpr_windows.jsonl","perm_windows.jsonl"):
    try: fh=open(f)
    except FileNotFoundError: continue
    for l in fh:
        d=json.loads(l)
        if d["id"] in want and d["id"] not in W: W[d["id"]]=d
print("loci to track:",len(W))
def one(kv):
    k,d=kv
    s=d["seq"]; L=fwd(s)[:,IDX]
    L=L-L.max(1,keepdims=True); e=np.exp(L); P=e/e.sum(1,keepdims=True)
    H=-(P*np.log2(np.clip(P,1e-12,None))).sum(1)
    ic=np.concatenate([[np.nan],(2.0-H)[:-1]])
    lp=np.full(len(s),np.nan); pred=[""]*len(s)
    for j in range(1,len(s)):
        b=B2I.get(s[j],-1)
        if b>=0:
            lp[j]=math.log2(max(float(P[j-1,b]),1e-12)); pred[j]="ACGT"[int(P[j-1].argmax())]
    return k,{"id":k,"seq":s,"lab":d["lab"],"nsp":d["nsp"],"cast":d.get("cast"),"ev":d.get("ev"),
              "ic":[None if not np.isfinite(x) else round(float(x),3) for x in ic],
              "lp":[None if not np.isfinite(x) else round(float(x),3) for x in lp],
              "pred":"".join(c or "-" for c in pred)}
out={}
with ThreadPoolExecutor(max_workers=4) as ex:
    for k,v in ex.map(one,list(W.items())): out[k]=v
json.dump(out,open("showcase_tracks.json","w"))
print("wrote tracks for",len(out))
