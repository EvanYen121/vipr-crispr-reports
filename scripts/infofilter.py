import json, sys
import numpy as np
SH=int(sys.argv[1]); NSH=int(sys.argv[2])
def blocks(lab,tag):
    r=[];cur=None
    for i,c in enumerate(lab+"X"):
        if c==tag:
            if cur is None: cur=i
        elif cur is not None: r.append((cur,i)); cur=None
    return r
out=open("info_%02d.txt"%SH,"w"); li=0; n=0
for f in ("windows.jsonl","imgvr_windows.jsonl","imgpr_windows.jsonl","perm_windows.jsonl"):
    try: fh=open(f)
    except FileNotFoundError: continue
    for l in fh:
        li+=1
        if li%NSH!=SH: continue
        d=json.loads(l)
        sp=[d["seq"][i:j] for i,j in blocks(d["lab"],"S") if j-i>=25]
        if len(sp)<3: continue
        b=np.array(list("".join(sp))); loc=[]
        for x in sp: loc+=list(range(len(x)))
        loc=np.array(loc); bg=np.clip(np.array([np.mean(b==c) for c in "ACGT"]),1e-9,None)
        Hbg=float(-(bg*np.log2(bg)).sum()); H=[]
        for p in range(5):
            fr=np.clip(np.array([np.mean(b[loc%5==p]==c) for c in "ACGT"]),1e-9,None)
            H.append(float(-(fr*np.log2(fr)).sum()))
        if sum(1 for h in H if h<Hbg-0.55)>=1 and sum(1 for h in H if h>Hbg-0.20)>=2:
            out.write(d["id"]+"\n"); n+=1
out.close(); print("shard %d: %d pass"%(SH,n))
