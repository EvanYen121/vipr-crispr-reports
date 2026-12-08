#!/usr/bin/env python3
"""Checkpoint analysis of the Evo 2 CRISPR-array sweep. Unsupervised oddity classes,
each paired with the sequence-only artefact control that could explain it away."""
import json, sys, collections, datetime
import numpy as np
E=[]
import glob
for l in [x for f in sorted(glob.glob("evofeat7b*.jsonl")) if "decoy" not in f for x in open(f)]:
    try:
        d=json.loads(l)
        if "err" not in d and d.get("lp_S") is not None: E.append(d)
    except: pass
S={}
for l in open("seqfeat.jsonl"):
    d=json.loads(l); S[d["id"]]=d
for r in E:
    if r.get("src") in (None,"?"):
        r["src"]="IMGVR" if r["id"].startswith("IMGVR:") else ("IMGPR" if r["id"].startswith("IMGPR:") else "CCDB")
    r.update({k:v for k,v in S.get(r["id"],{}).items() if k not in ("id","src")})
    r["gap"]=r["lp_R"]-r["lp_S"]
    r["sp_excess"]=r["lp_S"]-(r["lp_F"] if r.get("lp_F") is not None else -1.75)
    ps={p:r.get("per%d"%p) for p in range(2,13) if r.get("per%d"%p) is not None}
    r["maxper"]=max(ps.values()) if ps else 0.0
    r["argper"]=max(ps,key=ps.get) if ps else 0
    if (r.get("nS") or 0)<6: r["slope_S"]=None
CLEAN=[r for r in E if (r.get("sp_maxid") is not None and r["sp_maxid"]<0.60)]
def pct(v,x): return 100*float(np.mean(np.array(v)>=x))
now=datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
out=[]
W=out.append
W("# Evo 2 sweep over CRISPR arrays — oddity registry")
W("")
W("_checkpoint %s_  "%now)
bysrc=collections.Counter(r.get("src","?") for r in E)
W("**Scored so far: %d arrays** (%s). Non-redundant spacers (max pairwise ID < 0.60): %d."%(
    len(E),", ".join("%s %d"%(k,v) for k,v in sorted(bysrc.items())),len(CLEAN)))
W("")
W("## What a CRISPR array looks like to Evo 2")
W("")
W("| feature | meaning | p1 | median | p99 |")
W("|---|---|---|---|---|")
DESC={"lp_R":"log2 P(base) in repeats","lp_S":"log2 P(base) in spacers","lp_F":"log2 P(base) in flanks",
      "gap":"repeat minus spacer predictability","sp_excess":"spacer predictability above its own flank",
      "ic_S":"information content in spacers (bits)","slope_R":"repeats get easier along the array",
      "slope_S":"spacers get easier along the array","maxper":"strongest periodicity in the spacer IC track"}
for k in ("lp_R","lp_S","lp_F","gap","sp_excess","ic_S","slope_R","slope_S","maxper"):
    v=np.array([r[k] for r in E if r.get(k) is not None],float)
    if len(v)<50: continue
    W("| `%s` | %s | %.3f | %.3f | %.3f |"%(k,DESC[k],np.percentile(v,1),np.median(v),np.percentile(v,99)))
W("")
W("Baseline reading: the model reconstructs repeats almost perfectly and learns nothing about spacers — "
  "spacer log2 P sits at the %.2f-bit random floor (log2 0.25 = -2.00). That is the correct answer for "
  "independent captures, and it is what makes departures interesting."%np.median([r["lp_S"] for r in E]))
def table(rows, cols, hdr):
    W(""); W("| "+" | ".join(hdr)+" |"); W("|"+"---|"*len(hdr))
    for r in rows:
        W("| "+" | ".join(c(r) for c in cols)+" |")
def ident(r):
    s=r.get("src","?"); i=r["id"]
    return "`%s`"%(i[:8] if s=="CCDB" else i[:38])
def ctx(r):
    if r.get("src")!="CCDB": return r.get("src","?")
    return (r["cast"] if r["cast"]!="NONE" else "orphan")+" ev%d"%r["ev"]
# ---- O1
W(""); W("## O1 — Evo 2 knows the spacers")
W(""); W("Spacer log-probability far above the window's *own* flanking DNA, so it is not "
         "memorisation of the genome. Redundancy-controlled: near-duplicate spacer sets excluded.")
g=sorted([r for r in CLEAN if r.get("sp_excess") is not None],key=lambda r:-r["sp_excess"])[:20]
table(g,[ident,lambda r:ctx(r),lambda r:"%d"%r["nsp"],lambda r:"%.2f"%r["lp_F"],
         lambda r:"%.2f"%r["lp_S"],lambda r:"**%+.2f**"%r["sp_excess"],lambda r:"%.2f"%r["gap"],
         lambda r:"%.2f"%r["ic_S"],lambda r:"%.2f"%r["sp_maxid"]],
      ["array","context","sp","lp_F","lp_S","excess","gap","ic_S","maxID"])
# ---- O2
W(""); W("## O2 — inverted contrast: the spacers are more predictable than the repeats")
W(""); W("`gap` <= 0 should not happen in a real array.")
g=sorted([r for r in CLEAN if r["gap"]<=0.15],key=lambda r:r["gap"])[:15]
table(g,[ident,lambda r:ctx(r),lambda r:"%d"%r["nsp"],lambda r:"%.2f"%r["lp_R"],
         lambda r:"%.2f"%r["lp_S"],lambda r:"**%+.2f**"%r["gap"],lambda r:"%.2f"%r["sp_maxid"]],
      ["array","context","sp","lp_R","lp_S","gap","maxID"])
# ---- O3
W(""); W("## O3 — the repeat never becomes predictable")
W(""); W("Many repeat copies, yet the model keeps guessing. The called repeat is not conserved.")
g=sorted([r for r in E if (r.get("nR") or 0)>=5],key=lambda r:r["lp_R"])[:15]
table(g,[ident,lambda r:ctx(r),lambda r:"%d"%r["nsp"],lambda r:"**%.2f**"%r["lp_R"],
         lambda r:"%.2f"%r["lp_S"],lambda r:"%s"%(("%.2f"%r["rp_maxid"]) if r.get("rp_maxid") is not None else "-")],
      ["array","context","sp","lp_R","lp_S","repeat maxID"])
# ---- O4
W(""); W("## O4 — periodic structure in the spacer information track")
g=sorted([r for r in CLEAN if r.get("maxper")],key=lambda r:-r["maxper"])[:15]
table(g,[ident,lambda r:ctx(r),lambda r:"%d"%r["nsp"],lambda r:"%d"%r["argper"],
         lambda r:"**%.2f**"%r["maxper"],lambda r:"%.2f"%r["lp_S"],lambda r:"%.2f"%r["sp_maxid"]],
      ["array","context","sp","period","power","lp_S","maxID"])
# ---- O5
W(""); W("## O5 — spacers get more predictable along the array")
g=sorted([r for r in CLEAN if r.get("slope_S") is not None],key=lambda r:-r["slope_S"])[:15]
table(g,[ident,lambda r:ctx(r),lambda r:"%d"%r["nsp"],lambda r:"**%+.3f**"%r["slope_S"],
         lambda r:"%.2f"%r["lp_S"],lambda r:"%.2f"%r["sp_maxid"]],
      ["array","context","sp","slope","lp_S","maxID"])
# ---- corpus and class comparisons
W(""); W("## Global patterns")
W(""); W("### By corpus")
W(""); W("| corpus | n | median lp_R | median lp_S | median gap | median sp_excess |")
W("|---|---|---|---|---|---|")
for k in sorted(bysrc):
    g=[r for r in E if r.get("src")==k]
    if len(g)<30: continue
    W("| %s | %d | %.3f | %.3f | %.3f | %.3f |"%(k,len(g),np.median([r["lp_R"] for r in g]),
      np.median([r["lp_S"] for r in g]),np.median([r["gap"] for r in g]),
      np.median([r["sp_excess"] for r in g])))
cc=[r for r in E if r.get("src")=="CCDB"]
if len(cc)>200:
    W(""); W("### Does Evo 2 recover CRISPRCasdb's own confidence call?")
    W(""); W("| evidence level | n | median lp_R | median gap |")
    W("|---|---|---|---|")
    for ev in (1,2,3,4):
        g=[r for r in cc if r["ev"]==ev]
        if len(g)<10: continue
        W("| %d | %d | %.3f | %.3f |"%(ev,len(g),np.median([r["lp_R"] for r in g]),np.median([r["gap"] for r in g])))
    W(""); W("### By cas type (>=30 arrays)")
    W(""); W("| cas type | n | median sp_excess | median gap | %% with sp_excess > +0.3 |")
    W("|---|---|---|---|---|")
    byc=collections.defaultdict(list)
    for r in cc: byc[r["cast"] if r["cast"]!="NONE" else "ORPHAN"].append(r)
    rows=[(np.median([x["sp_excess"] for x in g]),k,g) for k,g in byc.items() if len(g)>=30]
    for m,k,g in sorted(rows,reverse=True):
        W("| %s | %d | %+.3f | %.3f | %.0f%% |"%(k,len(g),m,np.median([x["gap"] for x in g]),
          100*np.mean([x["sp_excess"]>0.3 for x in g])))

# ---- decoy calibration
import os
if os.path.exists("evofeat7b_decoy.jsonl"):
    D=[]
    for l in open("evofeat7b_decoy.jsonl"):
        try:
            d=json.loads(l)
            if "err" not in d and d.get("lp_S") is not None: D.append(d)
        except: pass
    for d in D:
        d["gap"]=d["lp_R"]-d["lp_S"]
        d["sp_excess"]=d["lp_S"]-(d["lp_F"] if d.get("lp_F") is not None else -1.75)
    if len(D)>=30:
        W(""); W("## Calibration against decoys")
        W(""); W("Three controls built from the same IMG/VR windows: **A** spacer bases shuffled in place "
                 "(composition held, sequence destroyed); **B** the whole window replaced by real genomic DNA "
                 "from other contigs, array labelling kept (geometry with no CRISPR); **C** the real repeats kept "
                 "but every spacer replaced by ordinary genomic DNA of the same length.")
        W(""); W("| set | n | lp_R | lp_S | gap | sp_excess |")
        W("|---|---|---|---|---|---|")
        real=[r for r in E if r.get("src")!="DECOY"]
        W("| **real arrays** | %d | %.3f | %.3f | %.3f | %.3f |"%(len(real),
           np.median([r["lp_R"] for r in real]),np.median([r["lp_S"] for r in real]),
           np.median([r["gap"] for r in real]),np.median([r["sp_excess"] for r in real])))
        for k in sorted(set(d["cast"] for d in D)):
            g=[d for d in D if d["cast"]==k]
            if len(g)<10: continue
            W("| %s | %d | %.3f | %.3f | %.3f | %.3f |"%(k,len(g),np.median([x["lp_R"] for x in g]),
               np.median([x["lp_S"] for x in g]),np.median([x["gap"] for x in g]),
               np.median([x["sp_excess"] for x in g])))
        rs=np.median([r["lp_S"] for r in real]); cs=[d for d in D if d["cast"].startswith("C_")]
        if cs:
            W(""); W("**Read this row first.** Decoy C keeps the real repeats and swaps in ordinary genomic DNA "
                     "for the spacers. Real spacers score %.3f; ordinary genomic DNA in the same slot scores %.3f. "
                     "%s"%(rs,np.median([x["lp_S"] for x in cs]),
                     "Real spacers are therefore LESS predictable than random genomic sequence - they are drawn from sequence space the model has not learned."
                     if rs < np.median([x["lp_S"] for x in cs]) else
                     "Real spacers are MORE predictable than ordinary genomic DNA in the same slot."))

open("ODDITIES.md","w").write("\n".join(out)+"\n")
print("wrote ODDITIES.md from %d arrays"%len(E))
