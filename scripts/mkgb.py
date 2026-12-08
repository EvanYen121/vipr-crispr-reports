#!/usr/bin/env python3
"""Annotated GenBank for the top-5 candidate elements: prodigal CDS with Pfam /
vipr_lib / nr evidence, plus every repeat and spacer of the array as its own feature."""
import re, json, os, collections
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
D="/groups/doudna/evany/arrayevo"
recs={r.id: r for r in SeqIO.parse(D+"/show.fna","fasta")}
short={k.split("|")[-1]: k for k in recs}

def besthmm(path, qcol, tcol):
    b={}
    for l in open(path):
        if l.startswith("#"): continue
        f=l.split()
        if len(f)<6: continue
        p=f[qcol]; sc=float(f[5]); ev=float(f[4]); prof=f[tcol]
        if p not in b or sc>b[p][1]: b[p]=(prof,sc,ev)
    return b
pfam=besthmm(D+"/show.pfam.tbl",0,2)
vipr=besthmm(D+"/show.vipr.tbl",0,2)
nr={}
if os.path.exists(D+"/show.nr.tsv"):
    for l in open(D+"/show.nr.tsv"):
        f=l.rstrip("\n").split("\t")
        if len(f)<5: continue
        if f[0] not in nr or float(f[3])<nr[f[0]][1]: nr[f[0]]=(f[4],float(f[3]),f[1],f[2])

cds=collections.defaultdict(list)
for l in open(D+"/show.gff"):
    if l.startswith("#"): continue
    f=l.rstrip("\n").split("\t")
    if len(f)<9 or f[2]!="CDS": continue
    m=re.search(r"ID=\d+_(\d+)",f[8])
    if not m: continue
    cds[f[0]].append((int(f[3]),int(f[4]),1 if f[6]=="+" else -1,int(m.group(1)),f[8]))

arrays=collections.defaultdict(list)
for src in ("perm_keep.jsonl","imgvr_keep.jsonl"):
    p=os.path.join(D,src)
    if not os.path.exists(p): continue
    for l in open(p):
        d=json.loads(l)
        if d["ctg"] in recs: arrays[d["ctg"]].append(d)

META=json.load(open(D+"/gb_meta.json")) if os.path.exists(D+"/gb_meta.json") else {}
out=[]
for sid, rec in recs.items():
    c=sid.split("|")[-1]
    r=SeqRecord(Seq(str(rec.seq).upper()), id=c[:16], name=c[:16],
        description="%s -- uncultivated viral contig carrying a candidate pentameric guide array (IMG/VR)"%c)
    r.annotations["molecule_type"]="DNA"; r.annotations["topology"]="linear"
    r.annotations["data_file_division"]="ENV"; r.annotations["date"]="20-SEP-2026"
    r.annotations["organism"]="uncultured virus"; r.annotations["source"]="uncultured virus"
    r.annotations["taxonomy"]=["Viruses"]
    mm=META.get(c,{})
    r.annotations["comment"]=(
      "Candidate pentameric guide array identified by a period-5 positional-composition scan\n"
      "of 122,528 CRISPR-format array windows (CRISPRCasdb + IMG/VR + IMG/PR), ranked by\n"
      "Evo 2 (evo2-7b) per-base information periodicity.\n"
      "Evo 2 period-5 score: %s (cohort median 0.19).\n"
      "Gapless self-alignment pentamer z: %s.\n"
      "Array called by minced -minRL 18 -maxRL 60 -minSL 20 -maxSL 120.\n"
      "CDS called by prodigal -p meta. Product evidence: nr blastp where available,\n"
      "otherwise best Pfam-A or vipr_lib HMM hit. Unannotated CDS left as hypothetical.\n"
      "NOTE: vipr_lib is an in-house 31-profile Cas7-clan RAMP library, not a public resource."
      %(mm.get("per5","n/a"), mm.get("gz","n/a")))
    f=SeqFeature(FeatureLocation(0,len(r.seq),strand=1), type="source")
    f.qualifiers={"organism":["uncultured virus"],"mol_type":["genomic DNA"],
                  "isolation_source":["metagenome"],"db_xref":["taxon:186617"],"note":[c]}
    r.features.append(f)
    # array features
    for a in sorted(arrays.get(sid,[]), key=lambda x:x["start"]):
        f=SeqFeature(FeatureLocation(a["start"]-1,a["end"],strand=1), type="repeat_region")
        f.qualifiers={"rpt_family":["CRISPR-format array (candidate pentameric guide array)"],
                      "note":["%d repeat units, %d spacers; called by minced"%(len(a["reps"]),len(a["sp"]))]}
        r.features.append(f)
        p=a["start"]-1; ri=si=0
        for i,rep in enumerate(a["reps"]):
            ri+=1
            g=SeqFeature(FeatureLocation(p,p+len(rep),strand=1), type="repeat_unit")
            g.qualifiers={"note":["direct repeat R%d"%ri],"rpt_type":["direct"]}
            r.features.append(g); p+=len(rep)
            if i<len(a["sp"]):
                sp=a["sp"][i]; si+=1
                g=SeqFeature(FeatureLocation(p,p+len(sp),strand=1), type="misc_feature")
                g.qualifiers={"note":["spacer S%d (%d nt); candidate guide unit, 5-nt frame restarts here"%(si,len(sp))]}
                r.features.append(g); p+=len(sp)
    # CDS
    for s,e,st,idx,attr in sorted(cds.get(sid,[])):
        pid="%s_%d"%(sid,idx)
        prod=None; ev=[]
        if pid in nr:
            ti,evl,pid_,ln=nr[pid]
            prod=re.sub(r"\s*\[[^\]]*\]\s*$","",ti).strip()
            ev.append("nr blastp %s%% identity over %s aa, E=%.0e"%(pid_,ln,evl))
        if pid in vipr:
            prof,sc,evl=vipr[pid]
            if not prod: prod="Cas7-clan RAMP, VIPR effector family (%s)"%prof
            ev.append("vipr_lib HMM %s E=%.0e"%(prof,evl))
        if pid in pfam:
            prof,sc,evl=pfam[pid]
            if not prod: prod="%s domain-containing protein"%prof
            ev.append("Pfam-A %s E=%.0e"%(prof,evl))
        if not prod: prod="hypothetical protein"
        f=SeqFeature(FeatureLocation(s-1,e,strand=st), type="CDS")
        q={"locus_tag":["%s_%04d"%(c[:12],idx)],"product":[prod],
           "codon_start":["1"],"transl_table":["11"],
           "translation":[str(Seq(str(r.seq[s-1:e]) if st==1 else str(Seq(str(r.seq[s-1:e])).reverse_complement())).translate(table=11)).rstrip("*")]}
        if ev: q["inference"]=ev
        if pid in vipr: q["note"]=["candidate VIPR RNA-guided effector; not recognised by Pfam or nr"]
        f.qualifiers=q
        r.features.append(f)
    out.append(r)
out.sort(key=lambda r: r.id)
SeqIO.write(out, D+"/candidates_annotated.gb","genbank")
for r in out:
    n=collections.Counter(f.type for f in r.features)
    print("%-20s %7d bp  %s"%(r.id,len(r.seq),dict(n)))
print("\nwrote candidates_annotated.gb")
