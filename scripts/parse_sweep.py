#!/usr/bin/env python3
"""Parse a directory of minced .crisprs files into one JSONL of arrays.
minced restarts CRISPR numbering per input file, so the key is (file, contig, range)."""
import re, os, json, sys, glob
outp=sys.argv[1]; dirs=sys.argv[2:]
out=open(outp,"w"); n=0
for d in dirs:
    for path in sorted(glob.glob(os.path.join(d,"*.crisprs"))):
        seqname=None; cur=None; ctglen=0
        for line in open(path, errors="replace"):
            m=re.match(r"Sequence '(.+?)' \((\d+) bp\)", line)
            if m: seqname=m.group(1); ctglen=int(m.group(2)); continue
            m=re.match(r"CRISPR \d+\s+Range:\s+(\d+)\s+-\s+(\d+)", line)
            if m:
                if cur and len(cur["sp"])>=3: out.write(json.dumps(cur)+"\n"); n+=1
                cur={"src":os.path.basename(path),"ctg":seqname,"ctglen":ctglen,
                     "start":int(m.group(1)),"end":int(m.group(2)),"reps":[],"sp":[]}
                continue
            m=re.match(r"^(\d+)\t\t([ACGTN]+)\t([ACGTN]*)", line)
            if m and cur is not None:
                cur["reps"].append(m.group(2))
                if m.group(3): cur["sp"].append(m.group(3))
        if cur and len(cur["sp"])>=3: out.write(json.dumps(cur)+"\n"); n+=1
out.close(); print("arrays with >=3 spacers:", n)
