#!/usr/bin/env python3
"""CDS inside each 3 kb window, parsed properly with biopython."""
import glob, os
from Bio import SeqIO

# The directory of candidate GenBank windows. Override with VIPR_CANDIDATES.
GB = os.environ.get("VIPR_CANDIDATES", "candidates")
WIN = {
    "Ga0456045_0000084": (10111, 13110, 1418, 2040),
    "Ga0233414_10000074": (20329, 23328, 1261, 1739),
    "Ga0307378_10024815": (3286, 6285, 1335, 1665),
    "Ga0137427_10000164": (549, 3548, 1304, 1697),
    "Ga0208454_1000096": (47116, 50115, 1330, 1670),
}
order = ["Ga0456045_0000084", "Ga0233414_10000074", "Ga0307378_10024815",
         "Ga0137427_10000164", "Ga0208454_1000096"]
recs = {}
for p in glob.glob(os.path.join(GB, "Ga*.gb")):
    for r in SeqIO.parse(p, "genbank"):
        k = next((k for k in WIN if k.startswith(r.id)), None)
        if k:
            recs[k] = r
for key in order:
    r = recs.get(key)
    if not r:
        continue
    a, b, ars, are = WIN[key]
    print("\n%-20s window %d-%d (3,000 bp) | array at %d-%d in window" % (key, a, b, ars, are))
    rows = []
    for f in r.features:
        if f.type != "CDS":
            continue
        s, e = int(f.location.start) + 1, int(f.location.end)
        if e < a or s > b:
            continue
        prod = f.qualifiers.get("product", ["?"])[0]
        st = "+" if f.location.strand == 1 else "-"
        rs, re_ = s - a + 1, e - a + 1
        if re_ < ars:
            gap = "%d bp upstream" % (ars - re_)
        elif rs > are:
            gap = "%d bp downstream" % (rs - are)
        else:
            gap = "overlaps array"
        rows.append((rs, re_, st, gap, prod))
    for rs, re_, st, gap, prod in sorted(rows):
        star = "   <<< VIPR EFFECTOR" if "RAMP" in prod else ""
        print("   %5d-%-5d %s  %-18s %s%s" % (rs, re_, st, gap, prod[:58], star))
