#!/usr/bin/env python3
"""Does the proposed anchor gate recover Ace Lake and the rest of the Top 50?

Gate: sweep 16 single-base pairs plus G[AC] and G[GT] at phases 4,5 of a period-5
unit; keep an array whose best anchor runs >=8 in any spacer, either strand.

Usage: acelake_gate.py GB_DIR
"""
import glob
import re
import sys
from collections import Counter

from Bio import SeqIO

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from anchor_sweep import ANCHORS, run_for

COMP = str.maketrans("ACGTN", "TGCAN")
SPLIT = {3: "E12a", 22: "E12b", 30: "E06a", 31: "E06b", 34: "E06b", 44: "E06b", 8: "E09a", 50: "E09b",
         29: "E10a", 49: "E10a", 48: "E10b", 21: "E24a", 41: "E24b"}

seen, rows = set(), []
for p in sorted(glob.glob(sys.argv[1] + "/rk*.gb")):
    r = SeqIO.read(p, "genbank")
    rank = int(re.search(r"rk(\d+)", p).group(1))
    el = SPLIT.get(rank) or re.search(r"element (E\d+)", r.description).group(1)
    if el in seen:
        continue
    seen.add(el)
    s = str(r.seq).upper()
    sp = [s[int(f.location.start):int(f.location.end)] for f in r.features
          if f.type == "misc_feature" and re.search(r"spacer S?\d+", " ".join(f.qualifiers.get("note", [])), re.I)]
    sp = [x for x in sp if len(x) >= 20]
    if len(sp) < 3:
        continue
    best = {}
    for name, s4, s5 in ANCHORS:
        best[name] = max((run_for(x, s4, s5) for y in sp for x in (y, y.translate(COMP)[::-1])), default=0)
    pairs = {k: v for k, v in best.items() if len(k) == 2}
    top = max(pairs, key=lambda k: pairs[k])
    rows.append((rank, el, best["GG"], top, pairs[top], best["G[AC]"]))

rows.sort()
for rank, el, gg, top, tv, gac in rows:
    mark = "  <- Ace Lake" if rank == 18 else ""
    print(f"rk{rank:<3}{el:<6} GG {gg:<3} best {top} {tv:<3} G[AC] {gac:<3}"
          f"{'  GG gate misses' if gg < 8 <= tv else ''}{mark}")
n = len(rows)
print(f"\nelements with >=3 spacers: {n}")
print("pass GG>=8:", sum(g >= 8 for _, _, g, _, _, _ in rows))
print("pass best-anchor>=8:", sum(t >= 8 for _, _, _, _, t, _ in rows))
print("pass G[AC]>=8:", sum(g >= 8 for *_, g in rows))
print("gained by the sweep:", sum(t >= 8 > g for _, _, g, _, t, _ in rows))
print("anchors winning:", Counter(t for _, _, _, t, v, _ in rows if v >= 8).most_common())
