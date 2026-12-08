#!/usr/bin/env python3
"""GG-anchored vs single-G-anchored period-5 ladders.

The YNNGG grammar anchors on GG. Ace Lake's grammar is NNN-G-M: one G at phase 4,
amino at phase 5. A GG-anchored scan cannot see it. This measures both anchors on
the same sequences.

Usage: single_g_ladder.py
"""
import glob
import re
from collections import Counter

from Bio import SeqIO


def chain(positions):
    """longest run at exactly 5 nt spacing"""
    s, best = set(positions), 0
    for p in s:
        if p - 5 in s:
            continue
        n = 1
        while p + 5 * n in s:
            n += 1
        best = max(best, n)
    return best


def gg(seq):
    return [i for i in range(len(seq) - 1) if seq[i:i + 2] == "GG"]


def phase_g(seq):
    """best single-G ladder over the 5 phases: run length, phase, purity, amino rate after"""
    out = (0, None, 0.0, 0.0)
    for ph in range(5):
        pos = [i for i in range(ph, len(seq), 5)]
        hit = [i for i in pos if seq[i] == "G"]
        if len(pos) < 3:
            continue
        run = chain(hit)
        nxt = [seq[i + 1] for i in hit if i + 1 < len(seq)]
        am = sum(c in "AC" for c in nxt) / len(nxt) if nxt else 0.0
        if (run, len(hit) / len(pos)) > (out[0], out[2]):
            out = (run, ph, len(hit) / len(pos), am)
    return out


def parts(path):
    r = SeqIO.read(path, "genbank")
    s = str(r.seq).upper()
    reps, sps = [], []
    for f in r.features:
        note = " ".join(f.qualifiers.get("note", []))
        seg = s[int(f.location.start):int(f.location.end)]
        if f.type == "repeat_unit":
            reps.append(seg)
        elif f.type == "misc_feature" and re.search(r"spacer S?\d+", note, re.I):
            sps.append(seg)
    return r, s, reps, sps


def consensus(copies):
    L = Counter(len(x) for x in copies).most_common(1)[0][0]
    same = [x for x in copies if len(x) == L]
    return "".join(Counter(c).most_common(1)[0][0] for c in zip(*same))


def row(tag, reps, sps):
    cons = consensus(reps) if reps else ""
    rg = chain(gg(cons)) if cons else 0
    rs = phase_g(cons) if cons else (0, None, 0, 0)
    sg = max((chain(gg(x)) for x in sps), default=0)
    sp = max((phase_g(x) for x in sps), default=(0, None, 0, 0))
    print(f"{tag:<30} repeat: GG-chain {rg}  G-chain {rs[0]} purity {rs[2]:.2f} amino {rs[3]:.2f} | "
          f"spacers: GG-chain {sg}  G-chain {sp[0]} purity {sp[2]:.2f} amino {sp[3]:.2f}")
    return rg, rs[0], sg, sp[0]


print("Ace Lake, two builds")
for p, label in (("../../GenBank/2026-11-04 ynngg_pentamer_annotation/rk18_Ga0374944_614632.gb", "rk18 top50 record"),
                 ("../../GenBank/2026-09-19 acelake_array_detail/AceLake_array_annotated_33810bp.gb", "2026-09-19 array detail")):
    r, s, reps, sps = parts(p)
    if not reps and sps:  # the detail build labels spacers only
        print(f"{label:<30} repeats not labelled in this build; spacers only")
        print(f"{'':<30} spacers: GG-chain {max(chain(gg(x)) for x in sps)}  "
              f"G-chain {max(phase_g(x) for x in sps)[0]} of {len(sps)} spacers")
        continue
    row(label, reps, sps)

print("\nTop 50, one record per corrected element")
SPLIT = {3: "E12a", 22: "E12b", 30: "E06a", 31: "E06b", 34: "E06b", 44: "E06b", 8: "E09a", 50: "E09b",
         29: "E10a", 49: "E10a", 48: "E10b", 21: "E24a", 41: "E24b"}
seen, rows = set(), []
for p in sorted(glob.glob("../../GenBank/2026-11-04 ynngg_pentamer_annotation/rk*.gb")):
    rank = int(re.search(r"rk(\d+)", p).group(1))
    r, s, reps, sps = parts(p)
    if not reps or not sps:
        continue
    el = SPLIT.get(rank) or re.search(r"element (E\d+)", r.description).group(1)
    if el in seen:
        continue
    seen.add(el)
    rows.append(row(f"rk{rank} {el}", reps, sps))

print(f"\nelements {len(rows)}")
print("repeats with GG-chain >=3:", sum(a >= 3 for a, b, c, d in rows))
print("repeats with single-G chain >=3 but GG-chain <3:", sum(b >= 3 > a for a, b, c, d in rows))
print("repeats with single-G chain >=4:", sum(b >= 4 for a, b, c, d in rows))
print("spacers with GG-chain >=3:", sum(c >= 3 for a, b, c, d in rows),
      "| single-G chain >=3:", sum(d >= 3 for a, b, c, d in rows))
