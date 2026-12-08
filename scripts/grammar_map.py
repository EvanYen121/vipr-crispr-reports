#!/usr/bin/env python3
"""Grammar-space map for period-5 ladders, as cyclic classes and in the junction frame.

Two earlier versions were wrong and both errors are worth keeping:
  v1 placed loci by the base following the fixed G. ARTEFACT: at period 5 the same ladder is
     visible under several anchor labels one position apart, so the label cannot define an axis.
  v2 rotated each PWM so the lowest-entropy position sat at index 3. ARTEFACT: a YNNGG-type
     unit has two or three zero-entropy positions, so the tie-break is arbitrary and CnnGG and
     nnGGC, which are the same ladder, landed in different groups.

A tandem ladder has no inherent start, so a grammar is only defined UP TO CYCLIC ROTATION.
This version therefore does two separate things:
  1. CYCLIC CLASS. Group loci by the lexicographically smallest rotation of their consensus.
     This is rotation-proof and is the right way to ask "which loci share a grammar".
  2. JUNCTION FRAME. Phase the same PWM against the repeat/spacer junction, which is where
     CLAUDE.md section 3.8 records the register is anchored, on the crRNA handle. This is the
     only frame with a biological meaning, and it is what makes position 5 comparable at all.

Usage: grammar_map.py GB_DIR OUT_JSON
"""
import glob
import json
import math
import re
import sys
from collections import Counter, defaultdict

from Bio import SeqIO

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from anchor_sweep import ANCHORS

B = "ACGT"
COMP = str.maketrans("ACGTN", "TGCAN")
SPLIT = {3: "E12a", 22: "E12b", 30: "E06a", 31: "E06b", 34: "E06b", 44: "E06b", 8: "E09a",
         50: "E09b", 29: "E10a", 49: "E10a", 48: "E10b", 21: "E24a", 41: "E24b"}


def chain_from(hits):
    s, best, at = set(hits), 0, None
    for p in sorted(s):
        if p - 5 in s:
            continue
        n = 1
        while p + 5 * n in s:
            n += 1
        if n > best:
            best, at = n, p
    return best, at


def best_ladder(seq, offset):
    """(run, absolute frame start, oriented seq, flipped) over 18 anchors and both strands"""
    out = (0, None, seq, False)
    for flip, s in ((False, seq), (True, seq.translate(COMP)[::-1])):
        for _, s4, s5 in ANCHORS:
            for ph in range(5):
                hits = [i for i in range(ph, len(s) - 1, 5) if s[i] in s4 and s[i + 1] in s5]
                run, at = chain_from(hits)
                if run > out[0]:
                    out = (run, at, s, flip)
    return out


def ent(row):
    return -sum(p * math.log2(p) for p in row if p > 0)


def frame_pwm(seq, start, run):
    rows = [[0] * 4 for _ in range(5)]
    for k in range(run):
        u0 = start + 5 * k
        if u0 + 5 > len(seq):
            break
        for j, ch in enumerate(seq[u0:u0 + 5]):
            if ch in B:
                rows[j][B.index(ch)] += 1
    return [[v / max(1, sum(r)) for v in r] for r in rows]


def letter(row):
    i = max(range(4), key=lambda j: row[j])
    h = ent(row)
    if h <= 0.4:
        return B[i]
    if h <= 1.3:
        s = "".join(B[j] for j in range(4) if row[j] >= 0.3)
        return {"CT": "Y", "AG": "R", "AC": "M", "GT": "K", "AT": "W", "CG": "S"}.get(s, "n")
    return "n"


def cyclic_key(cons):
    """lexicographically smallest rotation, so rotations of one grammar collapse together"""
    rots = [cons[k:] + cons[:k] for k in range(5)]
    return min(rots)


def spacer_and_junction(path):
    """spacers plus, for each, the offset of its 5' end, which is the repeat junction"""
    r = SeqIO.read(path, "genbank")
    s = str(r.seq).upper()
    out = []
    for f in r.features:
        if f.type == "misc_feature" and re.search(r"spacer S?\d+", " ".join(f.qualifiers.get("note", [])), re.I):
            a, b = int(f.location.start), int(f.location.end)
            if b - a >= 20:
                out.append(s[a:b])
    return r, out


recs, seen = [], set()
for p in sorted(glob.glob(sys.argv[1] + "/rk*.gb")):
    rank = int(re.search(r"rk(\d+)", p).group(1))
    r, sp = spacer_and_junction(p)
    if len(sp) < 3:
        continue
    el = SPLIT.get(rank) or re.search(r"element (E\d+)", r.description).group(1)
    if el in seen:
        continue
    seen.add(el)
    pick = max(((best_ladder(x, 0), x) for x in sp), key=lambda t: t[0][0])
    (run, at, oriented, flipped), raw = pick
    if at is None:
        continue
    m = frame_pwm(oriented, at, run)
    cons = "".join(letter(row) for row in m)
    # junction phase: how far the ladder's frame start sits from the spacer 5' end.
    # on a flipped spacer the 5' end of the oriented sequence is the spacer's 3' end, so say so.
    jphase = at % 5
    recs.append({
        "rank": rank, "element": el, "contig": r.description.split(" ")[0], "run": run,
        "cons": cons, "cyclic": cyclic_key(cons), "jphase": jphase, "flipped": flipped,
        "pwm": [[round(v, 3) for v in row] for row in m],
        "H": [round(ent(row), 2) for row in m],
    })

groups = defaultdict(list)
for d in recs:
    groups[d["cyclic"]].append(d)
order = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
json.dump({"loci": recs, "groups": {k: [d["element"] for d in v] for k, v in order}},
          open(sys.argv[2], "w"), separators=(",", ":"))

print(f"{'cyclic class':<14}{'n':<4}{'members (element, run, frame as written)'}")
for k, v in order:
    mem = ", ".join(f"{d['element']}/{d['run']}/{d['cons']}" + ("*" if d["rank"] == 18 else "") for d in sorted(v, key=lambda d: -d["run"]))
    print(f"{k:<14}{len(v):<4}{mem}")
print("\n* = Ace Lake")
print("distinct grammars:", len(order), "of", len(recs), "elements")
big = [k for k, v in order if len(v) >= 2]
print("classes with 2 or more members:", big)
ace = next(d for d in recs if d["rank"] == 18)
print(f"\nAce Lake cyclic class {ace['cyclic']}, consensus as written {ace['cons']}, run {ace['run']}")
print("same class:", [d["element"] for d in groups[ace["cyclic"]] if d["rank"] != 18] or "none")
