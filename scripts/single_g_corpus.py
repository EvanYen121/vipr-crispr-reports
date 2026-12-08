#!/usr/bin/env python3
"""How many arrays carry a single-G period-5 ladder that a GG-anchored scan misses?

Per array, spacers only, on the deposited strand and its reverse complement.
GG anchor = YNNGG grammar. Single-G anchor = one G at a fixed phase, which is what
Ace Lake uses (NNN-G-M). Reports the extra arrays the single-G anchor would surface.

Usage: single_g_corpus.py WINDOWS.jsonl LABEL
"""
import json
import sys
from collections import Counter

COMP = str.maketrans("ACGTN", "TGCAN")


def segs(lab, tag):
    out, s = [], None
    for i, c in enumerate(lab):
        if c == tag and s is None:
            s = i
        elif c != tag and s is not None:
            out.append((s, i))
            s = None
    if s is not None:
        out.append((s, len(lab)))
    return out


def chain(hits):
    s, best = set(hits), 0
    for p in s:
        if p - 5 in s:
            continue
        n = 1
        while p + 5 * n in s:
            n += 1
        best = max(best, n)
    return best


def gg_chain(seq):
    return chain([i for i in range(len(seq) - 1) if seq[i:i + 2] == "GG"])


def g_chain(seq):
    """best single-G ladder: (run, purity, amino rate at the next base)"""
    best = (0, 0.0, 0.0)
    for ph in range(5):
        pos = [i for i in range(ph, len(seq), 5)]
        if len(pos) < 4:
            continue
        hit = [i for i in pos if seq[i] == "G"]
        if not hit:
            continue
        nxt = [seq[i + 1] for i in hit if i + 1 < len(seq)]
        cand = (chain(hit), len(hit) / len(pos), sum(c in "AC" for c in nxt) / len(nxt) if nxt else 0.0)
        if cand > best:
            best = cand
    return best


src, label = sys.argv[1], sys.argv[2]
c = Counter()
for line in open(src):
    d = json.loads(line)
    seq, lab = d["seq"].upper(), d["lab"]
    sp = [seq[a:b] for a, b in segs(lab, "S") if b - a >= 20]
    if len(sp) < 3:
        continue
    c["arrays"] += 1
    best_gg = best_g = 0
    amino = 0.0
    for s in sp:
        for x in (s, s.translate(COMP)[::-1]):
            best_gg = max(best_gg, gg_chain(x))
            r, pur, am = g_chain(x)
            if (r, pur) > (best_g, 0):
                if r > best_g:
                    amino = am
                best_g = max(best_g, r)
    c["gg>=6"] += best_gg >= 6
    c["g>=6"] += best_g >= 6
    c["g>=6 only"] += best_g >= 6 > best_gg
    c["g>=8 only"] += best_g >= 8 and best_gg < 6
    if best_g >= 6 > best_gg:
        c["amino>=0.8 of g-only"] += amino >= 0.8
print(label, dict(c))
