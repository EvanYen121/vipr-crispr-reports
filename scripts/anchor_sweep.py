#!/usr/bin/env python3
"""Generalise the GG anchor: the best 2-position constraint per array, not a hardcoded GG.

The pipeline's grammar fixes phases 4 and 5 to G,G. Ace Lake fixes them to G,[AC].
This sweeps all 16 single-base pairs (X at phase 4, Y at phase 5) plus G,[AC] and
G,[GT], scores the longest period-5 run per array, and reports which anchor won.
Specificity is read off CRISPRCasdb, where almost nothing should fire.

Usage: anchor_sweep.py WINDOWS.jsonl LABEL [MAX]
"""
import json
import sys
from collections import Counter

B = "ACGT"
COMP = str.maketrans("ACGTN", "TGCAN")
# (label, phase-4 set, phase-5 set)
ANCHORS = [(x + y, x, y) for x in B for y in B] + [("G[AC]", "G", "AC"), ("G[GT]", "G", "GT")]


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


def run_for(seq, s4, s5):
    best = 0
    for ph in range(5):
        hits = {i for i in range(ph, len(seq) - 1, 5) if seq[i] in s4 and seq[i + 1] in s5}
        for p in hits:
            if p - 5 in hits:
                continue
            n = 1
            while p + 5 * n in hits:
                n += 1
            best = max(best, n)
    return best


if __name__ == "__main__":
    src, label = sys.argv[1], sys.argv[2]
    cap = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    c, won, tot = Counter(), Counter(), 0
    for line in open(src):
        d = json.loads(line)
        seq, lab = d["seq"].upper(), d["lab"]
        sp = [seq[a:b] for a, b in segs(lab, "S") if b - a >= 20]
        if len(sp) < 3:
            continue
        # low-complexity guard: an AA or TA microsatellite wins the sweep on composition alone
        sp = [s for s in sp if min(Counter(s).values() or [0]) or True]
        def ok(s):
            c2 = Counter(s[i:i + 2] for i in range(len(s) - 1))
            return max(c2.values()) / (len(s) - 1) < 0.25 and len(set(s)) == 4
        sp = [s for s in sp if ok(s)]
        if len(sp) < 3:
            c["dropped low-complexity"] += 1
            continue
        tot += 1
        if cap and tot > cap:
            break
        best = {}
        for name, s4, s5 in ANCHORS:
            r = 0
            for s in sp:
                for x in (s, s.translate(COMP)[::-1]):
                    r = max(r, run_for(x, s4, s5))
            best[name] = r
        gg = best["GG"]
        pairs = {k: v for k, v in best.items() if len(k) == 2}
        top = max(pairs, key=lambda k: pairs[k])
        for k in (6, 8):
            c[f"GG>={k}"] += gg >= k
            c[f"any pair>={k}"] += pairs[top] >= k
            c[f"pair>={k}, GG<{k}"] += pairs[top] >= k > gg
        c["G[AC]>=6, GG<6"] += best["G[AC]"] >= 6 > gg
        c["G[AC]>=8, GG<8"] += best["G[AC]"] >= 8 > gg
        if pairs[top] >= 6:
            won[top] += 1
    print(label, "arrays", tot, dict(c))
    print("  winning anchor at run>=6:", won.most_common(8))
