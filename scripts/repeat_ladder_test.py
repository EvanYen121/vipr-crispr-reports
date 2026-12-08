#!/usr/bin/env python3
"""Does the GG pentamer ladder run through the repeats?

Per array, on one strand: the longest chain of GGs at exact 5-nt spacing in the
consensus repeat, the register offset across repeat->spacer and spacer->repeat
junctions (ladder of >=2 GGs needed on both sides), and whether a ladder spans
a whole repeat. In frame = offset 0 mod 5, chance about 20%.

Usage: repeat_ladder_test.py WINDOWS.jsonl OUT.tsv
"""
import json
import sys
from collections import Counter

COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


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


def gg_in(seq, a, b):
    return {i for i in range(a, b - 1) if seq[i:i + 2] == "GG"}


def longest_chain(gs):
    best = 0
    for p in gs:
        if p - 5 in gs:
            continue
        n = 1
        while p + 5 * n in gs:
            n += 1
        best = max(best, n)
    return best


def consensus(copies):
    L = Counter(len(x) for x in copies).most_common(1)[0][0]
    same = [x for x in copies if len(x) == L]
    return "".join(Counter(c).most_common(1)[0][0] for c in zip(*same))


def junctions(seq, sr, ss):
    """offsets mod 5 for repeat->spacer and spacer->repeat, ladder needed on both sides"""
    rs, sp = [], []
    parts = sorted([(a, b, "R") for a, b in sr] + [(a, b, "S") for a, b in ss])
    for (a, b, t), (c, d, u) in zip(parts, parts[1:]):
        if b != c or t == u:
            continue
        left, right = gg_in(seq, a, b), gg_in(seq, c, d)
        lp = [p for p in left if p - 5 in left]
        rp = [q for q in right if q + 5 in right]
        if lp and rp:
            (rs if t == "R" else sp).append((min(rp) - max(lp)) % 5)
    return rs, sp


def spans(seq, sr, ss):
    """interior repeats fully crossed by one ladder, of interior repeats"""
    if not ss:
        return 0, 0
    lo, hi = min(a for a, _ in sr), max(b for _, b in sr)
    gs = gg_in(seq, max(0, lo), hi)
    runs = []
    for p in gs:
        if p - 5 in gs:
            continue
        n = 1
        while p + 5 * n in gs:
            n += 1
        runs.append((p, p + 5 * (n - 1)))
    interior = [(a, b) for a, b in sr if a > lo and b < hi]
    crossed = sum(any(s < a and e >= b - 1 for s, e in runs) for a, b in interior)
    return crossed, len(interior)


def measure(seq, lab):
    sr, ss = segs(lab, "R"), segs(lab, "S")
    if len(sr) < 3 or not ss:
        return None
    cons = consensus([seq[a:b] for a, b in sr])
    f = longest_chain(gg_in(cons, 0, len(cons)))
    r = rc(cons)
    v = longest_chain(gg_in(r, 0, len(r)))
    rs, sp = junctions(seq, sr, ss)
    crossed, interior = spans(seq, sr, ss)
    return dict(cons=cons, L=len(cons), gc=round((cons.count("G") + cons.count("C")) / len(cons), 3),
                chain_f=f, chain_r=v, rs=rs, sp=sp, crossed=crossed, interior=interior)


if __name__ == "__main__":
    src, out = sys.argv[1], sys.argv[2]
    seen = set()
    with open(out, "w") as fh:
        for line in open(src):
            d = json.loads(line)
            m = measure(d["seq"].upper(), d["lab"])
            if m is None or m["cons"] in seen:
                continue
            seen.add(m["cons"])
            fh.write("\t".join(str(m[k]) for k in ("cons", "L", "gc", "chain_f", "chain_r", "crossed", "interior"))
                     + "\t" + ",".join(map(str, m["rs"])) + "\t" + ",".join(map(str, m["sp"])) + "\n")
