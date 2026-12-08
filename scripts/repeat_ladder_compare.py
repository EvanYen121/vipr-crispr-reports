#!/usr/bin/env python3
"""Top 50 repeats against CRISPRCasdb and IMG/VR arrays. Output of repeat_ladder_test.py on biotite.

Usage: repeat_ladder_compare.py GB_DIR CCDB.tsv IMGVR.tsv
"""
import glob
import random
import re
import sys
import math
from collections import Counter

from Bio import SeqIO

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from repeat_ladder_test import gg_in, measure, segs

random.seed(20261106)
SPLIT = {3: "E12a", 22: "E12b", 30: "E06a", 31: "E06b", 34: "E06b", 44: "E06b", 8: "E09a", 50: "E09b",
         29: "E10a", 49: "E10a", 48: "E10b", 21: "E24a", 41: "E24b"}
TOP10 = {18, 8, 25, 3, 42, 13, 19}


def load_top(d):
    rows = {}
    for p in sorted(glob.glob(d + "/rk*.gb")):
        r = SeqIO.read(p, "genbank")
        rank = int(re.search(r"rk(\d+)", p).group(1))
        el = re.search(r"element (E\d+)", r.description).group(1)
        seq = str(r.seq).upper()
        lab = ["F"] * len(seq)
        for f in r.features:
            note = " ".join(f.qualifiers.get("note", []))
            t = "R" if f.type == "repeat_unit" else "S" if f.type == "misc_feature" and re.search(r"spacer S\d+", note) else None
            if t:
                for i in range(int(f.location.start), int(f.location.end)):
                    lab[i] = t
        m = measure(seq, "".join(lab))
        if m:
            m["rank"], m["el"], m["seq"], m["lab"] = rank, SPLIT.get(rank, el), seq, "".join(lab)
            rows.setdefault(m["el"], m)  # sorted by rank, so lowest rank is the representative
    return list(rows.values())


def load_ctrl(p):
    out = []
    for line in open(p):
        c = line.rstrip("\n").split("\t")
        ints = lambda s: [int(x) for x in s.split(",") if x]
        out.append(dict(cons=c[0], L=int(c[1]), gc=float(c[2]), chain_f=int(c[3]), chain_r=int(c[4]),
                        crossed=int(c[5]), interior=int(c[6]), rs=ints(c[7]), sp=ints(c[8])))
    return out


def matched(top, ctrl, k, key):
    ps = []
    for m in top:
        pool = [c for c in ctrl if abs(c["L"] - m["L"]) <= 2 and abs(c["gc"] - m["gc"]) <= 0.05]
        ps.append((sum(key(c) >= k for c in pool) / len(pool), len(pool)) if pool else (None, 0))
    good = [p for p, _ in ps if p is not None]
    obs = sum(m["chain_f"] >= k for m, (p, _) in zip(top, ps) if p is not None)
    sims = [sum(random.random() < p for p in good) for _ in range(100000)]
    return obs, sum(good), (sum(s >= obs for s in sims) + 1) / 100001, len(good), min(n for _, n in ps)


def frame(rows, f):
    x = [o for r in rows for o in r[f]]
    return sum(o == 0 for o in x), len(x), dict(sorted(Counter(x).items()))


top = load_top(sys.argv[1])
ctrls = {"CRISPRCasdb": load_ctrl(sys.argv[2]), "IMG/VR arrays": load_ctrl(sys.argv[3])}
print("elements", len(top))
for m in sorted(top, key=lambda x: -x["chain_f"]):
    print(f'{"*" if m["rank"] in TOP10 else " "} rk{m["rank"]:<3}{m["el"]:<6}L{m["L"]:<3} chain {m["chain_f"]} rev {m["chain_r"]} '
          f'R>S {m["rs"]} S>R {m["sp"]} spanned {m["crossed"]}/{m["interior"]} {m["cons"][:34]}')
print("chain dist, ours", sorted(Counter(m["chain_f"] for m in top).items()))
for name, c in ctrls.items():
    print(name, "n", len(c), "chain dist fwd", sorted(Counter(x["chain_f"] for x in c).items())[:7])
    for k in (3, 4):
        print(f"  chain>={k}, random strand: obs/exp/p/n/minpool", matched(top, c, k, lambda x: x["chain_f"]))
        print(f"  chain>={k}, best strand:   obs/exp/p/n/minpool", matched(top, c, k, lambda x: max(x["chain_f"], x["chain_r"])))
    print("  R>S in frame", frame(c, "rs"), " S>R in frame", frame(c, "sp"))
    print("  repeats spanned", sum(x["crossed"] for x in c), "of", sum(x["interior"] for x in c))
print("ours R>S in frame", frame(top, "rs"), " S>R in frame", frame(top, "sp"))
print("ours repeats spanned", sum(x["crossed"] for x in top), "of", sum(x["interior"] for x in top),
      "| elements with any span", sum(x["crossed"] > 0 for x in top))
el = [m for m in top if m["rs"]]
print("elements with R>S data", len(el), "majority in frame", sum(sum(o == 0 for o in m["rs"]) * 2 > len(m["rs"]) for m in el))


def majority(rows, f, ok):
    use = [r for r in rows if r[f]]
    return sum(sum(o in ok for o in r[f]) * 2 > len(r[f]) for r in use), len(use)


print("--- per element or array, majority of junctions")
print("ours  S>R in frame", majority(top, "sp", {0}), " R>S 0 or 4", majority(top, "rs", {0, 4}), " R>S in frame", majority(top, "rs", {0}))
for name, c in ctrls.items():
    a, b = majority(c, "sp", {0}), majority(c, "rs", {0, 4})
    print(name, "S>R in frame", a, "%.1f%%" % (100 * a[0] / a[1]), " R>S 0 or 4", b, "%.1f%%" % (100 * b[0] / b[1]))
t10 = [m for m in top if m["rank"] in TOP10]
print("clean set, 7 elements: S>R", majority(t10, "sp", {0}), "R>S 0 or 4", majority(t10, "rs", {0, 4}), "chain>=3", sum(m["chain_f"] >= 3 for m in t10))


def units(seq):
    gs = gg_in(seq, 0, len(seq))
    return [seq[p + 2:p + 5] for p in sorted(gs) if p + 5 in gs and p + 5 < len(seq)]


def entropy(c):
    n = sum(c.values())
    return -sum(v / n * math.log2(v / n) for v in c.values())


rep_nn, sp_nn, rep_y, sp_y = Counter(), Counter(), [], []
for m in top:
    for u in units(m["cons"]):
        rep_nn[u[1:]] += 1
        rep_y.append(u[0] in "CT")
    for a, b in segs(m["lab"], "S"):
        for u in units(m["seq"][a:b]):
            sp_nn[u[1:]] += 1
            sp_y.append(u[0] in "CT")
print("--- ladder units: NN entropy of 4 bits, Y at position 3 of GGYNN")
print("repeat consensus n", sum(rep_nn.values()), "H %.2f" % entropy(rep_nn), "Y %.2f" % (sum(rep_y) / len(rep_y)), rep_nn.most_common(5))
print("spacers          n", sum(sp_nn.values()), "H %.2f" % entropy(sp_nn), "Y %.2f" % (sum(sp_y) / len(sp_y)), sp_nn.most_common(5))
random.seed(3)
pool = list(sp_nn.elements())
sims = [entropy(Counter(random.sample(pool, sum(rep_nn.values())))) for _ in range(5000)]
print("spacer NN entropy at the repeat sample size: mean %.2f, min %.2f" % (sum(sims) / len(sims), min(sims)))


def ident(xs):
    pairs = [(a, b) for i, a in enumerate(xs) for b in xs[i + 1:] if len(a) == len(b)]
    return sum(sum(p == q for p, q in zip(a, b)) / len(a) for a, b in pairs) / len(pairs) if pairs else None


ends, starts = [], []
for m in top:
    sp = [m["seq"][a:b] for a, b in segs(m["lab"], "S") if b - a >= 12]
    e, s = ident([x[-10:] for x in sp]), ident([x[:10] for x in sp])
    if e is not None:
        ends.append(e)
        starts.append(s)
print("--- spacer ends across copies, mean pairwise identity over 10 nt (random about 0.3)")
print("last 10 nt %.2f, first 10 nt %.2f, elements %d" % (sum(ends) / len(ends), sum(starts) / len(starts), len(ends)))
