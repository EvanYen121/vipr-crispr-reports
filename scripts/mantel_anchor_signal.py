#!/usr/bin/env python3
"""The positive result inside the Mantel null: effector sequence predicts the
ANCHOR CLASS, which is categorical, and predicts nothing continuous beyond it.

mantel_run.py found a within-group grammar-vs-patristic r of ~0.055 that
vanishes (and twice goes negative) once a same-anchor-class indicator is
partialled out. That says the effector tree carries the anchor label and not a
finer grammar gradient. This measures the thing that survives, two ways:

  1. Mantel of patristic distance against a same-class/different-class
     indicator -- is the anchor label phylogenetically clustered at all?
  2. Leave-one-out nearest-neighbour-on-the-tree prediction of the anchor class,
     against the per-group majority-class baseline. This is the operational
     number: hand me a new effector, how often does its closest relative in the
     tree carry the same anchor?

Baseline matters more than accuracy here. A group that is 42% CC/GG gets 42%
free, so only the lift over the majority class is information.

Usage: mantel_anchor_signal.py TREEFILE ELEMENTS_TSV OUT.json [REPS]
"""
import json
import sys
from collections import Counter

import numpy as np

MIN_GROUP = 30


def main():
    tre, elt, outp = sys.argv[1], sys.argv[2], sys.argv[3]
    reps = int(sys.argv[4]) if len(sys.argv) > 4 else 10000
    src = open(sys.argv[0].replace("mantel_anchor_signal.py", "mantel_run.py")).read()
    g = {}
    exec(src.split("def main()")[0], g)
    patristic, mantel, pearson = g["patristic"], g["mantel"], g["pearson"]

    rows = []
    with open(elt) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for l in fh:
            rows.append(dict(zip(hdr, l.rstrip("\n").split("\t"))))
    order = [r["element"] for r in rows]
    D = patristic(tre, order)
    clade = np.array([r["clade"] for r in rows])
    cls = np.array([r["true_class"] for r in rows])
    rng = np.random.default_rng(20261107)

    out = {"reps": reps, "groups": {}}
    print("%-14s%5s%8s%9s%9s   %s" % ("group", "n", "r_cls", "p", "lift", "NN acc / baseline"))
    for c in sorted(set(clade)):
        ix = np.where(clade == c)[0]
        if len(ix) < MIN_GROUP:
            continue
        sub = D[np.ix_(ix, ix)]
        y = cls[ix]
        diff = (y[:, None] != y[None, :]).astype(float)
        np.fill_diagonal(diff, 0.0)
        # 1. is the anchor label phylogenetically clustered?
        m = mantel(diff, sub, reps, rng)

        # 2. leave-one-out nearest neighbour on the tree
        S = sub.copy()
        np.fill_diagonal(S, np.inf)
        nn = S.argmin(1)
        acc = float((y[nn] == y).mean())
        base = max(Counter(y).values()) / len(y)
        # permutation null for the NN accuracy: shuffle the labels
        ge = 0
        for _ in range(reps // 5):
            yp = rng.permutation(y)
            if float((yp[nn] == yp).mean()) >= acc:
                ge += 1
        p_nn = (ge + 1) / (reps // 5 + 1)

        d_same = sub[(diff == 0) & ~np.eye(len(ix), dtype=bool)].mean()
        d_diff = sub[diff == 1].mean()
        out["groups"][c] = dict(n=len(ix), r_class_vs_patristic=m["r"], p=m["p"],
                                mde_r95=m["mde_r95"], nn_acc=round(acc, 4),
                                majority_baseline=round(base, 4),
                                lift=round(acc - base, 4), p_nn=p_nn,
                                mean_patristic_same_class=round(float(d_same), 4),
                                mean_patristic_diff_class=round(float(d_diff), 4),
                                n_classes=len(set(y)))
        print("%-14s%5d%8.4f%9.4f%9.4f   %.3f / %.3f  (p=%.4f, %d classes)"
              % (c, len(ix), m["r"], m["p"], acc - base, acc, base, p_nn, len(set(y))))

    # pooled, across all 853 (secondary: this crosses groups)
    y = cls
    diff = (y[:, None] != y[None, :]).astype(float)
    np.fill_diagonal(diff, 0.0)
    S = D.copy()
    np.fill_diagonal(S, np.inf)
    nn = S.argmin(1)
    acc = float((y[nn] == y).mean())
    base = max(Counter(y).values()) / len(y)
    ge = 0
    for _ in range(reps // 5):
        yp = rng.permutation(y)
        if float((yp[nn] == yp).mean()) >= acc:
            ge += 1
    out["pooled"] = dict(n=len(y), nn_acc=round(acc, 4), majority_baseline=round(base, 4),
                         lift=round(acc - base, 4), p_nn=(ge + 1) / (reps // 5 + 1),
                         n_classes=len(set(y)))
    print("\npooled across all %d elements: NN acc %.3f vs baseline %.3f "
          "(lift %.3f, p=%.4f, %d classes)"
          % (len(y), acc, base, acc - base, out["pooled"]["p_nn"], len(set(y))))
    json.dump(out, open(outp, "w"), indent=1)


if __name__ == "__main__":
    main()
