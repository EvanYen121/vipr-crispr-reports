#!/usr/bin/env python3
"""Mantel test: does ladder GRAMMAR co-vary with EFFECTOR SEQUENCE?

Endpoints, strata, nulls and void conditions were fixed in
MANTEL_PREREGISTRATION.md before any distance matrix existed.

PRIMARY is the WITHIN-GROUP Mantel. The global across-group Mantel is reported
but is NOT evidence for the hypothesis -- it restates the clade result of
FINDINGS section 12, and is printed so the within-group number can be read
against it.

Grammar distance = Euclidean in the 20-dim base-fraction space that produces
d_acelake. Effector distance = patristic on the LG+G4 ML tree.

Usage: mantel_run.py TREEFILE ELEMENTS_TSV OUT.json [REPS] [LABEL]
"""
import json
import math
import sys

import numpy as np

MIN_GROUP = 30
DIMS20 = [f"p{i}{b}" for i in range(1, 6) for b in "ACGT"]
DIMS12 = [f"p{i}{b}" for i in range(1, 4) for b in "ACGT"]


# ---------------------------------------------------------------- newick
def parse_newick(path):
    """-> (children, parent, brlen, name) with integer node ids"""
    s = open(path).read().strip().rstrip(";")
    children, parent, brlen, name = {}, {}, {}, {}
    nid = [0]

    def newnode():
        n = nid[0]
        nid[0] += 1
        children[n] = []
        brlen[n] = 0.0
        name[n] = ""
        return n

    i = [0]

    def read_node():
        me = newnode()
        if s[i[0]] == "(":
            i[0] += 1
            while True:
                ch = read_node()
                parent[ch] = me
                children[me].append(ch)
                if s[i[0]] == ",":
                    i[0] += 1
                    continue
                assert s[i[0]] == ")", (i[0], s[i[0]])
                i[0] += 1
                break
        # label
        j = i[0]
        while j < len(s) and s[j] not in "(),:":
            j += 1
        name[me] = s[i[0]:j]
        i[0] = j
        if i[0] < len(s) and s[i[0]] == ":":
            i[0] += 1
            j = i[0]
            while j < len(s) and (s[j].isdigit() or s[j] in ".eE+-"):
                j += 1
            brlen[me] = float(s[i[0]:j])
            i[0] = j
        return me

    root = read_node()
    return children, parent, brlen, name, root


def patristic(path, order):
    children, parent, brlen, name, root = parse_newick(path)
    tips = {name[n]: n for n in children if not children[n]}
    missing = [t for t in order if t not in tips]
    assert not missing, f"{len(missing)} tips absent from the tree, e.g. {missing[:3]}"
    # ancestor chain with cumulative distance, per tip of interest
    chains = []
    for t in order:
        n, d, ch = tips[t], 0.0, {}
        while True:
            ch[n] = d
            if n == root:
                break
            d += brlen[n]
            n = parent[n]
        chains.append(ch)
    k = len(order)
    D = np.zeros((k, k))
    for a in range(k):
        ca = chains[a]
        for b in range(a + 1, k):
            cb = chains[b]
            # walk a's chain root-ward; first node also in b's chain is the LCA
            best = None
            n, d = tips[order[a]], 0.0
            while True:
                if n in cb:
                    best = d + cb[n]
                    break
                if n == root:
                    break
                d += brlen[n]
                n = parent[n]
            assert best is not None, (order[a], order[b])
            D[a, b] = D[b, a] = best
    return D


# ---------------------------------------------------------------- mantel
def ut(M):
    k = M.shape[0]
    iu = np.triu_indices(k, 1)
    return M[iu]


def pearson(x, y):
    xm, ym = x - x.mean(), y - y.mean()
    den = math.sqrt(float((xm * xm).sum()) * float((ym * ym).sum()))
    return float((xm * ym).sum() / den) if den > 0 else 0.0


def mantel(A, B, reps, rng):
    """A, B: square distance matrices on the same ordered objects"""
    k = A.shape[0]
    iu = np.triu_indices(k, 1)
    a, b = A[iu], B[iu]
    r = pearson(a, b)
    ge = 0
    null = np.empty(reps)
    idx = np.arange(k)
    for t in range(reps):
        rng.shuffle(idx)
        bp = B[np.ix_(idx, idx)][iu]
        rp = pearson(a, bp)
        null[t] = rp
        if rp >= r:
            ge += 1
    null.sort()
    return dict(r=round(r, 4), p=(ge + 1) / (reps + 1), n=k, pairs=len(a),
                null_mean=round(float(null.mean()), 4),
                null_sd=round(float(null.std()), 4),
                mde_r95=round(float(null[int(0.95 * reps)]), 4))


def partial_mantel(A, B, C, reps, rng):
    """r(A,B | C) with permutation of A's objects"""
    k = A.shape[0]
    iu = np.triu_indices(k, 1)
    a, b, c = A[iu], B[iu], C[iu]

    def pr(av):
        rab, rac, rbc = pearson(av, b), pearson(av, c), pearson(b, c)
        d = math.sqrt(max(1e-12, (1 - rac ** 2) * (1 - rbc ** 2)))
        return (rab - rac * rbc) / d

    r = pr(a)
    ge = 0
    idx = np.arange(k)
    for _ in range(reps):
        rng.shuffle(idx)
        if pr(A[np.ix_(idx, idx)][iu]) >= r:
            ge += 1
    return dict(r=round(r, 4), p=(ge + 1) / (reps + 1), n=k)


def main():
    tre, elt, outp = sys.argv[1], sys.argv[2], sys.argv[3]
    reps = int(sys.argv[4]) if len(sys.argv) > 4 else 10000
    label = sys.argv[5] if len(sys.argv) > 5 else "full"
    rng = np.random.default_rng(20261107)

    rows = []
    with open(elt) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    order = [r["element"] for r in rows]
    D = patristic(tre, order)
    assert D.shape[0] == len(order)
    print(f"[{label}] patristic over {len(order)} tips; median {np.median(ut(D)):.3f}, "
          f"max {ut(D).max():.3f}")

    V20 = np.array([[float(r[k]) for k in DIMS20] for r in rows])
    V12 = np.array([[float(r[k]) for k in DIMS12] for r in rows])

    def gdist(V):
        s = (V * V).sum(1)
        M = s[:, None] + s[None, :] - 2 * V @ V.T
        np.fill_diagonal(M, 0.0)
        return np.sqrt(np.maximum(M, 0.0))

    G20, G12 = gdist(V20), gdist(V12)
    clade = np.array([r["clade"] for r in rows])
    fp = np.array([float(r["fp_len"]) for r in rows])
    aa = np.array([float(r["aa_len"]) for r in rows])

    out = {"label": label, "n_elements": len(order), "reps": reps,
           "tree": tre, "min_group": MIN_GROUP}

    # ---- PRIMARY: within-group ------------------------------------------
    groups = {}
    for c in sorted(set(clade)):
        m = clade == c
        if m.sum() < MIN_GROUP:
            continue
        sub = np.ix_(np.where(m)[0], np.where(m)[0])
        groups[c] = mantel(G20[sub], D[sub], reps, rng)
    out["primary_within_group"] = groups

    def combine(gs):
        if not gs:
            return {}
        zs = [(0.5 * math.log((1 + g["r"]) / (1 - g["r"])), g["n"] - 3)
              for g in gs.values() if abs(g["r"]) < 0.999 and g["n"] > 3]
        W = sum(w for _, w in zs)
        z = sum(zz * w for zz, w in zs) / W
        chi = -2 * sum(math.log(max(g["p"], 1e-12)) for g in gs.values())
        df = 2 * len(gs)
        # survival of chi2 with even df has a closed form
        kk = df // 2
        t = chi / 2
        p = sum(t ** i / math.factorial(i) for i in range(kk)) * math.exp(-t)
        return {"weighted_fisher_z": round(z, 4),
                "equivalent_r": round(math.tanh(z), 4),
                "fisher_chi2": round(chi, 2), "fisher_df": df,
                "fisher_p": float(f"{min(1.0, p):.3e}"),
                "n_groups": len(gs),
                "groups_positive": sum(1 for g in gs.values() if g["r"] > 0),
                "groups_p05": sum(1 for g in gs.values() if g["p"] < 0.05)}

    out["primary_combined"] = combine(groups)

    # ---- SECONDARY ------------------------------------------------------
    out["secondary_global"] = mantel(G20, D, reps // 5, rng)
    same = (clade[:, None] == clade[None, :]).astype(float)
    np.fill_diagonal(same, 0.0)
    out["secondary_partial_on_clade"] = partial_mantel(G20, D, 1.0 - same,
                                                       reps // 5, rng)

    # ---- STRATA ---------------------------------------------------------
    strata = {}
    for nm, keep in (("anchor_free_12dim", None),
                     ("fp_len_ge40", fp >= 40),
                     ("effector_aa_150_300", (aa >= 150) & (aa <= 300))):
        gs = {}
        for c, _ in groups.items():
            m = clade == c
            if keep is not None:
                m = m & keep
            if m.sum() < MIN_GROUP:
                continue
            ix = np.where(m)[0]
            sub = np.ix_(ix, ix)
            Gm = G12 if nm == "anchor_free_12dim" else G20
            gs[c] = mantel(Gm[sub], D[sub], reps, rng)
        strata[nm] = {"per_group": gs, "combined": combine(gs)}
    out["strata"] = strata

    json.dump(out, open(outp, "w"), indent=1)

    print(f"\n[{label}] PRIMARY within-group Mantel (grammar 20-dim vs patristic)")
    print(f"{'group':<14}{'n':>5}{'r':>9}{'p':>10}{'MDE r95':>10}")
    for c, g in sorted(groups.items(), key=lambda kv: -kv[1]["n"]):
        print(f"{c:<14}{g['n']:>5}{g['r']:>9.4f}{g['p']:>10.4f}{g['mde_r95']:>10.4f}")
    print("  combined:", json.dumps(out["primary_combined"]))
    print(f"\n  secondary global (NOT the endpoint): r={out['secondary_global']['r']} "
          f"p={out['secondary_global']['p']}")
    print(f"  partial | clade: r={out['secondary_partial_on_clade']['r']} "
          f"p={out['secondary_partial_on_clade']['p']}")
    for nm, d in strata.items():
        print(f"  stratum {nm:<22} " + json.dumps(d["combined"]))


if __name__ == "__main__":
    main()
