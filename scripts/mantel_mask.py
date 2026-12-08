#!/usr/bin/env python3
"""Masking arms: does the grammar-effector correlation ride on the putative
nucleic-acid-binding surface, or on the protein generally?

A positive Mantel cannot by itself tell recognition co-evolution from plain
co-inheritance of a cassette. This is the arm that discriminates: if the signal
sits on the effector's nucleic-acid-contacting residues, masking those columns
should cost more than masking equally informative columns elsewhere.

PROXY, AND IT IS STATED AS ONE. No structures exist for ~850 effectors, so the
binding surface is approximated by alignment columns with the highest K+R
fraction -- the standard positively-charged nucleic-acid-contact proxy. The
arm's conclusion is bounded by that.

The control is NOT random columns. Unmatched random columns would confound
"charge" with "how much phylogenetic information the column carried", which is
the CLAUDE.md section 6.19 failure mode on a new axis. Each control draw takes
columns matched to the masked set on Shannon entropy and gap fraction by
nearest-neighbour in that 2-D space, sampled from the k nearest to give a
distribution rather than one point.

Usage: mantel_mask.py ALN.fa OUTDIR N_MASK N_DRAWS
"""
import json
import math
import os
import sys

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
BASIC = set("KR")
rng = np.random.default_rng(20261107)


def rd(p):
    n, b = None, []
    for l in open(p):
        if l.startswith(">"):
            if n:
                yield n, "".join(b)
            n, b = l[1:].split()[0], []
        else:
            b.append(l.strip())
    if n:
        yield n, "".join(b)


def write_aln(path, names, cols_keep, mat):
    with open(path, "w") as fh:
        for i, nm in enumerate(names):
            s = "".join(mat[i][c] for c in cols_keep)
            fh.write(f">{nm}\n")
            for j in range(0, len(s), 60):
                fh.write(s[j:j + 60] + "\n")


def main():
    aln, out, nmask, ndraw = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    os.makedirs(out, exist_ok=True)
    recs = list(rd(aln))
    names = [n for n, _ in recs]
    mat = [s for _, s in recs]
    W = len(mat[0])
    assert all(len(s) == W for s in mat), "ragged alignment"
    N = len(mat)
    print(f"{N} seqs x {W} columns")

    stats = []
    for c in range(W):
        col = [s[c] for s in mat]
        res = [x for x in col if x in AA]
        gap = 1.0 - len(res) / N
        if res:
            cnt = {}
            for x in res:
                cnt[x] = cnt.get(x, 0) + 1
            ent = -sum((v / len(res)) * math.log(v / len(res)) for v in cnt.values())
            kr = sum(1 for x in res if x in BASIC) / len(res)
        else:
            ent, kr = 0.0, 0.0
        stats.append(dict(col=c, gap=gap, ent=ent, kr=kr, n_res=len(res)))

    # mask: top-N by K/R fraction among columns with real occupancy
    elig = [s for s in stats if s["gap"] <= 0.70]
    assert len(elig) > 3 * nmask, f"only {len(elig)} eligible columns"
    masked = sorted(elig, key=lambda s: -s["kr"])[:nmask]
    mset = {s["col"] for s in masked}
    print(f"masked {len(mset)} columns, K/R fraction "
          f"{min(s['kr'] for s in masked):.3f}-{max(s['kr'] for s in masked):.3f}; "
          f"corpus median K/R {np.median([s['kr'] for s in elig]):.3f}")

    # matched control pool, standardised (entropy, gap)
    pool = [s for s in elig if s["col"] not in mset]
    E = np.array([[s["ent"], s["gap"]] for s in pool])
    mu, sd = E.mean(0), E.std(0) + 1e-9
    Ez = (E - mu) / sd
    Mz = (np.array([[s["ent"], s["gap"]] for s in masked]) - mu) / sd

    draws = []
    for d in range(ndraw):
        taken, pick = set(), []
        for t in range(len(Mz)):
            dist = np.sqrt(((Ez - Mz[t]) ** 2).sum(1))
            order = np.argsort(dist)
            cand = [i for i in order[:12] if i not in taken]
            if not cand:
                cand = [i for i in order if i not in taken][:1]
            j = int(rng.choice(cand))
            taken.add(j)
            pick.append(pool[j]["col"])
        draws.append(sorted(pick))

    keep_full = list(range(W))
    write_aln(os.path.join(out, "aln_mask.fa"), names,
              [c for c in keep_full if c not in mset], mat)
    for d, pick in enumerate(draws):
        ps = set(pick)
        write_aln(os.path.join(out, f"aln_ctrl_{d:02d}.fa"), names,
                  [c for c in keep_full if c not in ps], mat)

    def summ(cols):
        ss = [s for s in stats if s["col"] in set(cols)]
        return dict(n=len(ss),
                    ent=round(float(np.mean([s["ent"] for s in ss])), 4),
                    gap=round(float(np.mean([s["gap"] for s in ss])), 4),
                    kr=round(float(np.mean([s["kr"] for s in ss])), 4))

    info = {"n_seqs": N, "width": W, "n_mask": nmask, "n_draws": ndraw,
            "masked_cols": sorted(mset), "masked_summary": summ(sorted(mset)),
            "control_summaries": [summ(p) for p in draws],
            "control_cols": draws,
            "corpus_median_kr": round(float(np.median([s["kr"] for s in elig])), 4)}
    json.dump(info, open(os.path.join(out, "mask_info.json"), "w"), indent=1)
    cs = info["control_summaries"]
    print(f"masked  : entropy {info['masked_summary']['ent']:.3f}  "
          f"gap {info['masked_summary']['gap']:.3f}  K/R {info['masked_summary']['kr']:.3f}")
    print(f"controls: entropy {np.mean([c['ent'] for c in cs]):.3f}  "
          f"gap {np.mean([c['gap'] for c in cs]):.3f}  "
          f"K/R {np.mean([c['kr'] for c in cs]):.3f}   <- matched on the first two, "
          f"must differ on the third")
    with open(os.path.join(out, "col_stats.tsv"), "w") as fh:
        fh.write("col\tgap\tent\tkr\tn_res\tmasked\n")
        for s in stats:
            fh.write(f"{s['col']}\t{s['gap']:.4f}\t{s['ent']:.4f}\t{s['kr']:.4f}\t"
                     f"{s['n_res']}\t{int(s['col'] in mset)}\n")


if __name__ == "__main__":
    main()
