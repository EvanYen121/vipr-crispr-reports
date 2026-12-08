#!/usr/bin/env python3
"""What does Evo 2 see at the three ladders of Ga0346702_12021910?

Everything here is a WITHIN-MOLECULE comparison (CLAUDE.md 6.20(b)): the ladder
footprints against the rest of the same contig, so sample, assembler, GC, host
and annotation depth cancel by construction rather than by matching.

Two readouts:
  1. level -- mean log2 P(actual base) and mean entropy inside each footprint
     against the contig background, with a same-contig permutation null over
     length-matched windows.
  2. REGISTER -- autocorrelation of the entropy track at lag 5. If Evo 2 has
     learned the ladder's period-5 structure, its uncertainty should itself
     oscillate with period 5 inside the footprint and not outside. That is a
     different claim from "the sequence is periodic", which we already know;
     it asks whether the MODEL represents the period.

Usage: evo2_ladder_profile.py TRACK.json SEQ.txt OUT.json
"""
import json
import sys

import numpy as np

rng = np.random.default_rng(20261107)
# 0-based half-open footprints from arch_master, all minus strand
SITES = [("S1", 7210, 7251, 9), ("S2", 7846, 7942, 20), ("S3", 8864, 8915, 11)]
EFF = (8126, 8702)          # the vipr CDS, minus strand
REPS = 20000


def acf(x, lag):
    x = x[np.isfinite(x)]
    if len(x) <= lag + 2:
        return np.nan
    a, b = x[:-lag], x[lag:]
    a, b = a - a.mean(), b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else np.nan


def main():
    tr = json.load(open(sys.argv[1]))
    seq = "".join(open(sys.argv[2]).read().split()).upper()
    ent = np.array([np.nan if v is None else v for v in tr["entropy"]])
    lp = np.array([np.nan if v is None else v for v in tr["logprob"]])
    n = len(seq)
    assert len(ent) == n, (len(ent), n)

    fin = np.isfinite(lp)
    bg_lp, bg_ent = lp[fin].mean(), ent[np.isfinite(ent)].mean()
    print(f"contig {n} bp | background log2P {bg_lp:.3f}  entropy {bg_ent:.3f}\n")

    # mask out every footprint so the null draws from true background
    masked = np.zeros(n, bool)
    for _, a, b, _ in SITES:
        masked[a:b] = True

    out = {"background": {"log2P": round(float(bg_lp), 4),
                          "entropy": round(float(bg_ent), 4), "len": n},
           "sites": {}}
    print(f"{'site':<6}{'bp':>5}{'run':>5}{'log2P':>9}{'p':>9}{'entropy':>9}{'p':>9}"
          f"{'acf5':>8}{'p':>8}")
    for sid, a, b, run in SITES:
        L = b - a
        o_lp = float(np.nanmean(lp[a:b]))
        o_en = float(np.nanmean(ent[a:b]))
        o_ac = acf(ent[a:b], 5)
        # null: length-matched windows elsewhere on the same contig
        n_lp = n_en = n_ac = 0
        tot = 0
        for _ in range(REPS):
            s = int(rng.integers(1, n - L))
            if masked[s:s + L].any():
                continue
            w_lp = np.nanmean(lp[s:s + L])
            w_en = np.nanmean(ent[s:s + L])
            w_ac = acf(ent[s:s + L], 5)
            if not np.isfinite(w_lp):
                continue
            tot += 1
            n_lp += w_lp <= o_lp          # is the ladder MORE surprising?
            n_en += w_en >= o_en          # is the ladder LESS uncertain?
            if np.isfinite(w_ac) and np.isfinite(o_ac):
                n_ac += w_ac >= o_ac
        p_lp, p_en, p_ac = (n_lp + 1) / (tot + 1), (n_en + 1) / (tot + 1), (n_ac + 1) / (tot + 1)
        print(f"{sid:<6}{L:>5}{run:>5}{o_lp:>9.3f}{p_lp:>9.4f}{o_en:>9.3f}{p_en:>9.4f}"
              f"{o_ac:>8.3f}{p_ac:>8.4f}")
        out["sites"][sid] = dict(start=a, end=b, len=L, run=run,
                                 log2P=round(o_lp, 4), p_more_surprising=p_lp,
                                 entropy=round(o_en, 4), p_lower_entropy=p_en,
                                 acf_lag5=None if not np.isfinite(o_ac) else round(o_ac, 4),
                                 p_acf5=p_ac, null_windows=tot)

    # the effector CDS, as an orientation point
    e_lp = float(np.nanmean(lp[EFF[0]:EFF[1]]))
    e_en = float(np.nanmean(ent[EFF[0]:EFF[1]]))
    print(f"\nvipr CDS {EFF[0]+1}-{EFF[1]} ({EFF[1]-EFF[0]} bp): "
          f"log2P {e_lp:.3f}  entropy {e_en:.3f}")
    out["effector_cds"] = {"start": EFF[0], "end": EFF[1],
                           "log2P": round(e_lp, 4), "entropy": round(e_en, 4)}

    # lag profile inside the longest ladder vs the whole contig
    print(f"\nentropy autocorrelation by lag  (S2, the 20-unit ladder, vs whole contig)")
    print(f"{'lag':>4}{'S2':>9}{'contig':>9}")
    lagp = {}
    for lag in range(1, 11):
        s2 = acf(ent[SITES[1][1]:SITES[1][2]], lag)
        wh = acf(ent[1:], lag)
        lagp[lag] = [None if not np.isfinite(s2) else round(s2, 4), round(wh, 4)]
        print(f"{lag:>4}{s2:>9.3f}{wh:>9.3f}")
    out["acf_by_lag"] = lagp
    json.dump(out, open(sys.argv[3], "w"), indent=1)


if __name__ == "__main__":
    main()
