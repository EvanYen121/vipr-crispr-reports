#!/usr/bin/env python3
"""Is the candidate's Evo 2 signature the same as Ace Lake's?

Ace Lake and its sister assembly carry a REAL CRISPR array that minced calls at
default settings; the period-5 ladder sits inside their SPACERS. The candidate
Ga0346702_12021910 carries bare ladders in intergenic DNA with no repeat array
at any minced setting. So "Ace Lake-like" in this catalogue is a statement
about GRAMMAR, not about architecture, and this script measures whether the
model's view of the two is the same object.

Readout is the one from evo2_ladder_profile.py: autocorrelation of the per-base
entropy track at lag 5, against length-matched windows on the SAME molecule.

Usage: evo2_compare_acelake.py
"""
import json
import os

import numpy as np

# The 2026-11-07 acelake_best_candidate folder. Override with VIPR_ACELAKE_DIR.
ACELAKE_DIR = os.environ.get("VIPR_ACELAKE_DIR", "2026-11-07 acelake_best_candidate")

rng = np.random.default_rng(20261107)
REPS = 20000

# 1-based inclusive from minced -> 0-based half-open
def R(a, b):
    return (a - 1, b)

CONTIGS = {
    "acelake": dict(
        track="/tmp/evo2_acelake.json", seq="/tmp/acelake_seq.txt",
        regions={
            "ARRAY whole (minced default)": R(26321, 26707),
            "spacer 1 (56 bp)": R(26358, 26413),
            "spacer 2 (46 bp)": R(26451, 26496),
            "spacer 3 (49 bp)": R(26534, 26582),
            "spacer 4 (51 bp)": R(26620, 26670),
            "spacers concatenated": None,
            "repeats concatenated": None,
        },
        spacers=[R(26358, 26413), R(26451, 26496), R(26534, 26582), R(26620, 26670)],
        repeats=[R(26321, 26357), R(26414, 26450), R(26497, 26533),
                 R(26583, 26619), R(26671, 26707)]),
    "sister": dict(
        track="/tmp/evo2_sister.json", seq="/tmp/sister_seq.txt",
        regions={
            "ARRAY whole (minced default)": R(7096, 7490),
            "spacer 1 (43 bp)": R(7141, 7183),
            "spacer 2 (41 bp)": R(7229, 7269),
            "spacer 3 (38 bp)": R(7315, 7352),
            "spacer 4 (48 bp)": R(7398, 7445),
            "detector footprint 7500-7556": (7500, 7556),
            "spacers concatenated": None,
            "repeats concatenated": None,
        },
        spacers=[R(7141, 7183), R(7229, 7269), R(7315, 7352), R(7398, 7445)],
        repeats=[R(7096, 7140), R(7184, 7228), R(7270, 7314),
                 R(7353, 7397), R(7446, 7490)]),
    "candidate": dict(
        track="/tmp/evo2_locus.json",
        seq=os.path.join(ACELAKE_DIR, "contig.fna.txt"),
        regions={
            "ladder S1 (41 bp, run 9)": (7210, 7251),
            "ladder S2 (96 bp, run 20)": (7846, 7942),
            "ladder S3 (51 bp, run 11)": (8864, 8915),
            "ladders concatenated": None,
            "vipr CDS": (8126, 8702),
        },
        spacers=[(7210, 7251), (7846, 7942), (8864, 8915)],
        repeats=[]),
}


def acf(x, lag):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) <= lag + 2:
        return np.nan
    a, b = x[:-lag], x[lag:]
    a, b = a - a.mean(), b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else np.nan


def main():
    out = {}
    for name, cfg in CONTIGS.items():
        tr = json.load(open(cfg["track"]))
        ent = np.array([np.nan if v is None else v for v in tr["entropy"]])
        lp = np.array([np.nan if v is None else v for v in tr["logprob"]])
        seq = "".join(open(cfg["seq"]).read().split()).upper()
        n = len(seq)
        assert len(ent) == n, (name, len(ent), n)
        masked = np.zeros(n, bool)
        for a, b in cfg["spacers"] + cfg["repeats"]:
            masked[a:b] = True
        bg_lp = float(np.nanmean(lp))
        bg_en = float(np.nanmean(ent))
        print(f"\n=== {name}  ({n} bp)   background log2P {bg_lp:.3f}  "
              f"entropy {bg_en:.3f} ===")
        print(f"{'region':<32}{'bp':>5}{'log2P':>9}{'entropy':>9}{'acf3':>8}"
              f"{'acf5':>8}{'p(acf5)':>9}")
        out[name] = {"background": {"log2P": round(bg_lp, 4),
                                    "entropy": round(bg_en, 4), "len": n},
                     "regions": {}}
        for label, rng_ in cfg["regions"].items():
            if rng_ is None:
                parts = (cfg["spacers"] if "spacer" in label or "ladder" in label
                         else cfg["repeats"])
                if not parts:
                    continue
                e = np.concatenate([ent[a:b] for a, b in parts])
                p = np.concatenate([lp[a:b] for a, b in parts])
                L = len(e)
                pv = float("nan")
            else:
                a, b = rng_
                e, p, L = ent[a:b], lp[a:b], b - a
                o = acf(e, 5)
                ge = tot = 0
                for _ in range(REPS):
                    s = int(rng.integers(1, n - L))
                    if masked[s:s + L].any():
                        continue
                    w = acf(ent[s:s + L], 5)
                    if not np.isfinite(w):
                        continue
                    tot += 1
                    ge += w >= o
                pv = (ge + 1) / (tot + 1) if tot else float("nan")
            a5, a3 = acf(e, 5), acf(e, 3)
            mlp, men = float(np.nanmean(p)), float(np.nanmean(e))
            ps = "   n/a" if not np.isfinite(pv) else f"{pv:>9.4f}"
            print(f"{label:<32}{L:>5}{mlp:>9.3f}{men:>9.3f}{a3:>8.3f}{a5:>8.3f}{ps}")
            out[name]["regions"][label] = dict(
                len=L, log2P=round(mlp, 4), entropy=round(men, 4),
                acf3=None if not np.isfinite(a3) else round(a3, 4),
                acf5=None if not np.isfinite(a5) else round(a5, 4),
                p_acf5=None if not np.isfinite(pv) else pv)
    json.dump(out, open(os.path.join(ACELAKE_DIR, "evo2_acelake_compare.json"),
                        "w"), indent=1)


if __name__ == "__main__":
    main()
