#!/usr/bin/env python3
"""Between-clade effect size for grammar and for placement, at the right unit.

An adversarial pass (2026-11-06) found three faults in my first clade test and
this script is the corrected version:

  1. The exchangeable unit is the CONTIG, not the site. eff_profile is a property
     of the contig, and sites on one contig are not independent (ICC ~0.2 for
     placement, ~0.7 for grammar), so a site-shuffling null is too narrow.
  2. max-min range is not a measure of spread at these per-clade n -- it is set
     by the two smallest clades. Report the between-clade SD (DerSimonian-Laird
     tau) with a contig bootstrap interval.
  3. "within 2 kb" is a ceiling nearly everything clears, so it cannot show
     whether placement varies. Measure at 500 bp, where the architecture sits.

Output is one row per metric: pooled rate, tau, bootstrap CI, contig-level
permutation p. The comparison that matters is tau for grammar against tau for
placement, not a significant-vs-not dichotomy.

Usage: effect_sizes.py ARCH_MASTER.tsv [REPS] [BOOT]
"""
import csv
import json
import math
import random
import sys
from collections import defaultdict

random.seed(20261106)
GATE = 8
MIN_SITES = 40


def load(path):
    out = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        try:
            run = int(r["true_run"])
        except (ValueError, KeyError):
            continue
        if run < GATE:
            continue
        d_bp = r["d_eff_bp"]
        r["_run"] = run
        r["_gg"] = int(r["gg_run"]) if r.get("gg_run", "") not in ("", "NA") else None
        r["_dbp"] = int(d_bp) if d_bp not in ("", "NA") else None
        r["_dg"] = int(r["d_eff_genes"]) if r["d_eff_genes"] not in ("", "NA") else None
        r["_clade"] = r.get("eff_profile") or "none"
        # Sites with no effector call form a "none" pseudo-clade that is 0%
        # gene-adjacent BY CONSTRUCTION (it has no effector to be adjacent to).
        # Left in, it clears MIN_SITES and inflates every placement tau. Drop it.
        if r["_clade"] == "none":
            continue
        out.append(r)
    return out


METRICS = {
    "grammar: missed by a GG-only scan": lambda r: r["_gg"] < GATE,   # needs gg_run; skipped where absent
    "placement: within 500 bp of effector": lambda r: r["_dbp"] is not None and r["_dbp"] < 500,
    "placement: no gene between (adjacent)": lambda r: r["_dg"] == 0,
    "placement: within 2 kb of effector": lambda r: r["_dbp"] is not None and r["_dbp"] < 2000,
    "placement: intergenic": lambda r: r["coding_state"] == "intergenic",
}


def tau_dl(rates, ns):
    """DerSimonian-Laird between-group SD, in percentage points"""
    ws, ys = [], []
    for p, n in zip(rates, ns):
        if n < 2:
            continue
        pc = min(max(p, 0.5 / n), 1 - 0.5 / n)
        v = pc * (1 - pc) / n
        ws.append(1 / v)
        ys.append(pc)
    if len(ys) < 2:
        return 0.0
    W = sum(ws)
    mu = sum(w * y for w, y in zip(ws, ys)) / W
    Q = sum(w * (y - mu) ** 2 for w, y in zip(ws, ys))
    C = W - sum(w * w for w in ws) / W
    t2 = max(0.0, (Q - (len(ys) - 1)) / C) if C > 0 else 0.0
    return 100 * math.sqrt(t2)


def chi2(table):
    H = sum(h for h, _ in table)
    N = sum(n for _, n in table)
    if not N or not H or H == N:
        return 0.0
    p = H / N
    return sum((o - e) ** 2 / e for h, n in table
               for o, e in ((h, n * p), (n - h, n * (1 - p))) if e > 0)


def run(rows, reps, boot):
    # one clade per contig; contigs with a mixed profile are dropped, counted
    by_contig = defaultdict(list)
    for r in rows:
        by_contig[r["contig"]].append(r)
    pure, mixed = {}, 0
    for c, rs in by_contig.items():
        cl = {r["_clade"] for r in rs}
        if len(cl) == 1:
            pure[c] = (cl.pop(), rs)
        else:
            mixed += 1
    counts = defaultdict(int)
    for _, (cl, rs) in pure.items():
        counts[cl] += len(rs)
    keep = {k for k, v in counts.items() if v >= MIN_SITES}
    use = {c: v for c, v in pure.items() if v[0] in keep}
    print(f"contigs {len(by_contig)} | pure {len(pure)} | mixed dropped {mixed} "
          f"| clades >= {MIN_SITES} sites: {len(keep)} | contigs used {len(use)} "
          f"| sites {sum(len(v[1]) for v in use.values())}\n")

    out = []
    have_gg = any(r["_gg"] is not None for r in rows)
    for name, fn in METRICS.items():
        if name.startswith("grammar") and not have_gg:
            print("  (grammar metric skipped: no gg_run column in this input)")
            continue
        per = defaultdict(lambda: [0, 0])
        contig_vals = []
        for c, (cl, rs) in use.items():
            h = sum(1 for r in rs if fn(r))
            n = sum(1 for r in rs if fn(r) is not None)
            n = len(rs)
            per[cl][0] += h
            per[cl][1] += n
            contig_vals.append((cl, h, n))
        clades = sorted(per)
        table = [(per[k][0], per[k][1]) for k in clades]
        obs = chi2(table)
        rates = [h / n for h, n in table]
        ns = [n for _, n in table]
        pooled = sum(h for h, _ in table) / sum(ns)
        t = tau_dl(rates, ns)

        # permute the clade label across whole contigs
        labels = [cv[0] for cv in contig_vals]
        ge = 0
        for _ in range(reps):
            random.shuffle(labels)
            agg = defaultdict(lambda: [0, 0])
            for lab, (_, h, n) in zip(labels, contig_vals):
                agg[lab][0] += h
                agg[lab][1] += n
            if chi2([(agg[k][0], agg[k][1]) for k in clades]) >= obs:
                ge += 1
        pval = (ge + 1) / (reps + 1)

        # contig bootstrap for tau
        taus = []
        for _ in range(boot):
            samp = [contig_vals[random.randrange(len(contig_vals))] for _ in contig_vals]
            agg = defaultdict(lambda: [0, 0])
            for cl, h, n in samp:
                agg[cl][0] += h
                agg[cl][1] += n
            ks = [k for k in clades if agg[k][1] >= 2]
            taus.append(tau_dl([agg[k][0] / agg[k][1] for k in ks], [agg[k][1] for k in ks]))
        taus.sort()
        lo, hi = taus[int(.025 * len(taus))], taus[int(.975 * len(taus))]
        out.append({"metric": name, "pooled": round(100 * pooled, 1),
                    "lo": round(100 * min(rates), 1), "hi": round(100 * max(rates), 1),
                    "tau": round(t, 2), "tau_lo": round(lo, 2), "tau_hi": round(hi, 2),
                    "chi2": round(obs, 1), "df": len(clades) - 1, "p_contig": round(pval, 5),
                    "per_clade": {k: round(100 * per[k][0] / per[k][1], 1) for k in clades},
                    "n_clade": {k: per[k][1] for k in clades}})
    out.sort(key=lambda d: -d["tau"])
    print(f"{'metric':<38}{'pooled':>8}{'range':>14}{'tau pp':>9}{'95% CI':>15}{'p (contig)':>12}")
    for d in out:
        rng = "%s-%s" % (d["lo"], d["hi"])
        ci = "%s-%s" % (d["tau_lo"], d["tau_hi"])
        print("%-38s%7.1f%%%14s%9.2f%15s%12.5f"
              % (d["metric"], d["pooled"], rng, d["tau"], ci, d["p_contig"]))
    return out


if __name__ == "__main__":
    rows = load(sys.argv[1])
    reps = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    boot = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
    res = run(rows, reps, boot)
    json.dump(res, open(sys.argv[1].rsplit("/", 1)[0] + "/effect_sizes.json", "w"), indent=1)
