#!/usr/bin/env python3
"""Is the ladder ARCHITECTURE clade-structured, or only the detection rate?

FINDINGS_ynngg_corpuswide.md §11.7 records the catalogue's per-contig rate as
clade-structured (vipr_c017 0.475 vs vipr_c001 0.005) and flags the confound as
untested. That caveat is about WHICH CONTIGS CARRY A SITE. It is a different
claim from WHAT A SITE LOOKS LIKE once present, which is what §11.2 asserts and
what §6.20 of CLAUDE.md says this corpus can support — a within-molecule
geometry that needs no null.

This stratifies the architecture itself. Conditioned on a site existing, does
its placement (intergenic, zero genes from the effector, distance) depend on the
effector subfamily? If flat, the §11.7 confound bounds the rate and not the
architecture. If not flat, the architecture is a property of one clade and the
§6.24 headline has to be rewritten.

Heterogeneity by chi-square across clades, plus a permutation that shuffles the
clade label across sites so the test sees the same marginal counts.

Usage: clade_stratify.py ARCH_MASTER.tsv [MIN_SITES]
"""
import csv
import math
import random
import sys
from collections import Counter, defaultdict

random.seed(20261106)
GATE = 8          # the frozen detector's gate
BIG = 12          # the stringency knob; at the tiling ceiling, see §11.8


def load(path):
    out = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        try:
            r["run"] = int(r["true_run"])
            r["gg"] = int(r["gg_run"])
            r["d_bp"] = int(r["d_eff_bp"]) if r["d_eff_bp"] not in ("", "NA") else None
            r["d_genes"] = int(r["d_eff_genes"]) if r["d_eff_genes"] not in ("", "NA") else None
        except (ValueError, KeyError):
            continue
        out.append(r)
    return out


def chi2_rows(table):
    """table: list of (hit, n). Returns chi2, df, and the pooled rate."""
    H = sum(h for h, _ in table)
    N = sum(n for _, n in table)
    if not N or not H or H == N:
        return 0.0, 0, (H / N if N else 0.0)
    p = H / N
    chi = 0.0
    for h, n in table:
        for obs, exp in ((h, n * p), (n - h, n * (1 - p))):
            if exp > 0:
                chi += (obs - exp) ** 2 / exp
    return chi, len(table) - 1, p


def perm_p(groups, flags, reps=20000):
    """shuffle the clade label across sites, keeping group sizes and the marginal"""
    obs, _, _ = chi2_rows([(sum(flags[i] for i in idx), len(idx)) for idx in groups.values()])
    pool = list(flags)
    sizes = [len(v) for v in groups.values()]
    ge = 0
    for _ in range(reps):
        random.shuffle(pool)
        t, i = [], 0
        for s in sizes:
            t.append((sum(pool[i:i + s]), s))
            i += s
        if chi2_rows(t)[0] >= obs:
            ge += 1
    return obs, (ge + 1) / (reps + 1)


def report(rows, label, min_sites):
    by = defaultdict(list)
    for r in rows:
        prof = r.get("eff_profile") or "none"
        by[prof].append(r)
    big = {k: v for k, v in sorted(by.items(), key=lambda kv: -len(kv[1])) if len(v) >= min_sites}
    small = sum(len(v) for k, v in by.items() if k not in big)
    print(f"\n=== {label}: {len(rows)} sites, {len(big)} clades with >={min_sites} sites "
          f"({small} sites in smaller clades, pooled out) ===")
    print(f"{'clade':<14}{'sites':>6}{'contigs':>8}{'intergenic':>12}{'0 genes':>10}"
          f"{'med bp':>8}{'GG-missed':>11}{'med run':>9}")
    metrics = {"intergenic": [], "adjacent": [], "ggmiss": []}
    groups = {}
    flags = {k: [] for k in metrics}
    order = []
    for prof, rs in big.items():
        inter = sum(r["coding_state"] == "intergenic" for r in rs)
        adj = sum(r["d_genes"] == 0 for r in rs if r["d_genes"] is not None)
        nadj = sum(1 for r in rs if r["d_genes"] is not None)
        ggm = sum(r["gg"] < GATE for r in rs)
        ds = sorted(r["d_bp"] for r in rs if r["d_bp"] is not None)
        runs = sorted(r["run"] for r in rs)
        med = ds[len(ds) // 2] if ds else -1
        print(f"{prof:<14}{len(rs):>6}{len(set(r['contig'] for r in rs)):>8}"
              f"{100*inter/len(rs):>11.1f}%{100*adj/nadj if nadj else 0:>9.1f}%"
              f"{med:>8}{100*ggm/len(rs):>10.1f}%{runs[len(runs)//2]:>9}")
        metrics["intergenic"].append((inter, len(rs)))
        metrics["adjacent"].append((adj, nadj))
        metrics["ggmiss"].append((ggm, len(rs)))
        order.append(prof)
    flat = [r for prof in order for r in big[prof]]
    idx, i = {}, 0
    for prof in order:
        idx[prof] = list(range(i, i + len(big[prof])))
        i += len(big[prof])
    print()
    for name, table, flagfn in (
            ("intergenic", metrics["intergenic"], lambda r: r["coding_state"] == "intergenic"),
            ("0 genes to effector", metrics["adjacent"], lambda r: r["d_genes"] == 0),
            ("missed by a GG-only scan", metrics["ggmiss"], lambda r: r["gg"] < GATE)):
        chi, df, p = chi2_rows(table)
        fl = [1 if flagfn(r) else 0 for r in flat]
        _, pv = perm_p(idx, fl)
        spread = [h / n for h, n in table if n]
        print(f"  {name:<26} pooled {100*p:>5.1f}%   range {100*min(spread):>5.1f}-{100*max(spread):<5.1f}%"
              f"   chi2 {chi:>7.1f} df {df:<3} perm p = {pv:.4f}")


def gradient(rows, label):
    """the within-contig distance gradient, per clade"""
    print(f"\n=== {label}: distance to effector, per clade ===")
    bins = [(0, 2000), (2000, 5000), (5000, 10000), (10000, 25000), (25000, 10 ** 9)]
    by = defaultdict(list)
    for r in rows:
        if r["d_bp"] is not None:
            by[r.get("eff_profile") or "none"].append(r["d_bp"])
    print(f"{'clade':<14}" + "".join(f"{f'{a//1000}-{b//1000}k':>10}" for a, b in bins[:-1]) + f"{'>25k':>10}")
    for prof, ds in sorted(by.items(), key=lambda kv: -len(kv[1]))[:10]:
        if len(ds) < 20:
            continue
        counts = [sum(a <= d < b for d in ds) for a, b in bins]
        print(f"{prof:<14}" + "".join(f"{100*c/len(ds):>9.1f}%" for c in counts))


if __name__ == "__main__":
    rows = load(sys.argv[1])
    min_sites = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    # the SAME clade set at both gates. Dropping min_sites at the higher gate
    # changes which clades are compared, so a p-value rising there is attrition,
    # not convergence -- an adversarial pass caught exactly that here.
    report([r for r in rows if r["run"] >= GATE], f"gate >= {GATE}", min_sites)
    keep = {r.get("eff_profile") or "none" for r in rows if r["run"] >= GATE}
    keep = {k for k in keep if sum(1 for r in rows
                                   if r["run"] >= GATE and (r.get("eff_profile") or "none") == k) >= min_sites}
    report([r for r in rows if r["run"] >= BIG and (r.get("eff_profile") or "none") in keep],
           f"gate >= {BIG}, same clade set", 1)
    gradient([r for r in rows if r["run"] >= GATE], f"gate >= {GATE}")
