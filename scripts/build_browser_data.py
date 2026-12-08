#!/usr/bin/env python3
"""Data for the Ace Lake resemblance browser.

Two things the page has to show:
  1. the dissociation -- grammar varies by effector clade, placement does not
  2. the shortlist -- which sites sit closest to Ace Lake on both axes

Grammar distance is the catalogue's own `d_acelake`, calibrated by the one
ruler the project has: Ace Lake's second independent assembly
(Ga0307928_10007721) sits at 0.4997 from Ace Lake itself, so that value is the
scale for "as close as the same element sequenced twice".

Detector visibility is the split that matters operationally, and it is three
classes because a scatter caps at three categorical hues:
  gg       a GG-only detector would have found it at the same gate
  twofold  needs a two-fold IUPAC class (Ace Lake's own case)
  other    needs some other single-base anchor

Usage: build_browser_data.py ARCH_MASTER.tsv OUT.json
"""
import csv
import json
import sys
from collections import defaultdict

GATE = 8
RULER = 0.4997          # Ace Lake vs its own second assembly
ACE_SISTER = "Ga0307928_10007721"
ACE_SELF = "Ga0374944_614632"


def num(r, k, d=None):
    v = r.get(k, "")
    if v in ("", "NA"):
        return d
    try:
        return float(v)
    except ValueError:
        return d


def visibility(r):
    gg = num(r, "gg_run", 0)
    if gg is not None and gg >= GATE:
        return "gg"
    return "twofold" if "[" in (r.get("true_class") or "") else "other"


def short(contig):
    p = contig.split("|")
    return p[-1] if p else contig


def main():
    rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")
            if (num(r, "true_run") or 0) >= GATE]

    sites = []
    for r in rows:
        d_ace, d_eff = num(r, "d_acelake"), num(r, "d_eff_bp")
        if d_ace is None or d_eff is None:
            continue
        sites.append({
            "id": short(r["site_id"]), "contig": short(r["contig"]),
            "x": round(d_ace, 4), "y": int(d_eff),
            "run": int(num(r, "true_run")), "cls": r.get("true_class", ""),
            "vis": visibility(r), "clade": r.get("eff_profile") or "none",
            "state": r.get("coding_state", ""),
            "genes": int(num(r, "d_eff_genes", -1)),
            "bits": round(num(r, "eff_bits", 0) or 0, 1),
            "ace": (ACE_SISTER in r["contig"]) or (ACE_SELF in r["contig"]),
        })

    # per-clade dissociation: grammar spreads, placement does not
    by = defaultdict(list)
    for r in rows:
        by[r.get("eff_profile") or "none"].append(r)
    clades = []
    for name, rs in sorted(by.items(), key=lambda kv: -len(kv[1])):
        if len(rs) < 40:
            continue
        n = len(rs)
        near = [r for r in rs if num(r, "d_eff_bp") is not None]
        adj = [r for r in rs if num(r, "d_eff_genes") is not None]
        clades.append({
            "clade": name, "n": n,
            "contigs": len(set(r["contig"] for r in rs)),
            "ggmiss": round(100 * sum((num(r, "gg_run", 0) or 0) < GATE for r in rs) / n, 1),
            "intergenic": round(100 * sum(r.get("coding_state") == "intergenic" for r in rs) / n, 1),
            "within2k": round(100 * sum(num(r, "d_eff_bp") < 2000 for r in near) / len(near), 1) if near else 0,
            "adjacent": round(100 * sum(num(r, "d_eff_genes") == 0 for r in adj) / len(adj), 1) if adj else 0,
        })

    # the shortlist: close in grammar AND tight in placement
    short_list = sorted(
        [s for s in sites if s["x"] <= 1.0 and s["state"] == "intergenic" and s["genes"] == 0],
        key=lambda s: (s["x"], -s["run"]))[:60]

    out = {
        "ruler": RULER, "gate": GATE, "n_sites": len(sites),
        "n_contigs": len(set(s["contig"] for s in sites)),
        "sites": sites, "clades": clades, "shortlist": short_list,
        "counts": {
            "within_ruler": sum(1 for s in sites if s["x"] <= RULER),
            "within_0_8": sum(1 for s in sites if s["x"] <= 0.8),
            "twofold": sum(1 for s in sites if s["vis"] == "twofold"),
            "gg": sum(1 for s in sites if s["vis"] == "gg"),
            "other": sum(1 for s in sites if s["vis"] == "other"),
        },
    }
    json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))
    print(json.dumps({k: v for k, v in out.items() if k not in ("sites", "clades", "shortlist")}, indent=1))
    print("clades:", len(clades), " shortlist:", len(short_list))
    print("ggmiss range: %.1f - %.1f" % (min(c["ggmiss"] for c in clades), max(c["ggmiss"] for c in clades)))
    print("within2k range: %.1f - %.1f" % (min(c["within2k"] for c in clades), max(c["within2k"] for c in clades)))
    print("intergenic range: %.1f - %.1f" % (min(c["intergenic"] for c in clades), max(c["intergenic"] for c in clades)))


if __name__ == "__main__":
    main()
