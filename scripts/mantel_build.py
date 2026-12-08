#!/usr/bin/env python3
"""Inputs for the grammar-vs-effector-tree Mantel test (MANTEL_PREREGISTRATION.md).

One row per INDEPENDENT ELEMENT, defined exactly as arch/clonal.py defines the
published 877: contigs joined at skani ANI >= 99 OR sharing a metagenome sample.
Gate win_run_max >= 8 AND ac_pass == 1, which is the gate that figure uses.

Because the element definition ORs same-sample contigs together, every pair of
distinct elements is cross-sample by construction -- the ecosystem confound is
removed structurally rather than by matching.

Writes effectors.faa (one protein per element) + elements.tsv (metadata and the
20-dim grammar vector). Tripwires are hard failures: this project's dominant
failure mode is the fabricated clean negative, and a silently short FASTA would
produce exactly that.

Usage: mantel_build.py ARCH_OUT_DIR PROT_FAA OUTDIR
"""
import json
import os
import sys
from collections import defaultdict

DIMS = [f"p{i}{b}" for i in range(1, 6) for b in "ACGT"]


class DSU:
    def __init__(self, items):
        self.p = {i: i for i in items}

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb

    def groups(self):
        g = defaultdict(list)
        for i in self.p:
            g[self.find(i)].append(i)
        return list(g.values())


def read_matrix(path):
    with open(path) as fh:
        n = int(fh.readline().strip())
        names, rows = [], []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            names.append(f[0])
            rows.append([float(x) for x in f[1:]])
    assert len(names) == n, (len(names), n)
    assert all(len(r) == n for r in rows), "ragged matrix"
    return names, rows


def tsv(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                f += [""] * (len(hdr) - len(f))
            yield dict(zip(hdr, f))


def num(v, d=None):
    if v in ("", "NA", None):
        return d
    try:
        return float(v)
    except ValueError:
        return d


def main():
    outd, faa, dest = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(dest, exist_ok=True)

    names, ani = read_matrix(os.path.join(outd, "hit_ani.tsv"))
    idx = {nm: i for i, nm in enumerate(names)}

    rows = [r for r in tsv(os.path.join(outd, "arch_master.tsv"))
            if (num(r["win_run_max"], 0) or 0) >= 8 and r["ac_pass"] == "1"]
    gate_contigs = sorted({r["contig"] for r in rows})
    print(f"gate-8 sites {len(rows)} on {len(gate_contigs)} contigs, "
          f"{len({r['taxon'] for r in rows})} samples")

    # the published element definition, reproduced
    d = DSU(gate_contigs)
    for a in gate_contigs:
        ia = idx.get(a)
        if ia is None:
            continue
        for b in gate_contigs:
            ib = idx.get(b)
            if ib is None or ib <= ia:
                continue
            if ani[ia][ib] >= 99.0:
                d.union(a, b)
    bysamp = defaultdict(list)
    for r in rows:
        bysamp[r["taxon"]].append(r["contig"])
    for cl in bysamp.values():
        for c in cl[1:]:
            d.union(cl[0], c)
    comps = d.groups()
    print(f"independent elements {len(comps)}")
    assert len(comps) == 877, f"element count {len(comps)} != the published 877"

    elem_of = {}
    for k, members in enumerate(comps):
        for c in members:
            elem_of[c] = f"E{k:04d}"

    # grammar vectors, joined on site_id
    gv = {}
    for r in tsv(os.path.join(outd, "grammar_vectors.tsv")):
        gv[r["site_id"]] = [num(r[k], 0.0) for k in DIMS]

    # one site per element: longest true_run, ties to the smaller d_eff_bp
    best = {}
    for r in rows:
        if not r["eff_orf"] or r["eff_orf"] == "NA":
            continue
        if r["site_id"] not in gv:
            continue
        e = elem_of[r["contig"]]
        key = (-(num(r["true_run"], 0) or 0), num(r["d_eff_bp"], 1e9) or 1e9)
        if e not in best or key < best[e][0]:
            best[e] = (key, r)
    print(f"elements with an effector call and a grammar vector: {len(best)}")

    want = {r["eff_orf"]: e for e, (_, r) in best.items()}
    assert len(want) == len(best), "two elements share one effector ORF"

    # pull the proteins
    seqs, name, buf = {}, None, []
    with open(faa) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in want:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name in want:
        seqs[name] = "".join(buf)
    missing = sorted(set(want) - set(seqs))
    assert not missing, f"{len(missing)} effector ORFs absent from the FASTA, e.g. {missing[:3]}"

    # Length floor. A contig-edge fragment cannot be aligned meaningfully and
    # would get a long spurious branch; real vipr effectors run 150-330 aa and
    # the envelope trap costs a median 38 aa (CLAUDE.md 6.9). Decided before any
    # distance was computed; the count dropped is recorded in build.json.
    AA_MIN = 80
    short = {e for orf, e in want.items() if len(seqs[orf].rstrip("*")) < AA_MIN}
    want = {orf: e for orf, e in want.items() if e not in short}
    best = {e: v for e, v in best.items() if e not in short}
    print(f"dropped {len(short)} elements whose effector is < {AA_MIN} aa")

    with open(os.path.join(dest, "effectors.faa"), "w") as fh:
        for orf, e in sorted(want.items(), key=lambda kv: kv[1]):
            s = seqs[orf].rstrip("*").replace("*", "X")
            fh.write(f">{e}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")

    cols = ["element", "site_id", "contig", "taxon", "clade", "eff_orf", "eff_bits",
            "aa_len", "true_run", "true_class", "gg_run", "fp_len", "d_eff_bp",
            "d_eff_genes", "coding_state", "d_acelake"] + DIMS
    with open(os.path.join(dest, "elements.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for e, (_, r) in sorted(best.items()):
            v = gv[r["site_id"]]
            fh.write("\t".join([
                e, r["site_id"], r["contig"], r["taxon"],
                r["eff_profile"] or "none", r["eff_orf"], r["eff_bits"],
                str(len(seqs[r["eff_orf"]].rstrip("*"))),
                r["true_run"], r["true_class"], r["gg_run"], r["fp_len"],
                r["d_eff_bp"], r["d_eff_genes"], r["coding_state"],
                r["d_acelake"]] + [f"{x:.4f}" for x in v]) + "\n")

    cl = defaultdict(int)
    for _, (_, r) in best.items():
        cl[r["eff_profile"] or "none"] += 1
    big = {k: v for k, v in cl.items() if v >= 30}
    json.dump({"elements_total": len(comps), "elements_used": len(best),
               "proteins_written": len(want), "dropped_short_effector": len(short),
               "aa_min": AA_MIN,
               "clades": dict(sorted(cl.items(), key=lambda kv: -kv[1])),
               "clades_ge30": dict(sorted(big.items(), key=lambda kv: -kv[1])),
               "void_fewer_than_3_groups": len(big) < 3},
              open(os.path.join(dest, "build.json"), "w"), indent=1)
    print(json.dumps({"elements_used": len(best), "groups_ge30": len(big),
                      "groups": dict(sorted(big.items(), key=lambda kv: -kv[1]))}, indent=1))


if __name__ == "__main__":
    main()
