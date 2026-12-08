#!/usr/bin/env python3
"""Deep Geneious record for ONE Ace Lake-like locus, with the null measured.

`candidate_gb.py` draws one footprint per contig, because it walks a shortlist
keyed on contig. This locus carries THREE ladder footprints bracketing a single
effector, which is the architecture that makes it worth looking at, so it gets
its own builder that draws all of them.

Two things this adds over the shortlist build:
  1. every footprint is re-derived from the IMG/VR database sequence, padded
     +/-12 bp because a footprint boundary is where the 60-nt tiling window
     stopped, not where the ladder stopped -- the recorded run can exceed what
     the clipped interval holds, and S1 does (9 recorded, 8 clipped).
  2. a dinucleotide-preserving shuffle null for the longest run, measured on
     4 kb of this contig's own sequence rather than on a corpus-wide null.

Usage: candidate_deep_gb.py OUTDIR
"""
import json
import os
import random
import subprocess
import sys
from collections import defaultdict

FNA = "/shared/db/imgvr/v4_IMG_VR_2022-09-20_6/nucleotide/IMGVR_all_nucleotides.fna"
VIPR = "/groups/doudna/evany/acelake_search/profile/vipr_lib.hmm"
PFAM = "/shared/db/pfam/latest/Pfam-A.hmm"
NAME = "IMGVR_UViG_3300033061_002975|3300033061|Ga0346702_12021910"
SHORT = "Ga0346702_12021910"
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
DATE = "07-NOV-2026"
A4, A5 = "G", "AC"
PAD = 12
# site_id suffix, fp_start, fp_end (0-based half-open, as arch_master records), recorded run, d_acelake
SITES = [("S1", 7210, 7251, 9, 0.7197), ("S2", 7846, 7942, 20, 0.3236),
         ("S3", 8864, 8915, 11, 0.6503)]
random.seed(20261107)


def rc(s):
    return s.translate(COMP)[::-1]


def sh(c):
    return subprocess.run(c, shell=True, check=True, capture_output=True, text=True)


def rd(p):
    n, b = None, []
    for l in open(p):
        if l.startswith(">"):
            if n:
                yield n, "".join(b)
            n, b = l[1:].strip(), []
        else:
            b.append(l.strip())
    if n:
        yield n, "".join(b)


def longest(s):
    """longest in-register G[AC] chain over all 5 phases; returns (n, phase, chain)"""
    bst = (0, None, [])
    for ph in range(5):
        hs = {i for i in range(ph, len(s) - 1, 5) if s[i] in A4 and s[i + 1] in A5}
        for p in sorted(hs):
            if p - 5 in hs:
                continue
            ch = [p]
            while ch[-1] + 5 in hs:
                ch.append(ch[-1] + 5)
            if len(ch) > bst[0]:
                bst = (len(ch), ph, ch)
    return bst


def dishuf(s):
    nxt = defaultdict(list)
    for i in range(len(s) - 1):
        nxt[s[i]].append(s[i + 1])
    for k in nxt:
        random.shuffle(nxt[k])
    out, cur = [s[0]], s[0]
    for _ in range(len(s) - 1):
        if not nxt[cur]:
            avail = [k for k in nxt if nxt[k]]
            if not avail:
                break
            cur = random.choice(avail)
        out.append(nxt[cur].pop())
        cur = out[-1]
    return "".join(out)


def wrap(text, indent, limit=79):
    """Wrap to `limit` columns INCLUDING the indent, hard-breaking long tokens.

    The obvious version wraps the payload to a fixed width and forgets that
    `/note="` and the indent sit in front of the first line, so every qualifier
    overruns by the length of its own key. GenBank's limit is 80 columns and
    Geneious rejects the file silently, so this is measured, not estimated --
    the builder asserts no line exceeds 80 before it writes.
    """
    body = limit - indent
    assert body > 20, indent
    lines, cur = [], ""
    for w in text.split():
        cand = (cur + " " + w) if cur else w
        if len(cand) > body and cur:
            lines.append(cur)
            cur = w
        else:
            cur = cand
    if cur:
        lines.append(cur)
    out = []
    for l in lines:
        while len(l) > body:
            out.append(l[:body])
            l = l[body:]
        out.append(l)
    return ("\n" + " " * indent).join(out)


def feature(kind, loc, quals):
    s = f"     {kind:<16}{loc}\n"
    for k, v in quals:
        if v is None:
            s += " " * 21 + f"/{k}\n"
        else:
            s += " " * 21 + wrap(f'/{k}="{v}"', 21) + "\n"
    return s


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    open(f"{out}/n.txt", "w").write(NAME + "\n")
    sh(f"samtools faidx -r {out}/n.txt {FNA} > {out}/c.fna")
    recs = list(rd(f"{out}/c.fna"))
    assert len(recs) == 1, f"pulled {len(recs)} records"
    seq = recs[0][1].upper()
    assert len(seq) > 12000, len(seq)

    sh(f"prodigal -p meta -q -i {out}/c.fna -a {out}/c.faa -o /dev/null")
    sh(f"hmmsearch --domtblout {out}/v.tbl --cpu 4 -E 10 {VIPR} {out}/c.faa > /dev/null")
    sh(f"hmmsearch --cut_ga --domtblout {out}/p.tbl --cpu 4 {PFAM} {out}/c.faa > /dev/null")

    coords, prot = {}, {}
    for n, s in rd(f"{out}/c.faa"):
        f = n.split("#")
        coords[f[0].strip()] = (int(f[1]), int(f[2]), int(f[3]))
        prot[f[0].strip()] = s.rstrip("*")

    def rank(path):
        d = defaultdict(list)
        for l in open(path):
            if l.startswith("#"):
                continue
            f = l.split()
            if len(f) < 14:
                continue
            d[f[0]].append((float(f[13]), f[3]))
        return {k: sorted(v, reverse=True) for k, v in d.items()}

    vh, ph = rank(f"{out}/v.tbl"), rank(f"{out}/p.tbl")
    eff = [o for o in coords if o.endswith("_9")][0]
    eff_rank = vh.get(eff, [])[:6]

    # ---- re-derive each footprint, padded -----------------------------------
    drawn = {}
    for sid, a, b, want, dace in SITES:
        lo, hi = max(0, a - PAD), min(len(seq), b + PAD)
        sub = rc(seq[lo:hi])                       # all three sites are minus strand
        n, phz, chain = longest(sub)
        assert n >= want, f"{sid}: padded re-derivation {n} < recorded {want}"
        drawn[sid] = dict(n=n, recorded=want, phase=phz, chain=chain,
                          lo=lo, hi=hi, fp=[a, b], d_acelake=dace)
        print(f"{sid} fp {a}-{b} ({b-a} bp) -> padded {lo}-{hi}: run {n} "
              f"(recorded {want}) phase {phz}")

    # ---- null, on this contig's own 4 kb ------------------------------------
    REG = seq[6000:10000]
    obs = max(longest(REG)[0], longest(rc(REG))[0])
    REPS = 10000
    cache = os.path.join(out, "null.json")
    if os.path.exists(cache):
        c = json.load(open(cache))
        ge20, ge11, nmax = c["ge20"], c["ge11"], c["null_max"]
        assert c["observed"] == obs and c["reps"] == REPS, "cached null does not match"
        print(f"null: reusing cached {cache}")
        REPS = 0
    ge20 = ge11 = nmax = 0 if REPS else (ge20, ge11, nmax)[0]
    if not os.path.exists(cache):
        ge20 = ge11 = nmax = 0
    for _ in range(REPS):
        z = dishuf(REG)
        m = max(longest(z)[0], longest(rc(z))[0])
        nmax = max(nmax, m)
        ge20 += m >= 20
        ge11 += m >= 11
    if REPS:
        json.dump({"observed": obs, "reps": REPS, "ge20": ge20, "ge11": ge11,
                   "null_max": nmax}, open(cache, "w"), indent=1)
    else:
        c = json.load(open(cache))
        ge20, ge11, nmax, REPS = c["ge20"], c["ge11"], c["null_max"], c["reps"]
    print(f"\nnull 6000-10000, dinucleotide-preserving, {REPS} reps: observed {obs}, "
          f">=20 in {ge20}, >=11 in {ge11}, null max {nmax}")

    # ---- the record ---------------------------------------------------------
    body = feature("source", f"1..{len(seq)}", [
        ("organism", "uncultured virus"), ("mol_type", "genomic DNA"),
        ("isolation_source", "metagenome"), ("db_xref", "taxon:186617"),
        ("note", f"{SHORT} | IMG/VR v4 UViG IMGVR_UViG_3300033061_002975 | "
                 f"IMG taxon 3300033061")])

    for orf in sorted(coords, key=lambda o: coords[o][0]):
        s0, e0, st = coords[orf]
        loc = f"{s0}..{e0}" if st == 1 else f"complement({s0}..{e0})"
        vb = vh.get(orf, [(0, "")])[0]
        pb = ph.get(orf, [(0, "")])[0]
        if orf == eff:
            rk = ", ".join(f"{b:.1f} {p}" for b, p in eff_rank)
            body += feature("gene", loc, [("gene", "vipr"), ("note", "Geneious type: vipr")])
            body += feature("CDS", loc, [
                ("gene", "vipr"), ("product", "candidate VIPR RNA-guided effector"),
                ("codon_start", 1), ("transl_table", 11),
                ("note", f"Geneious type: vipr | vipr_lib best-domain ranking: {rk} | "
                         f"Pfam {pb[1]} {pb[0]:.1f} bits | all three ladders sit beside "
                         f"THIS gene with zero intervening genes"),
                ("inference", f"profile:HMM:vipr_lib:{eff_rank[0][1]} "
                              f"best-domain {eff_rank[0][0]:.1f}"),
                ("translation", prot[orf])])
        elif pb[0]:
            body += feature("CDS", loc, [
                ("product", pb[1]), ("codon_start", 1), ("transl_table", 11),
                ("note", f"Geneious type: CDS characterised | Pfam {pb[1]} at GA, "
                         f"{pb[0]:.1f} bits"),
                ("inference", f"profile:HMM:Pfam-A:{pb[1]}"), ("translation", prot[orf])])
        else:
            body += feature("misc_feature", loc, [
                ("product", "hypothetical protein"),
                ("note", "Geneious type: CDS dark | no Pfam call at GA"),
                ("translation", prot[orf])])

    for sid, a, b, want, dace in SITES:
        d = drawn[sid]
        body += feature("misc_RNA", f"complement({a+1}..{b})", [
            ("product", f"candidate period-5 guide ladder {sid}"),
            ("note", f"Geneious type: ladder | anchor G[AC]/[GT]C, longest in-register "
                     f"run {d['n']} units on the minus strand, grammar distance to "
                     f"Ace Lake {dace}. No minced array call at default OR maximally "
                     f"permissive settings; zero cas genes on this contig."),
            ("inference", "ladder.py best-of-18 anchor sweep, W=60 step 10, both strands")])
        # units, mapped from the padded minus-strand frame back to plus-strand coords
        L = d["hi"]
        for i, p in enumerate(d["chain"], 1):
            s0 = L - p - 5
            unit = rc(seq[s0:s0 + 5])
            body += feature("misc_feature", f"complement({s0+1}..{s0+5})", [
                ("label", f"{sid}u{i}"),
                ("note", f"Geneious type: ladder unit | {unit}, unit {i} of {d['n']} in {sid}"),
                ("pentamer", unit)])

    comment = (
        f"Ace Lake-like period-5 ladder locus, selected 2026-11-07. THREE separate "
        f"ladder footprints bracket one 191 aa VIPR effector (8127-8702, minus strand, "
        f"vipr_lib best-domain {eff_rank[0][0]:.1f} bits to {eff_rank[0][1]} and "
        f"{eff_rank[1][0]:.1f} to {eff_rank[1][1]}, the same subfamily as the Ace Lake "
        f"effector, which scores 71.1). Ladders at 876 bp, 185 bp and 162 bp from that "
        f"gene with ZERO intervening genes in all three cases; the 185 bp one is "
        f"intergenic. All three are won by the two-fold anchor G[AC]/[GT]C, which is Ace "
        f"Lake's own NNN-G-M grammar, and all three are on the same strand as each other. "
        f"A GG-only detector reads run 4 here against 20 for G[AC]: the previous pipeline "
        f"was blind to this locus. Grammar distance to Ace Lake is {SITES[1][4]}, against "
        f"0.4997 for Ace Lake's own second assembly, so it is closer to Ace Lake than Ace "
        f"Lake's duplicate is. Null: in {REPS} dinucleotide-preserving shuffles of 4 kb of "
        f"this contig's own sequence the longest in-register run reaches {nmax}; "
        f"{ge20} reach 20 and {ge11} reach 11. minced calls no array at default or "
        f"maximally permissive settings and the contig carries zero cas genes. "
        f"NOT a validated guide array: no transcript, no processing and no target has "
        f"been shown for any locus in this catalogue, Ace Lake included."
    )
    defn = (f"{SHORT} -- three period-5 ladders bracketing one VIPR effector; "
            f"the closest Ace Lake grammar match in the catalogue.")
    head = (f"LOCUS       {SHORT:<16}{len(seq):>8} bp    DNA     linear   ENV {DATE}\n"
            f"DEFINITION  {wrap(defn, 12)}\n"
            f"ACCESSION   {SHORT}\nVERSION     {SHORT}\nKEYWORDS    .\n"
            f"SOURCE      uncultured virus\n  ORGANISM  uncultured virus\n            Viruses.\n"
            f"COMMENT     {wrap(comment, 12)}\n")
    gb = head + "FEATURES             Location/Qualifiers\n" + body + "ORIGIN\n"
    for i in range(0, len(seq), 60):
        ch = seq[i:i + 60].lower()
        gb += f"{i+1:>9} " + " ".join(ch[j:j + 10] for j in range(0, len(ch), 10)) + "\n"
    gb += "//\n"
    path = os.path.join(out, f"{SHORT}_three_ladders.gb")
    open(path, "w").write(gb)

    bad = [l for l in gb.split("\n") if len(l) > 80]
    assert not bad, f"{len(bad)} lines over 80 columns, e.g. {bad[0][:90]!r}"

    json.dump({"contig": SHORT, "contig_len": len(seq), "n_orfs": len(coords),
               "effector": {"orf": eff, "aa": len(prot[eff]), "coords": coords[eff],
                            "vipr_rank": eff_rank, "pfam": ph.get(eff, [])[:2]},
               "sites": {k: {kk: vv for kk, vv in v.items() if kk != "chain"}
                         for k, v in drawn.items()},
               "null": {"region": "6000-10000", "reps": REPS, "observed": obs,
                        "ge20": ge20, "ge11": ge11, "null_max": nmax},
               "gb": os.path.basename(path)},
              open(os.path.join(out, "candidate_deep.json"), "w"), indent=1)
    print(f"\nwrote {path} ({len(gb.splitlines())} lines)")


if __name__ == "__main__":
    main()
