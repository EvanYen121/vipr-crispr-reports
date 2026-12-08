#!/usr/bin/env python3
"""Round 3 worker: one shard of contigs -> ORFs, effector calls, ladder sites.

Mirrors the round-1 pipeline so the output joins to arch_master.tsv directly,
and adds the effector annotation round 2 arms B and C never had. Each shard
takes every Nth record so no contig is processed twice and none is dropped.

Per shard: prodigal -p meta -> hmmsearch vipr_lib (best-domain gate, §7.7) ->
ladder.py over W=60 step 10 windows on both strands -> one row per site with
the distance and coding columns the architecture tests need.

Usage: round3_worker.py FASTA TASK_ID N_TASKS OUTDIR
"""
import json
import os
import subprocess
import sys

sys.path.insert(0, "/groups/doudna/evany/ladderhunt/bin")
import ladder  # the frozen detector; never re-implement (see its docstring)

HMM = "/groups/doudna/evany/acelake_search/profile/vipr_lib.hmm"
W, STEP, GATE = 60, 10, 8
EFF_BITS = 27.0          # best-domain gate, CLAUDE.md §7.7
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def run(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True, **kw)


def effectors(fna, tag, outdir):
    """prodigal + hmmsearch -> {contig: [(start, end, strand, bits, profile)]}"""
    faa = os.path.join(outdir, f"orf.{tag}.faa")
    tbl = os.path.join(outdir, f"vipr.{tag}.domtbl")
    run(f"prodigal -p meta -q -i {fna} -a {faa} -o /dev/null")
    run(f"hmmsearch --domtblout {tbl} --cpu 1 -E 10 {HMM} {faa} > /dev/null")
    # prodigal headers: >contig_N # start # end # strand # ...
    coords = {}
    for line in open(faa):
        if not line.startswith(">"):
            continue
        f = line[1:].split("#")
        orf = f[0].strip()
        coords[orf] = (int(f[1]), int(f[2]), int(f[3]))
    best = {}
    for line in open(tbl):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 14:
            continue
        orf, bits, prof = f[0], float(f[13]), f[3]   # col 14 = best-domain score
        if bits >= EFF_BITS and bits > best.get(orf, (0,))[0]:
            best[orf] = (bits, prof)
    out = {}
    for orf, (bits, prof) in best.items():
        if orf not in coords:
            continue
        contig = orf.rsplit("_", 1)[0]
        s, e, st = coords[orf]
        out.setdefault(contig, []).append((s, e, st, bits, prof))
    allorf = {}
    for orf, (s, e, st) in coords.items():
        allorf.setdefault(orf.rsplit("_", 1)[0], []).append((s, e, st))
    return out, allorf


def sites_in(seq):
    """every window at or above the gate, merged into maximal footprints"""
    raw = []
    for i in range(0, max(1, len(seq) - W + 1), STEP):
        win = seq[i:i + W]
        if len(win) < 25:
            continue
        try:
            res = ladder.best(win)
        except Exception:
            continue
        if res is None:
            continue
        anchor, run_len = res[0], res[1]
        if run_len >= GATE:
            raw.append((i, i + len(win), anchor, run_len))
    if not raw:
        return []
    merged = [list(raw[0])]
    for s, e, a, r in raw[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
            if r > merged[-1][3]:
                merged[-1][2], merged[-1][3] = a, r
        else:
            merged.append([s, e, a, r])
    return merged


def main():
    fasta, task, ntasks, outdir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    os.makedirs(outdir, exist_ok=True)
    tag = f"{task:03d}"
    shard = os.path.join(outdir, f"shard.{tag}.fna")
    n = 0
    with open(shard, "w") as fh:
        for i, (name, seq) in enumerate(read_fasta(fasta)):
            if i % ntasks != task:
                continue
            n += 1
            fh.write(f">{name}\n{seq}\n")
    if n == 0:
        print(json.dumps({"task": task, "contigs": 0}))
        return
    eff, allorf = effectors(shard, tag, outdir)

    rows, n_sites = [], 0
    for name, seq in read_fasta(shard):
        seq = seq.upper()
        hits = []
        for strand, s in ((1, seq), (-1, rc(seq))):
            for a, b, anchor, run_len in sites_in(s):
                fs, fe = (a, b) if strand == 1 else (len(seq) - b, len(seq) - a)
                hits.append((fs, fe, anchor, run_len, strand))
        if not hits:
            continue
        contig = name.split()[0]
        effs = eff.get(contig, [])
        orfs = sorted(allorf.get(contig, []))
        for fs, fe, anchor, run_len, strand in hits:
            n_sites += 1
            mid = (fs + fe) // 2
            # nearest effector, and genes between site and that effector
            d_bp = d_genes = None
            e_bits = e_prof = e_strand = ""
            if effs:
                s0, e0, st0, bits0, prof0 = min(
                    effs, key=lambda x: 0 if x[0] <= mid <= x[1] else min(abs(x[0] - mid), abs(x[1] - mid)))
                d_bp = 0 if s0 <= mid <= e0 else min(abs(s0 - mid), abs(e0 - mid))
                lo, hi = min(mid, (s0 + e0) // 2), max(mid, (s0 + e0) // 2)
                d_genes = sum(1 for (a2, b2, _) in orfs
                              if a2 > lo and b2 < hi and not (a2 <= mid <= b2) and not (a2 <= (s0 + e0) // 2 <= b2))
                e_bits, e_prof, e_strand = f"{bits0:.1f}", prof0, st0
            ov = [o for o in orfs if o[0] <= fe and o[1] >= fs]
            cov = 0
            for a2, b2, _ in ov:
                cov += max(0, min(fe, b2) - max(fs, a2))
            frac = cov / max(1, fe - fs)
            state = "intergenic" if frac == 0 else ("coding" if frac >= 0.9 else "straddle")
            rows.append({
                "site_id": f"{contig}:{fs}-{fe}", "contig": contig,
                "fp_start": fs, "fp_end": fe, "fp_len": fe - fs,
                "true_run": run_len, "true_class": anchor, "true_strand": strand,
                "d_eff_bp": "" if d_bp is None else d_bp,
                "d_eff_genes": "" if d_genes is None else d_genes,
                "eff_bits": e_bits, "eff_profile": e_prof, "eff_strand": e_strand,
                "n_eff_contig": len(effs), "coding_state": state,
                "cds_frac": f"{frac:.3f}", "n_cds_overlap": len(ov),
                "seq": (seq[fs:fe] if strand == 1 else rc(seq[fs:fe]))[:200],
            })

    cols = list(rows[0]) if rows else ["site_id"]
    with open(os.path.join(outdir, f"sites.{tag}.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(json.dumps({"task": task, "contigs": n, "contigs_with_effector": len(eff),
                      "sites": n_sites}))


if __name__ == "__main__":
    main()
