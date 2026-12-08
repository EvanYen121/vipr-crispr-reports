#!/usr/bin/env python3
"""Evo 2 per-base scoring of one locus, straight against the NVIDIA NIM endpoint.

Arc's own web scorer (arcinstitute.org/tools/evo/evo-designer, "Score a
sequence") posts to arcinstitute.org/api/nim/evo2/forward, and on 2026-11-07
that proxy hangs: a 500 bp window, a 13,189 bp contig and Arc's OWN "Human
actB" example all sit at statusCode pending past a minute. The model behind it
is fine -- health.api.nvidia.com/v1/biology/arc/evo2-40b/forward answers a
40 bp probe in 0.76 s with the same key this project has used since July.

So this goes direct. It also returns more than the web page does: the web page
draws entropy, this keeps per-base entropy AND the log-probability the model
assigned to the base that is actually there, which is the quantity that says
"this is surprising sequence" rather than "the model is unsure here".

Chunked with overlap because a single 13 kb forward is slow and the endpoint
has its own limits; only the interior of each chunk is kept, so every reported
base has at least PAD bases of left context.

Usage: evo2_score_locus.py SEQ.txt OUT.json [CHUNK] [PAD]
"""
import base64
import io
import json
import math
import os
import sys
import time
import urllib.request

import numpy as np

URL = "https://health.api.nvidia.com/v1/biology/arc/evo2-40b/forward"
KEY = open(os.path.expanduser("~/.evo2_key")).read().strip()
IDX = [65, 67, 71, 84]                      # A C G T rows of the unembed head
B2I = {b: k for k, b in enumerate("ACGT")}


def forward(seq, tries=5):
    body = json.dumps({"sequence": seq, "output_layers": ["unembed"]}).encode()
    for k in range(tries):
        try:
            req = urllib.request.Request(URL, data=body, method="POST", headers={
                "Authorization": "Bearer " + KEY,
                "Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=900) as r:
                resp = json.loads(r.read())
            z = np.load(io.BytesIO(base64.b64decode(resp["data"])))
            return np.squeeze(z[z.files[0]]).astype(np.float32)
        except Exception as e:
            if k == tries - 1:
                raise
            print(f"  retry {k+1}: {type(e).__name__} {e}", flush=True)
            time.sleep(2.0 * (k + 1))


def track(seq, logits):
    """-> per-base entropy of the NEXT-base distribution, and log2 P(actual base)"""
    P = logits[:, IDX].astype(np.float64)
    P = P - P.max(1, keepdims=True)
    e = np.exp(P)
    P = e / e.sum(1, keepdims=True)
    H = -(P * np.log2(np.clip(P, 1e-12, None))).sum(1)
    ent = np.full(len(seq), np.nan)
    lp = np.full(len(seq), np.nan)
    for j in range(1, len(seq)):
        ent[j] = H[j - 1]                   # uncertainty about position j
        b = B2I.get(seq[j], -1)
        if b >= 0:
            lp[j] = math.log2(max(float(P[j - 1, b]), 1e-12))
    return ent, lp


def main():
    seq = "".join(open(sys.argv[1]).read().split()).upper()
    out = sys.argv[2]
    chunk = int(sys.argv[3]) if len(sys.argv) > 3 else 4000
    pad = int(sys.argv[4]) if len(sys.argv) > 4 else 500
    n = len(seq)
    print(f"{n} bp, chunk {chunk}, pad {pad}")

    ent = np.full(n, np.nan)
    lp = np.full(n, np.nan)
    start = 0
    while start < n:
        lo = max(0, start - pad)
        hi = min(n, start + chunk)
        t0 = time.time()
        L = forward(seq[lo:hi])
        e, p = track(seq[lo:hi], L)
        keep0, keep1 = start - lo, hi - lo
        ent[start:hi] = e[keep0:keep1]
        lp[start:hi] = p[keep0:keep1]
        print(f"  {lo}-{hi} ok in {time.time()-t0:.1f}s", flush=True)
        start = hi
    assert np.isfinite(ent[1:]).all(), "gaps in the entropy track"

    json.dump({"len": n, "chunk": chunk, "pad": pad,
               "entropy": [None if not np.isfinite(x) else round(float(x), 5) for x in ent],
               "logprob": [None if not np.isfinite(x) else round(float(x), 5) for x in lp]},
              open(out, "w"))
    f = np.isfinite(lp)
    print(f"whole contig: mean log2 P(base) {lp[f].mean():.3f}, "
          f"mean entropy {ent[np.isfinite(ent)].mean():.3f}")


if __name__ == "__main__":
    main()
