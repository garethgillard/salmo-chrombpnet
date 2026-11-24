"""Step 5, models per tissue: sum ChromBPNet cut-site bigwigs base by base.

A merged model's bigwig is the sum of its conditions' bigwigs. Each was made by ChromBPNet's reads_to_bigwig from the
condition's BAM with the same settings and shift (+0/+0), so the sum equals the bigwig of all their reads together,
with no merged BAM (G: no copies of the AQUA-FAANG BAMs in the project folder).

The values are cut counts per base. Each input's intervals are added through a difference array per chromosome, and
the runs of equal values are written out. The output's total signal must equal the sum of the inputs' totals.

Usage (ChromBPNet image): python sum_bigwigs.py <chrom.sizes> <out.bw> <in.bw> [<in.bw> ...]
"""
import os
import sys

import numpy as np
import pyBigWig

sizes, out_path, inputs = sys.argv[1], sys.argv[2], sys.argv[3:]
chroms = [(f[0], int(f[1])) for f in (line.split() for line in open(sizes)) if f]
bws = [pyBigWig.open(p) for p in inputs]
total_in = 0.0  # over the chromosomes of <chrom.sizes>
part = out_path + ".part.bw"
out = pyBigWig.open(part, "w")
out.addHeader(chroms, maxZooms=10)
total_out, n_runs = 0.0, 0
for chrom, size in chroms:
    diff = np.zeros(size + 1, dtype=np.float64)
    for b in bws:
        if chrom not in b.chroms():
            continue
        iv = b.intervals(chrom)
        if not iv:
            continue
        a = np.asarray(iv, dtype=np.float64)
        del iv
        s, e = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64)
        total_in += float((a[:, 2] * (e - s)).sum())
        diff[s] += a[:, 2]  # the intervals of one file do not overlap, so each index appears once per line
        diff[e] -= a[:, 2]
        del a, s, e
    v = np.cumsum(diff[:size])
    del diff
    v[np.abs(v) < 1e-9] = 0  # round-off of the cumulative sum
    change = np.flatnonzero(v[1:] != v[:-1]) + 1
    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [size]))
    vals = v[starts]
    keep = vals != 0
    starts, ends, vals = starts[keep], ends[keep], vals[keep]
    total_out += float((vals * (ends - starts)).sum())
    n_runs += len(starts)
    step = 1_000_000
    for i in range(0, len(starts), step):
        j = min(i + step, len(starts))
        out.addEntries([chrom] * (j - i), starts[i:j].tolist(), ends=ends[i:j].tolist(), values=vals[i:j].tolist())
    print(f"{chrom}: {len(starts)} runs", flush=True)
out.close()
print(f"total signal: inputs {total_in:.0f}, output {total_out:.0f}; {n_runs} runs")
if abs(total_out - total_in) > 1e-6 * max(1.0, total_in):
    os.remove(part)
    sys.exit("FAIL: the output's total differs from the inputs' sum")
os.replace(part, out_path)
print(f"wrote {out_path}")
