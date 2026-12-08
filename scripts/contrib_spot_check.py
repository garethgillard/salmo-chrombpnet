#!/usr/bin/env python3
"""Spot check of a merged contribution-score track (scripts/20_contrib_merge.sbatch), as done for Gill's.

Usage, inside the image:
  python contrib_spot_check.py <tasks.tsv> <model> <bigWig> <training peaks (.narrowPeak)> <chrom.sizes>

- The strongest peak (signalValue) of the model's first task (fold 0's first chunk): every base within 250 bp of its
  summit must have a value; prints the largest values and their distance to the summit.
- The longest gap between two neighbouring training peaks on chromosome 1: its middle 10 kb must have no data, since
  values are written only around peaks.
- The header: chromosomes named 1-29, with the sizes of chrom.sizes.
Exits non-zero if a check fails.
"""
import gzip
import sys

import numpy as np
import pyBigWig

tasks, model, bw_path, peaks_path, sizes_path = sys.argv[1:6]
first = next(line.rstrip("\n").split("\t") for line in open(tasks) if line.split("\t")[0] == model)
chunk = [line.split("\t") for line in open(first[2])]
best = max(chunk, key=lambda f: float(f[6]))
chrom = best[0].removeprefix("chr")
summit = int(best[1]) + int(best[9])
bw = pyBigWig.open(bw_path)
ok = True

head = bw.chroms()
named = set(head) == {str(i) for i in range(1, 30)}
sizes = {c.removeprefix("chr"): int(n) for c, n in (line.split()[:2] for line in open(sizes_path) if line.strip())}
sized = all(sizes.get(c) == n for c, n in head.items())
print(f"chromosomes: {len(head)}, named 1-29: {named}, sizes as chrom.sizes: {sized}")
ok &= named and sized

v = np.array(bw.values(chrom, summit - 250, summit + 250), dtype=float)
have = int(np.isfinite(v).sum())
top = np.argsort(np.nan_to_num(v, nan=-np.inf))[::-1][:5]
print(f"strongest peak of {first[2].rsplit('/', 1)[-1]}: {best[0]}:{int(best[1]):,}-{int(best[2]):,}, summit {summit:,}; "
      f"values at {have} of 500 bases around the summit")
print("largest values: " + ", ".join(f"{v[i]:.4f} at {i - 250:+d} bp" for i in top))
ok &= have == 500

with (gzip.open(peaks_path, "rt") if peaks_path.endswith(".gz") else open(peaks_path)) as f:
    s = sorted(int(x[1]) + int(x[9]) for x in (line.split("\t") for line in f) if x[0].removeprefix("chr") == "1")
gaps = np.diff(s)
i = int(np.argmax(gaps))
mid = (s[i] + s[i + 1]) // 2
iv = bw.intervals("1", mid - 5000, mid + 5000)
print(f"longest gap between neighbouring chr1 peak summits: {gaps[i]:,} bp ({s[i]:,}-{s[i + 1]:,}); "
      f"data in its middle 10 kb: {len(iv) if iv else 0} intervals")
ok &= not iv
print("spot check:", "OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
