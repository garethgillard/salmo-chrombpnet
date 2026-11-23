"""Describe the TF-MoDISco motifs of ChromBPNet bias model runs by their own sequence, to tell enzyme bias, sequence
composition (homopolymer tracts, GC-rich runs) and possible transcription factor motifs apart.

For each motif: the number of seqlets; the consensus of its contribution weight matrix (CWM), trimmed to positions
carrying at least 20% of the strongest position's weight (upper case: the base carries most of the weight there);
its GC fraction; its longest run of one base; and a class:
  homopolymer  a run of 5 or more of one base covers at least half the trimmed motif
  GC-rich      at least 75% G or C
  AT-rich      at least 75% A or T
  other        none of these: look at the logo (Tn5 patterns and any TF motif fall here)

Usage, inside the image: python bias_motif_sequences.py <run folder> [<run folder> ...]
Reads <run>/auxiliary/interpret_subsample/modisco_results_{profile,counts}_scores.h5.
"""
import os
import re
import sys

import h5py
import numpy as np

BASES = "ACGT"


def describe(cwm):
    w = np.abs(cwm).sum(axis=1)
    keep = np.where(w >= 0.2 * w.max())[0]
    cwm = cwm[keep[0]:keep[-1] + 1]
    w = np.abs(cwm).sum(axis=1)
    seq = ""
    for row, tot in zip(cwm, w):
        i = int(np.argmax(np.abs(row)))
        seq += BASES[i] if abs(row[i]) >= 0.5 * tot else BASES[i].lower()
    s = seq.upper()
    gc = (s.count("G") + s.count("C")) / len(s)
    run = max(len(m.group(0)) for m in re.finditer(r"(.)\1*", s))
    if run >= 5 and run >= len(s) / 2:
        kind = "homopolymer"
    elif gc >= 0.75:
        kind = "GC-rich"
    elif gc <= 0.25:
        kind = "AT-rich"
    else:
        kind = "other"
    return seq, gc, run, kind


for run_dir in sys.argv[1:]:
    print(f"== {run_dir}")
    for head in ("profile", "counts"):
        path = os.path.join(run_dir, "auxiliary", "interpret_subsample", f"modisco_results_{head}_scores.h5")
        if not os.path.isfile(path):
            print(f"  {head}: no TF-MoDISco results")
            continue
        totals = {}
        with h5py.File(path, "r") as f:
            for sign in ("pos_patterns", "neg_patterns"):
                if sign not in f:
                    continue
                names = sorted(f[sign].keys(), key=lambda k: int(k.split("_")[1]))
                for name in names:
                    g = f[sign][name]
                    n = g["seqlets"]["contrib_scores"].shape[0]
                    seq, gc, run, kind = describe(g["contrib_scores"][:])
                    totals[kind] = totals.get(kind, 0) + n
                    print(f"  {head:7s} {sign[:3]}.{name:11s} {n:6d}  {kind:11s} GC {gc:.2f} run {run:2d}  {seq}")
        total = sum(totals.values())
        print(f"  {head}: " + ", ".join(f"{k} {100 * v / total:.0f}%" for k, v in sorted(totals.items(), key=lambda x: -x[1]))
              + f" of {total} seqlets")
