"""Summarise ChromBPNet bias model runs: test metrics and the TF-MoDISco motifs of each run.

For each run folder (a `chrombpnet bias pipeline` output): counts Pearson r and profile median JSD on the test
chromosomes' peaks and background regions (evaluation/bias_metrics.json), and every motif TF-MoDISco found in the
profile and counts contribution scores (evaluation/modisco_profile/motifs.html, modisco_counts/motifs.html) with
its number of seqlets and its best match in ChromBPNet's motif database (TN5_* are Tn5 patterns).

A motif is flagged "TF?" when its best match is not a Tn5 pattern and that match's q-value is below 0.05: the
bias model may have learnt a transcription factor (ChromBPNet wiki, Bias model training).

Usage, inside the image: python bias_qc_table.py <run folder> [<run folder> ...]
"""
import html
import json
import os
import re
import sys


def motifs(path):
    if not os.path.isfile(path):
        return None
    out = []
    for row in re.findall(r"<tr>(.*?)</tr>", open(path).read(), flags=re.S):
        cells = [re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", c))).strip()
                 for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, flags=re.S)]
        if not cells or not cells[0].startswith(("pos_patterns", "neg_patterns")):
            continue
        name, seqlets = cells[0], int(cells[1])
        matches = [c for c in cells[2:] if c]
        best, q = (matches[0], float(matches[1])) if len(matches) >= 2 else ("none", 1.0)
        flag = "TF?" if not best.upper().startswith("TN5") and q < 0.05 else ""
        out.append((name, seqlets, best, q, flag))
    return out


for run in sys.argv[1:]:
    print(f"== {run}")
    m = os.path.join(run, "evaluation", "bias_metrics.json")
    if os.path.isfile(m):
        d = json.load(open(m))
        for k in ("peaks", "nonpeaks"):
            print(f"  {k:9s} counts pearson r {d['counts_metrics'][k]['pearsonr']:.3f}   "
                  f"profile median JSD {d['profile_metrics'][k]['median_jsd']:.3f}")
    for kind in ("profile", "counts"):
        rows = motifs(os.path.join(run, "evaluation", f"modisco_{kind}", "motifs.html"))
        if rows is None:
            print(f"  {kind}: no TF-MoDISco report yet")
            continue
        tn5 = sum(r[1] for r in rows if r[2].upper().startswith("TN5"))
        total = sum(r[1] for r in rows)
        flagged = [r for r in rows if r[4]]
        print(f"  {kind}: {len(rows)} motifs, {total} seqlets, {100 * tn5 / max(total, 1):.0f}% in motifs whose best "
              f"match is Tn5; flagged as possible TF: {len(flagged)}")
        for name, n, best, q, flag in rows:
            print(f"    {name:26s} {n:6d}  best {best:24s} q {q:.2g} {flag}")
