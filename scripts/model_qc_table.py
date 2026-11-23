"""Summarise quick QC runs of ChromBPNet models (scripts/quick_qc.py output folders).

For each folder: epochs trained so far; counts Pearson r and profile median JSD on the test chromosomes' peaks and
background regions; ChromBPNet's Tn5 footprint verdict for the bias-free model ("corrected" when every Tn5 motif's
mean response is below 0.003); and the TF-MoDISco motifs of the bias-free model's profile contribution scores, with
their best matches in ChromBPNet's motif database. A motif whose best match is a Tn5 pattern is marked "TN5!": bias
left in the corrected model.

Usage, inside the image: python model_qc_table.py <quick QC folder> [<quick QC folder> ...] [--top N]
"""
import html
import json
import os
import re
import sys

top = 12
paths = []
argv = sys.argv[1:]
while argv:
    a = argv.pop(0)
    if a == "--top":
        top = int(argv.pop(0))
    else:
        paths.append(a)


def motifs(path):
    if not os.path.isfile(path):
        return None
    out = []
    for row in re.findall(r"<tr>(.*?)</tr>", open(path).read(), flags=re.S):
        cells = [re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", c))).strip()
                 for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, flags=re.S)]
        if not cells or not cells[0].startswith(("pos_patterns", "neg_patterns")):
            continue
        matches = [c for c in cells[2:] if c]
        names = matches[0::2][:3]
        qs = [float(q) if q not in ("nan", "None") else float("nan") for q in matches[1::2][:3]]
        out.append((cells[0], int(cells[1]), names, qs))
    return out


for p in paths:
    s = json.load(open(os.path.join(p, "summary.json")))
    print(f"== {p}")
    print(f"  epochs trained {s.get('epochs_done')}, best {s.get('best_epoch')} (val loss {s.get('best_val_loss', float('nan')):.1f})")
    m = s["metrics"]
    for k in ("peaks", "nonpeaks"):
        if k in m["counts_metrics"]:
            print(f"  test {k:9s} counts pearson r {m['counts_metrics'][k]['pearsonr']:.3f}  spearman "
                  f"{m['counts_metrics'][k]['spearmanr']:.3f}   profile median JSD {m['profile_metrics'][k]['median_jsd']:.3f}"
                  f"  (norm {m['profile_metrics'][k]['median_norm_jsd']:.3f})")
    b = s.get("bias_model_in_peaks")
    if b:
        print(f"  bias model alone in peaks: counts r {b['counts_metrics']['peaks']['pearsonr']:.3f}, "
              f"profile median JSD {b['profile_metrics']['peaks']['median_jsd']:.3f}")
    print(f"  Tn5 footprint of the bias-free model: {s.get('tn5_max_response')}  "
          f"({s.get('footprint_regions')} test background regions)")
    rows = motifs(os.path.join(p, "evaluation", "modisco_profile", "motifs.html"))
    if rows is None:
        print("  no TF-MoDISco report")
        continue
    total = sum(r[1] for r in rows)
    tn5 = sum(r[1] for r in rows if r[2] and r[2][0].upper().startswith("TN5"))
    print(f"  TF-MoDISco on {s.get('contribution_peaks')} test peaks: {len(rows)} motifs, {total} seqlets, "
          f"{100 * tn5 / max(total, 1):.0f}% in motifs whose best match is Tn5")
    for name, n, names, qs in rows[:top]:
        flag = "TN5!" if names and names[0].upper().startswith("TN5") else ""
        best = ", ".join(f"{a} ({q:.1g})" for a, q in zip(names, qs))
        print(f"    {name:24s} {n:5d}  {best} {flag}")
