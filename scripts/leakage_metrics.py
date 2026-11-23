"""Ss4R leakage check for one model and fold (AGENTS.md, plan step 2, "Folds"): ChromBPNet's test metrics split by
the Ss4R class of each test region, from <results>/folds/fold_<k>.test_classes.bed (scripts/02_folds.sbatch):

  lore_partner_train  in a LORe region whose homeologous partner is on a training chromosome (leakage possible)
  aore_partner_train  in another (AORe) homeologous block whose partner is on a training chromosome
  partner_not_train   in a homeologous block whose partner is not in training
  no_block            in no homeologous block

Reads the predictions of the model's QC (qc/evaluation/chrombpnet_predictions.h5, ChromBPNet's predict) and the
observed counts from the condition's bigwig, the way ChromBPNet reads them: the output window (1,000 bp) around each
region's summit, log(1 + total) for counts. The metrics are ChromBPNet's: counts Pearson and Spearman r, MSE of log
counts, median profile JSD (its metrics.profile_metrics). The "all" rows must equal ChromBPNet's own metrics.

Leakage shows as a better score in lore_partner_train than in the regions without a partner in training
(partner_not_train and no_block together, "no_partner_train"). For each class, the difference in counts Pearson r
from that reference has a bootstrap 95% interval (1,000 resamples of regions, seed 1234). Pearson r also depends on
the spread of observed counts in a class, so their mean and SD are reported too; MSE and JSD do not depend on it.

Usage, inside the image: python leakage_metrics.py <predictions.h5> <bigwig> <test classes bed> <out tsv>
"""
import sys

import h5py
import numpy as np
import pandas as pd
import pyBigWig
import scipy.stats

from chrombpnet.training import metrics

pred_h5, bigwig, classes_bed, out = sys.argv[1:5]

with h5py.File(pred_h5, "r") as h:
    chrom = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in h["coords/coords_chrom"][:]])
    center = h["coords/coords_center"][:].astype(np.int64)
    is_peak = h["coords/coords_peak"][:].astype(int) == 1
    pred_lc = h["predictions/logcounts"][:]
    probs = h["predictions/profs"][:]
n, w = probs.shape
print(f"{n} regions ({is_peak.sum()} peaks), output width {w}")

bw = pyBigWig.open(bigwig)
true = np.zeros((n, w), dtype=np.float32)
for i in range(n):
    true[i] = np.nan_to_num(bw.values(chrom[i], int(center[i] - w // 2), int(center[i] + w // 2)))
true_lc = np.log(1 + true.sum(axis=1))

# Ss4R class of each region's summit. Homeologous blocks can overlap (a region with partners on two chromosomes),
# so a summit in several classes takes the one most exposed to leakage: lore_partner_train, then
# aore_partner_train, then partner_not_train, then no_block.
cls = np.full(n, "unassigned", dtype=object)
bed = pd.read_csv(classes_bed, sep="\t", header=None, names=["chrom", "start", "end", "cls"])
for name in ("no_block", "partner_not_train", "aore_partner_train", "lore_partner_train"):
    for c, b in bed[bed["cls"] == name].groupby("chrom"):
        idx = np.where(chrom == c)[0]
        if len(idx) == 0:
            continue
        merged = []
        for s, e in sorted(zip(b["start"], b["end"])):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        starts, ends = np.array(merged).T
        j = np.searchsorted(starts, center[idx], side="right") - 1
        ok = (j >= 0) & (center[idx] < ends[np.clip(j, 0, None)])
        cls[idx[ok]] = name

_, _, jsd, jsd_norm, *_ = metrics.profile_metrics(true, probs)
jsd, jsd_norm = np.asarray(jsd), np.asarray(jsd_norm)

rng = np.random.default_rng(1234)


def pearson(sel):
    return scipy.stats.pearsonr(true_lc[sel], pred_lc[sel])[0]


def boot_diff(a, b, k=1000):
    a, b = np.where(a)[0], np.where(b)[0]
    d = []
    for _ in range(k):
        x, y = rng.choice(a, len(a)), rng.choice(b, len(b))
        d.append(scipy.stats.pearsonr(true_lc[x], pred_lc[x])[0] - scipy.stats.pearsonr(true_lc[y], pred_lc[y])[0])
    return np.percentile(d, [2.5, 97.5])


rows = []
for region_set, base in (("peaks", is_peak), ("nonpeaks", ~is_peak)):
    ref = base & np.isin(cls, ["partner_not_train", "no_block"])
    groups = [("all", base), ("lore_partner_train", base & (cls == "lore_partner_train")),
              ("aore_partner_train", base & (cls == "aore_partner_train")),
              ("partner_not_train", base & (cls == "partner_not_train")), ("no_block", base & (cls == "no_block")),
              ("no_partner_train", ref), ("unassigned", base & (cls == "unassigned"))]
    for name, sel in groups:
        if sel.sum() < 10:
            continue
        r = {"set": region_set, "class": name, "n": int(sel.sum()),
             "obs_logcounts_mean": true_lc[sel].mean(), "obs_logcounts_sd": true_lc[sel].std(),
             "counts_pearson_r": pearson(sel),
             "counts_spearman_r": scipy.stats.spearmanr(true_lc[sel], pred_lc[sel])[0],
             "counts_mse": float(np.mean((true_lc[sel] - pred_lc[sel]) ** 2)),
             "profile_median_jsd": float(np.nanmedian(jsd[sel])),
             "profile_median_norm_jsd": float(np.nanmedian(jsd_norm[sel]))}
        if name in ("lore_partner_train", "aore_partner_train", "partner_not_train", "no_block"):
            r["r_minus_no_partner_train"] = r["counts_pearson_r"] - pearson(ref)
            r["ci_low"], r["ci_high"] = boot_diff(sel, ref)
        rows.append(r)
res = pd.DataFrame(rows)
res.to_csv(out, sep="\t", index=False, float_format="%.4f")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(res.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
