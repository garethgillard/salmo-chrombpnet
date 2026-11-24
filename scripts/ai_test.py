"""Step 4, allelic imbalance test of one model's variant scores (AGENTS.md, Evaluation; settings G, 2026-11-24).

Per fish and het site (scripts/04_ai_counts.sbatch), kept when:
  - the two alleles have at least <min reads> reads together in that fish;
  - the site passes the in-silico allele mapping check (scripts/04_ai_mappability.sbatch: both alleles map back
    equally), so mapping does not favour the reference allele there;
  - the genome's base is the VCF's reference allele.
Imbalance: two-sided binomial test of alt reads against 50:50, Benjamini-Hochberg over every fish and site; significant
at q < <fdr>. Observed effect: log2((alt + 0.5) / (ref + 0.5)). Predicted effect: variant-scorer's logFC (log2, alt vs
ref, both strands averaged) of the model.

Reported, for the fold's test chromosomes (held out from the model) and, for reference only, for all chromosomes:
  - reference bias left: the share of reference reads over all tested fish-sites, before and after the mapping check;
  - at significant fish-sites: how often the predicted direction (sign of logFC) matches the observed one, with a
    Wilson 95% interval and a binomial test against 50%; by quartile of |logFC|;
  - Pearson and Spearman correlation of predicted logFC with the observed log ratio, at significant and at all tested
    fish-sites;
  - the same direction agreement per site, pooling the reads of every fish heterozygous there (a site counts once).

Usage, inside the image: python ai_test.py <ai dir> <scores tsv> <fold json> <min reads> <fdr> <out prefix>
Writes <out prefix>.summary.tsv and <out prefix>.sites.tsv.gz (every tested fish-site with its test and score).
"""
import glob
import json
import math
import os
import sys

import numpy as np
import pandas as pd
import scipy.stats

ai_dir, scores_tsv, fold_json, min_reads, fdr, out = sys.argv[1:7]
min_reads, fdr = int(min_reads), float(fdr)
test = {c[3:] if c.startswith("chr") else c for c in json.load(open(fold_json))["test"]}

fish = pd.read_csv(os.path.join(ai_dir, "fish.tsv"), sep="\t", header=None,
                   names=["fish", "sample", "condition", "replicate", "bam"])
counts = []
for f in sorted(glob.glob(os.path.join(ai_dir, "counts", "*.tsv"))):
    d = pd.read_csv(f, sep="\t", dtype={"chrom": str, "ref_base_ok": str})
    d["fish"] = os.path.basename(f)[:-4]
    counts.append(d)
d = pd.concat(counts, ignore_index=True).merge(fish[["fish", "condition"]], on="fish")
d["n"] = d["ref_reads"] + d["alt_reads"]
d = d[(d["n"] >= min_reads) & (d["ref_base_ok"] != "0")].copy()
m = pd.read_csv(os.path.join(ai_dir, "mappability.tsv"), sep="\t", dtype={"chrom": str})
d = d.merge(m[["chrom", "pos", "keep"]], on=["chrom", "pos"], how="left")
d["keep"] = d["keep"].fillna(0).astype(int)
bias_before = d["ref_reads"].sum() / d["n"].sum()
n_before = len(d)
d = d[d["keep"] == 1].copy()
bias_after = d["ref_reads"].sum() / d["n"].sum()

d["p"] = [scipy.stats.binomtest(int(a), int(n), 0.5).pvalue for a, n in zip(d["alt_reads"], d["n"])]
order = np.argsort(d["p"].to_numpy())
p_sorted = d["p"].to_numpy()[order]
q = p_sorted * len(p_sorted) / np.arange(1, len(p_sorted) + 1)
q = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
d["q"] = np.empty(len(d))
d.iloc[order, d.columns.get_loc("q")] = q
d["significant"] = d["q"] < fdr
d["observed"] = np.log2((d["alt_reads"] + 0.5) / (d["ref_reads"] + 0.5))
d["variant_id"] = d["chrom"] + "_" + d["pos"].astype(str) + "_" + d["ref"] + "_" + d["alt"]

s = pd.read_csv(scores_tsv, sep="\t", usecols=["variant_id", "logfc", "abs_logfc", "jsd", "active_allele_quantile"])
d = d.merge(s, on="variant_id", how="left")
d["heldout"] = d["chrom"].isin(test)
d.to_csv(out + ".sites.tsv.gz", sep="\t", index=False, compression="gzip")


def wilson(k, n, z=1.959964):
    if not n:
        return (float("nan"),) * 2
    p, den = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / den, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, mid - half), min(1.0, mid + half)


rows = [("all chromosomes", "fish-sites tested before the mapping check", n_before, "", "", ""),
        ("all chromosomes", "reference read share before the mapping check", round(bias_before, 4), "", "", ""),
        ("all chromosomes", "fish-sites tested (after the check)", len(d), "", "", ""),
        ("all chromosomes", "reference read share after the mapping check", round(bias_after, 4), "", "", ""),
        ("all chromosomes", "sites tested", d[["chrom", "pos"]].drop_duplicates().shape[0], "", "", ""),
        ("all chromosomes", f"significant fish-sites (q < {fdr})", int(d["significant"].sum()), "", "", ""),
        ("all chromosomes", "fish-sites without a score", int(d["logfc"].isna().sum()), "", "", "")]


def agreement(x, label, where):
    x = x[x["logfc"].notna() & (x["logfc"] != 0) & (x["observed"] != 0)]
    k, n = int((np.sign(x["logfc"]) == np.sign(x["observed"])).sum()), len(x)
    lo, hi = wilson(k, n)
    p = scipy.stats.binomtest(k, n, 0.5).pvalue if n else float("nan")
    rows.append((where, label, n, round(k / n, 4) if n else "", f"{lo:.3f}-{hi:.3f}", f"{p:.2g}"))


for where, x in (("held-out chromosomes", d[d["heldout"]]), ("all chromosomes", d)):
    sig = x[x["significant"]]
    agreement(sig, "direction agreement, significant fish-sites", where)
    if len(sig) >= 8:
        bins = pd.qcut(sig["abs_logfc"], 4, labels=["|logFC| Q1 (smallest)", "|logFC| Q2", "|logFC| Q3", "|logFC| Q4 (largest)"])
        for b in bins.cat.categories:
            agreement(sig[bins == b], f"direction agreement, significant fish-sites, {b}", where)
    for label, y in (("significant fish-sites", sig), ("all tested fish-sites", x)):
        y = y[y["logfc"].notna()]
        if len(y) > 2:
            r, pr = scipy.stats.pearsonr(y["logfc"], y["observed"])
            rho, prho = scipy.stats.spearmanr(y["logfc"], y["observed"])
            rows.append((where, f"Pearson r, predicted logFC vs observed log2 ratio, {label}", len(y), round(r, 4), "", f"{pr:.2g}"))
            rows.append((where, f"Spearman rho, {label}", len(y), round(rho, 4), "", f"{prho:.2g}"))
    # per site: reads pooled over the fish heterozygous there, sites significant in at least one fish
    sites = x.groupby(["chrom", "pos", "variant_id"], as_index=False).agg(
        ref_reads=("ref_reads", "sum"), alt_reads=("alt_reads", "sum"), significant=("significant", "any"),
        logfc=("logfc", "first"), fish=("fish", "nunique"))
    sites["observed"] = np.log2((sites["alt_reads"] + 0.5) / (sites["ref_reads"] + 0.5))
    agreement(sites[sites["significant"]], "direction agreement per site (reads pooled over fish), sites significant in a fish", where)

res = pd.DataFrame(rows, columns=["chromosomes", "measure", "n", "value", "95% interval", "p"])
res.to_csv(out + ".summary.tsv", sep="\t", index=False)
with pd.option_context("display.width", 220, "display.max_colwidth", 110, "display.max_rows", 200):
    print(res.to_string(index=False))
