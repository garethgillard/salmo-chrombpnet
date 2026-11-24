"""Benchmark: the SNPs that every fold of a model scores, to measure how well the five folds agree (AGENTS.md,
Evaluation, "Benchmark and QC plan", item 4).

Agreement matters most where effects are real, so the set is SNPs with evidence of an effect:
  - allelic-imbalance sites with a two-sided binomial p < <p max> in at least one fish (any tissue; the same read
    filters as the test: at least <min reads> reads, the genome's base is the VCF's ref, passing the mapping check);
  - every caQTL lead of the benchmark (all tissues);
  - every likely-causal Synchrosmolt eQTL SNP (finemap_sets.tsv, role "likely").
Output: <out list> in variant-scorer's format (chr prefix, no header), and a count per source on stdout.

Usage (ChromBPNet image): python bench_agreement_list.py <ai dir> <benchmark dir> <out list> <min reads> <p max>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import scipy.stats

ai_dir, bench, out, min_reads, p_max = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5])
ids = {}
n_ai = 0
for tissue_dir in sorted(glob.glob(os.path.join(ai_dir, "*"))):
    m_path = os.path.join(tissue_dir, "mappability.tsv")
    if not os.path.isfile(m_path):
        continue
    keep = pd.read_csv(m_path, sep="\t", dtype={"chrom": str})
    keep = keep[keep["keep"] == 1][["chrom", "pos"]]
    for f in glob.glob(os.path.join(tissue_dir, "counts", "*.tsv")):
        d = pd.read_csv(f, sep="\t", dtype={"chrom": str, "ref_base_ok": str})
        d["n"] = d["ref_reads"] + d["alt_reads"]
        d = d[(d["n"] >= min_reads) & (d["ref_base_ok"] != "0")].merge(keep, on=["chrom", "pos"])
        k, n = d["alt_reads"].to_numpy(), d["n"].to_numpy()
        p = np.minimum(1.0, 2 * np.minimum(scipy.stats.binom.cdf(k, n, 0.5), scipy.stats.binom.sf(k - 1, n, 0.5)))
        for c, pos, r, a in d.loc[p < p_max, ["chrom", "pos", "ref", "alt"]].itertuples(index=False):
            ids[f"{c}_{pos}_{r}_{a}"] = (c, pos, r, a)
    n_ai = len(ids)
print(f"allelic-imbalance sites with p < {p_max} in a fish: {n_ai}")
for f in glob.glob(os.path.join(bench, "caqtl", "caqtl_*_all.tsv.gz")):   # TSV copies: the image reads no parquet
    t = pd.read_csv(f, sep="\t", usecols=["set_role", "chrom", "pos", "ref", "alt"], dtype={"chrom": str})
    for c, pos, r, a in t.loc[t["set_role"] == "positive", ["chrom", "pos", "ref", "alt"]].itertuples(index=False):
        ids[f"{c}_{pos}_{r}_{a}"] = (str(c), pos, r, a)
print(f"  plus caQTL leads: {len(ids)}")
e = pd.read_csv(os.path.join(bench, "eqtl_synchrosmolt", "finemap_sets.tsv"), sep="\t", dtype={"chrom": str})
for c, pos, r, a in e.loc[e["role"] == "likely", ["chrom", "pos", "ref", "alt"]].itertuples(index=False):
    ids[f"{c}_{pos}_{r}_{a}"] = (c, pos, r, a)
print(f"  plus likely-causal eQTL SNPs: {len(ids)}")
rows = sorted(ids.items(), key=lambda kv: (int(kv[1][0]), int(kv[1][1])))
with open(out, "w") as fh:
    for vid, (c, pos, r, a) in rows:
        fh.write(f"chr{c}\t{pos}\t{r}\t{a}\t{vid}\n")
print(f"wrote {len(rows)} SNPs to {out}")
