"""Benchmark: the LD-expanded Synchrosmolt gill eQTL test (AGENTS.md, Evaluation, item 5b).

Compares each likely block (a gene's fine-mapped likely SNP with its parent LD partners) against its size-matched
control blocks of the same gene (scripts/eqtl_ld_sets.py), with one model's held-out scores of every member SNP
(scripts/predict.sh, the scorer's scores.tsv). Each block gets one value per statistic:
  - the fine-mapped SNP alone (|logFC|; the largest when a likely block has several): the current test on these genes;
  - the block's largest |logFC|; the largest among its SNPs inside the model's training peaks (0 if none); the largest
    |logFC| x JSD x active-allele quantile;
  - size-adjusted: 1 - q^n, where q is the percentile of the block's largest |logFC| among 100,000 random public SNPs
    and n its SNPs (the chance that n random SNPs beat it; smaller is stronger), compared as -(1 - q^n);
  - openness without alleles: whether the block has a SNP in a training peak;
  - a strong effect in a peak: whether a SNP in a training peak has |logFC| in the random SNPs' top 1%.
For each statistic: AUC, likely block against each of its controls (1 when larger, 0.5 when tied), averaged over a
likely block's controls and then over likely blocks; 95% intervals from 1,000 resamples of genes. Also the share of
likely and of control blocks with a SNP in a peak, and with a strong effect in a peak.

Usage (the image's Python): python eqtl_ld_test.py <sets dir> <scores.tsv> <model> <out dir>
Output: <out dir>/eqtl_ld.tsv (the table), blocks_scored.tsv (each block's values), printed summary.
"""
import os
import sys

import numpy as np
import pandas as pd

sets, scores_path, model, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
rng = np.random.default_rng(1)
N_BOOT = 1000

blocks = pd.read_csv(os.path.join(sets, "blocks.tsv"), sep="\t")
members = pd.read_csv(os.path.join(sets, "members.tsv"), sep="\t", dtype={"chrom": str})
sc = pd.read_csv(scores_path, sep="\t", dtype={"chrom": str, "id": str}, low_memory=False)
sc = sc[(sc["model"] == model) & (sc["scored"].astype(str).str.lower() == "true")]
sc["in_peak"] = sc["in_peak"].astype(str).str.lower() == "true"
ips = "abs_logfc_x_jsd_x_active_allele_quantile"
sc = sc.rename(columns={"id": "variant_id"})[["variant_id", "abs_logfc", ips, "abs_logfc_percentile", "in_peak"]]
members["in_panel"] = members["in_panel"].astype(str).str.lower() == "true"
m = members.merge(sc, on="variant_id", how="inner")
m["snp"] = "ssa" + m["chrom"].str.zfill(2) + "_" + m["pos"].astype(str)
print(f"{model}: {len(sc)} scored SNPs; block members scored {len(m)} of {len(members)}")

fm_snps = {b: set(s.split(",")) for b, s in zip(blocks["block"], blocks["finemapped_snps"])}
m["finemapped"] = [s in fm_snps.get(b, ()) for b, s in zip(m["block"], m["snp"])]
m["strong_in_peak"] = m["in_peak"] & (m["abs_logfc_percentile"] >= 0.99)
m["abs_logfc_in_peak"] = np.where(m["in_peak"], m["abs_logfc"], 0.0)

g = m.groupby("block")
per = pd.DataFrame({
    "scored_snps": g.size(),
    "snp_only_abs_logfc": m[m["finemapped"]].groupby("block")["abs_logfc"].max(),
    "max_abs_logfc": g["abs_logfc"].max(),
    "max_abs_logfc_in_peak": g["abs_logfc_in_peak"].max(),
    "max_ips": g[ips].max(),
    "top_percentile": g["abs_logfc_percentile"].max(),
    "snps_in_peak": g["in_peak"].sum(),
    "strong_in_peak": g["strong_in_peak"].any().astype(int),
})
per["has_snp_in_peak"] = (per["snps_in_peak"] > 0).astype(int)
per["size_adjusted"] = -(1 - per["top_percentile"].clip(upper=1 - 1e-9) ** per["scored_snps"])
per = blocks.set_index("block").join(per, how="inner").reset_index()
per = per[per["snp_only_abs_logfc"].notna()]   # the block's fine-mapped SNP must be scored itself
lk = per[per["role"] == "likely"].set_index("block")
ct = per[(per["role"] == "control") & per["matched_to"].isin(lk.index)]
lk = lk[lk.index.isin(ct["matched_to"])]
print(f"likely blocks with scored controls: {len(lk)} in {lk['gene'].nunique()} genes; control blocks {len(ct)}")

stats = [
    ("the fine-mapped SNP alone: |logFC| (the current test, on these genes)", "snp_only_abs_logfc"),
    ("block: largest |logFC|", "max_abs_logfc"),
    ("block: largest |logFC| among its SNPs in the model's training peaks (0 if none)", "max_abs_logfc_in_peak"),
    ("block: largest |logFC| x JSD x active-allele quantile", "max_ips"),
    ("block: largest |logFC|, size-adjusted (-(1 - q^n))", "size_adjusted"),
    ("block: has a SNP in a training peak (openness, no allele)", "has_snp_in_peak"),
    ("block: has a SNP in a training peak with |logFC| in the random SNPs' top 1%", "strong_in_peak"),
]
genes = lk["gene"].unique()
ct_by = {b: grp for b, grp in ct.groupby("matched_to")}
lk_by_gene = {gn: grp for gn, grp in lk.groupby("gene")}


def block_auc(col, lbs):
    vals = []
    for b, row in lbs.iterrows():
        c = ct_by[b][col].to_numpy(float)
        x = float(row[col])
        vals.append(np.mean((x > c) + 0.5 * (x == c)))
    return vals


rows = []
for label, col in stats:
    per_gene = {gn: block_auc(col, grp) for gn, grp in lk_by_gene.items()}
    allv = np.concatenate([per_gene[gn] for gn in genes])
    boots = []
    for _ in range(N_BOOT):
        pick = rng.choice(genes, len(genes))
        boots.append(np.concatenate([per_gene[gn] for gn in pick]).mean())
    lo, hi = np.percentile(boots, [2.5, 97.5])
    rows.append(("AUC, likely block against its size-matched controls", label, len(lk), len(ct), allv.mean(), lo, hi))

for label, col in (("share of blocks with a SNP in a training peak", "has_snp_in_peak"),
                   ("share of blocks with a strong effect in a peak (|logFC| in the random SNPs' top 1%)", "strong_in_peak")):
    for role, d in (("likely blocks", lk.reset_index()), ("control blocks", ct)):
        by = {gn: grp[col].to_numpy(float) for gn, grp in d.groupby("gene")}
        allv = np.concatenate([by[gn] for gn in genes if gn in by])
        boots = [np.concatenate([by[gn] for gn in rng.choice(genes, len(genes)) if gn in by]).mean() for _ in range(N_BOOT)]
        lo, hi = np.percentile(boots, [2.5, 97.5])
        rows.append((label, role, len(d), None, allv.mean(), lo, hi))

top = m.loc[m.groupby("block")["abs_logfc"].idxmax()].set_index("block")
lk_top = top.loc[lk.index]
rows.append(("likely blocks: the SNP with the largest |logFC| is in the offspring panel (was tested in the eQTL analysis)",
             "share", len(lk_top), None, lk_top["in_panel"].astype(bool).mean(), None, None))
rows.append(("likely blocks: SNPs, median", "count", len(lk), None, float(lk["scored_snps"].median()), None, None))
rows.append(("control blocks: SNPs, median", "count", len(ct), None, float(ct["scored_snps"].median()), None, None))

res = pd.DataFrame(rows, columns=["measure", "statistic", "n_likely_or_blocks", "n_controls", "value", "low", "high"])
res.insert(0, "model", model)
res.to_csv(os.path.join(out, "eqtl_ld.tsv"), sep="\t", index=False, float_format="%.4g")
per.to_csv(os.path.join(out, "blocks_scored.tsv"), sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 250, "display.max_colwidth", 95):
    print(res.to_string(index=False))
