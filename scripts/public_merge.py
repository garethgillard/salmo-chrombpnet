#!/usr/bin/env python3
"""Public SNP effects for salmo-snp (step 13): one model's scored chunks as salmo-snp's files.
scripts/18_public_merge.sbatch runs it in the ChromBPNet image, after variant-scorer's
variant_summary_across_folds.py has written each chunk's all.mean.variant_scores.tsv (the mean of five, with
geometric-mean p-values).
Input: <model dir>/chunk_<c>/fold_<k>.variant_scores.tsv (k = 0-4, scored against fold k's null) and
all.mean.variant_scores.tsv; the release's scorer/manifest.json (each fold's test chromosomes); the null's
background_mean.npz (the 100,000 random public SNPs' mean of five); lists/snps.tsv.gz (the peak bit masks).
Output in <out dir>:
  chrombpnet_<key>.tsv.gz        chrom pos ref alt score effect percentile pvalue jsd_pvalue from the mean of five, as
                                 null_summary.py writes the gill layer's file (salmo-snp DECISIONS #82): score
                                 abs_logfc.mean, effect logfc.mean, percentile the share of the random SNPs' mean-of-five
                                 |logFC| below the score, pvalue abs_logfc.mean.pval, jsd_pvalue jsd.mean.pval; genome order
  chrombpnet_<key>.full.tsv.gz   the same SNPs with every fold's logfc, abs_logfc, jsd, active_allele_quantile and
                                 p-values (fold<k>_*), the mean of five's (mean_*), the held-out fold's (heldout_*, and
                                 heldout_fold), in_peak and near_summit (this model's narrowPeak interval; within the summit
                                 flank): the sbatch turns it into chrombpnet_<key>.parquet (float32) with DuckDB, by
                                 chrombpnet_<key>.parquet.sql, since the image has no pyarrow
  chrombpnet_<key>.summary.json  the SNPs listed and scored, the shares with P < 0.01 and P < 0.05
Usage: python public_merge.py <model> <key> <model index in models.tsv> <release dir> <null dir> <model dir>
       <lists dir, or - (the chunk lists, lists/inpeak.chunk_<c>.tsv, to count the SNPs listed)> <snps.tsv.gz> <out dir>
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FOLD_COLS = {"logfc": "logfc", "abs_logfc": "abs_logfc", "jsd": "jsd",
             "active_allele_quantile": "active_allele_quantile", "logfc.pval": "logfc_pval",
             "abs_logfc.pval": "abs_logfc_pval", "jsd.pval": "jsd_pval"}
MEAN_COLS = {"logfc.mean": "logfc", "abs_logfc.mean": "abs_logfc", "jsd.mean": "jsd",
             "active_allele_quantile.mean": "active_allele_quantile", "logfc.mean.pval": "logfc_pval",
             "abs_logfc.mean.pval": "abs_logfc_pval", "jsd.mean.pval": "jsd_pval"}
ID = ["chr", "pos", "allele1", "allele2", "variant_id"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def chunk_table(d, fold_of):
    mean = pd.read_table(d / "all.mean.variant_scores.tsv", usecols=ID + list(MEAN_COLS),
                         dtype={"chr": str, "variant_id": str})
    t = mean.rename(columns={c: f"mean_{n}" for c, n in MEAN_COLS.items()})
    for k in range(5):
        f = pd.read_table(d / f"fold_{k}.variant_scores.tsv", usecols=["variant_id"] + list(FOLD_COLS),
                          dtype={"variant_id": str})
        f = f.rename(columns={c: f"fold{k}_{n}" for c, n in FOLD_COLS.items()})
        t = t.merge(f, on="variant_id", how="left", validate="one_to_one")
    t["chrom"] = t["chr"].str.replace("chr", "", regex=False)
    t["heldout_fold"] = t["chrom"].map(fold_of).astype("int8")
    for n in FOLD_COLS.values():
        stack = np.stack([t[f"fold{k}_{n}"].to_numpy() for k in range(5)], axis=1)
        t[f"heldout_{n}"] = stack[np.arange(len(t)), t["heldout_fold"].to_numpy()]
    return t


def main(model, key, index, release, null_dir, model_dir, lists, snps, out):
    release, null_dir, model_dir, out = Path(release), Path(null_dir), Path(model_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((release / "scorer" / "manifest.json").read_text())
    fold_of = {c: int(k) for k, f in manifest["folds"].items() for c in f["test"]}
    chunks = sorted((p for p in model_dir.glob("chunk_*") if p.is_dir()), key=lambda p: int(p.name.split("_")[1]))
    if not chunks:
        raise SystemExit(f"no chunk_<c> folders in {model_dir}")
    listed = 0
    parts = []
    for d in chunks:
        lst = Path(lists) / f"inpeak.{d.name}.tsv" if lists != "-" else None
        n_list = sum(1 for _ in open(lst)) if lst else None
        t = chunk_table(d, fold_of)
        missing = int(t.filter(like="fold").isna().any(axis=1).sum())
        if missing:
            raise SystemExit(f"{d}: {missing} SNPs lack a fold's score")
        listed += n_list or 0
        parts.append(t)
        print(f"{d.name}: {len(t):,} SNPs with all five folds" + (f" of {n_list:,} listed" if n_list else ""))
    t = pd.concat(parts, ignore_index=True)
    if t["variant_id"].duplicated().any():
        raise SystemExit(f"{int(t['variant_id'].duplicated().sum())} SNPs in more than one chunk")
    # this model's peaks (bit <index> of snps.tsv.gz's masks)
    masks = pd.read_table(snps, dtype={"chrom": str}, usecols=["chrom", "pos", "ref", "alt", "peak_models",
                                                                "summit_models"])
    masks["variant_id"] = masks["chrom"] + "_" + masks["pos"].astype(str) + "_" + masks["ref"] + "_" + masks["alt"]
    bit = np.int64(1) << np.int64(index)
    masks["in_peak"] = (masks["peak_models"].to_numpy(np.int64) & bit) > 0
    masks["near_summit"] = (masks["summit_models"].to_numpy(np.int64) & bit) > 0
    t = t.merge(masks[["variant_id", "in_peak", "near_summit"]], on="variant_id", how="left", validate="one_to_one")
    if t["in_peak"].isna().any():
        raise SystemExit(f"{int(t['in_peak'].isna().sum())} scored SNPs are not in {snps}")
    t["ref"], t["alt"] = t["allele1"], t["allele2"]
    t["chrom_n"] = t["chrom"].astype(int)
    t = t.sort_values(["chrom_n", "pos", "ref", "alt"], kind="stable").reset_index(drop=True)
    # percentile of the mean of five, as the scorer reads background_mean.npz
    with np.load(null_dir / "background_mean.npz") as z:
        ref = z["abs_logfc"].astype(np.float64)
    score = t["mean_abs_logfc"].to_numpy()
    pct = np.searchsorted(ref, score, side="left") / len(ref)
    # salmo-snp's score file
    cols = ["chrom", "pos", "ref", "alt", "score", "effect", "percentile", "pvalue", "jsd_pvalue"]
    dest = out / f"chrombpnet_{key}.tsv.gz"
    part = dest.with_name(dest.name + ".part")
    with gzip.open(part, "wt", compresslevel=6) as f:
        f.write("\t".join(cols) + "\n")
        for c, p, r, a, s, e, q, p1, p2 in zip(t["chrom"], t["pos"], t["ref"], t["alt"], score, t["mean_logfc"],
                                                pct, t["mean_abs_logfc_pval"], t["mean_jsd_pval"]):
            f.write(f"{c}\t{p}\t{r}\t{a}\t{s:.6g}\t{e:.6g}\t{q:.6g}\t{p1:.6g}\t{p2:.6g}\n")
    part.rename(dest)
    # the full table, for Parquet
    floats = ([f"fold{k}_{n}" for k in range(5) for n in FOLD_COLS.values()] +
              [f"mean_{n}" for n in MEAN_COLS.values()] + [f"heldout_{n}" for n in FOLD_COLS.values()])
    full = t[["chrom", "pos", "ref", "alt"]].copy()
    full["percentile"] = pct
    full = pd.concat([full, t[floats + ["heldout_fold"]]], axis=1)
    full["in_peak"] = t["in_peak"].astype(bool)
    full["near_summit"] = t["near_summit"].astype(bool)
    fpath = out / f"chrombpnet_{key}.full.tsv.gz"
    full.to_csv(fpath, sep="\t", index=False, float_format="%.8g", compression={"method": "gzip", "compresslevel": 1})
    sel = (["chrom", "CAST(pos AS INTEGER) AS pos", "ref", "alt", "CAST(percentile AS FLOAT) AS percentile"] +
           [f"CAST({c} AS FLOAT) AS {c}" for c in floats] +
           ["CAST(heldout_fold AS TINYINT) AS heldout_fold", "CAST(in_peak AS BOOLEAN) AS in_peak",
            "CAST(near_summit AS BOOLEAN) AS near_summit"])
    pq = out / f"chrombpnet_{key}.parquet"
    (out / f"chrombpnet_{key}.parquet.sql").write_text(
        f"COPY (SELECT {', '.join(sel)} FROM read_csv('{fpath}', delim = '\\t', header = true, "
        f"types = {{'chrom': 'VARCHAR', 'ref': 'VARCHAR', 'alt': 'VARCHAR'}})) "
        f"TO '{pq}.part' (FORMAT PARQUET, COMPRESSION ZSTD);\n")
    # summary
    summary = {"model": model, "key": key, "snps_listed": listed or None, "snps_scored": int(len(t)),
               "chunks": len(chunks), "in_peak": int(t["in_peak"].sum()), "near_summit": int(t["near_summit"].sum()),
               "tsv": {"file": dest.name, "sha256": sha256(dest), "columns": cols}, "shares": []}
    for by, prefix in (("mean of five", "mean_"), ("held-out fold", "heldout_")):
        for what, rows in (("all", np.ones(len(t), bool)), ("in this model's peaks", t["in_peak"].to_numpy(bool))):
            for s in ("abs_logfc", "jsd"):
                p = t.loc[rows, f"{prefix}{s}_pval"].to_numpy()
                summary["shares"].append({"by": by, "snps": what, "score": s, "n": int(len(p)),
                                          "p_lt_0.01": float(np.mean(p < 0.01)), "p_lt_0.05": float(np.mean(p < 0.05))})
    (out / f"chrombpnet_{key}.summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"{dest}: {len(t):,} SNPs ({summary['in_peak']:,} in {model}'s peaks)")
    for s in summary["shares"]:
        print(f"  {s['by']}, {s['snps']}, {s['score']}: P < 0.01 {100 * s['p_lt_0.01']:.2f}%, "
              f"P < 0.05 {100 * s['p_lt_0.05']:.2f}% of {s['n']:,}")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 10:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2], int(sys.argv[3]), *sys.argv[4:]))
