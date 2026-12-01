#!/usr/bin/env python3
"""Step 11: what one model's five nulls give (salmo-snp docs/CHROMBPNET.md, "Significance: p-values against a
shuffled null", What to make 3 and 5; Hand back). scripts/12_null_summary.sbatch runs it in the ChromBPNet image,
after variant-scorer's variant_summary_across_folds.py has written each set's all.mean.variant_scores.tsv.
For the 100,000 random public SNPs (<null dir>/fold_<k>.variant_scores.tsv, scored with each fold's null) and, when
given, a score layer's SNPs (<null dir>/<layer>/fold_<k>.variant_scores.tsv, scored with -sh against the same nulls):
  heldout.variant_scores.tsv.gz   each SNP's scores and p-values from the fold that held its chromosome out
  shares, in summary.json and summary.md: the share with P < 0.01 and P < 0.05 (|logFC|, JSD and signed logFC), by
                                  the held-out fold and by the mean of five (geometric-mean p-values)
  the null's |logFC| and JSD quantiles beside the random SNPs' held-out ones
  background_mean.npz             the random SNPs' mean-of-five abs_logfc and jsd, sorted float32 (the scorer's
                                  percentiles of the mean of five; scripts/null_bundle.py puts it in scorer/)
With a published score file (salmo-snp's format: chrom pos ref alt score ...), it writes the layer's score file again
from the mean of the five folds (salmo-snp DECISIONS #82, G 2026-11-29; docs/CHROMBPNET.md "Hand back"), with the
published file's SNPs in its order: score = abs_logfc.mean, effect = logfc.mean, percentile = the share of
background_mean.npz's abs_logfc below the score, pvalue = abs_logfc.mean.pval, jsd_pvalue = jsd.mean.pval (the
geometric mean of the folds' p-values). It first checks that the published score equals variant-scorer's held-out
|logFC| (the same SNPs and scoring).
Usage: python null_summary.py <model> <release dir> <null dir> [<layer name> <published score file>]
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCORES = [("abs_logfc", "|logFC|"), ("jsd", "JSD"), ("logfc", "logFC, both tails")]
KEEP = ["chr", "pos", "allele1", "allele2", "variant_id", "fold", "logfc", "abs_logfc", "jsd", "logfc.pval",
        "abs_logfc.pval", "jsd.pval", "active_allele_quantile"]
QUANTILES = [0.5, 0.9, 0.99, 0.999]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def heldout(d, fold_of):
    parts = []
    for k in sorted(set(fold_of.values())):
        t = pd.read_table(d / f"fold_{k}.variant_scores.tsv")
        t = t[t["chr"].str.replace("chr", "", regex=False).map(fold_of) == k].copy()
        t["fold"] = k
        parts.append(t)
    out = pd.concat(parts, ignore_index=True)
    out.sort_values(["fold", "chr", "pos"], inplace=True, kind="stable")
    out[[c for c in KEEP if c in out]].to_csv(d / "heldout.variant_scores.tsv.gz", sep="\t", index=False)
    return out


def shares(ho, mean):
    rows = []
    for score, label in SCORES:
        for what, t, col in (("held-out fold", ho, f"{score}.pval"), ("mean of five", mean, f"{score}.mean.pval")):
            p = t[col].to_numpy()
            rows.append({"score": label, "by": what, "n": int(len(p)), "p_lt_0.01": float(np.mean(p < 0.01)),
                         "p_lt_0.05": float(np.mean(p < 0.05)), "smallest_p": float(p.min())})
    return rows


def main(model, release, null_dir, layer=None, published=None):
    release, null_dir = Path(release), Path(null_dir)
    manifest = json.loads((release / "scorer" / "manifest.json").read_text())
    fold_of = {c: int(k) for k, f in manifest["folds"].items() for c in f["test"]}
    summary = {"model": model, "sets": {}}
    # the nulls
    null_q, n_null = {}, {}
    pooled = {"abs_logfc": [], "jsd": []}
    for k in sorted(set(fold_of.values())):
        s = pd.read_table(null_dir / f"fold_{k}.variant_scores.shuffled.tsv", usecols=["abs_logfc", "jsd"])
        n_null[k] = int(len(s))
        for c in pooled:
            pooled[c].append(s[c].to_numpy())
    for c in pooled:
        null_q[c] = [float(x) for x in np.quantile(np.concatenate(pooled[c]), QUANTILES)]
    summary["null"] = {"n_per_fold": n_null, "quantiles": QUANTILES, **{c: null_q[c] for c in null_q}}
    sets = [("random public SNPs", null_dir)]
    if layer:
        sets.append((f"{layer} SNPs", null_dir / layer))
    tables, means = {}, {}
    for name, d in sets:
        ho = heldout(d, fold_of)
        mean = pd.read_table(d / "all.mean.variant_scores.tsv")
        tables[name], means[name] = ho, mean
        summary["sets"][name] = {"n": int(len(ho)), "shares": shares(ho, mean),
                                 "quantiles_heldout": {c: [float(x) for x in np.quantile(ho[c], QUANTILES)]
                                                       for c in ("abs_logfc", "jsd")}}
        print(f"{name}: {len(ho):,} SNPs held out; {len(mean):,} with the mean of five")
    # the random SNPs' held-out scores against the release's background (the same SNPs, the benchmark's scoring)
    with np.load(release / "scorer" / "background.npz") as z:
        bg = np.sort(z["abs_logfc"].astype(np.float64))
    ho = np.sort(tables["random public SNPs"]["abs_logfc"].to_numpy())
    summary["random_vs_background"] = {"n": int(len(ho)), "n_background": int(len(bg)),
                                       "largest_sorted_difference": float(np.abs(ho - bg).max())
                                       if len(ho) == len(bg) else None}
    # the random SNPs' mean of five, for the scorer's percentiles with --folds all (scorer/background_mean.npz)
    rm = means["random public SNPs"]
    bg_mean = {c: np.sort(rm[f"{c}.mean"].to_numpy().astype(np.float32)) for c in ("abs_logfc", "jsd")}
    np.savez_compressed(null_dir / "background_mean.npz", **bg_mean)
    summary["background_mean"] = {"file": str(null_dir / "background_mean.npz"), "n": int(len(rm)),
                                  "sha256": sha256(null_dir / "background_mean.npz")}
    # the published score file again, from the mean of five, with its p-values
    if published:
        pub = pd.read_table(published, dtype={"chrom": str})
        lt = tables[f"{layer} SNPs"]
        lt = lt.assign(chrom=lt["chr"].str.replace("chr", "", regex=False), ref=lt["allele1"], alt=lt["allele2"])
        m = pub.merge(lt[["chrom", "pos", "ref", "alt", "abs_logfc", "logfc", "abs_logfc.pval", "jsd.pval"]],
                      on=["chrom", "pos", "ref", "alt"], how="left", validate="one_to_one")
        missing = int(m["abs_logfc.pval"].isna().sum())
        diff = np.abs(m["score"] - m["abs_logfc"])
        big = m["abs_logfc"] >= 1e-3  # the relative difference, where rounding the published score cannot dominate it
        summary["published"] = {
            "file": str(published), "sha256": sha256(published), "rows": int(len(pub)), "without_pvalue": missing,
            "largest_score_difference": float(diff.max()),
            "largest_relative_score_difference_at_abs_logfc_0.001_or_more":
                float((diff[big] / m.loc[big, "abs_logfc"]).max())}
        if "effect" in m:
            other = np.sign(m["effect"]) != np.sign(m["logfc"])
            summary["published"]["effect_sign_differs"] = {
                "rows": int(other.sum()),
                "largest_abs_logfc": float(m.loc[other, "abs_logfc"].max()) if other.any() else None}
        if missing:
            raise SystemExit(f"{missing} rows of {published} have no held-out score")
        lm = means[f"{layer} SNPs"]
        lm = lm.assign(chrom=lm["chr"].str.replace("chr", "", regex=False), ref=lm["allele1"], alt=lm["allele2"])
        mm = pub[["chrom", "pos", "ref", "alt"]].merge(
            lm[["chrom", "pos", "ref", "alt", "abs_logfc.mean", "logfc.mean", "abs_logfc.mean.pval", "jsd.mean.pval"]],
            on=["chrom", "pos", "ref", "alt"], how="left", validate="one_to_one")
        if mm["abs_logfc.mean"].isna().any():
            raise SystemExit(f"{int(mm['abs_logfc.mean'].isna().sum())} rows of {published} have no mean of five")
        ref = bg_mean["abs_logfc"].astype(np.float64)  # as the scorer reads background_mean.npz
        score = mm["abs_logfc.mean"].to_numpy()
        pct = np.searchsorted(ref, score, side="left") / len(ref)
        cols = ["chrom", "pos", "ref", "alt", "score", "effect", "percentile", "pvalue", "jsd_pvalue"]
        dest = null_dir / layer / Path(published).name
        with gzip.open(published, "rt") as f_in, gzip.open(dest, "wt") as f_out:
            f_in.readline()
            f_out.write("\t".join(cols) + "\n")
            n_lines = 0
            for line, a, e, q, p1, p2 in zip(f_in, score, mm["logfc.mean"], pct, mm["abs_logfc.mean.pval"],
                                             mm["jsd.mean.pval"]):
                key = "\t".join(line.split("\t")[:4])  # chrom pos ref alt, as published
                f_out.write(f"{key}\t{a:.6g}\t{e:.6g}\t{q:.6g}\t{p1:.6g}\t{p2:.6g}\n")
                n_lines += 1
        if n_lines != len(pub):
            raise SystemExit(f"{published}: {n_lines} lines written, {len(pub)} rows read")
        r = float(np.corrcoef(score, m["abs_logfc"])[0, 1])
        summary["published"]["mean_of_five"] = {
            "file": str(dest), "sha256": sha256(dest), "columns": cols, "rows": n_lines,
            "pearson_r_with_heldout_abs_logfc": r,
            "p_lt_0.01": float(np.mean(mm["abs_logfc.mean.pval"] < 0.01)),
            "p_lt_0.05": float(np.mean(mm["abs_logfc.mean.pval"] < 0.05)),
            "jsd_p_lt_0.01": float(np.mean(mm["jsd.mean.pval"] < 0.01))}
        Path(str(dest) + ".sha256").write_text(f"{sha256(dest)}  {dest.name}\n")
        print(f"{dest}: {n_lines:,} rows from the mean of five, columns {', '.join(cols)}; the published score "
              f"against variant-scorer's held-out |logFC|: largest difference {diff.max():.3g}; mean-of-five |logFC| "
              f"against held-out: r {r:.3f}")
    (null_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    # summary.md, for the report
    lines = [f"### {model}", "", "| SNPs | Score | By | n | P < 0.01 | P < 0.05 | Smallest p |", "|---|---|---|---|---|---|---|"]
    for name, s in summary["sets"].items():
        for r in s["shares"]:
            label = r["score"].replace("|", "\\|")  # a markdown table cell
            lines.append(f"| {name} | {label} | {r['by']} | {r['n']:,} | {100 * r['p_lt_0.01']:.2f}% | "
                         f"{100 * r['p_lt_0.05']:.2f}% | {r['smallest_p']:.2g} |")
    lines += ["", "| Quantile | Null \\|logFC\\| | Random SNPs \\|logFC\\| | Null JSD | Random SNPs JSD |",
              "|---|---|---|---|---|"]
    rq = summary["sets"]["random public SNPs"]["quantiles_heldout"]
    for i, q in enumerate(QUANTILES):
        lines.append(f"| {q:g} | {null_q['abs_logfc'][i]:.4f} | {rq['abs_logfc'][i]:.4f} | {null_q['jsd'][i]:.4f} | "
                     f"{rq['jsd'][i]:.4f} |")
    (null_dir / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    if len(sys.argv) not in (4, 6):
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
