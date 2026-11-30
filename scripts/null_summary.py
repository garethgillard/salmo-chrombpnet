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
With a published score file (salmo-snp's format: chrom pos ref alt score ...), it writes that file again with two
more columns, from the held-out fold as its score is: pvalue (abs_logfc.pval) and jsd_pvalue (jsd.pval), each line
the published one as it is (byte for byte) with the two appended, and checks that its score equals variant-scorer's
held-out |logFC|.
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
    tables = {}
    for name, d in sets:
        ho = heldout(d, fold_of)
        mean = pd.read_table(d / "all.mean.variant_scores.tsv")
        tables[name] = ho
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
    # the published score file with its p-values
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
            raise SystemExit(f"{missing} rows of {published} have no p-value")
        cols = ["pvalue", "jsd_pvalue"]
        added = [f"\t{a:.6g}\t{b:.6g}\n" for a, b in zip(m["abs_logfc.pval"], m["jsd.pval"])]
        dest = null_dir / layer / Path(published).name
        with gzip.open(published, "rt") as f_in, gzip.open(dest, "wt") as f_out:
            head = f_in.readline().rstrip("\n")
            f_out.write(head + "\t" + "\t".join(cols) + "\n")
            n_lines = 0
            for line, extra in zip(f_in, added):
                f_out.write(line.rstrip("\n") + extra)
                n_lines += 1
        if n_lines != len(pub):
            raise SystemExit(f"{published}: {n_lines} lines written, {len(pub)} rows read")
        summary["published"]["with_pvalues"] = {"file": str(dest), "sha256": sha256(dest),
                                                "columns": head.split("\t") + cols}
        Path(str(dest) + ".sha256").write_text(f"{sha256(dest)}  {dest.name}\n")
        print(f"{dest}: {n_lines:,} rows, columns {', '.join(summary['published']['with_pvalues']['columns'])}; "
              f"score against variant-scorer's held-out "
              f"|logFC|: largest difference {diff.max():.3g}")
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
