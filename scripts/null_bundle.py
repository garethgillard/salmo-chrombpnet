#!/usr/bin/env python3
"""Step 11: the scorer's p-value files of one model (G, 2026-11-29; salmo-snp docs/CHROMBPNET.md, "Significance:
p-values against a shuffled null", What to make 4). scripts/13_null_scorer.sbatch runs it in the ChromBPNet image.
Writes <out dir>/, the files that a release's scorer/ gains or that change in it:
  null.npz               per fold, variant-scorer's null scores (fold_<k>.variant_scores.shuffled.tsv: 1,000,000
                         dinucleotide-shuffled variants): sorted float32 arrays fold_<k>_logfc, fold_<k>_abs_logfc and
                         fold_<k>_jsd
  background_mean.npz    the random public SNPs' mean-of-five abs_logfc and jsd (<null dir>/background_mean.npz, from
                         scripts/null_summary.py): the percentiles of --folds all (salmo-snp DECISIONS #82)
  manifest.json          the release's, with a null block (the file, its arrays, n, the base set, total_shuf,
                         random_seed, variant-scorer's commit, the p-value rule) and the test SNPs' p-value check
  test_variants.tsv      the release's test SNPs with variant-scorer's p-values of them against the same null
                         (logfc_pval, abs_logfc_pval, jsd_pval: its logfc.pval, abs_logfc.pval, jsd.pval)
  chrombpnet_predict.py  the scorer that computes the same p-values, the version that passed the check below
Then it stages the release with these files and runs the scorer's --self-test with onnxruntime and with Keras: it
fails unless the scores still equal variant-scorer's and every p-value is in the range the null gives.
Usage: python null_bundle.py <model> <release dir> <null dir> <test scores dir> <out dir> <stage dir> <base list>
       <genome FASTA (chr1-29)> <provenance JSON>
"""
import csv
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chrombpnet_predict as cp  # noqa: E402

PVALUE_SCORE_TOLERANCE = 1e-4  # the self-test's p-value check: the null's range for a score moved by this much
PCOLS = {"logfc_pval": "logfc.pval", "abs_logfc_pval": "abs_logfc.pval", "jsd_pval": "jsd.pval"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_columns(path, columns):
    with open(path, newline="") as f:
        r = csv.reader(f, delimiter="\t")
        head = next(r)
        idx = [head.index(c) for c in columns]
        out = [[] for _ in columns]
        for row in r:
            for o, i in zip(out, idx):
                o.append(row[i])
    return dict(zip(columns, out))


def main(model, release, null_dir, test_dir, out, stage, base, fasta, provenance):
    release, null_dir, test_dir, out, stage = map(Path, (release, null_dir, test_dir, out, stage))
    manifest = json.loads((release / "scorer" / "manifest.json").read_text())
    folds = sorted(int(k) for k in manifest["folds"])
    out.mkdir(parents=True, exist_ok=True)
    # 1. the null of each fold, as variant-scorer scored it
    arrays, n = {}, {}
    for k in folds:
        t0 = time.time()
        shuf = null_dir / f"fold_{k}.variant_scores.shuffled.tsv"
        cols = read_columns(shuf, ["logfc", "abs_logfc", "jsd"])
        for c, v in cols.items():
            arrays[f"fold_{k}_{c}"] = np.sort(np.array(v, dtype=np.float64)).astype(np.float32)
        n[f"fold_{k}"] = len(cols["logfc"])
        print(f"fold {k}: {n[f'fold_{k}']:,} null variants from {shuf} ({time.time() - t0:.0f} s); |logFC| median "
              f"{np.median(arrays[f'fold_{k}_abs_logfc']):.4g}, 99th percentile "
              f"{np.quantile(arrays[f'fold_{k}_abs_logfc'], 0.99):.4g}")
    np.savez_compressed(out / "null.npz", **arrays)
    bg_mean = null_dir / "background_mean.npz"
    if not bg_mean.exists():
        raise SystemExit(f"no {bg_mean}: run scripts/12_null_summary.sbatch {model} first")
    shutil.copy(bg_mean, out / "background_mean.npz")
    with np.load(bg_mean) as z:
        n_mean = {k: int(len(z[k])) for k in z.files}
    # 2. the test SNPs with variant-scorer's p-values against that null
    with open(release / "scorer" / "test_variants.tsv") as f:
        r = csv.reader(f, delimiter="\t")
        head = next(r)
        tests = [dict(zip(head, row)) for row in r]
    pv = {}
    for k in folds:
        vs = read_columns(test_dir / f"fold_{k}.variant_scores.tsv",
                          ["chr", "pos", "allele1", "allele2", "logfc", "jsd"] + list(PCOLS.values()))
        for i in range(len(vs["chr"])):
            key = (str(k), cp.canonical_chrom(vs["chr"][i]), vs["pos"][i], vs["allele1"][i], vs["allele2"][i])
            pv[key] = {a: vs[b][i] for a, b in PCOLS.items()}
            pv[key]["_logfc"], pv[key]["_jsd"] = float(vs["logfc"][i]), float(vs["jsd"][i])
    worst = {"logfc": 0.0, "jsd": 0.0}
    for t in tests:
        key = (t["fold"], t["chrom"], t["pos"], t["ref"], t["alt"])
        if key not in pv:
            raise SystemExit(f"test SNP {key} has no variant-scorer p-values in {test_dir}")
        t.update({a: pv[key][a] for a in PCOLS})
        worst["logfc"] = max(worst["logfc"], abs(pv[key]["_logfc"] - float(t["logfc"])))
        worst["jsd"] = max(worst["jsd"], abs(pv[key]["_jsd"] - float(t["jsd"])))
    print(f"test SNPs: {len(tests)}, the p-value run's scores against the release's: largest difference "
          f"logfc {worst['logfc']:.3g}, jsd {worst['jsd']:.3g}")
    # the scorer's p-value rule on null.npz, applied to variant-scorer's own scores of that run, against its p-values
    # They may differ only where null scores tie with the SNP's score in float32. variant-scorer computes logFC in
    # float32 from float32 counts, so its values lie on a grid (about 1e-7 apart near 0) and a 1,000,000-variant null
    # has many ties (Gill fold 0: 580,477 distinct logFC values). variant-scorer compares the SNP's float32 score with
    # the null's text values read back as float64, which falls either side of a tie; null.npz keeps the float32
    # values, so ties count as >= (the rule as written). So the bound for each SNP is the number of null scores equal
    # to its score in float32, plus one for rounding (both tails: twice that).
    tails = {"logfc_pval": ("logfc", "both"), "abs_logfc_pval": ("abs_logfc", "right"), "jsd_pval": ("jsd", "right")}
    worst_counts, worst_ties, over = {}, {}, {}
    for name, (score, tail) in tails.items():
        worst_counts[name], worst_ties[name], over[name] = 0.0, 0, 0
        bgs = {k: arrays[f"fold_{k}_{score}"].astype(np.float64) for k in folds}
        for key, v in pv.items():
            bg = bgs[int(key[0])]
            m = len(bg)
            x = abs(v["_logfc"]) if score == "abs_logfc" else v["_" + score]
            right = (m - np.searchsorted(bg, x, side="left") + 1) / (m + 1)
            p = right if tail == "right" else 2 * min(right, (np.searchsorted(bg, x, side="right") + 1) / (m + 1))
            x32 = float(np.float32(x))
            ties = int(np.searchsorted(bg, x32, side="right") - np.searchsorted(bg, x32, side="left"))
            d = abs(p - float(v[name])) * (m + 1)
            worst_counts[name] = max(worst_counts[name], d)
            worst_ties[name] = max(worst_ties[name], ties)
            if d > (ties + 1) * (2 if tail == "both" else 1) + 0.01:
                over[name] += 1
    print("the scorer's rule on null.npz against variant-scorer's p-values of the same scores: largest difference "
          + ", ".join(f"{k} {c:.2g} null variants (most float32 ties at a test score {worst_ties[k]}; over the tie "
                      f"bound {over[k]})" for k, c in worst_counts.items()))
    if any(over.values()):
        raise SystemExit("the p-values from null.npz differ from variant-scorer's by more than the null's float32 ties "
                         "at the score allow")
    cols = head + [c for c in PCOLS if c not in head]
    with open(out / "test_variants.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for t in tests:
            f.write("\t".join(t[c] for c in cols) + "\n")
    # 3. the manifest
    prov = json.loads(provenance)
    manifest["null"] = {
        "file": "scorer/null.npz",
        "arrays": "fold_<k>_logfc, fold_<k>_abs_logfc, fold_<k>_jsd: sorted, float32",
        "n": n,
        "base": ("the benchmark's 100,000 random public SNPs (the set behind scorer/background.npz: a seeded sample of "
                 "salmo-snp's public pool, release 2026-11-20)"),
        "base_sha256": sha256(base),
        "total_shuf": prov["total_shuf"], "random_seed": prov["random_seed"],
        "variant_scorer_commit": prov["variant_scorer_commit"],
        "made_by": ("variant_scoring.per_chrom.py -l <base> -sc chrombpnet -m folds/fold_<k>/chrombpnet_nobias.h5 "
                    "-p training_peaks.narrowPeak.gz --no_hdf5 --total_shuf <total_shuf> --random_seed <random_seed> "
                    "--merge: <total_shuf> variants drawn from the base set (with replacement), each one's 2,114-bp "
                    "window dinucleotide-shuffled with its own seed, the variant's two alleles at the centre, scored "
                    "as the observed variants are (fold_<k>.variant_scores.shuffled.tsv)"),
        "pvalue": ("variant-scorer's get_pvals: right tail p = (null scores >= x, + 1) / (N + 1), for abs_logfc and "
                   "jsd; both tails for logfc: 2 x min(right, left), left = (null scores <= x, + 1) / (N + 1). With "
                   "all five folds, the geometric mean of their p-values (variant_summary_across_folds.py)"),
        "reference": ("Marderstein, Kundu et al. 2025, Mapping the regulatory effects of common and rare non-coding "
                      "variants across cellular and developmental contexts in the brain and heart, bioRxiv, "
                      "doi:10.1101/2025.02.18.638922 (Methods, 'Predicting variant effects using ChromBPNet models')"),
        "provenance": {k: v for k, v in prov.items() if k not in ("total_shuf", "random_seed",
                                                                 "variant_scorer_commit")},
    }
    manifest["background_mean"] = {
        "file": "scorer/background_mean.npz",
        "arrays": "abs_logfc, jsd, sorted, float32",
        "n": n_mean["abs_logfc"],
        "description": ("the same 100,000 random public SNPs as scorer/background.npz, scored by all five fold models "
                        "against their nulls and summarised by variant-scorer's variant_summary_across_folds.py (the "
                        "mean of the five folds' scores): the reference for the percentiles of the mean of five "
                        "(--folds all)")}
    tv = manifest["test_variants"]
    tv["pvalue_score_tolerance"] = PVALUE_SCORE_TOLERANCE
    tv["pvalue_source"] = ("variant-scorer 0e1e341 with -sh <the fold's null> (fold_<k>.variant_scores.shuffled.tsv), "
                           "Keras on CPU: its logfc.pval, abs_logfc.pval and jsd.pval")
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    shutil.copy(Path(cp.__file__), out / "chrombpnet_predict.py")
    print(f"wrote {out}: " + ", ".join(sorted(p.name for p in out.iterdir())))
    # 4. the release staged with the new files, through the scorer
    if stage.exists():
        shutil.rmtree(stage)  # does not follow the links
    (stage / "scorer").mkdir(parents=True)
    for p in (release / "scorer").iterdir():
        target = out / p.name if (out / p.name).exists() else p
        (stage / "scorer" / p.name).symlink_to(target.resolve())
    for p in out.iterdir():
        if not (stage / "scorer" / p.name).exists():
            (stage / "scorer" / p.name).symlink_to(p.resolve())
    for p in release.iterdir():
        if p.name != "scorer":
            (stage / p.name).symlink_to(p.resolve())
    threads = os.environ.get("SLURM_CPUS_PER_TASK", "4")
    ok = True
    for backend in ("onnx", "keras"):
        ok = cp.main(["--model", str(stage), "--genome", fasta, "--self-test", "--backend", backend,
                      "--threads", threads]) == 0 and ok
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) != 10:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
