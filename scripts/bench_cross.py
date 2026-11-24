"""Step 6, benchmark across models, from the per-model results of scripts/bench_model.py (whichever exist so far).

Writes <bench>/results/cross/:
  - models.tsv: one row per benchmarked model with its headline numbers (summary.tsv of each);
  - tissue_specificity.tsv: each tissue's significant allelic-imbalance fish-sites (from its own model's ai_sites)
    scored by every benchmarked model's held-out scores: direction agreement and Pearson r. The matching tissue's model
    should do best;
  - merged_vs_condition.tsv: the merged Liver model against the per-condition Liver_Mature_Female model
    (results/Liver_Mature_Female_as_Liver) on the same significant liver fish-sites, with an exact McNemar test;
  - qc.tsv: per-fold QC of every model of models.tsv that has any (test-chromosome counts r and profile JSD, the bias
    model alone, Tn5 response, Ss4R leakage), read from each model's qc/summary.json and leakage.tsv.

Usage (ChromBPNet image): python bench_cross.py <results dir> [--run tissue] [--bench benchmark] [--repo <repo>]
"""
import argparse
import glob
import json
import math
import os

import numpy as np
import pandas as pd
import scipy.stats

ap = argparse.ArgumentParser()
ap.add_argument("results")
ap.add_argument("--run", default="tissue")
ap.add_argument("--bench", default="benchmark")
ap.add_argument("--repo", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
a = ap.parse_args()
rdir = os.path.join(a.results, a.bench, "results")
out = os.path.join(rdir, "cross")
os.makedirs(out, exist_ok=True)
names = sorted(d for d in os.listdir(rdir) if d != "cross" and os.path.isfile(os.path.join(rdir, d, "summary.tsv")))
print("benchmarked:", ", ".join(names) or "none")


def wilson(k, n, z=1.959964):
    if not n:
        return float("nan"), float("nan")
    p, den = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / den, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, mid - half), min(1.0, mid + half)


# headline numbers
rows = []
for n in names:
    s = pd.read_csv(os.path.join(rdir, n, "summary.tsv"), sep="\t")
    rows.append({"model": n, **{r.measure: f"{r.value}" + (f" [n={r.n}]" if pd.notna(r.n) else "") for r in s.itertuples()}})
pd.DataFrame(rows).to_csv(os.path.join(out, "models.tsv"), sep="\t", index=False)

# tissue specificity: each tissue's significant fish-sites against every model's scores
scores = {}
for n in names:
    f = os.path.join(rdir, n, "scores.tsv.gz")
    if os.path.isfile(f) and "_as_" not in n:
        scores[n] = pd.read_csv(f, sep="\t", usecols=["variant_id", "logfc"]).set_index("variant_id")["logfc"]
ts = []
for n in names:
    f = os.path.join(rdir, n, "ai_sites.tsv.gz")
    if "_as_" in n or not os.path.isfile(f):
        continue
    sig = pd.read_csv(f, sep="\t", usecols=["variant_id", "observed", "significant"])
    sig = sig[sig["significant"] & (sig["observed"] != 0)]
    for m, s in scores.items():
        x = sig.join(s.rename("pred"), on="variant_id")
        x = x[x["pred"].notna() & (x["pred"] != 0)]
        k, nn = int((np.sign(x["pred"]) == np.sign(x["observed"])).sum()), len(x)
        lo, hi = wilson(k, nn)
        r = scipy.stats.pearsonr(x["pred"], x["observed"])[0] if nn > 2 else float("nan")
        ts.append((n, m, nn, k / nn if nn else float("nan"), lo, hi, r))
pd.DataFrame(ts, columns=["fish_sites_of", "scored_by", "n", "direction_agreement", "low", "high", "pearson_r"]).to_csv(
    os.path.join(out, "tissue_specificity.tsv"), sep="\t", index=False, float_format="%.4g")

# merged against per-condition, liver
mv = []
a_f, b_f = (os.path.join(rdir, x, "ai_sites.tsv.gz") for x in ("Liver", "Liver_Mature_Female_as_Liver"))
if os.path.isfile(a_f) and os.path.isfile(b_f):
    A = pd.read_csv(a_f, sep="\t", usecols=["variant_id", "fish", "observed", "significant", "logfc"])
    B = pd.read_csv(b_f, sep="\t", usecols=["variant_id", "fish", "logfc"]).rename(columns={"logfc": "logfc_condition"})
    x = A.merge(B, on=["variant_id", "fish"])
    x = x[x["significant"] & (x["observed"] != 0) & x["logfc"].notna() & x["logfc_condition"].notna()
          & (x["logfc"] != 0) & (x["logfc_condition"] != 0)]
    for label, col in (("merged Liver model", "logfc"), ("per-condition Liver_Mature_Female model", "logfc_condition")):
        k, nn = int((np.sign(x[col]) == np.sign(x["observed"])).sum()), len(x)
        lo, hi = wilson(k, nn)
        r = scipy.stats.pearsonr(x[col], x["observed"])[0] if nn > 2 else float("nan")
        mv.append((label, nn, k / nn if nn else float("nan"), lo, hi, r, None))
    ok_m = np.sign(x["logfc"]) == np.sign(x["observed"])
    ok_c = np.sign(x["logfc_condition"]) == np.sign(x["observed"])
    b, c = int((ok_m & ~ok_c).sum()), int((~ok_m & ok_c).sum())
    p = min(1.0, 2 * scipy.stats.binom.cdf(min(b, c), b + c, 0.5)) if b + c else float("nan")
    mv.append((f"paired: only merged right {b}, only per-condition right {c}; exact McNemar p", len(x), None, None, None, None, p))
pd.DataFrame(mv, columns=["model", "fish_sites", "direction_agreement", "low", "high", "pearson_r", "p"]).to_csv(
    os.path.join(out, "merged_vs_condition.tsv"), sep="\t", index=False, float_format="%.4g")

# QC of every model of models.tsv
models = pd.read_csv(os.path.join(a.repo, "models.tsv"), sep="\t", dtype=str)
qc = []
for m in models["model"]:
    for k in range(5):
        q = os.path.join(a.results, "models", a.run, m, f"fold_{k}", "qc")
        if not os.path.isfile(os.path.join(q, "summary.json")):
            continue
        s = json.load(open(os.path.join(q, "summary.json")))
        cm, pm = s.get("metrics", {}).get("counts_metrics", {}), s.get("metrics", {}).get("profile_metrics", {})
        bm = s.get("bias_model_in_peaks", {})
        lore = [None, None, None]
        if os.path.isfile(os.path.join(q, "leakage.tsv")):
            lk = pd.read_csv(os.path.join(q, "leakage.tsv"), sep="\t")
            r = lk[(lk["set"] == "peaks") & (lk["class"] == "lore_partner_train")]
            if len(r):
                lore = list(r.iloc[0][["r_minus_no_partner_train", "ci_low", "ci_high"]])
        qc.append((m, k, s.get("epochs_done"), s.get("best_epoch"), cm.get("peaks", {}).get("pearsonr"),
                   pm.get("peaks", {}).get("median_jsd"), bm.get("counts_metrics", {}).get("peaks", {}).get("pearsonr"),
                   bm.get("profile_metrics", {}).get("peaks", {}).get("median_jsd"), s.get("tn5_max_response"), *lore))
pd.DataFrame(qc, columns=["model", "fold", "epochs", "best_epoch", "counts_r_peaks", "profile_jsd_peaks",
                          "bias_alone_counts_r", "bias_alone_jsd", "tn5_response", "lore_r_minus_no_partner",
                          "lore_ci_low", "lore_ci_high"]).to_csv(os.path.join(out, "qc.tsv"), sep="\t", index=False,
                                                                 float_format="%.4g")
for f in ("models.tsv", "tissue_specificity.tsv", "merged_vs_condition.tsv", "qc.tsv"):
    print(f"== {f}")
    print(open(os.path.join(out, f)).read())
