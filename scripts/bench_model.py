"""Step 6, benchmark of one model (AGENTS.md, Evaluation, "Benchmark and QC plan"), from scores made by the fold that
held each SNP's chromosome out, so every score is out of sample.

Tests:
  - allelic imbalance in the model's own fish (models.tsv members; Ovary and Testis: the gonad fish of each sex), with
    the settings of step 4 (AGENTS.md Decided): direction agreement at significant fish-sites, by quarter of |logFC|,
    correlations, per site; DeepFARM on the same fish-sites (each fish's own condition's tracks) with an exact McNemar
    test, on all chromosomes and on 21 and 25, the only ones DeepFARM held out;
  - caQTL leads of the model's tissue against salmo-snp's matched controls (AUC with a bootstrap interval; top 10% and
    1% of the background), everywhere and within the model's training peaks, with region-only controls (predicted
    openness of the ref allele), DeepFARM, and salmo-snp's chromatin layer, motif rule and tier <= 1 as baselines;
  - Synchrosmolt gill eQTLs: likely-causal against unlikely SNPs of the same genes, on within-gene percentiles, so the
    region cancels out (AUC, bootstrap over genes; how often a gene's top-scoring SNP is a likely one); within peaks;
    and the cis leads' direction against the eQTL slope (assuming the slope is per ALT allele, still to be confirmed);
  - fold agreement on the agreement SNPs, which every fold scored: correlation of logFC between folds, and of the
    held-out fold against the mean of the other four;
  - per-fold QC: test-chromosome accuracy, the bias model alone, Tn5 response, Ss4R leakage.

Usage (ChromBPNet image): python bench_model.py <results dir> <model> <out dir> [--scores <dir>] [--as-model <model>]
  [--min-reads 10] [--fdr 0.1] [--likely 0.9] [--unlikely 0.01] [--run tissue] [--bench benchmark] [--ai allelic_imbalance]
  [--ai-exclude <condition:replicate=reason,...>]
  --ai-exclude: libraries left out of the allelic-imbalance test (config.yaml allelic_imbalance.exclude_libraries),
  such as one whose reads do not match its fish's genotypes; 'none' or empty for none.
  --scores <dir>: held-out scores in <dir>/fold_<k>/<name>.variant_scores.tsv instead of <bench>/scores/<model>/;
  --as-model: take the fish, tissue and peaks of this models.tsv model (to test another model's scores on them, such as
  a per-condition model against the merged one).
Writes <out dir>/scores.tsv.gz, ai_sites.tsv.gz, ai.tsv, caqtl.tsv, eqtl.tsv, folds.tsv, qc.tsv and summary.tsv.
"""
import argparse
import bisect
import glob
import json
import math
import os

import numpy as np
import pandas as pd
import scipy.stats

ap = argparse.ArgumentParser()
ap.add_argument("results")
ap.add_argument("model")
ap.add_argument("out")
ap.add_argument("--scores")
ap.add_argument("--as-model")
ap.add_argument("--min-reads", type=int, default=10)
ap.add_argument("--fdr", type=float, default=0.1)
ap.add_argument("--likely", type=float, default=0.9)
ap.add_argument("--unlikely", type=float, default=0.01)
ap.add_argument("--run", default="tissue")
ap.add_argument("--bench", default="benchmark")
ap.add_argument("--ai", default="allelic_imbalance")
ap.add_argument("--ai-exclude", default="")
ap.add_argument("--repo", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
a = ap.parse_args()
res, model = a.results, a.model
bench = os.path.join(res, a.bench)
os.makedirs(a.out, exist_ok=True)
rng_seed = 1
summary = []

models = pd.read_csv(os.path.join(a.repo, "models.tsv"), sep="\t", dtype=str).fillna("")
base = a.as_model or model
row = models[models["model"] == base]
if row.empty:
    raise SystemExit(f"{base} is not in models.tsv")
members = row.iloc[0]["members"].split(",")
tissue = members[0].split("_")[0]          # Liver, Brain, Muscle, Gonad, Gill, HeadKidney, or a DevMap stage
peaks_bed = os.path.join(res, "peaks", f"{base}.narrowPeak")
print(f"model {model}" + (f" (tested as {base})" if a.as_model else "") + f": {', '.join(members)}; tissue {tissue}")


# ---------- helpers
def wilson(k, n, z=1.959964):
    if not n:
        return float("nan"), float("nan")
    p, den = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / den, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, mid - half), min(1.0, mid + half)


def katz(k1, n1, k2, n2, z=1.959964):
    """Ratio of two proportions with Katz's log interval (as snpscore.benchmark)."""
    if not (k1 and k2 and n1 and n2):
        return float("nan"), float("nan"), float("nan")
    r = (k1 / n1) / (k2 / n2)
    se = math.sqrt(1 / k1 - 1 / n1 + 1 / k2 - 1 / n2)
    return r, r * math.exp(-z * se), r * math.exp(z * se)


def auc(pos, neg):
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    r = scipy.stats.rankdata(np.concatenate([pos, neg]))
    return (r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def two_sided_binom(k, n):
    k, n = np.asarray(k), np.asarray(n)
    return np.minimum(1.0, 2 * np.minimum(scipy.stats.binom.cdf(k, n, 0.5), scipy.stats.binom.sf(k - 1, n, 0.5)))


def mcnemar(b, c):
    m = b + c
    return min(1.0, 2 * scipy.stats.binom.cdf(min(b, c), m, 0.5)) if m else float("nan")


class Intervals:
    """Training peaks (MACS2 intervals) for 'is this SNP inside a peak'."""
    def __init__(self, path):
        self.iv = {}
        if os.path.isfile(path):
            p = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
            for c, g in p.groupby("c"):
                g = g.sort_values("s")
                ends = np.maximum.accumulate(g["e"].to_numpy())
                self.iv[c.removeprefix("chr")] = (g["s"].to_numpy(), ends)

    def inside(self, chrom, pos):
        out = np.zeros(len(pos), bool)
        for c in pd.unique(chrom):
            if c not in self.iv:
                continue
            s, e = self.iv[c]
            m = chrom == c
            p = pos[m] - 1                      # 0-based base
            i = np.searchsorted(s, p, side="right") - 1
            out[m] = (i >= 0) & (e[np.maximum(i, 0)] > p)
        return out


peaks = Intervals(peaks_bed)

# ---------- scores
sdir = a.scores or os.path.join(bench, "scores", model)
parts = []
for k in range(5):
    f = os.path.join(sdir, f"fold_{k}", f"{model}.variant_scores.tsv")
    if os.path.isfile(f):
        s = pd.read_csv(f, sep="\t")
        s["fold"] = k
        parts.append(s)
if not parts:
    raise SystemExit(f"no scores in {sdir}")
sc = pd.concat(parts, ignore_index=True).drop_duplicates("variant_id")
cols = ["variant_id", "fold", "logfc", "abs_logfc", "jsd", "abs_logfc_x_jsd", "allele1_pred_counts",
        "active_allele_quantile", "abs_logfc_x_jsd_x_active_allele_quantile"]
for c in cols:
    if c not in sc.columns:
        sc[c] = np.nan
sc = sc[cols].rename(columns={"abs_logfc_x_jsd_x_active_allele_quantile": "ips", "allele1_pred_counts": "ref_counts"})
sc.to_csv(os.path.join(a.out, "scores.tsv.gz"), sep="\t", index=False, compression="gzip")
folds_scored = sorted(sc["fold"].unique().tolist())
summary.append(("held-out scores", len(sc), f"folds {folds_scored}"))
print(f"{len(sc)} SNPs with held-out scores from folds {folds_scored}")

dfm_path = os.path.join(bench, "deepfarm", "all.tsv.gz")
dfm = pd.read_csv(dfm_path, sep="\t", dtype={"chrom": str}) if os.path.isfile(dfm_path) else pd.DataFrame()
if not dfm.empty:
    dfm = dfm[dfm["ref_ok"] == 1].drop_duplicates("variant_id")
df_cols = [f"d_{m}" for m in members if f"d_{m}" in dfm.columns]
if not dfm.empty and df_cols:
    dfm["d_model"] = dfm[df_cols].mean(axis=1)
print(f"DeepFARM tracks for this model: {df_cols or 'none'}")

# ---------- allelic imbalance
ai_rows = []
ai_dir = os.path.join(res, a.ai, tissue)
if os.path.isfile(os.path.join(ai_dir, "fish.tsv")):
    fish = pd.read_csv(os.path.join(ai_dir, "fish.tsv"), sep="\t", header=None,
                       names=["fish", "sample", "condition", "replicate", "bam"])
    fish = fish[fish["condition"].isin(members)]
    excluded = []  # (condition, replicate, fish, reason)
    for e in [x.strip() for x in a.ai_exclude.split(",") if x.strip() and x.strip().lower() != "none"]:
        lib, _, why = e.partition("=")
        cond, _, rep = lib.partition(":")
        hit = (fish["condition"] == cond) & (fish["replicate"] == rep)
        excluded += [(cond, rep, f, why.strip()) for f in fish.loc[hit, "fish"]]
        fish = fish[~hit]
    for cond, rep, f, why in excluded:
        print(f"allelic imbalance: {cond} {rep} (fish {f}) left out: {why}")
    keep = pd.read_csv(os.path.join(ai_dir, "mappability.tsv"), sep="\t", dtype={"chrom": str})
    keep = keep.loc[keep["keep"] == 1, ["chrom", "pos"]]
    d = []
    for f, cond in fish[["fish", "condition"]].itertuples(index=False):
        x = pd.read_csv(os.path.join(ai_dir, "counts", f"{f}.tsv"), sep="\t", dtype={"chrom": str, "ref_base_ok": str})
        x["fish"], x["condition"] = f, cond
        d.append(x)
    d = pd.concat(d, ignore_index=True)
    d["n"] = d["ref_reads"] + d["alt_reads"]
    d = d[(d["n"] >= a.min_reads) & (d["ref_base_ok"] != "0")].merge(keep, on=["chrom", "pos"])
    d["p"] = two_sided_binom(d["alt_reads"], d["n"])
    order = np.argsort(d["p"].to_numpy())
    q = d["p"].to_numpy()[order] * len(d) / np.arange(1, len(d) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
    d["q"] = np.nan
    d.iloc[order, d.columns.get_loc("q")] = q
    d["significant"] = d["q"] < a.fdr
    d["observed"] = np.log2((d["alt_reads"] + 0.5) / (d["ref_reads"] + 0.5))
    d["variant_id"] = d["chrom"] + "_" + d["pos"].astype(str) + "_" + d["ref"] + "_" + d["alt"]
    d = d.merge(sc[["variant_id", "fold", "logfc", "abs_logfc"]], on="variant_id", how="left")
    d["deepfarm"] = np.nan
    if not dfm.empty:
        d = d.merge(dfm[["variant_id"] + [c for c in dfm.columns if c.startswith("d_")]], on="variant_id", how="left")
        for cond in d["condition"].unique():
            col = f"d_{cond}"
            if col in d.columns:
                d.loc[d["condition"] == cond, "deepfarm"] = d.loc[d["condition"] == cond, col]
        d = d.drop(columns=[c for c in d.columns if c.startswith("d_")])
    d["in_peak"] = peaks.inside(d["chrom"].to_numpy(), d["pos"].to_numpy())
    d.to_csv(os.path.join(a.out, "ai_sites.tsv.gz"), sep="\t", index=False, compression="gzip")
    n_sig = int(d["significant"].sum())
    summary += [("allelic imbalance: libraries left out", len(excluded),
                 "; ".join(f"{c} {r} (fish {f}): {w}" for c, r, f, w in excluded))] if excluded else []
    summary += [("allelic imbalance: fish", len(fish), ", ".join(fish["fish"])),
                ("allelic imbalance: fish-sites tested", len(d), f"reference read share {d['ref_reads'].sum() / d['n'].sum():.4f}"),
                ("allelic imbalance: significant fish-sites", n_sig, f"q < {a.fdr}")]

    def agree(x, col, label, where):
        x = x[x[col].notna() & (x[col] != 0) & (x["observed"] != 0)]
        k, n = int((np.sign(x[col]) == np.sign(x["observed"])).sum()), len(x)
        lo, hi = wilson(k, n)
        p = scipy.stats.binomtest(k, n, 0.5).pvalue if n else float("nan")
        ai_rows.append((where, label, n, k / n if n else float("nan"), lo, hi, p))
        return k, n

    for where, x in (("all chromosomes", d), ("chromosomes 21 and 25 (DeepFARM held them out)",
                                               d[d["chrom"].isin(["21", "25"])])):
        sig = x[x["significant"]]
        agree(sig, "logfc", "ChromBPNet: direction agreement, significant fish-sites", where)
        s2 = sig[sig["logfc"].notna()]
        if len(s2) >= 8:
            bins = pd.qcut(s2["abs_logfc"], 4, labels=["Q1 (smallest)", "Q2", "Q3", "Q4 (largest)"])
            for b in bins.cat.categories:
                agree(s2[bins == b], "logfc", f"ChromBPNet: direction agreement, |logFC| {b}", where)
        for label, y in (("significant fish-sites", sig), ("all tested fish-sites", x)):
            y = y[y["logfc"].notna()]
            if len(y) > 2:
                r, pr = scipy.stats.pearsonr(y["logfc"], y["observed"])
                rho, prho = scipy.stats.spearmanr(y["logfc"], y["observed"])
                ai_rows.append((where, f"ChromBPNet: Pearson r with the observed log2 ratio, {label}", len(y), r, None, None, pr))
                ai_rows.append((where, f"ChromBPNet: Spearman rho, {label}", len(y), rho, None, None, prho))
        sites = x.groupby("variant_id", as_index=False).agg(
            ref_reads=("ref_reads", "sum"), alt_reads=("alt_reads", "sum"), significant=("significant", "any"),
            logfc=("logfc", "first"))
        sites["observed"] = np.log2((sites["alt_reads"] + 0.5) / (sites["ref_reads"] + 0.5))
        agree(sites[sites["significant"]], "logfc", "ChromBPNet: direction agreement per site (reads pooled over fish)", where)
        if sig["deepfarm"].notna().any():
            agree(sig, "deepfarm", "DeepFARM (each fish's own condition's tracks): direction agreement", where)
            both = sig[sig["logfc"].notna() & sig["deepfarm"].notna() & (sig["logfc"] != 0) & (sig["deepfarm"] != 0)]
            cb = np.sign(both["logfc"]) == np.sign(both["observed"])
            dfr = np.sign(both["deepfarm"]) == np.sign(both["observed"])
            b_, c_ = int((cb & ~dfr).sum()), int((~cb & dfr).sum())
            ai_rows.append((where, f"paired: only ChromBPNet right {b_}, only DeepFARM right {c_}; exact McNemar p",
                            len(both), None, None, None, mcnemar(b_, c_)))
            if len(both) > 2:
                r, pr = scipy.stats.pearsonr(both["deepfarm"], both["observed"])
                ai_rows.append((where, "DeepFARM: Pearson r with the observed log2 ratio, significant fish-sites",
                                len(both), r, None, None, pr))
    main = [r for r in ai_rows if r[0] == "all chromosomes" and r[1] == "ChromBPNet: direction agreement, significant fish-sites"]
    if main:
        summary.append(("allelic imbalance: ChromBPNet direction agreement", main[0][2],
                        f"{main[0][3]:.3f} ({main[0][4]:.3f}-{main[0][5]:.3f})"))
else:
    print(f"no allelic-imbalance data for {tissue}")
pd.DataFrame(ai_rows, columns=["chromosomes", "measure", "n", "value", "low", "high", "p"]).to_csv(
    os.path.join(a.out, "ai.tsv"), sep="\t", index=False, float_format="%.4g")

# ---------- caQTL leads
cq_rows = []
cq_path = os.path.join(bench, "caqtl", f"caqtl_{tissue}_all.tsv.gz")   # TSV copies (scripts/04_vt_sets.sbatch)
if os.path.isfile(cq_path):
    preset = {"Liver": "tier__liver", "Brain": "tier__brain", "Muscle": "tier__muscle", "Gonad": "tier__gonad"}.get(tissue)
    t = pd.read_csv(cq_path, sep="\t", dtype={"chrom": str, "chromatin": str, "motif": str, "motif_changed": str})
    t["variant_id"] = t["chrom"] + "_" + t["pos"].astype(str) + "_" + t["ref"] + "_" + t["alt"]
    t["salmo-snp chromatin layer"] = t["chromatin"].str.lower().eq("true")
    t["salmo-snp motif change"] = t["motif_changed"].str.lower().eq("true")
    if preset in t.columns:
        t[f"salmo-snp tier <= 1 ({preset[6:]})"] = t[preset].fillna(9) <= 1
    flags = [c for c in t.columns if c.startswith("salmo-snp ")]
    bg = pd.read_csv(os.path.join(bench, "caqtl", "background.tsv.gz"), sep="\t", dtype={"chrom": str})
    bg["variant_id"] = bg["chrom"] + "_" + bg["pos"].astype(str) + "_" + bg["ref"] + "_" + bg["alt"]
    score_cols = {"ChromBPNet |logFC|": "abs_logfc", "ChromBPNet JSD": "jsd", "ChromBPNet |logFC| x JSD": "abs_logfc_x_jsd",
                  "ChromBPNet |logFC| x JSD x active-allele quantile": "ips",
                  "control: ChromBPNet predicted counts, ref allele (no allele)": "ref_counts"}
    t = t.merge(sc, on="variant_id", how="inner")
    bgs = bg.merge(sc, on="variant_id", how="inner")
    if not dfm.empty and "d_model" in dfm.columns:
        dd = dfm[["variant_id", "d_model", "max_abs_d_atac"]].copy()
        dd["d_model"] = dd["d_model"].abs()
        t, bgs = t.merge(dd, on="variant_id", how="left"), bgs.merge(dd, on="variant_id", how="left")
        score_cols["DeepFARM |delta|, the model's tracks"] = "d_model"
        score_cols["DeepFARM largest |delta|, 48 ATAC tracks"] = "max_abs_d_atac"
    t["in_peak"] = peaks.inside(t["chrom"].to_numpy(), t["pos"].to_numpy())
    rng = np.random.default_rng(rng_seed)
    for subset, x in (("all", t), ("in the model's training peaks", t[t["in_peak"]])):
        pos_, neg_ = x[x["set_role"] == "positive"], x[x["set_role"] == "control"]
        if len(pos_) < 5 or len(neg_) < 5:
            cq_rows.append((subset, "too few leads", len(pos_), len(neg_)) + (None,) * 8)
            continue
        ip = rng.integers(0, len(pos_), (1000, len(pos_)))
        ineg = rng.integers(0, len(neg_), (1000, len(neg_)))
        for name, col in score_cols.items():
            pv, nv = pos_[col].to_numpy(float), neg_[col].to_numpy(float)
            if np.isnan(pv).any() or np.isnan(nv).any():
                continue
            a0 = auc(pv, nv)
            boots = np.sort([auc(pv[ip[b]], nv[ineg[b]]) for b in range(1000)])
            ref = np.sort(bgs[col].dropna().to_numpy(float))
            enr = []
            for cut in (0.9, 0.99):
                thr = ref[min(len(ref) - 1, int(cut * len(ref)))] if len(ref) else float("nan")
                kp, kc = int((pv > thr).sum()), int((nv > thr).sum())
                enr += list(katz(kp, len(pv), kc, len(nv)))
            cq_rows.append((subset, name, len(pv), len(nv), a0, boots[25], boots[974], *enr))
        for name in flags:
            kp, kc = int(pos_[name].sum()), int(neg_[name].sum())
            r, lo, hi = katz(kp, len(pos_), kc, len(neg_))
            cq_rows.append((subset, f"{name} (share {kp / len(pos_):.3f} of leads, {kc / len(neg_):.3f} of controls)",
                            len(pos_), len(neg_), None, None, None, r, lo, hi, None, None, None))
    best = [r for r in cq_rows if r[0] == "all" and r[1] == "ChromBPNet |logFC|"]
    if best:
        summary.append(("caQTL leads: ChromBPNet |logFC| AUC", best[0][2], f"{best[0][4]:.3f} ({best[0][5]:.3f}-{best[0][6]:.3f})"))
pd.DataFrame(cq_rows, columns=["subset", "score", "leads", "controls", "auc", "auc_low", "auc_high", "top10_enrichment",
                               "top10_low", "top10_high", "top1_enrichment", "top1_low", "top1_high"]).to_csv(
    os.path.join(a.out, "caqtl.tsv"), sep="\t", index=False, float_format="%.4g")

# ---------- Synchrosmolt gill eQTLs
eq_rows = []
fm_path = os.path.join(bench, "eqtl_synchrosmolt", "finemap_sets.tsv")
if os.path.isfile(fm_path):
    fm = pd.read_csv(fm_path, sep="\t", dtype={"chrom": str})
    fm = fm[fm["role"].isin(["likely", "unlikely"])].merge(sc, on="variant_id", how="inner")
    escores = {"ChromBPNet |logFC|": "abs_logfc", "ChromBPNet |logFC| x JSD x active-allele quantile": "ips",
               "control: ChromBPNet predicted counts, ref allele (no allele)": "ref_counts"}
    if not dfm.empty and "d_model" in dfm.columns:
        dd = dfm[["variant_id", "d_model", "max_abs_d_atac"]].copy()
        dd["d_model"] = dd["d_model"].abs()
        fm = fm.merge(dd, on="variant_id", how="left")
        escores["DeepFARM |delta|, the model's tracks"] = "d_model"
        escores["DeepFARM largest |delta|, 48 ATAC tracks"] = "max_abs_d_atac"
    fm["in_peak"] = peaks.inside(fm["chrom"].to_numpy(), fm["pos"].to_numpy())
    rng = np.random.default_rng(rng_seed)
    for subset, x in (("all", fm), ("in the model's training peaks", fm[fm["in_peak"]])):
        for name, col in escores.items():
            y = x[x[col].notna()].copy()
            g = y.groupby("gene")["role"].agg(lambda r: (r == "likely").any() and (r == "unlikely").any())
            y = y[y["gene"].isin(g[g].index)]
            if y["gene"].nunique() < 5:
                eq_rows.append((subset, name, y["gene"].nunique(), 0, 0, None, None, None, None, None))
                continue
            y["pct"] = y.groupby("gene")[col].rank(pct=True)
            genes = y["gene"].unique()
            by_gene = {gname: grp for gname, grp in y.groupby("gene")}

            def stats(gs):
                z = pd.concat([by_gene[gg] for gg in gs])
                au = auc(z.loc[z["role"] == "likely", "pct"], z.loc[z["role"] == "unlikely", "pct"])
                top = z.loc[z.groupby("gene")[col].idxmax()]
                exp = z.groupby("gene")["role"].apply(lambda r: (r == "likely").mean()).mean()
                return au, (top["role"] == "likely").mean(), exp

            au, top_rate, expected = stats(genes)
            boots = np.sort([stats(rng.choice(genes, len(genes)))[0] for _ in range(200)])
            nl, nu = int((y["role"] == "likely").sum()), int((y["role"] == "unlikely").sum())
            eq_rows.append((subset, name, len(genes), nl, nu, au, boots[5], boots[194], top_rate, expected))
    leads = pd.read_csv(os.path.join(bench, "eqtl_synchrosmolt", "cis_leads.tsv"), sep="\t", dtype={"chrom": str})
    leads = leads.merge(sc[["variant_id", "logfc", "abs_logfc"]], on="variant_id", how="inner")
    leads["in_peak"] = peaks.inside(leads["chrom"].to_numpy(), leads["pos"].to_numpy())
    for subset, x in (("cis leads, all", leads), ("cis leads in the model's training peaks", leads[leads["in_peak"]])):
        x = x[(x["logfc"] != 0) & (x["slope"] != 0)]
        k, n = int((np.sign(x["logfc"]) == np.sign(x["slope"])).sum()), len(x)
        lo, hi = wilson(k, n)
        eq_rows.append((subset, "direction: sign of logFC equals sign of the eQTL slope (assuming the slope is per ALT allele)",
                        n, None, None, k / n if n else None, lo, hi, scipy.stats.binomtest(k, n, 0.5).pvalue if n else None, None))
    head = [r for r in eq_rows if r[0] == "all" and r[1] == "ChromBPNet |logFC|"]
    if head and head[0][5] is not None:
        summary.append(("eQTL: likely against unlikely SNPs, ChromBPNet |logFC| AUC (within genes)", head[0][2],
                        f"{head[0][5]:.3f} ({head[0][6]:.3f}-{head[0][7]:.3f})"))
pd.DataFrame(eq_rows, columns=["subset", "score", "genes", "likely", "unlikely", "auc_or_agreement", "low", "high",
                               "top_snp_likely_or_p", "top_snp_expected"]).to_csv(
    os.path.join(a.out, "eqtl.tsv"), sep="\t", index=False, float_format="%.4g")

# ---------- fold agreement
fo_rows = []
fl = []
for k in range(5):
    f = os.path.join(bench, "scores_allfolds", model, f"fold_{k}", f"{model}.variant_scores.tsv")
    if os.path.isfile(f):
        x = pd.read_csv(f, sep="\t", usecols=["variant_id", "logfc"]).drop_duplicates("variant_id")
        fl.append(x.rename(columns={"logfc": f"fold_{k}"}).set_index("variant_id"))
if len(fl) >= 2:
    m = pd.concat(fl, axis=1, join="inner")
    fcols = list(m.columns)
    rs = [m[c1].corr(m[c2]) for i, c1 in enumerate(fcols) for c2 in fcols[i + 1:]]
    fo_rows.append(("pairwise Pearson r of logFC between folds", len(m), np.mean(rs), np.min(rs), np.max(rs)))
    mean = m.mean(axis=1)
    big = mean.abs() >= mean.abs().median()
    same = (np.sign(m[big]).nunique(axis=1) == 1).mean()
    fo_rows.append(("share of SNPs (the larger half of |mean logFC|) where all folds give the same sign", int(big.sum()), same, None, None))
    if len(fl) == 5:
        test = {}
        for k in range(5):
            for c in json.load(open(os.path.join(res, "folds", f"fold_{k}.json")))["test"]:
                test[c.removeprefix("chr")] = f"fold_{k}"
        chrom = m.index.str.split("_").str[0]
        held = np.array([m.iloc[i][test[c]] for i, c in enumerate(chrom)])
        others = np.array([(m.iloc[i].sum() - m.iloc[i][test[c]]) / 4 for i, c in enumerate(chrom)])
        fo_rows.append(("Pearson r, held-out fold against the mean of the other four", len(m), np.corrcoef(held, others)[0, 1], None, None))
        fo_rows.append(("same sign, held-out fold and the mean of the other four", len(m), float(np.mean(np.sign(held) == np.sign(others))), None, None))
    summary.append(("fold agreement: mean pairwise r of logFC", len(m), f"{np.mean(rs):.3f}"))
pd.DataFrame(fo_rows, columns=["measure", "snps", "value", "min", "max"]).to_csv(
    os.path.join(a.out, "folds.tsv"), sep="\t", index=False, float_format="%.4g")

# ---------- per-fold QC
qc_rows = []
for k in range(5):
    q = os.path.join(res, "models", a.run, model, f"fold_{k}", "qc")
    sj = os.path.join(q, "summary.json")
    if not os.path.isfile(sj):
        continue
    s = json.load(open(sj))
    cm, pm = s.get("metrics", {}).get("counts_metrics", {}), s.get("metrics", {}).get("profile_metrics", {})
    bm = s.get("bias_model_in_peaks", {})
    leak = os.path.join(q, "leakage.tsv")
    lore = (None, None, None)
    if os.path.isfile(leak):
        lk = pd.read_csv(leak, sep="\t")
        r = lk[(lk["set"] == "peaks") & (lk["class"] == "lore_partner_train")]
        if len(r):
            lore = tuple(r.iloc[0][["r_minus_no_partner_train", "ci_low", "ci_high"]])
    qc_rows.append((k, s.get("epochs_done"), s.get("best_epoch"),
                    cm.get("peaks", {}).get("pearsonr"), cm.get("peaks", {}).get("spearmanr"),
                    pm.get("peaks", {}).get("median_jsd"), cm.get("nonpeaks", {}).get("pearsonr"),
                    bm.get("counts_metrics", {}).get("peaks", {}).get("pearsonr"),
                    bm.get("profile_metrics", {}).get("peaks", {}).get("median_jsd"),
                    s.get("tn5_max_response"), *lore))
qc = pd.DataFrame(qc_rows, columns=["fold", "epochs", "best_epoch", "counts_r_peaks", "counts_spearman_peaks",
                                    "profile_jsd_peaks", "counts_r_background", "bias_alone_counts_r_peaks",
                                    "bias_alone_jsd_peaks", "tn5_response", "lore_r_minus_no_partner",
                                    "lore_ci_low", "lore_ci_high"])
qc.to_csv(os.path.join(a.out, "qc.tsv"), sep="\t", index=False, float_format="%.4g")
if len(qc):
    summary.append(("QC: counts r in test peaks, mean over folds", len(qc),
                    f"{qc['counts_r_peaks'].mean():.3f} (bias alone {qc['bias_alone_counts_r_peaks'].mean():.3f})"))

pd.DataFrame(summary, columns=["measure", "n", "value"]).to_csv(os.path.join(a.out, "summary.tsv"), sep="\t", index=False)
for m_, n_, v_ in summary:
    print(f"{m_}: {n_}  {v_}")
