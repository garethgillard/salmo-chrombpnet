"""The cross-species pilot's results (scripts/24_crossspecies_eval.sbatch; reports/step15_crossspecies.md).

Usage (the image's Python): python crossspecies_eval.py <crossspecies dir> <models, e.g. Liver,Brain> <folds.tsv>
                            <models run dir, <results>/models/<train.run>> <bootstrap rounds> <seed>

Reads <dir>/pairs/ (scripts/crossspecies_pairs.py) and <dir>/predictions/<model>/ (scripts/crossspecies_predict.py)
and writes <dir>/results/: test1.tsv, test2.tsv, results.json, results.md (the tables for the report) and two plots.

Test 1, does a salmon model predict how open trout peaks are? Pearson (and Spearman) r between log(1 + observed
count) and the predicted log count, as ChromBPNet's counts r:
  - salmon peaks, each predicted by the fold that held its chromosome out ("held out"; ChromBPNet's own test r, from
    its QC, alongside) and by the other four folds ("seen", the mean of their r);
  - trout peaks, by each fold (the mean and range of the five r), and split by the peak's salmon ortholog in the
    comparison table: a trout peak whose summit lies in a trout copy's aligned stretch has the salmon copy of that
    pair as its ortholog (Omyk_A: Ssal_A; Omyk_B: Ssal_B). For these, the fold that held the ortholog's chromosome
    out against the other four: if the models do better where they saw the ortholog, part of the transfer is
    memory of the salmon sequence rather than learnt rules.

Test 2, does the model pick the open copy? For each pair discordant in a tissue (one copy open there, the other not),
each copy's bias-free prediction by its window's fold: right when the open copy's predicted count is higher (ties
count half). Accuracy for each direction (which copy is open) and their mean, the balanced accuracy, with a bootstrap
95% interval (pairs resampled within each direction). Pairs with an N in either window are left out. Alongside:
  - the other tissue's model on the same pairs (tissue specificity);
  - baselines that know no model: the copy with the higher GC fraction, or more CpGs, in its central 1,000 bp;
  - the homeolog pairs scored by one fold for both copies (same_fold), and every pair type without LORe blocks.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

FOLDS = 5


def rs(obs, pred):
    y = np.log1p(obs)
    return float(stats.pearsonr(y, pred)[0]), float(stats.spearmanr(y, pred)[0])


def pick(df, folds):
    """Each row's prediction by the fold in folds (an array)."""
    p = df[[f"pred_f{k}" for k in range(FOLDS)]].to_numpy()
    return p[np.arange(len(df)), folds]


def heldout_vs_seen(df, fold):
    """r with each row's held-out fold, and the four seen folds' r (mean, min, max)."""
    out = {"n": int(len(df))}
    if len(df) < 3:
        return out
    out["heldout_pearson"], out["heldout_spearman"] = rs(df["obs"], pick(df, fold))
    seen = [rs(df["obs"], pick(df, (fold + j) % FOLDS)) for j in range(1, FOLDS)]
    out["seen_pearson"] = float(np.mean([s[0] for s in seen]))
    out["seen_pearson_min"], out["seen_pearson_max"] = float(min(s[0] for s in seen)), float(max(s[0] for s in seen))
    out["seen_spearman"] = float(np.mean([s[1] for s in seen]))
    return out


def per_fold(df):
    r = [rs(df["obs"], df[f"pred_f{k}"]) for k in range(FOLDS)]
    ens = rs(df["obs"], df[[f"pred_f{k}" for k in range(FOLDS)]].mean(axis=1))
    return {"n": int(len(df)), "pearson": float(np.mean([x[0] for x in r])),
            "pearson_min": float(min(x[0] for x in r)), "pearson_max": float(max(x[0] for x in r)),
            "spearman": float(np.mean([x[1] for x in r])), "five_fold_mean_pearson": ens[0]}


def map_trout(peaks, windows, pairs, model):
    """Each trout peak's salmon ortholog from the copy whose aligned stretch holds its summit."""
    seg = windows[windows["genome"] == "trout"][["window", "copy", "chrom", "seg_start", "seg_end", "fold",
                                                 "fold_from"]].copy()
    ortho = pairs[pairs["type"].isin(["ortholog_A", "ortholog_B"])]
    salmon_open = pd.Series(ortho[f"open1_{model}"].to_numpy(), index=ortho["w2"].to_numpy())
    seg["salmon_open"] = seg["window"].map(salmon_open)  # NaN: the block has no salmon copy of that pair
    peaks = peaks.copy()
    peaks["class"], peaks["ortholog_fold"] = "no_ortholog", -1
    for c, sp in peaks.groupby("chrom"):
        s = seg[seg["chrom"] == c].sort_values("seg_start")
        if s.empty:
            continue
        starts, ends = s["seg_start"].to_numpy(), s["seg_end"].to_numpy()
        longest = int((ends - starts).max())
        for i, x in zip(sp.index, sp["summit"].to_numpy()):
            lo, hi = np.searchsorted(starts, x - longest, "left"), np.searchsorted(starts, x, "right")
            hit = [j for j in range(lo, hi) if ends[j] > x]
            if not hit:
                continue
            h = s.iloc[hit]
            own = h[h["fold_from"] == h["copy"].str.replace("Omyk", "Ssal")]  # the ortholog itself sets the fold
            if own.empty:
                peaks.at[i, "class"] = "ortholog_unknown"
            elif own["fold"].nunique() > 1 or own["salmon_open"].nunique() > 1:
                peaks.at[i, "class"] = "ortholog_ambiguous"
            else:
                peaks.at[i, "class"] = "ortholog_open" if own["salmon_open"].iloc[0] == 1 else "ortholog_closed"
                peaks.at[i, "ortholog_fold"] = int(own["fold"].iloc[0])
    return peaks


def test1(top, model, fold_of, run_dir):
    s = pd.read_csv(os.path.join(top, "predictions", model, "peaks_salmon.tsv.gz"), sep="\t")
    t = pd.read_csv(os.path.join(top, "predictions", model, "peaks_trout.tsv.gz"), sep="\t")
    windows = pd.read_csv(os.path.join(top, "pairs", "windows.tsv.gz"), sep="\t")
    pairs = pd.read_csv(os.path.join(top, "pairs", "pairs.tsv.gz"), sep="\t")
    res = {"salmon": heldout_vs_seen(s, s["chrom"].map(fold_of).to_numpy()),
           "trout_all": per_fold(t)}
    own = []
    for k in range(FOLDS):
        f = os.path.join(run_dir, model, f"fold_{k}", "qc", "evaluation", "chrombpnet_metrics.json")
        if os.path.exists(f):
            own.append(json.load(open(f))["counts_metrics"]["peaks"]["pearsonr"])
    if own:
        res["salmon"]["chrombpnet_test_pearson"] = float(np.mean(own))
        res["salmon"]["chrombpnet_test_pearson_min"], res["salmon"]["chrombpnet_test_pearson_max"] = min(own), max(own)
    t = map_trout(t, windows, pairs, model)
    res["trout_classes"] = {c: int(n) for c, n in t["class"].value_counts().items()}
    for c in ("ortholog_open", "ortholog_closed"):
        sub = t[t["class"] == c]
        res[f"trout_{c}"] = heldout_vs_seen(sub, sub["ortholog_fold"].to_numpy())
    res["trout_no_ortholog"] = per_fold(t[t["class"] == "no_ortholog"])
    # every trout peak by a fold that never saw its salmon ortholog: the ortholog's held-out fold where the table
    # gives one, else the folds in turn (a peak without an ortholog in the table has nothing to leak)
    mapped = t["class"].isin(["ortholog_open", "ortholog_closed"]).to_numpy()
    leakfree = np.where(mapped, t["ortholog_fold"].to_numpy(), np.arange(len(t)) % FOLDS)
    p, sp = rs(t["obs"], pick(t, leakfree))
    res["trout_leakfree"] = {"n": int(len(t)), "pearson": p, "spearman": sp}
    # the same mix of folds, for comparison: the folds in turn for every peak, and the ortholog's next fold (one that
    # saw it) where the table gives one
    res["trout_folds_in_turn"] = {"n": int(len(t)), "pearson": rs(t["obs"], pick(t, np.arange(len(t)) % FOLDS))[0]}
    seen = np.where(mapped, (t["ortholog_fold"].to_numpy() + 1) % FOLDS, np.arange(len(t)) % FOLDS)
    res["trout_ortholog_seen"] = {"n": int(len(t)), "pearson": rs(t["obs"], pick(t, seen))[0]}
    res["observed_median"] = {"salmon": float(s["obs"].median()), "trout": float(t["obs"].median())}
    # each class's openness, observed and predicted (the fold above), on the log scale
    pred = pick(t, leakfree)
    res["trout_class_levels"] = {c: {"n": int(g.size), "mean_log1p_observed": float(np.log1p(t["obs"].to_numpy()[g]).mean()),
                                     "mean_predicted": float(pred[g].mean())}
                                 for c in ("ortholog_open", "ortholog_closed", "no_ortholog")
                                 for g in [np.flatnonzero((t["class"] == c).to_numpy())]}
    return res, s, t


def balanced(c1, c2, rounds, rng):
    """Balanced accuracy of two directions' right/wrong (1, 0.5, 0) arrays, with a bootstrap 95% interval."""
    a1, a2 = c1.mean() if c1.size else np.nan, c2.mean() if c2.size else np.nan
    bal = np.nanmean([a1, a2])
    if c1.size == 0 or c2.size == 0:
        return float(a1), float(a2), float(bal), np.nan, np.nan
    boot = np.array([(c1[rng.integers(0, c1.size, c1.size)].mean() + c2[rng.integers(0, c2.size, c2.size)].mean()) / 2
                     for _ in range(rounds)])
    return float(a1), float(a2), float(bal), float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))


def right(open_v, closed_v):
    return (open_v > closed_v) + 0.5 * (open_v == closed_v)


def test2(top, models, rounds, seed):
    pairs = pd.read_csv(os.path.join(top, "pairs", "pairs.tsv.gz"), sep="\t")
    pred = {m: pd.read_csv(os.path.join(top, "predictions", m, "windows.tsv.gz"), sep="\t").set_index("window")
            for m in models}
    feat = pred[models[0]][["gc", "cpg", "n"]]
    rng = np.random.default_rng(seed)
    rows = []
    for tis in models:
        d = pairs[pairs[f"discordant_{tis}"] == 1].copy()
        d = d[(d["w1"].map(feat["n"]) == 0) & (d["w2"].map(feat["n"]) == 0)]
        one_open = (d[f"open1_{tis}"] == 1).to_numpy()
        w_open = np.where(one_open, d["w1"], d["w2"])
        w_closed = np.where(one_open, d["w2"], d["w1"])
        subsets = {"all": np.ones(len(d), bool), "no_lore": (d["lore"] == 0).to_numpy(),
                   "same_fold": (d["fold1"] == d["fold2"]).to_numpy()}
        scorers = {f"model_{m}": pred[m]["pred"] for m in models}
        scorers["gc"], scorers["cpg"] = feat["gc"], feat["cpg"]
        for typ in d["type"].unique():
            is_t = (d["type"] == typ).to_numpy()
            for sub, keep in subsets.items():
                if sub == "same_fold" and not typ.startswith("homeolog"):
                    continue  # an ortholog pair's two copies always share a fold
                sel = is_t & keep
                for name, v in scorers.items():
                    po, pc = v.reindex(w_open[sel]).to_numpy(), v.reindex(w_closed[sel]).to_numpy()
                    c = right(po, pc)
                    d1, d2 = one_open[sel], ~one_open[sel]
                    a1, a2, bal, lo, hi = balanced(c[d1], c[d2], rounds, rng)
                    row = {"tissue": tis, "type": typ, "subset": sub, "scorer": name, "pairs": int(sel.sum()),
                           "copy1_open": int(d1.sum()), "copy2_open": int(d2.sum()),
                           "accuracy_copy1_open": a1, "accuracy_copy2_open": a2, "balanced_accuracy": bal,
                           "ci_low": lo, "ci_high": hi, "accuracy": float(c.mean()) if c.size else np.nan}
                    if name.startswith("model_"):
                        row["median_log2_open_over_closed"] = float(np.median(po - pc) / np.log(2)) if c.size else np.nan
                    rows.append(row)
    return pd.DataFrame(rows)


def fmt(x, d=3):
    return "" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{d}f}"


def markdown(t1, t2, models):
    out = ["## Test 1: counts r on peaks (Pearson; log(1 + observed) against the predicted log count)", "",
           "| model | salmon, held out | salmon, seen | ChromBPNet's test r | trout, any fold (range) | "
           "trout, no fold saw the ortholog (same mix, ortholog seen) | trout, ortholog open in salmon: held out / seen | "
           "ortholog closed: held out / seen | trout, no ortholog in the table |",
           "|---|---|---|---|---|---|---|---|---|"]
    for m in models:
        r = t1[m]
        s, ta, o, c, no = r["salmon"], r["trout_all"], r["trout_ortholog_open"], r["trout_ortholog_closed"], \
            r["trout_no_ortholog"]
        out.append(f"| {m} | {fmt(s.get('heldout_pearson'))} (n {s['n']:,}) | {fmt(s.get('seen_pearson'))} | "
                   f"{fmt(s.get('chrombpnet_test_pearson'))} | {fmt(ta['pearson'])} ({fmt(ta['pearson_min'])}-"
                   f"{fmt(ta['pearson_max'])}; n {ta['n']:,}) | {fmt(r['trout_leakfree']['pearson'])} "
                   f"({fmt(r['trout_ortholog_seen']['pearson'])}) | "
                   f"{fmt(o.get('heldout_pearson'))} / "
                   f"{fmt(o.get('seen_pearson'))} (n {o['n']:,}) | {fmt(c.get('heldout_pearson'))} / "
                   f"{fmt(c.get('seen_pearson'))} (n {c['n']:,}) | {fmt(no['pearson'])} (n {no['n']:,}) |")
    out += ["", "Trout peaks by their salmon ortholog: mean log(1 + observed count) and mean predicted log count "
            "(each peak by a fold that never saw its ortholog):", "",
            "| model | ortholog open in salmon | ortholog closed in salmon | no ortholog in the table |",
            "|---|---|---|---|"]
    for m in models:
        lv = t1[m]["trout_class_levels"]
        out.append(f"| {m} | " + " | ".join(
            f"{fmt(lv[c]['mean_log1p_observed'], 2)} / {fmt(lv[c]['mean_predicted'], 2)} (n {lv[c]['n']:,})"
            for c in ("ortholog_open", "ortholog_closed", "no_ortholog")) + " |")
    out += ["", "## Test 2: balanced accuracy at picking the open copy (95% bootstrap interval)", ""]
    for tis in models:
        out += [f"### Pairs discordant in {tis}", "",
                "| pair type | subset | pairs (copy 1 open / copy 2 open) | " +
                " | ".join(f"{m} model" for m in models) + f" | {tis} model when copy 1 / copy 2 is open | GC | CpG | "
                f"median log2 open/closed ({tis} model) |",
                "|---|---|---|" + "---|" * (len(models) + 4)]
        sub = t2[t2["tissue"] == tis]
        for (typ, ss), g in sub.groupby(["type", "subset"], sort=False):
            g = g.set_index("scorer")
            cells = [f"{fmt(g.at[f'model_{m}', 'balanced_accuracy'])} ({fmt(g.at[f'model_{m}', 'ci_low'])}-"
                     f"{fmt(g.at[f'model_{m}', 'ci_high'])})" for m in models]
            first = g.iloc[0]
            out.append(f"| {typ} | {ss} | {first['pairs']:,} ({first['copy1_open']:,} / {first['copy2_open']:,}) | "
                       + " | ".join(cells) + f" | {fmt(g.at[f'model_{tis}', 'accuracy_copy1_open'])} / "
                       f"{fmt(g.at[f'model_{tis}', 'accuracy_copy2_open'])} | {fmt(g.at['gc', 'balanced_accuracy'])} | "
                       f"{fmt(g.at['cpg', 'balanced_accuracy'])} | "
                       f"{fmt(g.at[f'model_{tis}', 'median_log2_open_over_closed'], 2)} |")
        out.append("")
    return "\n".join(out) + "\n"


def plots(out, models, frames, t2, fold_of):
    fig, axes = plt.subplots(len(models), 2, figsize=(9, 4.2 * len(models)), squeeze=False)
    for i, m in enumerate(models):
        s, t = frames[m]
        s0 = s[s["chrom"].map(fold_of) == 0]
        for ax, df, title in ((axes[i, 0], s0, f"{m} model, salmon {m.lower()} peaks held out by fold 0"),
                              (axes[i, 1], t, f"{m} model fold 0, trout {m.lower()} peaks")):
            y = np.log1p(df["obs"])
            ax.hexbin(df["pred_f0"], y, gridsize=60, bins="log", cmap="viridis", mincnt=1)
            ax.set_title(f"{title}\nr {stats.pearsonr(y, df['pred_f0'])[0]:.3f}, n {len(df):,}", fontsize=9)
            ax.set_xlabel("predicted log count")
            ax.set_ylabel("log(1 + observed count)")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "test1_scatter.png"), dpi=130)
    plt.close(fig)

    sub = t2[t2["subset"] == "all"]
    types = list(dict.fromkeys(sub["type"]))
    scorers = [f"model_{m}" for m in models] + ["gc", "cpg"]
    fig, axes = plt.subplots(1, len(models), figsize=(6 * len(models), 4), squeeze=False)
    for ax, tis in zip(axes[0], models):
        g = sub[sub["tissue"] == tis].set_index(["type", "scorer"])
        x = np.arange(len(types))
        wdt = 0.8 / len(scorers)
        for j, sc in enumerate(scorers):
            v = [g.loc[(ty, sc), "balanced_accuracy"] for ty in types]
            lo = [g.loc[(ty, sc), "balanced_accuracy"] - g.loc[(ty, sc), "ci_low"] for ty in types]
            hi = [g.loc[(ty, sc), "ci_high"] - g.loc[(ty, sc), "balanced_accuracy"] for ty in types]
            ax.bar(x + (j - (len(scorers) - 1) / 2) * wdt, v, wdt, yerr=[lo, hi],
                   label=sc.replace("model_", "") + (" model" if sc.startswith("model_") else " baseline"))
        ax.axhline(0.5, color="grey", lw=0.8, ls="--")
        ax.set_xticks(x)
        ax.set_xticklabels(types, fontsize=8)
        ax.set_ylim(0.4, 1)
        ax.set_ylabel("balanced accuracy (open copy predicted higher)")
        ax.set_title(f"pairs discordant in {tis.lower()}", fontsize=10)
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "test2_accuracy.png"), dpi=130)
    plt.close(fig)


def main():
    top, models, folds_path, run_dir, rounds, seed = sys.argv[1:7]
    models, rounds, seed = models.split(","), int(rounds), int(seed)
    out = os.path.join(top, "results")
    os.makedirs(out, exist_ok=True)
    folds = pd.read_csv(folds_path, sep="\t")
    fold_of = {c: int(k) for k, test in zip(folds["fold"], folds["test"]) for c in test.split(",")}
    t1, frames = {}, {}
    for m in models:
        r, s, t = test1(top, m, fold_of, run_dir)
        t1[m], frames[m] = r, (s, t)
        t.to_csv(os.path.join(out, f"trout_peaks_{m}.tsv.gz"), sep="\t", index=False, float_format="%.5f")
    rows = []
    for m, r in t1.items():
        for part, v in r.items():
            if isinstance(v, dict) and part not in ("trout_classes", "observed_median", "trout_class_levels"):
                rows.append({"model": m, "set": part, **v})
    pd.DataFrame(rows).to_csv(os.path.join(out, "test1.tsv"), sep="\t", index=False, float_format="%.4f")
    t2 = test2(top, models, rounds, seed)
    t2.to_csv(os.path.join(out, "test2.tsv"), sep="\t", index=False, float_format="%.4f")
    with open(os.path.join(out, "results.json"), "w") as f:
        json.dump({"test1": t1, "bootstrap_rounds": rounds, "seed": seed}, f, indent=1)
    md = markdown(t1, t2, models)
    with open(os.path.join(out, "results.md"), "w") as f:
        f.write(md)
    plots(out, models, frames, t2, fold_of)
    print(md)


if __name__ == "__main__":
    main()
