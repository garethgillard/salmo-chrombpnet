"""Predicted ATAC tracks: salmon models over one salmon region and its trout ortholog, against the observed tracks
(scripts/25_crossspecies_tracks.sbatch, 26_crossspecies_tracks_eval.sbatch; reports/step15_crossspecies.md,
"Predicted tracks").

G (2026-12-08): "Run the check for those 3 tissues, Liver, Brain and Gill, on trout. Do for one chromosome region.
Run as well for the salmon orthologous region. Then check if the tracks produce match the liver and brain tracks for
the corresponding species, and between species, and then check if gill does well on trout where we don't have gill
data for that species. Make this a quick test".

Usage (the image's Python):
  python crossspecies_tracks.py predict <release dir> <fold> <models> <species> <FASTA> <chrom.sizes> <region> <out dir>
  python crossspecies_tracks.py eval <settings JSON>

predict (GPU): each model's full model (chrombpnet.h5, with Tn5 bias, as the observed cut-site tracks have it) of
fold <fold>, over <region> (chrom:start-end, 0-based, a multiple of 1,000 bp long) tiled by the 1,000-bp output
windows, each predicted from its 2,114-bp input. Per-base prediction: softmax(profile logits) x exp(log count), the
two strands averaged (the reverse strand's profile flipped back), so each window's predicted total is its count.
  -> <out dir>/<species>.<model>.bw (base resolution, the region only), <species>.windows.tsv.gz (each window's
     start and the non-ACGT bases of its input), run.<species>.json

eval (CPU): settings JSON {"out", "models", "windows" (the pilot's pairs/windows.tsv.gz), "species": {<species>:
{"region", "observed": {tissue: bigWig}, "peaks": {tissue: narrowPeak}, "blacklist"}}}. In 1-kb bins (the output
windows; bins with a non-ACGT input base or on the blacklist left out), each predicted track against each observed one
(Pearson r of log(1 + count), and how well the prediction ranks the bins holding an observed peak summit: AUROC and
average precision); each tissue's observed peaks (r over summit +-500 bp, as ChromBPNet's counts r); and between
species at the aligned blocks of AQUA-FAANG's comparison table whose salmon peak (Ssal_A) is in the salmon region
and whose trout ortholog (Omyk_A) is in the trout region (1 kb around each copy's centre).
  Also each track's contrast (its share in the bins holding a summit of its tissue's peaks) and tissue specificity:
  places with a summit of one tissue's peaks and not the other's, scored by the two models' predicted difference
  (AUROC), along each species' track and at the aligned blocks (labels from the salmon peaks). Bins with no read in
  any observed track (unmappable) are left out too.
  -> bins.tsv, peaks.tsv, contrast.tsv, specificity.tsv, blocks.tsv, blocks_signal.tsv.gz, results.json, results.md,
     tracks.png, match.png, specificity.png, scatter.png
"""
import json
import socket
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

from crossspecies_predict import BATCH, FLANK, HALF_OUT, log, one_hot, read_sizes, sha256

OUT = 2 * HALF_OUT  # 1,000-bp output window = one bin
PAD = FLANK - HALF_OUT  # 557 bp of input beyond the output window on each side
COLOURS = {"Liver": "#a0522d", "Brain": "#4b5bab", "Gill": "#2a9d8f"}


def parse_region(region):
    chrom, rest = region.split(":")
    start, end = (int(x.replace(",", "")) for x in rest.split("-"))
    return chrom, start, end


# ---------------------------------------------------------------------------------------------------------------- predict

def write_bw(path, chrom, size, start, track):
    bw = pyBigWig.open(str(path), "w")
    bw.addHeader([(chrom, size)])
    step = 1_000_000
    for i in range(0, len(track), step):
        bw.addEntries(chrom, start + i, values=track[i:i + step].astype(np.float64), span=1, step=1)
    bw.close()


def cmd_predict(release, fold, models, species, fasta, sizes_path, region, out):
    import pyfaidx
    import tensorflow as tf
    from crossspecies_predict import load_net
    t_start = time.time()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    chrom, start, end = parse_region(region)
    size = read_sizes(sizes_path)[chrom]
    if (end - start) % OUT or start - PAD < 0 or end + PAD > size:
        sys.exit(f"{region}: not a multiple of {OUT} bp long, or its inputs run off {chrom} ({size:,} bp)")
    n_win = (end - start) // OUT
    seq = pyfaidx.Fasta(fasta, as_raw=True, sequence_always_upper=True)[chrom][start - PAD:end + PAD]
    seqs = [seq[i * OUT:i * OUT + 2 * FLANK] for i in range(n_win)]
    other = [len(s) - sum(s.count(b) for b in "ACGT") for s in seqs]
    pd.DataFrame({"start": start + OUT * np.arange(n_win), "n": other}).to_csv(
        out / f"{species}.windows.tsv.gz", sep="\t", index=False)
    log(f"{species} {region}: {n_win:,} windows, {sum(o > 0 for o in other):,} with a non-ACGT input base")
    run = {"species": species, "region": region, "fold": fold, "host": socket.gethostname(),
           "gpus": [d.name for d in tf.config.list_physical_devices("GPU")], "started": time.strftime("%F %T"),
           "files": {}, "seconds": {}}
    for m in models:
        path = Path(release) / m / "folds" / f"fold_{fold}" / "chrombpnet.h5"
        run["files"][str(path.relative_to(release))] = sha256(path)
        net = load_net(str(path))
        t0 = time.time()
        track = np.zeros(end - start, dtype=np.float32)
        for i in range(0, n_win, BATCH):
            x = one_hot(seqs[i:i + BATCH])
            n = len(x)
            logits, lc = net.predict_on_batch(np.ascontiguousarray(np.concatenate([x, x[:, ::-1, ::-1]])))
            logits = np.asarray(logits, dtype=np.float64)
            p = np.exp(logits - logits.max(axis=1, keepdims=True))
            p /= p.sum(axis=1, keepdims=True)
            c = p * np.exp(np.asarray(lc, dtype=np.float64)[:, :1])
            track[i * OUT:(i + n) * OUT] = (0.5 * (c[:n] + c[n:, ::-1])).reshape(-1)
        write_bw(out / f"{species}.{m}.bw", chrom, size, start, track)
        run["seconds"][m] = round(time.time() - t0, 1)
        log(f"  {m}: {n_win:,} windows x 2 strands in {time.time() - t0:.0f} s -> {species}.{m}.bw")
        del net
        tf.keras.backend.clear_session()
    run["finished"] = time.strftime("%F %T")
    run["total_seconds"] = round(time.time() - t_start, 1)
    (out / f"run.{species}.json").write_text(json.dumps(run, indent=1) + "\n")


# ------------------------------------------------------------------------------------------------------------------- eval

def bin_sums(path, chrom, start, end):
    bw = pyBigWig.open(str(path))
    v = bw.stats(chrom, start, end, type="sum", nBins=(end - start) // OUT, exact=True)
    bw.close()
    return np.array([0.0 if x is None else x for x in v])


def interval_sums(path, chrom, starts, ends):
    bw = pyBigWig.open(str(path))
    v = [bw.stats(chrom, int(a), int(b), type="sum", exact=True)[0] for a, b in zip(starts, ends)]
    bw.close()
    return np.array([0.0 if x is None else x for x in v])


def fine(path, chrom, start, end, nbins):
    bw = pyBigWig.open(str(path))
    v = bw.stats(chrom, int(start), int(end), type="sum", nBins=nbins, exact=True)
    bw.close()
    return np.array([0.0 if x is None else x for x in v])


def blacklist_bins(path, chrom, start, end):
    bad = np.zeros((end - start) // OUT, dtype=bool)
    bl = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    for s, e in bl.loc[(bl.c == chrom) & (bl.e > start) & (bl.s < end), ["s", "e"]].itertuples(index=False):
        bad[max(s - start, 0) // OUT:(min(e, end) - start - 1) // OUT + 1] = True
    return bad


def summits(path, chrom, start, end):
    p = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 9], names=["c", "s", "off"])
    x = (p.s + p.off)[p.c == chrom].to_numpy()
    return np.sort(x[(x >= start) & (x < end)])


def pearson(x, y):
    return float(np.corrcoef(x, y)[0, 1])


def spearman(x, y):
    from scipy.stats import spearmanr
    return float(spearmanr(x, y)[0])


def masked(keep, start, mids):
    """True where the 1 kb around a centre touches a bin left out."""
    a = (np.asarray(mids) - HALF_OUT - start) // OUT
    b = (np.asarray(mids) + HALF_OUT - 1 - start) // OUT
    return ~(keep[a] & keep[b])


def cmd_eval(settings_path):
    from sklearn.metrics import average_precision_score, roc_auc_score
    cfg = json.loads(Path(settings_path).read_text())
    out = Path(cfg["out"])
    models = cfg["models"]
    sp = cfg["species"]
    data, rows_bins, rows_peaks, rows_contrast, rows_spec, excluded = {}, [], [], [], [], {}
    for s, c in sp.items():
        chrom, start, end = parse_region(c["region"])
        obs = {t: bin_sums(p, chrom, start, end) for t, p in c["observed"].items()}
        pred = {m: bin_sums(out / f"{s}.{m}.bw", chrom, start, end) for m in models}
        n_other = pd.read_csv(out / f"{s}.windows.tsv.gz", sep="\t")["n"].to_numpy()
        bl = blacklist_bins(c["blacklist"], chrom, start, end)
        unread = sum(obs.values()) == 0  # no read in any observed track: unmappable here, nothing to compare with
        keep = (n_other == 0) & ~bl & ~unread
        lab, summit_pos = {}, {}
        for t, p in c["peaks"].items():
            summit_pos[t] = summits(p, chrom, start, end)
            lab[t] = np.zeros(len(keep), dtype=bool)
            lab[t][(summit_pos[t] - start) // OUT] = True
        log(f"{s} {c['region']}: {len(keep):,} bins, {int((n_other > 0).sum())} with a non-ACGT base, "
            f"{int(bl.sum())} on the blacklist, {int((unread & ~bl & (n_other == 0)).sum())} more with no read in "
            f"any observed track, {int(keep.sum()):,} kept")
        excluded[s] = {"bins": len(keep), "non_acgt": int((n_other > 0).sum()), "blacklist": int(bl.sum()),
                       "no_read": int((unread & ~bl & (n_other == 0)).sum()), "kept": int(keep.sum())}
        # tissue specificity along the track: bins with a summit of one tissue only, by the two models' difference
        with_peaks = [t for t in c["peaks"] if t in models]
        for i, t1 in enumerate(with_peaks):
            for t2 in with_peaks[i + 1:]:
                o1, o2 = keep & lab[t1] & ~lab[t2], keep & lab[t2] & ~lab[t1]
                d = np.log1p(pred[t1]) - np.log1p(pred[t2])
                y = np.r_[np.ones(o1.sum()), np.zeros(o2.sum())]
                rows_spec.append({"where": f"{s} 1-kb bins", "labels": f"{s} peaks", "first": t1, "second": t2,
                                  "first_only": int(o1.sum()), "second_only": int(o2.sum()),
                                  "scored_by": f"{s} predicted {t1} minus {t2}",
                                  "auroc": float(roc_auc_score(y, np.r_[d[o1], d[o2]]))})
        tracks = {f"predicted {m}": pred[m] for m in models} | {f"observed {t}": obs[t] for t in obs}
        for name, x in tracks.items():  # contrast: how much of the track sits in its tissue's peak-summit bins
            t = name.split()[1]
            if t in lab:
                xs, y = x[keep], lab[t][keep]
                rows_contrast.append({"species": s, "track": name, "summit_bins": int(y.sum()),
                                      "share_in_summit_bins": float(xs[y].sum() / xs.sum()),
                                      "median_summit_bin": float(np.median(xs[y])),
                                      "median_other_bin": float(np.median(xs[~y]))})
        for name, x in tracks.items():
            for t in obs:
                if name == f"observed {t}":
                    continue
                xl, yl, y = np.log1p(x[keep]), np.log1p(obs[t][keep]), lab[t][keep]
                rows_bins.append({"species": s, "track": name, "observed": t, "bins": int(keep.sum()),
                                  "r": pearson(xl, yl), "spearman": spearman(xl, yl),
                                  "auroc": float(roc_auc_score(y, xl)), "ap": float(average_precision_score(y, xl)),
                                  "summit_bins": int(y.sum())})
        for t in obs:
            if t not in models:
                continue
            m = summits(c["peaks"][t], chrom, start + HALF_OUT, end - HALF_OUT)
            m = m[~masked(keep, start, m)]
            o = interval_sums(c["observed"][t], chrom, m - HALF_OUT, m + HALF_OUT)
            q = interval_sums(out / f"{s}.{t}.bw", chrom, m - HALF_OUT, m + HALF_OUT)
            rows_peaks.append({"species": s, "tissue": t, "peaks": len(m), "r": pearson(np.log1p(q), np.log1p(o)),
                               "spearman": spearman(np.log1p(q), np.log1p(o))})
        data[s] = {"chrom": chrom, "start": start, "end": end, "obs": obs, "pred": pred, "keep": keep, "lab": lab,
                   "summits": summit_pos}
    bins = pd.DataFrame(rows_bins)
    peaks = pd.DataFrame(rows_peaks)
    contrast = pd.DataFrame(rows_contrast)

    # between species: the aligned blocks
    S, T = data["salmon"], data["trout"]
    w = pd.read_csv(cfg["windows"], sep="\t", usecols=["block", "copy", "chrom", "start", "open_Liver", "open_Brain"])
    w["mid"] = w["start"] + FLANK
    a = w[(w["copy"] == "Ssal_A") & (w.chrom == S["chrom"]) & (w.mid - HALF_OUT >= S["start"]) &
          (w.mid + HALF_OUT <= S["end"])]
    b = w[(w["copy"] == "Omyk_A") & (w.chrom == T["chrom"]) & (w.mid - HALF_OUT >= T["start"]) &
          (w.mid + HALF_OUT <= T["end"])]
    blk = a[["block", "mid", "open_Liver", "open_Brain"]].merge(b[["block", "mid", "open_Liver", "open_Brain"]],
                                                                on="block", suffixes=("_s", "_t"))
    n_all = len(blk)
    blk = blk[~masked(S["keep"], S["start"], blk.mid_s) & ~masked(T["keep"], T["start"], blk.mid_t)].copy()
    log(f"blocks: {len(a):,} salmon peaks in the region, {n_all:,} with their trout ortholog in the trout region, "
        f"{len(blk):,} kept")
    for s, d, col in (("salmon", S, "mid_s"), ("trout", T, "mid_t")):
        for t, p in sp[s]["observed"].items():
            blk[f"{s}_obs_{t}"] = interval_sums(p, d["chrom"], blk[col] - HALF_OUT, blk[col] + HALF_OUT)
        for m in models:
            blk[f"{s}_pred_{m}"] = interval_sums(out / f"{s}.{m}.bw", d["chrom"], blk[col] - HALF_OUT,
                                                 blk[col] + HALF_OUT)
    blk.to_csv(out / "blocks_signal.tsv.gz", sep="\t", index=False, float_format="%.4g")
    L = {k: np.log1p(blk[k].to_numpy()) for k in blk.columns if "_obs_" in k or "_pred_" in k}
    rows_blocks = []

    def add(tissue, what, x, y):
        rows_blocks.append({"tissue": tissue, "comparison": what, "blocks": len(x), "r": pearson(x, y),
                            "spearman": spearman(x, y)})

    for m in models:
        tr = f"trout_obs_{m}" in L
        if tr:
            add(m, "observed salmon ~ observed trout", L[f"salmon_obs_{m}"], L[f"trout_obs_{m}"])
        add(m, "predicted salmon ~ observed salmon", L[f"salmon_pred_{m}"], L[f"salmon_obs_{m}"])
        if tr:
            add(m, "predicted trout ~ observed trout", L[f"trout_pred_{m}"], L[f"trout_obs_{m}"])
        add(m, "predicted trout ~ observed salmon", L[f"trout_pred_{m}"], L[f"salmon_obs_{m}"])
        add(m, "predicted salmon ~ predicted trout", L[f"salmon_pred_{m}"], L[f"trout_pred_{m}"])
        if tr:
            add(m, "trout minus salmon: predicted ~ observed", L[f"trout_pred_{m}"] - L[f"salmon_pred_{m}"],
                L[f"trout_obs_{m}"] - L[f"salmon_obs_{m}"])
    for m in models:  # each trout prediction against each tissue's salmon track: does trout gill look like gill?
        for t in sp["salmon"]["observed"]:
            add(m, f"predicted trout ~ observed salmon {t}", L[f"trout_pred_{m}"], L[f"salmon_obs_{t}"])
    blocks = pd.DataFrame(rows_blocks)

    # tissue specificity across species: blocks whose salmon peak holds a summit of one tissue only (salmon peaks),
    # scored by the two models' difference on the salmon copy and on the trout copy, and by trout's observed tracks
    def has_summit(pos, mids):
        mids = np.asarray(mids)
        return np.searchsorted(pos, mids + HALF_OUT) > np.searchsorted(pos, mids - HALF_OUT)
    slab = {t: has_summit(S["summits"][t], blk.mid_s) for t in S["summits"]}
    with_peaks = [t for t in S["summits"] if t in models]
    for i, t1 in enumerate(with_peaks):
        for t2 in with_peaks[i + 1:]:
            o1, o2 = slab[t1] & ~slab[t2], slab[t2] & ~slab[t1]
            y = np.r_[np.ones(o1.sum()), np.zeros(o2.sum())]
            scores = {f"salmon predicted {t1} minus {t2}": L[f"salmon_pred_{t1}"] - L[f"salmon_pred_{t2}"],
                      f"trout predicted {t1} minus {t2}": L[f"trout_pred_{t1}"] - L[f"trout_pred_{t2}"]}
            if f"trout_obs_{t1}" in L and f"trout_obs_{t2}" in L:
                scores[f"trout observed {t1} minus {t2}"] = L[f"trout_obs_{t1}"] - L[f"trout_obs_{t2}"]
            for name, d in scores.items():
                rows_spec.append({"where": "aligned blocks", "labels": "salmon peaks", "first": t1, "second": t2,
                                  "first_only": int(o1.sum()), "second_only": int(o2.sum()), "scored_by": name,
                                  "auroc": float(roc_auc_score(y, np.r_[d[o1], d[o2]]))})
    spec = pd.DataFrame(rows_spec)

    for name, df in (("bins", bins), ("peaks", peaks), ("blocks", blocks), ("contrast", contrast),
                     ("specificity", spec)):
        df.to_csv(out / f"{name}.tsv", sep="\t", index=False, float_format="%.4f")
    (out / "results.json").write_text(json.dumps(
        {"bins": rows_bins, "peaks": rows_peaks, "blocks": rows_blocks, "contrast": rows_contrast,
         "specificity": rows_spec, "bins_excluded": excluded, "blocks_in_regions": n_all, "blocks_kept": len(blk),
         "salmon_peaks_in_region": len(a)}, indent=1) + "\n")
    write_md(out, bins, peaks, blocks, contrast, spec, excluded, cfg, n_all, len(blk))
    plot_tracks(out, cfg, data, blk)
    plot_match(out, bins, blocks, models, sp)
    plot_specificity(out, spec)
    plot_scatter(out, data, blk, models, sp)
    log("done")


def write_md(out, bins, peaks, blocks, contrast, spec, excluded, cfg, n_all, n_kept):
    lines = ["# Predicted tracks: results", "",
             f"Salmon {cfg['species']['salmon']['region']}, trout {cfg['species']['trout']['region']}; "
             f"fold {cfg['fold']} models (full, with Tn5 bias).", "",
             "1-kb bins left out: " + "; ".join(
                 f"{s} {e['non_acgt']} with a non-ACGT input base, {e['blacklist']} on the blacklist, "
                 f"{e['no_read']} more with no read in any observed track ({e['kept']:,} of {e['bins']:,} kept)"
                 for s, e in excluded.items()), "",
             "## 1-kb bins: predicted (rows) against observed (columns), Pearson r of log(1 + count)", ""]
    for s in bins.species.unique():
        b = bins[bins.species == s]
        p = b.pivot(index="track", columns="observed", values="r")
        lines += [f"{s}:", "", "| track | " + " | ".join(p.columns) + " |",
                  "|---|" + "---|" * len(p.columns)]
        lines += [f"| {i} | " + " | ".join(f"{v:.3f}" if v == v else "" for v in p.loc[i]) + " |" for i in p.index]
        lines.append("")
    lines += ["## 1-kb bins: ranking the bins with an observed peak summit (AUROC / average precision)", "",
              "| species | track | observed peaks of | AUROC | average precision | summit bins / bins |",
              "|---|---|---|---|---|---|"]
    lines += [f"| {r.species} | {r.track} | {r.observed} | {r.auroc:.3f} | {r.ap:.3f} | {r.summit_bins:,} / {r.bins:,} |"
              for r in bins.itertuples()]
    lines += ["", "## Observed peaks (summit +-500 bp)", "", "| species | tissue | peaks | r | Spearman |",
              "|---|---|---|---|---|"]
    lines += [f"| {r.species} | {r.tissue} | {r.peaks:,} | {r.r:.3f} | {r.spearman:.3f} |" for r in peaks.itertuples()]
    lines += ["", "## Contrast: share of each track in the 1-kb bins holding a peak summit of its tissue", "",
              "| species | track | summit bins | share of the track's count | median count, summit bins / others |",
              "|---|---|---|---|---|"]
    lines += [f"| {r.species} | {r.track} | {r.summit_bins:,} | {r.share_in_summit_bins:.3f} | "
              f"{r.median_summit_bin:.1f} / {r.median_other_bin:.1f} |" for r in contrast.itertuples()]
    lines += ["", "## Tissue specificity: places open in one tissue only, scored by the two models' difference "
              "(AUROC; 0.5 = no tissue signal)", "",
              "| where | labels | first only / second only | scored by | AUROC |", "|---|---|---|---|---|"]
    lines += [f"| {r.where} | {r.labels} | {r.first} {r.first_only:,} / {r.second} {r.second_only:,} | {r.scored_by} | "
              f"{r.auroc:.3f} |" for r in spec.itertuples()]
    lines += ["", f"## Between species: aligned blocks ({n_kept:,} of {n_all:,} kept)", "",
              "| tissue | comparison | blocks | r | Spearman |", "|---|---|---|---|---|"]
    lines += [f"| {r.tissue} | {r.comparison} | {r.blocks:,} | {r.r:.3f} | {r.spearman:.3f} |"
              for r in blocks.itertuples()]
    (out / "results.md").write_text("\n".join(lines) + "\n")


def plot_tracks(out, cfg, data, blk, width=200_000, binsize=100):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    S, T = data["salmon"], data["trout"]
    width = min(width, S["end"] - S["start"])
    nbins = width // binsize
    # the salmon window with the most aligned blocks (25-kb steps), and its trout image by a line through them
    best, w0 = -1, S["start"]
    for x in range(S["start"], S["end"] - width + 1, 25_000):
        n = int(((blk.mid_s >= x) & (blk.mid_s < x + width)).sum())
        if n > best:
            best, w0 = n, x
    w1 = w0 + width
    inw = blk[(blk.mid_s >= w0) & (blk.mid_s < w1)]
    fit = inw if len(inw) >= 10 else blk
    slope, icpt = np.polyfit(fit.mid_s, fit.mid_t, 1)
    t0, t1 = sorted([icpt + slope * w0, icpt + slope * w1])
    t0, t1 = int(max(t0, T["start"])), int(min(t1, T["end"]))
    rev = slope < 0
    models = cfg["models"]
    rows = []
    for m in models:
        if m in cfg["species"]["salmon"]["observed"]:
            rows.append(("salmon", "observed", m))
        rows.append(("salmon", "predicted", m))
    rows.append(("link", None, None))
    for m in models:
        rows.append(("trout", "observed", m))
        rows.append(("trout", "predicted", m))
    heights = [2.2 if r[0] == "link" else 1 for r in rows]
    fig_h = 0.8 * sum(heights) + 1.4
    fig, axes = plt.subplots(len(rows), 1, figsize=(13, fig_h), gridspec_kw={"height_ratios": heights})
    fig.subplots_adjust(left=0.14, right=0.95, top=1 - 0.8 / fig_h, bottom=0.55 / fig_h, hspace=0.15)
    out_dir = Path(out)
    for ax, (s, kind, m) in zip(axes, rows):
        if s == "link":
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            ax.axis("off")
            for r in inw.itertuples():
                xs = (r.mid_s - w0) / (w1 - w0)
                xt = (t1 - r.mid_t) / (t1 - t0) if rev else (r.mid_t - t0) / (t1 - t0)
                if 0 <= xt <= 1:
                    ax.plot([xs, xt], [1, 0], color="0.6", lw=0.5)
            ax.text(0.5, 0.5, f"{len(inw)} aligned blocks (salmon peak and its trout ortholog)", ha="center",
                    va="center", fontsize=9, color="0.3", bbox={"fc": "white", "ec": "none", "alpha": 0.8})
            continue
        d = data[s]
        a, b = (w0, w1) if s == "salmon" else (t0, t1)
        nb = nbins if s == "salmon" else max(int(nbins * (t1 - t0) / width), 10)
        x = np.linspace(a, b, nb, endpoint=False) + (b - a) / nb / 2
        if kind == "observed" and m not in cfg["species"][s]["observed"]:
            ax.text(0.5, 0.5, f"no {s} {m.lower()} data", transform=ax.transAxes, ha="center", va="center",
                    fontsize=9, color="0.4")
            ax.set_yticks([])
        else:
            path = cfg["species"][s]["observed"][m] if kind == "observed" else out_dir / f"{s}.{m}.bw"
            y = fine(path, d["chrom"], a, b, nb)
            col = COLOURS.get(m, "k")
            ax.fill_between(x, y, step="mid", color=col, alpha=1.0 if kind == "observed" else 0.45, lw=0)
            top = max(float(np.max(y)), 1e-9)
            ax.set_ylim(0, top * 1.05)
            ax.set_yticks([])
            ax.text(1.002, 0.5, f"{top:,.0f}", transform=ax.transAxes, fontsize=7, va="center", color="0.4")
        ax.set_xlim(a, b)
        if s == "trout" and rev:
            ax.invert_xaxis()
        ax.text(-0.005, 0.5, f"{s} {m} {kind}", transform=ax.transAxes, ha="right", va="center", fontsize=8.5)
        for sp_ in ("top", "right", "left"):
            ax.spines[sp_].set_visible(False)
        last = (s == "salmon" and rows[rows.index((s, kind, m)) + 1][0] == "link") or (ax is axes[-1])
        if last:
            ax.set_xlabel(f"{s} {d['chrom']} (Mb){', reversed' if s == 'trout' and rev else ''}", fontsize=9)
            ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1e6:.2f}"))
        else:
            ax.set_xticklabels([])
    fig.suptitle(f"Salmon {S['chrom']}:{w0:,}-{w1:,} (held out by fold {cfg['fold']}) and its trout ortholog "
                 f"{T['chrom']}:{t0:,}-{t1:,}\nobserved (solid) and predicted (light) Tn5 cut sites in "
                 f"{binsize}-bp bins; each track scaled to its own maximum (right)", fontsize=10,
                 y=1 - 0.12 / fig_h, va="top")
    fig.savefig(out_dir / "tracks.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_match(out, bins, blocks, models, sp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(15, 4.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 0.8, 1.9], wspace=0.45)
    for k, s in enumerate(("salmon", "trout")):
        ax = fig.add_subplot(gs[0, k])
        obs = list(sp[s]["observed"])
        tr = [f"predicted {m}" for m in models] + [f"observed {t}" for t in obs]
        mat = np.full((len(tr), len(obs)), np.nan)
        for i, name in enumerate(tr):
            for j, t in enumerate(obs):
                v = bins[(bins.species == s) & (bins.track == name) & (bins.observed == t)].r
                if len(v):
                    mat[i, j] = v.iloc[0]
        ax.imshow(mat, vmin=0, vmax=1, cmap="viridis", aspect="auto")
        for i in range(len(tr)):
            for j in range(len(obs)):
                if mat[i, j] == mat[i, j]:
                    ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=8.5,
                            color="white" if mat[i, j] < 0.6 else "black")
        ax.set_xticks(range(len(obs)), [f"observed\n{t}" for t in obs], fontsize=8.5)
        ax.set_yticks(range(len(tr)), tr, fontsize=8.5)
        ax.set_title(f"{s}: 1-kb bins, r", fontsize=10)
    ax = fig.add_subplot(gs[0, 2])
    comps = ["observed salmon ~ observed trout", "predicted salmon ~ observed salmon",
             "predicted trout ~ observed trout", "predicted trout ~ observed salmon",
             "predicted salmon ~ predicted trout"]
    cols = ["0.55", "#e9c46a", "#264653", "#e76f51", "#8ab17d"]
    wbar = 0.16
    for k, (cmp_, col) in enumerate(zip(comps, cols)):
        ys = []
        for m in models:
            v = blocks[(blocks.tissue == m) & (blocks.comparison == cmp_)].r
            ys.append(v.iloc[0] if len(v) else np.nan)
        xs = np.arange(len(models)) + (k - 2) * wbar
        ax.bar(xs, ys, wbar, color=col, label=cmp_)
        for x_, y_ in zip(xs, ys):
            if y_ == y_:
                ax.text(x_, y_ + 0.01, f"{y_:.2f}", ha="center", fontsize=7, rotation=90)
            else:
                ax.text(x_, 0.02, "no trout data", ha="center", fontsize=7, rotation=90, color="0.4")
    ax.set_xticks(range(len(models)), models)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("r at aligned blocks (1 kb, log)")
    ax.set_title("between species: salmon peaks and their trout orthologs", fontsize=10)
    ax.legend(fontsize=7.5, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.savefig(Path(out) / "match.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_specificity(out, spec):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    kinds = [("salmon 1-kb bins", "salmon predicted", "along the salmon track: salmon predictions", "#e9c46a"),
             ("trout 1-kb bins", "trout predicted", "along the trout track: trout predictions", "#264653"),
             ("aligned blocks", "salmon predicted", "salmon peaks: salmon predictions", "#f4a261"),
             ("aligned blocks", "trout predicted", "their trout orthologs: trout predictions", "#e76f51"),
             ("aligned blocks", "trout observed", "their trout orthologs: trout's observed data", "0.55")]
    pairs = list(dict.fromkeys(zip(spec["first"], spec["second"])))
    fig, ax = plt.subplots(figsize=(10, 4.6))
    w = 0.16
    for k, (where, by, label, col) in enumerate(kinds):
        ys = []
        for t1, t2 in pairs:
            v = spec[(spec["where"] == where) & (spec["first"] == t1) & (spec["second"] == t2) &
                     spec["scored_by"].str.startswith(by)]
            ys.append(v.auroc.iloc[0] if len(v) else np.nan)
        xs = np.arange(len(pairs)) + (k - 2) * w
        ax.bar(xs, ys, w, color=col, label=label)
        for x_, y_ in zip(xs, ys):
            if y_ == y_:
                ax.text(x_, y_ + 0.01, f"{y_:.2f}", ha="center", fontsize=7, rotation=90)
            else:
                ax.text(x_, 0.52, "no trout gill data", ha="center", fontsize=6.5, rotation=90, color="0.4")
    ax.axhline(0.5, color="0.3", lw=0.8, ls="--")
    ax.set_xticks(range(len(pairs)), [f"{a} only vs {b} only" for a, b in pairs])
    ax.set_ylim(0.45, 1.0)
    ax.set_ylabel("AUROC of the two models' difference")
    ax.set_title("Tissue specificity: do the predictions tell apart places open in one tissue only?\n"
                 "(labels from each species' peaks along the tracks; at aligned blocks, from the salmon peaks)",
                 fontsize=9.5)
    ax.legend(fontsize=7.5, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.savefig(Path(out) / "specificity.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_scatter(out, data, blk, models, sp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    panels = [("salmon", m) for m in models if m in sp["salmon"]["observed"]]
    panels += [("trout", m) for m in models if m in sp["trout"]["observed"]]
    extra = [m for m in models if m not in sp["trout"]["observed"]]
    n = len(panels) + len(extra)
    ncol = 3
    nrow = -(-n // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.9 * nrow), squeeze=False)
    for ax, (s, m) in zip(axes.flat, panels):
        d = data[s]
        x, y = np.log1p(d["pred"][m][d["keep"]]), np.log1p(d["obs"][m][d["keep"]])
        ax.hexbin(x, y, gridsize=60, bins="log", mincnt=1, cmap="viridis")
        ax.set_title(f"{s} {m}: 1-kb bins, r {pearson(x, y):.3f}, n {len(x):,}", fontsize=9)
        ax.set_xlabel("predicted log(1 + count)")
        ax.set_ylabel("observed log(1 + count)")
    for ax, m in zip(list(axes.flat)[len(panels):], extra):
        x, y = np.log1p(blk[f"trout_pred_{m}"]), np.log1p(blk[f"salmon_obs_{m}"])
        ax.hexbin(x, y, gridsize=40, bins="log", mincnt=1, cmap="magma")
        ax.set_title(f"{m}: trout predicted vs salmon observed,\naligned blocks, r {pearson(x, y):.3f}, n {len(x):,}",
                     fontsize=9)
        ax.set_xlabel("trout predicted log(1 + count)")
        ax.set_ylabel("salmon observed log(1 + count)")
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(Path(out) / "scatter.png", dpi=150)
    plt.close(fig)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "predict" and len(sys.argv) == 10:
        _, _, release, fold, models, species, fasta, sizes, region, out = sys.argv
        cmd_predict(release, int(fold), models.split(","), species, fasta, sizes, region, out)
    elif len(sys.argv) == 3 and sys.argv[1] == "eval":
        cmd_eval(sys.argv[2])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
