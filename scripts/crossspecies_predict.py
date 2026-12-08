"""The cross-species pilot's predictions with one salmon model (scripts/23_crossspecies_predict.sbatch;
reports/step15_crossspecies.md).

Usage (the image's Python, on a GPU):
  python crossspecies_predict.py <model> <release dir> <folds.tsv> <salmon FASTA> <salmon chrom.sizes>
         <salmon peaks> <salmon bigWig> <trout FASTA> <trout chrom.sizes> <trout peaks> <trout bigWig>
         <pairs dir> <peaks per species> <seed> <out dir> [<parts: test1,test2 (default) or one of them>]

The model's five fold models from the release (<release dir>/<model>/folds/fold_<k>/), loaded as ChromBPNet loads
them. Every prediction is the predicted total count of the 1,000-bp output window, both strands averaged (as
variant-scorer averages them), kept as the natural log.

Test 1, accessibility of trout peaks: <peaks per species> peaks sampled (<seed>) from the trout peaks of the model's
tissue and as many from the model's own training peaks; for each, the observed count (the cut-site bigWig summed over
the 1,000 bp around the summit, as ChromBPNet's counts target) and the full model's (chrombpnet.h5, with Tn5 bias)
prediction for a 2,114-bp window centred on the summit, from each of the five folds. Peaks whose window runs off the
chromosome are skipped, as ChromBPNet skips them.
  -> peaks_salmon.tsv.gz, peaks_trout.tsv.gz: chrom start end summit obs pred_f0 .. pred_f4

Test 2, copy pairs (scripts/crossspecies_pairs.py): every window of a pair discordant in any pilot tissue
(windows.tsv.gz needed = 1), scored by the bias-free model (chrombpnet_nobias.h5) of the window's fold; with the GC
fraction and CpG count of the central 1,000 bp and the N count of the whole window, for the baselines and filters.
  -> windows.tsv.gz: window pred gc cpg n

Also run.<part>.json: the model files with their sha256, counts, timings, host and GPU. Test 2 needs no trout inputs
but the genome, so it can run before them.
"""
import hashlib
import json
import os
import socket
import sys
import time

import numpy as np
import pandas as pd
import pyBigWig
import pyfaidx

FLANK = 1057  # input 2,114 bp
HALF_OUT = 500  # output 1,000 bp
BATCH = 256  # sequences per strand and call

ONE_HOT = np.zeros((256, 4), dtype=np.float32)
for _i, _b in enumerate("ACGT"):
    ONE_HOT[ord(_b), _i] = 1  # sequences are upper case; N and anything else stay all zeros


def log(msg):
    print(f"{time.strftime('%F %T')} {msg}", flush=True)


def one_hot(seqs):
    return ONE_HOT[np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8)].reshape(len(seqs), -1, 4)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load_net(path):
    import tensorflow as tf
    from tensorflow.keras.utils import get_custom_objects
    import chrombpnet.training.utils.losses as losses
    get_custom_objects().update({"multinomial_nll": losses.multinomial_nll, "tf": tf})
    return tf.keras.models.load_model(path, compile=False)


def predict(nets, seqs, label):
    """Log predicted counts of each sequence from each net, both strands' counts averaged -> (len(nets), n)."""
    out = np.zeros((len(nets), len(seqs)))
    t0 = time.time()
    step = max(len(seqs) // 10 // BATCH * BATCH, BATCH)
    for i in range(0, len(seqs), BATCH):
        x = one_hot(seqs[i:i + BATCH])
        n = len(x)
        xx = np.ascontiguousarray(np.concatenate([x, x[:, ::-1, ::-1]]))
        for j, net in enumerate(nets):
            _, lc = net.predict_on_batch(xx)
            lc = np.asarray(lc, dtype=np.float64)[:, 0]
            out[j, i:i + n] = np.logaddexp(lc[:n], lc[n:]) - np.log(2)
        if i and i % step == 0:
            log(f"  {label}: {i:,} of {len(seqs):,} ({(i * 2 * len(nets)) / (time.time() - t0):.0f} sequences/s)")
    log(f"  {label}: {len(seqs):,} sequences x {len(nets)} models x 2 strands in {time.time() - t0:.0f} s")
    return out


def read_sizes(path):
    return dict(pd.read_csv(path, sep="\t", header=None, names=["c", "n"]).itertuples(index=False))


def sample_peaks(path, sizes, n, seed):
    p = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 9], names=["chrom", "start", "end", "offset"])
    p["summit"] = p["start"] + p["offset"]
    size = p["chrom"].map(sizes)
    if size.isna().any():
        raise SystemExit(f"{path}: chromosomes not in the chrom.sizes: {sorted(set(p.loc[size.isna(), 'chrom']))}")
    ok = (p["summit"] - FLANK >= 0) & (p["summit"] + FLANK <= size)
    total, kept = len(p), int(ok.sum())
    p = p[ok]
    if len(p) > n:
        p = p.sample(n=n, random_state=seed)
    p = p.sort_values(["chrom", "summit"]).reset_index(drop=True)
    return p[["chrom", "start", "end", "summit"]], {"peaks": total, "in_bounds": kept, "sampled": int(len(p))}


def observed(bw_path, peaks):
    bw = pyBigWig.open(bw_path)
    obs = np.zeros(len(peaks))
    for i, (c, s) in enumerate(zip(peaks["chrom"], peaks["summit"])):
        v = np.array(bw.values(c, int(s) - HALF_OUT, int(s) + HALF_OUT), dtype=np.float64)
        obs[i] = np.nansum(v)
    bw.close()
    return obs


def test1(name, fasta, sizes_path, peaks_path, bw_path, n, seed, full, out):
    peaks, counts = sample_peaks(peaks_path, read_sizes(sizes_path), n, seed)
    fa = pyfaidx.Fasta(fasta, as_raw=True, sequence_always_upper=True)
    seqs = [fa[c][int(s) - FLANK:int(s) + FLANK] for c, s in zip(peaks["chrom"], peaks["summit"])]
    assert all(len(x) == 2 * FLANK for x in seqs)
    peaks["obs"] = observed(bw_path, peaks)
    pred = predict(full, seqs, f"{name} peaks, full models")
    for k in range(len(full)):
        peaks[f"pred_f{k}"] = pred[k]
    peaks.to_csv(os.path.join(out, f"peaks_{name}.tsv.gz"), sep="\t", index=False, float_format="%.5f")
    counts["zero_observed"] = int((peaks["obs"] == 0).sum())
    return counts


def test2(windows_path, fastas, nobias, out):
    w = pd.read_csv(windows_path, sep="\t", usecols=["window", "genome", "chrom", "start", "end", "fold", "needed",
                                                    "in_bounds"])
    w = w[(w["needed"] == 1) & (w["in_bounds"] == 1)].reset_index(drop=True)
    seqs = [None] * len(w)
    for g, fasta in fastas.items():
        fa = pyfaidx.Fasta(fasta, as_raw=True, sequence_always_upper=True)
        for i in np.flatnonzero(w["genome"].to_numpy() == g):
            seqs[i] = fa[w.at[i, "chrom"]][int(w.at[i, "start"]):int(w.at[i, "end"])]
    assert all(s is not None and len(s) == 2 * FLANK for s in seqs)
    mid = slice(FLANK - HALF_OUT, FLANK + HALF_OUT)
    w["gc"] = [(s[mid].count("G") + s[mid].count("C")) / (2 * HALF_OUT) for s in seqs]
    w["cpg"] = [s[mid].count("CG") for s in seqs]
    w["n"] = [s.count("N") for s in seqs]
    w["pred"] = np.nan
    for k, net in enumerate(nobias):
        idx = np.flatnonzero(w["fold"].to_numpy() == k)
        if idx.size:
            w.loc[idx, "pred"] = predict([net], [seqs[i] for i in idx], f"copy windows of fold {k}, bias-free")[0]
    assert not w["pred"].isna().any()
    w[["window", "pred", "gc", "cpg", "n"]].to_csv(os.path.join(out, "windows.tsv.gz"), sep="\t", index=False,
                                                   float_format="%.5f")
    return {"windows": int(len(w)), "by_fold": {int(k): int(v) for k, v in w["fold"].value_counts().items()},
            "with_n": int((w["n"] > 0).sum())}


def main():
    (model, release, folds_path, s_fa, s_sizes, s_peaks, s_bw, t_fa, t_sizes, t_peaks, t_bw, pairs, n, seed,
     out) = sys.argv[1:16]
    parts = sys.argv[16].split(",") if len(sys.argv) > 16 else ["test1", "test2"]
    if set(parts) - {"test1", "test2"}:
        raise SystemExit(f"unknown parts {parts}: test1, test2 or both")
    n, seed = int(n), int(seed)
    os.makedirs(out, exist_ok=True)
    import tensorflow as tf
    gpus = tf.config.list_physical_devices("GPU")
    for g in gpus:
        tf.config.experimental.set_memory_growth(g, True)
    log(f"{model}: {socket.gethostname()}, GPUs {[g.name for g in gpus]}")
    n_folds = len(pd.read_csv(folds_path, sep="\t"))
    kinds = (["chrombpnet"] if "test1" in parts else []) + (["chrombpnet_nobias"] if "test2" in parts else [])
    files = {kind: [os.path.join(release, model, "folds", f"fold_{k}", f"{kind}.h5") for k in range(n_folds)]
             for kind in kinds}
    nets = {kind: [load_net(p) for p in ps] for kind, ps in files.items()}
    log(f"loaded {', '.join(f'{len(v)} {k}' for k, v in nets.items())} fold models")
    for part in parts:
        run = {"model": model, "part": part, "host": socket.gethostname(), "gpus": [g.name for g in gpus],
               "started": time.strftime("%F %T"), "peaks_per_species": n, "seed": seed}
        t0 = time.time()
        if part == "test1":
            run["files"] = {os.path.relpath(p, release): sha256(p) for p in files["chrombpnet"]}
            run["salmon"] = test1("salmon", s_fa, s_sizes, s_peaks, s_bw, n, seed, nets["chrombpnet"], out)
            run["trout"] = test1("trout", t_fa, t_sizes, t_peaks, t_bw, n, seed, nets["chrombpnet"], out)
        else:
            run["files"] = {os.path.relpath(p, release): sha256(p) for p in files["chrombpnet_nobias"]}
            run["windows"] = test2(os.path.join(pairs, "windows.tsv.gz"), {"salmon": s_fa, "trout": t_fa},
                                   nets["chrombpnet_nobias"], out)
        run["seconds"] = round(time.time() - t0)
        run["finished"] = time.strftime("%F %T")
        with open(os.path.join(out, f"run.{part}.json"), "w") as f:
            json.dump(run, f, indent=1)
        log(json.dumps({k: v for k, v in run.items() if k != "files"}))


if __name__ == "__main__":
    main()
