#!/usr/bin/env python3
"""Step 9: the scorer files of one model, for scripts/chrombpnet_predict.py (AGENTS.md Plan step 7; "What to hand
back to salmo-snp", items 6, 8 and 9). scripts/09_scorer_bundle.sbatch runs it in the ChromBPNet image, with tf2onnx,
onnx and onnxruntime on PYTHONPATH (config.yaml tools.onnx_py39).

Writes <out dir>/, which 07_release.sbatch copies into the model's release as scorer/:
  fold_<k>.onnx      each fold's bias-free model (folds/fold_<k>/chrombpnet_nobias.h5) converted by tf2onnx (opset 13)
  onnx_check.tsv     ONNX against Keras (TensorFlow, CPU) on real windows, per fold: largest differences
  peak_counts.npz    per fold, variant-scorer's predicted counts over the model's training peaks (both strands
                     averaged; the benchmark's <model>.peak_scores.tsv): the reference of the active-allele quantile
  background.npz     |logFC| and JSD of the benchmark's 100,000 random public SNPs (salmo-snp's public pool, seeded
                     sample), each from the fold that held it out (variant-scorer): the reference of the percentiles
  test_variants.tsv  test SNPs with variant-scorer's scores (per fold: 30 random background SNPs and the 10 largest
                     |logFC| of the benchmark), for chrombpnet_predict.py --self-test
  manifest.json      what the scorer reads: lengths, chromosome sizes, folds and their test chromosomes, files and
                     checksums, provenance
  chrombpnet_predict.py  the scorer itself (G, 2026-11-25: "Add the scorer script to the releases under the same
                     licence"; PolyForm Noncommercial 1.0.0, NMBU), the version that passed the check below
Then it scores the test SNPs with the new files, with onnxruntime and with Keras, and fails unless both equal
variant-scorer's scores within the manifest's tolerance.

Usage: python scorer_bundle.py <model> <out dir> <models dir> <bench scores dir> <background.tsv.gz> <folds dir>
       <chrom.sizes> <genome FASTA (chr1-29)> <peaks narrowPeak> <stage dir> <provenance JSON>
"""
import gzip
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

N_RANDOM, N_TOP, N_CHECK, SEED = 30, 10, 64, 1
TOLERANCE = {"ref_counts": 1e-3, "alt_counts": 1e-3, "logfc": 1e-3, "jsd": 1e-3, "active_allele_quantile": 1e-3}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(path, columns):
    """{column: list of text} of a TSV with a header."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        idx = [head.index(c) for c in columns]
        out = {c: [] for c in columns}
        for line in f:
            p = line.rstrip("\n").split("\t")
            for c, i in zip(columns, idx):
                out[c].append(p[i])
    return out


def main(model, out, models, bench, background, folds_dir, chrom_sizes, fasta, peaks, stage, provenance):
    import onnx
    import onnxruntime as ort
    import tensorflow as tf
    import tf2onnx
    tf.config.set_visible_devices([], "GPU")
    out, stage = Path(out), Path(stage)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    sizes = {}
    for line in open(chrom_sizes):
        c, n = line.split()[:2]
        sizes[cp.canonical_chrom(c)] = int(n)
    genome = cp.Genome(fasta)
    peak_rows = [line.rstrip("\n").split("\t") for line in open(peaks)]
    bg = read_tsv(background, ["chrom", "pos", "ref", "alt"])
    bg_ids = {f"{c}_{p}_{r}_{a}" for c, p, r, a in zip(bg["chrom"], bg["pos"], bg["ref"], bg["alt"])}
    print(f"background: {len(bg_ids):,} SNPs in {background}")

    folds, checks, tests, peak_counts, bg_scores = {}, [], [], {}, {"abs_logfc": [], "jsd": []}
    for k in range(5):
        split = json.loads((Path(folds_dir) / f"fold_{k}.json").read_text())
        test = [cp.canonical_chrom(c) for c in split["test"]]
        folds[str(k)] = {"test": sorted(test, key=int),
                         "validation": sorted((cp.canonical_chrom(c) for c in split["valid"]), key=int),
                         "onnx": f"scorer/fold_{k}.onnx", "keras": f"folds/fold_{k}/chrombpnet_nobias.h5"}
        h5 = Path(models) / f"fold_{k}" / "models" / "chrombpnet_nobias.h5"
        net = tf.keras.models.load_model(str(h5), compile=False)
        spec = (tf.TensorSpec((None, 2114, 4), tf.float32, name="sequence"),)
        onnx_path = out / f"fold_{k}.onnx"
        t0 = time.time()
        tf2onnx.convert.from_keras(net, input_signature=spec, opset=13, output_path=str(onnx_path))
        onnx.checker.check_model(str(onnx_path))
        folds[str(k)]["onnx_sha256"] = sha256(onnx_path)
        print(f"fold {k}: {h5} -> {onnx_path} ({onnx_path.stat().st_size / 1e6:.1f} MB, {time.time() - t0:.0f} s)")

        # variant-scorer's benchmark scores of this fold's held-out SNPs
        vs = read_tsv(Path(bench) / f"fold_{k}" / f"{model}.variant_scores.tsv",
                      ["chr", "pos", "allele1", "allele2", "variant_id", "allele1_pred_counts", "allele2_pred_counts",
                       "logfc", "jsd", "active_allele_quantile", "abs_logfc_x_jsd_x_active_allele_quantile"])
        ids = vs["variant_id"]
        in_bg = np.array([i in bg_ids for i in ids])
        logfc = np.array(vs["logfc"], dtype=float)
        jsd = np.array(vs["jsd"], dtype=float)
        bg_scores["abs_logfc"].append(np.abs(logfc[in_bg]))
        bg_scores["jsd"].append(jsd[in_bg])
        pick = list(rng.choice(np.flatnonzero(in_bg), N_RANDOM, replace=False))
        pick += [i for i in np.argsort(-np.abs(logfc)) if i not in pick][:N_TOP]
        for i in pick:
            tests.append({"chrom": cp.canonical_chrom(vs["chr"][i]), "pos": vs["pos"][i], "ref": vs["allele1"][i],
                          "alt": vs["allele2"][i], "fold": str(k), "set": "top |logFC|" if not in_bg[i] else
                          "background", "ref_counts": vs["allele1_pred_counts"][i],
                          "alt_counts": vs["allele2_pred_counts"][i], "logfc": vs["logfc"][i], "jsd": vs["jsd"][i],
                          "active_allele_quantile": vs["active_allele_quantile"][i],
                          "abs_logfc_x_jsd_x_active_allele_quantile":
                              vs["abs_logfc_x_jsd_x_active_allele_quantile"][i]})
        pk = read_tsv(Path(bench) / f"fold_{k}" / f"{model}.peak_scores.tsv", ["peak_score"])["peak_score"]
        peak_counts[f"fold_{k}"] = np.sort(np.array(pk, dtype=np.float32))

        # ONNX against Keras: summit-centred windows of test-chromosome peaks, and the test SNPs' windows
        rows = [r for r in peak_rows if cp.canonical_chrom(r[0]) in test]
        wins = []
        for i in rng.choice(len(rows), N_CHECK, replace=False):
            c, s = cp.canonical_chrom(rows[i][0]), int(rows[i][1]) + int(rows[i][9])
            if 1057 <= s <= sizes[c] - 1057:
                wins.append(genome.fetch(c, s - 1057, s + 1057))
        for t in tests[-(N_RANDOM + N_TOP):]:
            p = int(t["pos"])
            wins.append(genome.fetch(t["chrom"], p - 1 - 1057, p - 1 + 1057))
        x = cp.one_hot(wins)
        k_prof, k_count = net.predict(x, batch_size=32, verbose=0)
        so = ort.SessionOptions()  # explicit threads: within a SLURM job, onnxruntime can't pin threads to all cores
        so.intra_op_num_threads = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
        so.inter_op_num_threads = 1
        sess = ort.InferenceSession(str(onnx_path), so, providers=["CPUExecutionProvider"])
        o = sess.run(None, {sess.get_inputs()[0].name: x})
        o_prof, o_count = (o[0], o[1]) if o[0].shape[-1] == 1000 else (o[1], o[0])
        checks.append({"fold": k, "windows": len(wins),
                       "max_abs_diff_profile_logits": float(np.abs(o_prof - k_prof).max()),
                       "max_abs_diff_log_counts": float(np.abs(o_count - k_count).max()),
                       "max_rel_diff_counts": float(np.abs(np.exp(o_count - k_count) - 1).max())})
        print(f"fold {k}: ONNX against Keras on {len(wins)} windows: "
              + ", ".join(f"{a} {b:.3g}" for a, b in checks[-1].items() if a.startswith("max")))
        tf.keras.backend.clear_session()

    np.savez_compressed(out / "peak_counts.npz", **peak_counts)
    bgz = {k: np.sort(np.concatenate(v)).astype(np.float32) for k, v in bg_scores.items()}
    np.savez_compressed(out / "background.npz", **bgz)
    cols = ["chrom", "pos", "ref", "alt", "fold", "set", "ref_counts", "alt_counts", "logfc", "jsd",
            "active_allele_quantile", "abs_logfc_x_jsd_x_active_allele_quantile"]
    with open(out / "test_variants.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for t in tests:
            f.write("\t".join(str(t[c]) for c in cols) + "\n")
    with open(out / "onnx_check.tsv", "w") as f:
        f.write("\t".join(checks[0]) + "\n")
        for c in checks:
            f.write("\t".join(f"{v:.3g}" if isinstance(v, float) else str(v) for v in c.values()) + "\n")
    prov = json.loads(provenance)
    prov.update({"tf2onnx": tf2onnx.__version__, "onnx": onnx.__version__, "opset": 13,
                 "onnxruntime_checked": ort.__version__, "tensorflow": tf.__version__})
    manifest = {
        "format": 1, "model": model, "version": prov.pop("release_version"), "assembly": "Ssal_v3.1",
        "created": time.strftime("%Y-%m-%d %H:%M:%S"),
        "input_length": 2114, "output_length": 1000,
        "scoring": ("variant-scorer (github.com/kundajelab/variant-scorer, commit 0e1e341) variant_scoring.per_chrom.py "
                    "rules: 2,114-bp window centred on the SNP (1-based pos at 0-based index 1057), ref and alt, both "
                    "strands averaged (counts: mean of exp(log counts); profiles: mean of logits); logfc = log2(alt/ref "
                    "counts); jsd = scipy jensenshannon(softmax(alt), softmax(ref), base 2); allele quantile = "
                    "max(share of peak_counts below the counts, 1/n); active = the larger of the two"),
        "chrom_sizes": {c: sizes[c] for c in sorted(sizes, key=int)},
        "folds": folds,
        "peaks": "training_peaks.narrowPeak.gz",
        "peak_counts": {"file": "scorer/peak_counts.npz", "arrays": "fold_<k>, sorted",
                        "n": {k: int(len(v)) for k, v in peak_counts.items()},
                        "description": "variant-scorer's predicted counts over the training peaks (de-duplicated, "
                                       "within chromosome bounds), both strands averaged, per fold model"},
        "background": {"file": "scorer/background.npz", "arrays": "abs_logfc, jsd, sorted",
                       "n": int(len(bgz["abs_logfc"])),
                       "description": "held-out scores (variant-scorer, each SNP by the fold that held its chromosome "
                                      "out) of the benchmark's 100,000 random public SNPs: a seeded sample of "
                                      "salmo-snp's public pool, release 2026-11-20"},
        "test_variants": {"file": "scorer/test_variants.tsv", "n": len(tests), "tolerance": TOLERANCE,
                          "source": "the benchmark's held-out scoring with variant-scorer 0e1e341 on a GPU "
                                    "(benchmark/scores/<model>/fold_<k>)"},
        "onnx_check": "scorer/onnx_check.tsv",
        "provenance": prov,
        "licence": "PolyForm Noncommercial 1.0.0, copyright NMBU (the release's LICENSE)",
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    shutil.copy(Path(cp.__file__), out / "chrombpnet_predict.py")
    print(f"wrote {out}: " + ", ".join(sorted(p.name for p in out.iterdir())))

    # the new files, staged as a release folder, through the scorer, against variant-scorer's scores
    if stage.exists():
        shutil.rmtree(stage)  # does not follow the scorer link
    (stage / "folds").mkdir(parents=True)
    (stage / "scorer").symlink_to(out.resolve())
    (stage / "training_peaks.narrowPeak.gz").write_bytes(gzip.compress(Path(peaks).read_bytes()))
    for k in range(5):
        (stage / "folds" / f"fold_{k}").mkdir()
        (stage / "folds" / f"fold_{k}" / "chrombpnet_nobias.h5").symlink_to(
            Path(models) / f"fold_{k}" / "models" / "chrombpnet_nobias.h5")
    ok = True
    threads = os.environ.get("SLURM_CPUS_PER_TASK", "4")
    for backend in ("onnx", "keras"):
        ok = cp.main(["--model", str(stage), "--genome", fasta, "--self-test", "--backend", backend,
                      "--threads", threads]) == 0 and ok
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) != 12:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
