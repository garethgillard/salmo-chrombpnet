"""Quick QC of a ChromBPNet model, also while it is still training: ChromBPNet's own QC steps (as in its
`chrombpnet qc`), on the latest checkpoint, with contribution scores on a sample of test-chromosome peaks so that
it finishes in well under an hour.

  1. Copy the training run's checkpoint (models/chrombpnet.h5, the best epoch so far) and take the bias-free model
     out of it (the "model_wo_bias" layer, as ChromBPNet's save_model_without_bias does at the end of training).
  2. Test metrics: predictions on the fold's test chromosomes (peaks and background regions), counts Pearson r and
     profile JSD (ChromBPNet's predict).
  3. Tn5 bias left in the bias-free model: marginal footprints of ChromBPNet's five Tn5 motifs inserted into
     <n footprint> random test background regions (ChromBPNet's marginal_footprinting; max_bias_response.txt).
     Small = bias removed.
  4. What the bias-free model learnt: profile contribution scores on <n> random test-chromosome peaks, then
     TF-MoDISco (modisco motifs, modisco report against ChromBPNet's motif database).

Full QC (scripts/04_full_qc.sbatch) sets two environment variables:
  QC_PEAK_SET=all  contribution scores on <n> random peaks from all chromosomes, as `chrombpnet qc` does (30,000,
                   random_state 1234); the default "test" samples test-chromosome peaks only.
  QC_MODISCO=0     stop after the contribution scores; TF-MoDISco then runs on CPU (scripts/04_modisco.sbatch), so
                   the GPU is not held for hours.
  QC_CONTRIB=0     stop after the Tn5 footprints (no contribution scores, no TF-MoDISco): the per-fold QC of the
                   full run (scripts/05_train.sbatch), which computes motifs for one fold per condition only.

Usage, inside the image (GPU or CPU):
  python quick_qc.py <training run dir> <output dir> <bigwig> <genome> <chrom sizes> <fold json> <nonpeaks>
                     [n peaks, default 500] [n footprint regions, default 4000]
Writes <output dir>/summary.json and the usual evaluation/ files.
"""
import copy
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

run_dir, out_dir, bigwig, genome, sizes, fold_json, nonpeaks = sys.argv[1:8]
n_peaks = int(sys.argv[8]) if len(sys.argv) > 8 else 500
n_footprint = int(sys.argv[9]) if len(sys.argv) > 9 else 4000
peak_set = os.environ.get("QC_PEAK_SET", "test")
run_modisco = os.environ.get("QC_MODISCO", "1") != "0"
run_contrib = os.environ.get("QC_CONTRIB", "1") != "0"
os.makedirs(os.path.join(out_dir, "evaluation"), exist_ok=True)
os.makedirs(os.path.join(out_dir, "auxiliary"), exist_ok=True)
t0 = time.time()
summary = {"run": run_dir, "started": time.strftime("%Y-%m-%d %H:%M:%S"), "peak_set": peak_set}

import tensorflow as tf  # noqa: E402
from tensorflow.keras.models import Model, load_model  # noqa: E402
from tensorflow.keras.utils import get_custom_objects  # noqa: E402

import chrombpnet.training.utils.losses as losses  # noqa: E402
from chrombpnet.data import DefaultDataFile, get_default_data_path  # noqa: E402

get_custom_objects().update({"multinomial_nll": losses.multinomial_nll, "tf": tf})

# 1. checkpoint and bias-free model
ckpt = os.path.join(out_dir, "chrombpnet_checkpoint.h5")
for attempt in range(6):          # the training job may be writing the checkpoint right now
    shutil.copy(os.path.join(run_dir, "models", "chrombpnet.h5"), ckpt)
    try:
        model = load_model(ckpt)
        break
    except Exception as e:  # noqa: BLE001
        print("checkpoint not readable yet:", e)
        time.sleep(30)
else:
    raise SystemExit("could not read the checkpoint")
nb_layer = model.get_layer("model_wo_bias")
nobias = Model(inputs=nb_layer.inputs, outputs=[nb_layer.output[0], nb_layer.output[1]])
nb = os.path.join(out_dir, "chrombpnet_nobias_checkpoint.h5")
nobias.save(nb)
log = os.path.join(run_dir, "logs", "chrombpnet.log")          # after training
if not os.path.isfile(log):
    log = os.path.join(run_dir, "models", "chrombpnet.log")    # while it trains
if os.path.isfile(log):
    h = pd.read_csv(log)
    summary["epochs_done"] = int(len(h))
    summary["best_epoch"] = int(h["val_loss"].idxmin()) + 1
    summary["best_val_loss"] = float(h["val_loss"].min())
print("checkpoint:", summary.get("epochs_done"), "epochs done, best", summary.get("best_epoch"))

# ChromBPNet's own argument set for its qc command, then its qc steps
import chrombpnet.parsers as parsers  # noqa: E402
sys.argv = ["chrombpnet", "qc", "-bw", bigwig, "-cm", ckpt, "-cmb", nb, "-g", genome, "-c", sizes, "-o", out_dir,
            "-d", "ATAC", "-p", os.path.join(run_dir, "auxiliary", "filtered.peaks.bed"), "-n", nonpeaks,
            "-fl", fold_json]
args = parsers.read_parser()
args.inputlen = int(model.input_shape[1])
args.outputlen = int(model.output_shape[0][1])

# 2. test metrics (peaks and background regions on the test chromosomes)
import chrombpnet.training.predict as predict  # noqa: E402
a = copy.deepcopy(args)
a.output_prefix = os.path.join(out_dir, "evaluation", "chrombpnet")
a.model_h5 = ckpt
a.peaks = os.path.join(run_dir, "auxiliary", "filtered.peaks.bed")
a.nonpeaks = os.path.join(run_dir, "auxiliary", "filtered.nonpeaks.bed")
predict.main(a)
summary["metrics"] = json.load(open(a.output_prefix + "_metrics.json"))
bias_metrics = os.path.join(run_dir, "evaluation", "bias_metrics.json")
if os.path.isfile(bias_metrics):
    summary["bias_model_in_peaks"] = json.load(open(bias_metrics))
print("metrics done", round(time.time() - t0), "s")

# 3. Tn5 footprints of the bias-free model
import chrombpnet.evaluation.marginal_footprints.marginal_footprinting as marginal_footprinting  # noqa: E402
tn5 = [["tn5_1", "GCACAGTACAGAGCTG"], ["tn5_2", "GTGCACAGTTCTAGAGTGTGCAG"], ["tn5_3", "CCTCTACACTGTGCAGAA"],
       ["tn5_4", "GCACAGTTCTAGACTGTGCAG"], ["tn5_5", "CTGCACAGTGTAGAGTTGTGC"]]
pwm = os.path.join(out_dir, "auxiliary", "motif_to_pwm.tsv")
pd.DataFrame(tn5).to_csv(pwm, sep="\t", header=False, index=False)
test_chroms = set(json.load(open(fold_json))["test"])
bg = pd.read_csv(nonpeaks, sep="\t", header=None)
bg = bg[bg[0].isin(test_chroms)]
bg = bg.sample(min(n_footprint, len(bg)), random_state=1234)
bg_bed = os.path.join(out_dir, "auxiliary", "test_nonpeaks_sample.bed")
bg.to_csv(bg_bed, sep="\t", header=False, index=False)
summary["footprint_regions"] = int(len(bg))
a = copy.deepcopy(args)
a.model_h5 = nb
a.regions = bg_bed
a.output_prefix = os.path.join(out_dir, "evaluation", "chrombpnet_nobias")
a.motifs_to_pwm = pwm
a.ylim = None
marginal_footprinting.main(a)
resp = a.output_prefix + "_max_bias_response.txt"
summary["tn5_max_response"] = open(resp).read().strip() if os.path.isfile(resp) else None
print("footprints done", round(time.time() - t0), "s")
if not run_contrib:
    summary["seconds"] = round(time.time() - t0)
    summary["contribution_scores"] = "not run (QC_CONTRIB=0)"
    json.dump(summary, open(os.path.join(out_dir, "summary.json"), "w"), indent=1)
    print("QC done without contribution scores", summary["seconds"], "s")
    raise SystemExit(0)

# 4. contribution scores on a sample of test-chromosome peaks, then TF-MoDISco
import chrombpnet.evaluation.interpret.interpret as interpret  # noqa: E402
test = set(json.load(open(fold_json))["test"])
peaks = pd.read_csv(os.path.join(run_dir, "auxiliary", "filtered.peaks.bed"), sep="\t", header=None)
if peak_set == "test":
    peaks = peaks[peaks[0].isin(test)]
sub = peaks.sample(min(n_peaks, len(peaks)), random_state=1234)
sub_bed = os.path.join(out_dir, "auxiliary", "test_peaks_sample.bed")
sub.to_csv(sub_bed, sep="\t", header=False, index=False)
idir = os.path.join(out_dir, "auxiliary", "interpret_subsample")
os.makedirs(idir, exist_ok=True)
a = copy.deepcopy(args)
a.profile_or_counts = ["profile"]
a.regions = sub_bed
a.model_h5 = nb
a.output_prefix = os.path.join(idir, "chrombpnet_nobias")
a.debug_chr = None
interpret.main(a)
summary["contribution_peaks"] = int(len(sub))
print("contribution scores done", round(time.time() - t0), "s")
if not run_modisco:
    summary["seconds"] = round(time.time() - t0)
    summary["modisco"] = "pending (scripts/04_modisco.sbatch)"
    json.dump(summary, open(os.path.join(out_dir, "summary.json"), "w"), indent=1)
    print("GPU part of the QC done", summary["seconds"], "s; TF-MoDISco runs separately")
    raise SystemExit(0)
meme = get_default_data_path(DefaultDataFile.motifs_meme)
res = os.path.join(idir, "modisco_results_profile_scores.h5")
subprocess.run(["modisco", "motifs", "-i", a.output_prefix + ".profile_scores.h5", "-n", "50000", "-o", res, "-w", "500"],
               check=True)
subprocess.run(["modisco", "report", "-i", res, "-o", os.path.join(out_dir, "evaluation", "modisco_profile"), "-m", meme],
               check=True)
summary["seconds"] = round(time.time() - t0)
json.dump(summary, open(os.path.join(out_dir, "summary.json"), "w"), indent=1)
print("quick QC done", summary["seconds"], "s")
