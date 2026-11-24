"""Step 7, release: the model card and per-fold QC table of one model's release folder (scripts/07_release.sbatch).

Reads models.tsv, samples.tsv and conditions.tsv (the data), config.yaml values given as arguments, the folds, each fold's
qc/summary.json and leakage.tsv, and the benchmark summary if there is one. Writes <release dir>/qc.tsv and prints the
card (Markdown) to stdout.

Usage (ChromBPNet image): python release_card.py <repo> <results> <run> <model> <release dir> <version> <commit>
                                                 <image> <bench results dir or ->
"""
import json
import os
import sys

import pandas as pd

repo, res, run, model, rel, version, commit, image, bench = sys.argv[1:10]
models = pd.read_csv(os.path.join(repo, "models.tsv"), sep="\t", dtype=str).fillna("")
row = models[models["model"] == model].iloc[0]
members = row["members"].split(",")
samples = pd.read_csv(os.path.join(repo, "samples.tsv"), sep="\t", dtype=str).set_index("condition")
conds = pd.read_csv(os.path.join(repo, "conditions.tsv"), sep="\t", dtype=str).set_index("condition")

qc = []
for k in range(5):
    q = os.path.join(res, "models", run, model, f"fold_{k}", "qc")
    s = json.load(open(os.path.join(q, "summary.json"))) if os.path.isfile(os.path.join(q, "summary.json")) else {}
    cm, pm = s.get("metrics", {}).get("counts_metrics", {}), s.get("metrics", {}).get("profile_metrics", {})
    bm = s.get("bias_model_in_peaks", {})
    lore = [None, None, None]
    if os.path.isfile(os.path.join(q, "leakage.tsv")):
        lk = pd.read_csv(os.path.join(q, "leakage.tsv"), sep="\t")
        r = lk[(lk["set"] == "peaks") & (lk["class"] == "lore_partner_train")]
        if len(r):
            lore = list(r.iloc[0][["r_minus_no_partner_train", "ci_low", "ci_high"]])
    fold = json.load(open(os.path.join(res, "folds", f"fold_{k}.json")))
    qc.append({"fold": k, "test_chromosomes": " ".join(fold["test"]), "validation_chromosomes": " ".join(fold["valid"]),
               "epochs": s.get("epochs_done"), "best_epoch": s.get("best_epoch"),
               "counts_r_test_peaks": cm.get("peaks", {}).get("pearsonr"),
               "profile_median_jsd_test_peaks": pm.get("peaks", {}).get("median_jsd"),
               "bias_alone_counts_r": bm.get("counts_metrics", {}).get("peaks", {}).get("pearsonr"),
               "tn5_response": s.get("tn5_max_response"),
               "lore_r_minus_no_partner": lore[0], "lore_ci_low": lore[1], "lore_ci_high": lore[2]})
qc = pd.DataFrame(qc)
qc.to_csv(os.path.join(rel, "qc.tsv"), sep="\t", index=False, float_format="%.4g")
n_peaks = sum(1 for _ in open(os.path.join(res, "peaks", f"{model}.narrowPeak")))


def f3(x):
    return "" if x is None or pd.isna(x) else f"{x:.3f}"


def i0(x):
    return "" if x is None or pd.isna(x) else f"{int(x)}"


lines = [f"# ChromBPNet model: {model} (Atlantic salmon, Ssal_v3.1; release {version})", "",
         "Bias-factorized ChromBPNet models of ATAC-seq accessibility, trained on AQUA-FAANG data. Five models, one per "
         "chromosome fold: score each variant with the fold that held its chromosome out.", "",
         "## Data", "",
         f"- Dataset: {row['dataset']} ({row['note']}).",
         "- Conditions merged (reads summed; peaks called by MACS2 on all their reads, nf-core/atacseq 1.2.1's command):" if len(members) > 1
         else "- Condition:", ""]
lines += ["| Condition | Lab | Replicates (fish) | Reads |", "|---|---|---|---|"]
for c in members:
    s, n = samples.loc[c], conds.loc[c]
    lines.append(f"| {c} | {s.get('lab', '')} | {s.get('replicates', '')} ({n.get('note', '')}) | {s.get('reads', '')} |")
lines += ["", f"- Training peaks: {n_peaks:,} (MACS2 intervals on chromosomes 1-29, peaks within 1,057 bp of the AQUA-FAANG "
          "blacklist removed); background regions: ChromBPNet's GC-matched non-peak regions per fold.", "",
          "## Model", "",
          "- ChromBPNet's defaults: input 2,114 bp, output 1,000 bp (profile and total counts), 512 filters, 8 dilated "
          "layers, jitter 500 bp, up to 50 epochs with early stopping after 5.",
          "- Bias model: the project's standard Tn5 bias model of each fold, trained on background regions of all "
          "AQUA-FAANG conditions pooled.",
          "- Folds: whole chromosomes (test and validation chromosomes in the table below). Chromosome names chr1-chr29.",
          f"- Software: ChromBPNet 1.0.1 (image {image}); code: salmo-chrombpnet commit {commit}.", "",
          "Files per fold: `folds/fold_<k>/chrombpnet_nobias.h5` (the bias-free model: use it to score variants) and "
          "`chrombpnet.h5` (with the bias model: predicts observed ATAC profiles). `training_peaks.narrowPeak.gz`: the "
          "training peaks (column 10 = summit offset), also the reference for active-allele quantiles.", "",
          "## Quality on held-out chromosomes", "",
          "| Fold | Test chromosomes | Epochs (best) | Counts r in test peaks | Profile median JSD | Bias model alone: counts r | Tn5 response | Ss4R LORe r difference (95% CI) |",
          "|---|---|---|---|---|---|---|---|"]
for r in qc.itertuples():
    lore = f"{f3(r.lore_r_minus_no_partner)} ({f3(r.lore_ci_low)} to {f3(r.lore_ci_high)})" if r.lore_r_minus_no_partner is not None and pd.notna(r.lore_r_minus_no_partner) else ""
    epochs = f"{i0(r.epochs)} ({i0(r.best_epoch)})" if i0(r.epochs) else ""
    lines.append(f"| {r.fold} | {r.test_chromosomes} | {epochs} | {f3(r.counts_r_test_peaks)} | "
                 f"{f3(r.profile_median_jsd_test_peaks)} | {f3(r.bias_alone_counts_r)} | {r.tn5_response or ''} | {lore} |")
lines += ["", "Tn5 response: 'corrected' when every Tn5 motif's mean response of the bias-free model is below 0.003 "
          "(ChromBPNet's test). LORe: test peaks whose Ss4R homeolog is in training, against peaks without a partner in "
          "training; near zero means no leakage between the duplicated chromosome copies.", ""]
if bench != "-" and os.path.isfile(os.path.join(bench, "summary.tsv")):
    s = pd.read_csv(os.path.join(bench, "summary.tsv"), sep="\t")
    lines += ["## Benchmark (every score from the fold that held the SNP out)", "", "| Measure | n | Value |", "|---|---|---|"]
    lines += [f"| {r.measure} | {r.n} | {r.value} |" for r in s.itertuples()]
    lines += ["", "Details in `benchmark/` (ai.tsv: allelic imbalance in the genotyped fish; caqtl.tsv: caQTL leads "
              "against matched controls; eqtl.tsv: Synchrosmolt gill eQTLs; folds.tsv: fold agreement).", ""]
lines += ["## Use", "",
          "Score SNPs with [variant-scorer](https://github.com/kundajelab/variant-scorer) as this project did:",
          "`variant_scoring.per_chrom.py -l <variants> -sc chrombpnet -g <Ssal_v3.1 chr1-chr29 FASTA> -s <chrom sizes> "
          "-m folds/fold_<k>/chrombpnet_nobias.h5 -p training_peaks.narrowPeak.gz -o <out> --no_hdf5 -n 0 --merge`",
          "(both strands averaged; logFC = log2 of predicted counts, alt over ref).", "",
          "## Licence and citation", "",
          "- Copyright Norwegian University of Life Sciences (NMBU). [PolyForm Noncommercial 1.0.0](LICENSE), as "
          "salmo-snp: free for research, teaching and other noncommercial use, including by universities, public "
          "research institutes and government bodies. Commercial use (for example by breeding companies) needs NMBU's "
          "permission; contact Gareth Gillard. Keep the LICENSE file, with its `Required Notice:` line, with any copy.",
          "- The models were trained on AQUA-FAANG ATAC-seq data (ENA, open data); the data keep their own terms.",
          "- Cite ChromBPNet (Pampari A et al., bioRxiv 2024, doi:10.1101/2024.12.25.630221), AQUA-FAANG and this "
          "repository."]
print("\n".join(lines))
