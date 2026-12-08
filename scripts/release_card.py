"""Step 7, release: the model card and per-fold QC table of one model's release folder (scripts/07_release.sbatch).

Reads models.tsv, samples.tsv and conditions.tsv (the data), config.yaml values given as arguments, the folds, each fold's
qc/summary.json and leakage.tsv, and the benchmark tables the release holds (07_release.sbatch copies them first, without
internal tests). Writes <release dir>/qc.tsv and prints the card (Markdown) to stdout. The card is public: no internal
notes (models.tsv's note column), no Orion paths.

The card's "How far to trust this model" section (G, 2026-11-27: "We'll just give warnings for how well the models work
in the end, how much they can be trusted") is cards/trust/<model>.md (its first paragraph, "**In short:** ...", is also
the card's "Trust:" line) followed by cards/common_trust.md; reports/step12_card_trust.md says where they came from.
cards/data_notes/<model>.md, when there is one, goes under the card's data table, and then each library's ENA
accessions from cards/ena_libraries.tsv (scripts/ena_libraries.py; G, 2026-12-01: "add also to the model card the ena
accession numbers to samples for traceability").

Usage (ChromBPNet image): python release_card.py <repo> <results> <run> <model> <release dir> <version> <commit>
                                                 <image> <release benchmark dir or -> [<salmo-snp release of scores/>]
"""
import json
import os
import re
import sys

import pandas as pd

repo, res, run, model, rel, version, commit, image, bench = sys.argv[1:10]
snp_release = sys.argv[10] if len(sys.argv) > 10 else ""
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
    ss4r = {c: [None, None, None] for c in ("lore", "aore", "noblock")}
    if os.path.isfile(os.path.join(q, "leakage.tsv")):
        lk = pd.read_csv(os.path.join(q, "leakage.tsv"), sep="\t")
        for c, cls in (("lore", "lore_partner_train"), ("aore", "aore_partner_train"), ("noblock", "no_block")):
            r = lk[(lk["set"] == "peaks") & (lk["class"] == cls)]
            if len(r):
                ss4r[c] = list(r.iloc[0][["r_minus_no_partner_train", "ci_low", "ci_high"]])
    fold = json.load(open(os.path.join(res, "folds", f"fold_{k}.json")))
    chroms = lambda cs: " ".join(sorted(cs, key=lambda c: int(c[3:]) if c[3:].isdigit() else 99))
    qc.append({"fold": k, "test_chromosomes": chroms(fold["test"]), "validation_chromosomes": chroms(fold["valid"]),
               "epochs": s.get("epochs_done"), "best_epoch": s.get("best_epoch"),
               "counts_r_test_peaks": cm.get("peaks", {}).get("pearsonr"),
               "profile_median_jsd_test_peaks": pm.get("peaks", {}).get("median_jsd"),
               "bias_alone_counts_r": bm.get("counts_metrics", {}).get("peaks", {}).get("pearsonr"),
               "tn5_response": s.get("tn5_max_response"),
               **{f"{c}_{v}": ss4r[c][i] for c in ss4r for i, v in enumerate(("r_minus_no_partner", "ci_low", "ci_high"))}})
qc = pd.DataFrame(qc)
qc.to_csv(os.path.join(rel, "qc.tsv"), sep="\t", index=False, float_format="%.4g")
n_peaks = sum(1 for _ in open(os.path.join(res, "peaks", f"{model}.narrowPeak")))
has_scorer = os.path.isfile(os.path.join(rel, "scorer", "manifest.json"))
scorer_manifest = json.load(open(os.path.join(rel, "scorer", "manifest.json"))) if has_scorer else {}
has_null = "null" in scorer_manifest  # scorer/null.npz: p-values (step 11; published with G's go-ahead)
has_bg_mean = "background_mean" in scorer_manifest
# scores/: the model's scores of the public SNPs (07_release.sbatch copies them from 18_public_merge.sbatch's output;
# G, 2026-12-03: "Yes, upload Gill"), when it has them
scores_dir = os.path.join(rel, "scores")
scores = sorted(f for f in os.listdir(scores_dir) if not f.endswith(".sha256")) if os.path.isdir(scores_dir) else []
scores_tsv = [f for f in scores if f.endswith(".tsv.gz")]
scores_pq = [f for f in scores if f.endswith(".parquet")]
if scores and (len(scores) != 2 or len(scores_tsv) != 1 or len(scores_pq) != 1):
    sys.exit(f"{scores_dir}: expected one .tsv.gz and one .parquet, found {scores}")
snp_set = f"SNPs of salmo-snp release `{snp_release}`" if snp_release else "public SNPs of salmo-snp"
scores_lines = [
    f"- `scores/`: this model's scores of the {snp_set} that lie in a training peak of any of the {len(models)} "
    f"models, precomputed for salmo-snp: `{scores_tsv[0]}` (chrom, pos, ref, alt; `score` and `effect`, the |logFC| "
    "and logFC of the mean of the five folds; `percentile`, among the 100,000 random public SNPs; `pvalue` and "
    f"`jsd_pvalue`, against each fold's null, combined over the five) and `{scores_pq[0]}` (also each fold's values, "
    "the held-out fold's, and whether the SNP lies in this model's peaks or within 500 bp of a summit), each with a "
    "`.sha256`."] if scores else []
# tracks/: the model's contribution-score track (07_release.sbatch copies it from 20_contrib_merge.sbatch's output,
# <results>/<tracks.dir: tracks>/<version>/<model>/, beside its summary), when it has one
tracks_dir = os.path.join(rel, "tracks")
tracks = sorted(f for f in os.listdir(tracks_dir) if f.endswith(".bw")) if os.path.isdir(tracks_dir) else []
if len(tracks) > 1:
    sys.exit(f"{tracks_dir}: expected one bigWig, found {tracks}")
tracks_lines = []
if tracks:
    summ = os.path.join(res, "tracks", version, model, tracks[0] + ".summary.json")
    s = json.load(open(summ)) if os.path.isfile(summ) else {}
    left = s.get("peaks_listed", 0) - s.get("peaks_interpreted", 0)
    peaks = (f"; {s['peaks_interpreted']:,} of the {s['peaks_listed']:,} training peaks"
             + (f", the other {left:,} too close to a chromosome end" if left > 1 else
                ", the other one too close to a chromosome end" if left == 1 else "") if s else "")
    tracks_lines = [
        f"- `tracks/`: `{tracks[0]}`, how much each base of this model's training peaks contributes to its predicted "
        "accessibility, as a bigWig with its `.sha256` (DeepSHAP on the counts head of the bias-free model, as "
        "ChromBPNet's `contribs_bw`; 2,114 bp around each summit, each peak scored by the fold model that held its "
        f"chromosome out; chromosomes 1-29{peaks}). It shows which reference bases matter, not what another allele "
        "would do."]
trust_file = os.path.join(repo, "cards", "trust", f"{model}.md")
if not os.path.isfile(trust_file):
    sys.exit(f"no {trust_file}: write the model's trust section first (reports/step12_card_trust.md)")
trust = open(trust_file).read().strip()
short = trust.split("\n\n")[0]
if not short.startswith("**In short:** "):
    sys.exit(f"{trust_file} must start with '**In short:** '")
short = " ".join(short[len("**In short:** "):].split()).rstrip(".")
common = open(os.path.join(repo, "cards", "common_trust.md")).read().strip()
if "scorer/null.npz" in trust and not has_null:
    sys.exit(f"{trust_file} describes scorer/null.npz, but this release has none: publish the null files first")
data_note = os.path.join(repo, "cards", "data_notes", f"{model}.md")
data_note = open(data_note).read().strip() if os.path.isfile(data_note) else ""
ena = pd.read_csv(os.path.join(repo, "cards", "ena_libraries.tsv"), sep="\t", dtype=str).fillna("")
ena = ena[ena["condition"].isin(members)]
ena = ena.assign(o=ena["condition"].map(members.index), k=ena["replicate"].str[1:].astype(int)).sort_values(["o", "k"])
missing = [f"{c} {r}" for c in members for r in samples.loc[c, "replicates"].split(",")
           if not ((ena["condition"] == c) & (ena["replicate"] == r)).any()]
if missing:
    sys.exit(f"no ENA accessions in cards/ena_libraries.tsv for {', '.join(missing)}: run scripts/ena_libraries.py")
ENA_URL = "https://www.ebi.ac.uk/ena/browser/view/"


def ena_link(acc):
    return f"[{acc}]({ENA_URL}{acc})" if acc else ""


nonpeaks = row.get("nonpeaks", "")
background = ("ChromBPNet's non-peak regions per fold, GC-matched to "
              f"{int(nonpeaks):,} randomly sampled training peaks (for a close GC match)" if nonpeaks.isdigit()
              else "ChromBPNet's GC-matched non-peak regions per fold")
AQUAFAANG = ("Baudement M-O, Perojil Morata D, Gillard GB, ..., Kent MP, Lien S, Macqueen DJ. Developmental contexts of "
             "gene-regulatory evolution following whole genome duplication in salmonids. Nat Ecol Evol 2026;10:1959-1981, "
             "doi:10.1038/s41559-026-03171-6")


def f3(x):
    return "" if x is None or pd.isna(x) else f"{x:.3f}"


def i0(x):
    return "" if x is None or pd.isna(x) else f"{int(x)}"


def ci(x, lo, hi):
    return "" if x is None or pd.isna(x) else f"{f3(x)} ({f3(lo)} to {f3(hi)})"


def tn5(x):
    """ChromBPNet's max_bias_response ('corrected_0.001_0.002/...') as 'corrected (at most 0.002)'."""
    if not x:
        return ""
    v = [float(n) for n in re.findall(r"\d+\.\d+", x)]
    return f"{x.split('_')[0]} (at most {max(v):.3f})" if v else x


def cell(x):
    return str(x).replace("|", "\\|")


lines = [f"# ChromBPNet model: {model} (Atlantic salmon, Ssal_v3.1; release {version})", "",
         "Bias-factorized ChromBPNet models of ATAC-seq accessibility, trained on AQUA-FAANG data. Five models, one per "
         "chromosome fold: score each variant with the fold that held its chromosome out.", "",
         f"**Trust:** {short} (see *How far to trust this model*).", "",
         "## Data", "",
         f"- Dataset: AQUA-FAANG {row['dataset']}.",
         "- Conditions merged (reads summed; peaks called by MACS2 on all their reads, nf-core/atacseq 1.2.1's command):" if len(members) > 1
         else "- Condition:", ""]
lines += ["| Condition | Lab | Replicates (fish) | Reads |", "|---|---|---|---|"]
for c in members:
    s, n = samples.loc[c], conds.loc[c]
    reads = s.get("reads", "")
    reads = f"{int(reads):,}" if str(reads).isdigit() else reads
    lines.append(f"| {c} | {s.get('lab', '')} | {s.get('replicates', '')} ({n.get('note', '')}) | {reads} |")
lines += [""] + ([data_note, ""] if data_note else [])
projects = sorted(set(ena["ena_project"]))
fish = all(v.startswith("fish ") for v in ena["sample"])
not_in_ena = (ena["run"] == "").any()
if not_in_ena:
    lines += ["- Libraries: made in 2026 from the same fish and not in ENA yet; the BioSample is each fish's gill sample "
              f"in AQUA-FAANG BodyMap's ENA project, {', '.join(ena_link(p) for p in projects)}:", ""]
else:
    lines += [f"- Libraries, with their raw reads in ENA ({', '.join(ena_link(p) for p in projects)}):", ""]
lines += [f"| Condition | Replicate | {'Fish' if fish else 'Sample'} | ENA run | ENA experiment | BioSample |",
          "|---|---|---|---|---|---|"]
for r in ena.itertuples():
    lines.append(f"| {r.condition} | {r.replicate} | {r.sample[5:] if fish else r.sample} | "
                 f"{ena_link(r.run) or 'not in ENA yet'} | {ena_link(r.experiment)} | {ena_link(r.biosample)} |")
lines += [""]
lines += [f"- Training peaks: {n_peaks:,} (MACS2 intervals on chromosomes 1-29, peaks within 1,057 bp of the AQUA-FAANG "
          f"blacklist removed); background regions: {background}.", "",
          "## Model", "",
          "- ChromBPNet's defaults: input 2,114 bp, output 1,000 bp (profile and total counts), 512 filters, 8 dilated "
          "layers, jitter 500 bp, up to 50 epochs with early stopping after 5.",
          "- Bias model: the project's standard Tn5 bias model of each fold, trained on background regions of all "
          "AQUA-FAANG conditions pooled.",
          "- Folds: whole chromosomes (test and validation chromosomes in the table below). Chromosome names chr1-chr29.",
          f"- Software: ChromBPNet 1.0.1 (image {image}); code: salmo-chrombpnet commit {commit}.", "",
          "Files:", "",
          "- `folds/fold_<k>/chrombpnet_nobias.h5`: the bias-free model of fold k; use it to score variants. "
          "`folds/fold_<k>/chrombpnet.h5`: the same with the bias model; it predicts observed ATAC profiles.",
          "- `training_peaks.narrowPeak.gz`: the training peaks (column 10 = summit offset), also the reference for "
          "active-allele quantiles.",
          "- `qc.tsv`: the table below, with each fold's validation chromosomes; `motifs_fold4.txt`: fold 4's test "
          "metrics and its TF-MoDISco motifs (contribution scores on 30,000 test peaks), with their best known matches.",
          "- `benchmark/`: the variant tests (below), when the model has them; `LICENSE`; `SHA256SUMS`."] + (
          ["- `scorer/`: the scorer of your own SNPs, `chrombpnet_predict.py` (below), and what it reads: ONNX copies "
           "of the five bias-free fold models (they run with onnxruntime, without TensorFlow), each fold's predictions "
           "over the training peaks (for active-allele quantiles), the held-out |logFC| and JSD of 100,000 random "
           "public SNPs (for percentiles), test SNPs with variant-scorer's scores, and `manifest.json`."
           + (" Also each fold's null of 1,000,000 dinucleotide-shuffled variants (`null.npz`, for p-values)"
              + (" and the same random SNPs' mean of five folds (`background_mean.npz`, for the percentiles of "
                 "`--folds all`)" if has_bg_mean else "") + "." if has_null else "")]
          if has_scorer else []) + scores_lines + tracks_lines + [
          "", "## Quality on held-out chromosomes", "",
          "| Fold | Test chromosomes | Epochs (best) | Counts r in test peaks | Profile median JSD | Bias model alone: "
          "counts r | Tn5 bias | Ss4R LORe, homeolog in training | Ss4R AORe, homeolog in training | Ss4R, no homeologous block |",
          "|---|---|---|---|---|---|---|---|---|---|"]
for r in qc.itertuples():
    epochs = f"{i0(r.epochs)} ({i0(r.best_epoch)})" if i0(r.epochs) else ""
    lines.append(f"| {r.fold} | {r.test_chromosomes} | {epochs} | {f3(r.counts_r_test_peaks)} | "
                 f"{f3(r.profile_median_jsd_test_peaks)} | {f3(r.bias_alone_counts_r)} | {tn5(r.tn5_response)} | "
                 f"{ci(r.lore_r_minus_no_partner, r.lore_ci_low, r.lore_ci_high)} | "
                 f"{ci(r.aore_r_minus_no_partner, r.aore_ci_low, r.aore_ci_high)} | "
                 f"{ci(r.noblock_r_minus_no_partner, r.noblock_ci_low, r.noblock_ci_high)} |")
lines += ["", "Tn5 bias: ChromBPNet's check inserts each of five Tn5 motifs into background regions of the test "
          "chromosomes and takes the largest value of the bias-free model's profile, averaged over the regions (rounded "
          "to three decimals; a flat profile is 0.001). 'corrected' when all five are below 0.003; the column gives the "
          "largest.",
          "",
          "Ss4R columns: counts r in test peaks, minus that of the test peaks whose Ss4R homeolog is not on a training "
          "chromosome (95% CI); for test peaks whose homeolog is on a training chromosome, in LORe and in AORe regions, "
          "and for test peaks in no homeologous block, which have no partner at all (a reference for the region type). "
          "Leakage between the duplicated chromosome copies would lift the LORe and AORe differences above the "
          "no-block one, most in LORe, where the copies are most similar.", ""]
if bench != "-" and os.path.isfile(os.path.join(bench, "summary.tsv")):
    s = pd.read_csv(os.path.join(bench, "summary.tsv"), sep="\t")
    lines += ["## Benchmark (every score from the fold that held the SNP out)", "", "| Measure | n | Value |", "|---|---|---|"]
    lines += [f"| {cell(r.measure)} | {cell(r.n)} | {cell(r.value)} |" for r in s.itertuples()]
    about = {"ai.tsv": "allelic imbalance in the genotyped fish", "caqtl.tsv": "caQTL leads against matched controls",
             "eqtl.tsv": "Synchrosmolt gill eQTLs", "folds.tsv": "fold agreement", "qc.tsv": "per-fold QC"}
    have = [f"{f}: {d}" for f, d in about.items() if os.path.isfile(os.path.join(bench, f))]
    lines += ["", f"Details in `benchmark/` ({'; '.join(have)}).", ""]
lines += ["## How far to trust this model", "", trust, "", "**For every model:**", "", common, ""]
if has_scorer:
    lines += ["## Score your own SNPs", "",
              "With the scorer in this release, `scorer/chrombpnet_predict.py`. It needs Python 3.9 or newer with numpy "
              "and onnxruntime (`pip install numpy onnxruntime matplotlib`; matplotlib only for plots), and the "
              "Ssal_v3.1 genome, uncompressed (Ensembl's `Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa`, on salmobase under "
              "`datafiles/genomes/AtlanticSalmon/Ssal_v3.1/sequence_Ensembl/`). In this folder:", "",
              "```",
              "python scorer/chrombpnet_predict.py --model . --genome <genome FASTA> --self-test",
              "python scorer/chrombpnet_predict.py --model . --genome <genome FASTA> --variants <your SNPs> --out <folder>",
              "```", "",
              "Your SNPs: a VCF, or a table with chrom, pos, ref and alt columns (Ssal_v3.1, 1-based; chromosomes 1, chr1 "
              "or ssa01). `--self-test` checks that your computer reproduces the expected scores. `--help` lists the "
              "options (GPU, all five folds, number of plotted SNPs).", "",
              "It scores each SNP with the fold model that held its chromosome out (or all five, `--folds all`), as "
              "variant-scorer does: a 2,114-bp window centred on the SNP, ref and alt, both strands averaged. It writes "
              "one table (logFC, JSD, active-allele quantile, percentiles among the 100,000 random public SNPs, "
              + ("empirical p-values against each fold's shuffled null (with `--folds all`, the geometric mean of the "
                 "five), " if has_null else "") +
              "whether the SNP is in a training peak), a salmo-snp score file with its layers.yaml entry, a BED track, and the "
              "predicted profiles of the top SNPs with plots. Its scores equal variant-scorer's on "
              "`scorer/test_variants.tsv`, the SNPs that `--self-test` scores.", ""]
lines += ["## Use with variant-scorer", "",
          "Score SNPs with [variant-scorer](https://github.com/kundajelab/variant-scorer) as this project did:",
          "`variant_scoring.per_chrom.py -l <variants> -sc chrombpnet -g <Ssal_v3.1 chr1-chr29 FASTA> -s <chrom sizes> "
          "-m folds/fold_<k>/chrombpnet_nobias.h5 -p training_peaks.narrowPeak.gz -o <out> --no_hdf5 -n 0 --merge`",
          "(both strands averaged; logFC = log2 of predicted counts, alt over ref).", "",
          "## Licence and citation", "",
          f"- The models{' and the scorer' if has_scorer else ''}: copyright Norwegian University of Life Sciences (NMBU), "
          "[PolyForm Noncommercial 1.0.0](LICENSE), as salmo-snp: free for research, teaching and other noncommercial "
          "use, including by universities, public "
          "research institutes and government bodies. Commercial use (for example by breeding companies) needs NMBU's "
          "permission; contact Gareth Gillard. Keep the LICENSE file, with its `Required Notice:` line, with any copy.",
          "- The models were trained on AQUA-FAANG ATAC-seq data (ENA, open data); the data keep their own terms."]
if has_scorer:
    lines += ["- The scorer reimplements the scoring rules of variant-scorer (https://github.com/kundajelab/variant-scorer; "
              "MIT License, Copyright (c) 2022 Kundaje Lab)."]
lines += [
          f"- Cite ChromBPNet (Pampari A et al., bioRxiv 2024, doi:10.1101/2024.12.25.630221), AQUA-FAANG ({AQUAFAANG}) "
          "and salmo-chrombpnet (NMBU)."]
print("\n".join(lines))
