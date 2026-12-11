---
title: "Salmobase - ChromBPNet models of Atlantic salmon"
---

<!-- Source: salmo-chrombpnet, salmobase/README.md (https://github.com/garethgillard/salmo-chrombpnet).
     Rendered and sent to datafiles/datasets/chrombpnet/ by scripts/08_salmobase_readme.sh. -->

> Deep-learning models that predict chromatin accessibility (ATAC-seq) from DNA sequence in Atlantic salmon, and so
> how a SNP may change it. 14 models: six adult tissues, three immune treatments of head kidney and five embryo stages,
> trained on AQUA-FAANG ATAC-seq. Each model comes with its predicted effects of 1.58 million SNPs and a
> genome-browser track of how much each base of its peaks contributes to the prediction.

**Code, documentation and the SNP scorer: <https://github.com/garethgillard/salmo-chrombpnet>**

## What these are

[ChromBPNet](https://github.com/kundajelab/chrombpnet) learns a tissue's base-resolution ATAC-seq signal from the
2,114 bp of DNA around each position, with the sequence bias of the Tn5 enzyme factored out. Predicting a window once
with each allele of a SNP gives the SNP's predicted effect: **logFC** (log2 of predicted accessibility, alt over ref)
and **JSD** (how much the shape of the signal changes). The models are meant for ranking non-coding variants for
follow-up, for example in [salmo-snp](https://github.com/garethgillard/salmo-snp).

All models use the **Ssal_v3.1** genome (chromosomes 1-29).

## The models

Release v1 (November-December 2026), one folder each in
[`AtlanticSalmon/v1/`](https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/), whose page lists the
folders, their score files and their tracks.

| Model | AQUA-FAANG samples | Training peaks | Accuracy (r) |
|---|---|---|---|
| Gill | BodyMap: gill, 2026 libraries | 212,433 | 0.60 |
| Liver | BodyMap: liver | 392,222 | 0.65 |
| Brain | BodyMap: brain | 275,643 | 0.65 |
| Testis | BodyMap: male gonad | 263,642 | 0.67 |
| Ovary | BodyMap: female gonad | 441,527 | 0.66 |
| Muscle | BodyMap: muscle | 624,196 | 0.60 |
| HeadKidney_invivo_pbs | ImmunoMap: head kidney, PBS (control) | 144,326 | 0.66 |
| HeadKidney_invivo_polyIC | ImmunoMap: head kidney, poly I:C (viral mimic) | 149,491 | 0.67 |
| HeadKidney_invivo_vibrio | ImmunoMap: head kidney, Vibrio (bacterial) | 130,987 | 0.67 |
| LateBlastulation | DevMap: embryos | 91,294 | 0.63 |
| MidGastrulation | DevMap: embryos | 87,681 | 0.64 |
| EarlySomitogenesis | DevMap: embryos | 124,487 | 0.63 |
| MidSomitogenesis | DevMap: embryos | 123,990 | 0.61 |
| LateSomitogenesis | DevMap: embryos | 125,576 | 0.62 |

Accuracy: Pearson r between predicted and observed read counts in peaks on chromosomes held out of training, the mean
of the five fold models. Each BodyMap model merges the tissue's immature and mature fish (gonads split by sex). The
samples are described in the [AQUA-FAANG README](https://salmobase.org/datafiles/datasets/Aqua-Faang/README.html).

## In each model folder

- `MODEL_CARD.md`: **start here**; the folder's page shows it. The data, training, quality of each fold, benchmark,
  how far to trust the model, how to use it, licence.
- `folds/fold_<k>/chrombpnet_nobias.h5`: the five bias-free models (Keras), one per chromosome fold. Score a SNP with
  the fold that held its chromosome out. `chrombpnet.h5` is the same model with the Tn5 bias model added back.
- `scorer/`: ONNX copies of the models, `chrombpnet_predict.py`, the SNP scorer (no TensorFlow needed), and each
  fold's null of 1,000,000 dinucleotide-shuffled variants for the p-values.
- `scores/`: the model's predicted effects of 1,581,477 SNPs (below).
- `tracks/`: the model's contribution-score track, a bigWig for genome browsers (below).
- `training_peaks.narrowPeak.gz`, `qc.tsv`, `motifs_fold4.txt` (TF-MoDISco motifs), `LICENSE` and `SHA256SUMS`;
  `benchmark/`, the model's SNP tests.

Each folder takes 1.7-4.7 GB: the Keras models, 330 MB of SNP scores and the track (0.7-4.0 GB, larger for models
with more peaks). The scorer needs only about 150 MB of it.

## Precomputed SNP scores

Each model's `scores/` folder has its predicted effects of the same 1,581,477 SNPs: those of
[salmo-snp](https://github.com/garethgillard/salmo-snp) release `atlantic_salmon-Ssal_v3.1-2026-11-26` that lie inside
a training peak of at least one of the 14 models. Every SNP was scored by all five fold models, with p-values against
dinucleotide-shuffled variants. salmo-snp shows them; anyone can download them.

- `chrombpnet_<key>.tsv.gz` (37 MB): chrom, pos, ref, alt and, from the mean of the five fold models, `score`
  (|logFC|), `effect` (logFC: above zero the alt allele is predicted more accessible), `percentile` (among 100,000
  random public SNPs), `pvalue` and `jsd_pvalue`.
- `chrombpnet_<key>.parquet` (about 290 MB): the same SNPs with each fold model's values, those of the fold that held
  the SNP's chromosome out, and whether the SNP lies in the model's own peaks.

The README of each `scores/` folder describes the columns and gives the model's numbers, for example
[Gill's](https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/scores/).

## Contribution-score tracks

Each model's `tracks/` folder has `chrombpnet_<key>.contrib_counts.bw`: how much each base of the model's training
peaks contributes to its predicted accessibility (ChromBPNet's DeepSHAP scores of the counts head, each peak scored by
the fold model that never saw its chromosome). Above zero a base raises the predicted accessibility, below zero it
lowers it; a transcription factor motif the model uses shows as a short run of high values. A track covers 2,114 bp
around each training peak summit, on chromosomes 1-29, and has no values elsewhere.

A track shows which bases of the reference genome matter, not what another allele would do: for a SNP's effect, use
`scores/`. Load a track in IGV from its URL, for example
`https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Liver/tracks/chrombpnet_liver.contrib_counts.bw`.
The README of each `tracks/` folder describes its track, for example
[Liver's](https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Liver/tracks/).

## Score your own SNPs

With the scorer of any of the 14 models:

```bash
git clone https://github.com/garethgillard/salmo-chrombpnet && cd salmo-chrombpnet
pip install numpy onnxruntime matplotlib
scripts/predict_download.sh Gill      # the scorer's files, checked against SHA256SUMS
curl -O https://salmobase.org/datafiles/genomes/AtlanticSalmon/Ssal_v3.1/sequence_Ensembl/Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz
gunzip Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz
python chrombpnet_models/v1/Gill/scorer/chrombpnet_predict.py --model chrombpnet_models/v1/Gill \
  --genome Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa --variants my_snps.vcf.gz --out my_results/
```

Input: a VCF, or a table of chrom, pos, ref and alt (Ssal_v3.1, 1-based). Output for each SNP: logFC, JSD, their
percentiles among 100,000 random public SNPs, and empirical p-values against dinucleotide-shuffled sequence, as
Marderstein, Kundu et al. made them (Nat Genet 2026,
[doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)); also a BED track and plots of the
predicted signal. It runs on a laptop CPU; the
[GitHub README](https://github.com/garethgillard/salmo-chrombpnet) has the details.

## How they were made

- **Data:** AQUA-FAANG ATAC-seq processed with nf-core/atacseq; the QC-passing replicates of each model's conditions
  merged, peaks called with MACS2, blacklisted regions removed.
- **Training:** ChromBPNet 1.0.1 with its default settings and one shared Tn5 bias model per fold. Five folds of whole
  chromosomes: each chromosome is held out of training by one fold, so every SNP can be scored by a model that never
  saw its sequence. Leakage between the duplicated chromosome copies of the salmonid genome duplication (Ss4R) was
  checked.
- **Checks:** accuracy on held-out chromosomes and TF-MoDISco motifs for every model. The BodyMap models were also
  benchmarked on SNPs: allelic imbalance in the ATAC-seq reads of the genotyped fish, caQTL lead SNPs (not Gill), and
  agreement between folds. The head kidney and embryo models have no genotyped fish or caQTL of their own, so theirs
  is agreement between folds and the BodyMap tissues' allelic imbalance. Each card gives its model's results; the full
  reports are in the repository's `reports/`.

They are predictions, not measurements. Use the scores to rank variants for follow-up, and read the model card's
"How far to trust this model" section first: it says what was tested, what wasn't, and each model's weak spots.

## Licence and citation

- **Models and scorer:** copyright Norwegian University of Life Sciences (NMBU),
  [PolyForm Noncommercial 1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0) (each folder's `LICENSE`).
  They are free for research, teaching and other noncommercial use. Commercial use needs NMBU's permission.
- **Training data:** AQUA-FAANG (ENA, open data).
- **Please cite** ChromBPNet (Pampari A et al., bioRxiv 2024,
  [doi:10.1101/2024.12.25.630221](https://doi.org/10.1101/2024.12.25.630221)), AQUA-FAANG (Baudement M-O et al., Nat
  Ecol Evol 2026;10:1959-1981, [doi:10.1038/s41559-026-03171-6](https://doi.org/10.1038/s41559-026-03171-6)) and
  [salmo-chrombpnet](https://github.com/garethgillard/salmo-chrombpnet).
- **Questions:** open an issue on the GitHub repository.
