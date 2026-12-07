---
title: "Salmobase - ChromBPNet models of Atlantic salmon, release v1"
---

<!-- Source: salmo-chrombpnet (https://github.com/garethgillard/salmo-chrombpnet), salmobase/AtlanticSalmon/v1/README.md,
     written by scripts/salmobase_readmes.py and sent here by scripts/08_salmobase_readme.sh. -->

> Release v1 (November-December 2026): 14 ChromBPNet models of AQUA-FAANG ATAC-seq on the Ssal_v3.1 genome. Each
> folder holds one model: its five fold models, a scorer for your own SNPs, and its predicted effects of
> 1,581,477 SNPs. What the models are and how they were made: the [ChromBPNet README](../../README.html).

**Code and documentation: <https://github.com/garethgillard/salmo-chrombpnet>**

| Model | Trained on (AQUA-FAANG ATAC-seq) | SNP scores | SNPs in the model's own peaks |
|---|---|---|---|
| [Gill](Gill/) | BodyMap: gill, 2026 libraries | [`chrombpnet_gill`](Gill/scores/) (37 MB TSV, 292 MB Parquet) | 216,586 |
| [Liver](Liver/) | BodyMap: liver | [`chrombpnet_liver`](Liver/scores/) (37 MB TSV, 293 MB Parquet) | 441,902 |
| [Brain](Brain/) | BodyMap: brain | [`chrombpnet_brain`](Brain/scores/) (37 MB TSV, 291 MB Parquet) | 416,479 |
| [Testis](Testis/) | BodyMap: male gonad | [`chrombpnet_testis`](Testis/scores/) (37 MB TSV, 292 MB Parquet) | 365,925 |
| [Ovary](Ovary/) | BodyMap: female gonad | [`chrombpnet_ovary`](Ovary/scores/) (37 MB TSV, 292 MB Parquet) | 529,642 |
| [Muscle](Muscle/) | BodyMap: muscle | [`chrombpnet_muscle`](Muscle/scores/) (37 MB TSV, 292 MB Parquet) | 824,255 |
| [HeadKidney_invivo_pbs](HeadKidney_invivo_pbs/) | ImmunoMap: head kidney, PBS (control) | [`chrombpnet_head_kidney_pbs`](HeadKidney_invivo_pbs/scores/) (37 MB TSV, 291 MB Parquet) | 199,590 |
| [HeadKidney_invivo_polyIC](HeadKidney_invivo_polyIC/) | ImmunoMap: head kidney, poly I:C (viral mimic) | [`chrombpnet_head_kidney_polyic`](HeadKidney_invivo_polyIC/scores/) (37 MB TSV, 291 MB Parquet) | 197,996 |
| [HeadKidney_invivo_vibrio](HeadKidney_invivo_vibrio/) | ImmunoMap: head kidney, Vibrio (bacterial) | [`chrombpnet_head_kidney_vibrio`](HeadKidney_invivo_vibrio/scores/) (37 MB TSV, 291 MB Parquet) | 191,485 |
| [LateBlastulation](LateBlastulation/) | DevMap: embryos, late blastulation | [`chrombpnet_late_blastulation`](LateBlastulation/scores/) (37 MB TSV, 290 MB Parquet) | 180,001 |
| [MidGastrulation](MidGastrulation/) | DevMap: embryos, mid-gastrulation | [`chrombpnet_mid_gastrulation`](MidGastrulation/scores/) (37 MB TSV, 289 MB Parquet) | 218,294 |
| [EarlySomitogenesis](EarlySomitogenesis/) | DevMap: embryos, early somitogenesis | [`chrombpnet_early_somitogenesis`](EarlySomitogenesis/scores/) (37 MB TSV, 290 MB Parquet) | 190,452 |
| [MidSomitogenesis](MidSomitogenesis/) | DevMap: embryos, mid-somitogenesis | [`chrombpnet_mid_somitogenesis`](MidSomitogenesis/scores/) (37 MB TSV, 290 MB Parquet) | 201,617 |
| [LateSomitogenesis](LateSomitogenesis/) | DevMap: embryos, late somitogenesis | [`chrombpnet_late_somitogenesis`](LateSomitogenesis/scores/) (37 MB TSV, 289 MB Parquet) | 194,318 |

## In each folder

- The folder's page shows its model card, `MODEL_CARD.md`: the data, training, quality, benchmark, how far to trust
  the model, how to use it, and its licence. Start there.
- `folds/` (the five Keras models), `scorer/` (ONNX copies and the scorer of your own SNPs), `scores/` (the SNP
  scores), `benchmark/`, `training_peaks.narrowPeak.gz`, `qc.tsv`, `motifs_fold4.txt`, `LICENSE`.
- `SHA256SUMS`: every file's checksum (`sha256sum -c SHA256SUMS` in a downloaded copy).

## The SNP scores

Every model scores the same 1,581,477 SNPs, in the same order: the SNPs of salmo-snp release `atlantic_salmon-Ssal_v3.1-2026-11-26` that lie
inside a training peak of at least one of the 14 models. `chrombpnet_<key>.tsv.gz` has, for each SNP, `chrom pos ref
alt` and five scores from the mean of the five fold models: `score` (\|logFC\|), `effect` (logFC: above zero the alt
allele is predicted more accessible), `percentile` (among 100,000 random public SNPs), and `pvalue` and `jsd_pvalue`
(empirical p-values against dinucleotide-shuffled variants). `chrombpnet_<key>.parquet` adds each fold model's values,
the held-out fold's, and whether the SNP lies in the model's own peaks. Each `scores/` folder's page describes them.

## Download

- A file: its link, or `curl -O` with it. Check it with its `.sha256` file, or with the folder's `SHA256SUMS`.
- A model's scorer files only: `scripts/predict_download.sh <Model>` from the [GitHub repository](https://github.com/garethgillard/salmo-chrombpnet).
