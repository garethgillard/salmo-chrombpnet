---
title: "Salmobase - ChromBPNet HeadKidney_invivo_polyIC v1: contribution-score track"
---

<!-- Source: salmo-chrombpnet (https://github.com/garethgillard/salmo-chrombpnet), salmobase/AtlanticSalmon/v1/HeadKidney_invivo_polyIC/tracks/README.md,
     written by scripts/salmobase_readmes.py and sent here by scripts/08_salmobase_readme.sh. -->

> How much each base of the HeadKidney_invivo_polyIC ChromBPNet model's training peaks contributes to its predicted ATAC-seq accessibility
> in head kidney after a poly I:C injection (viral mimic), on Atlantic salmon Ssal_v3.1: a bigWig track for genome browsers. Free for noncommercial use.

**Trust:** predicts head kidney accessibility well, but its SNP effects can't be tested in head kidney (there are no genotyped fish or caQTL for it). On the allelic imbalance of brain and liver it is right more often than chance, but less often than those tissues' own models. The [model card](../) says what was tested and where the model is weak: read
it before using the track.

## Files

| File | Size | Contents |
|---|---|---|
| [`chrombpnet_head_kidney_polyic.contrib_counts.bw`](chrombpnet_head_kidney_polyic.contrib_counts.bw) | 1,178 MB | one value per base of the model's training peaks, on chromosomes `1`-`29` |
| [`chrombpnet_head_kidney_polyic.contrib_counts.bw.sha256`](chrombpnet_head_kidney_polyic.contrib_counts.bw.sha256) | | its checksum: `sha256sum -c chrombpnet_head_kidney_polyic.contrib_counts.bw.sha256` |

## Reading the track

- A base's value is its contribution to the model's predicted read count around the peak (in log units): above zero
  the base raises the predicted accessibility, below zero it lowers it, each against dinucleotide-shuffled versions of
  the same sequence.
- Bases that matter come in short runs: a transcription factor motif the model uses shows as a run of high values.
  The model folder's `motifs_fold4.txt` lists the motifs TF-MoDISco found in the model.
- It covers the model's training peaks, 2,114 bp around each summit: 149,490 of the 149,491 peaks; the other one lies too close to a chromosome end for the model's 2,114-bp input.
  Elsewhere it has no value. Where two peaks' windows overlap, each base takes the value from the nearer summit's
  window, as ChromBPNet's own bigWig writer does.
- It shows which bases of the reference genome matter, not what another allele would do: an allele that creates a
  motif doesn't show. Each SNP's predicted effect is in `scores/`, in the [model folder](../).
- The values are small:

  | Min | 0.1% | 1% | 50% | 99% | 99.9% | 99.99% | Max |
  |---|---|---|---|---|---|---|---|
  | -0.16 | -0.011 | -0.0053 | -8.7e-06 | 0.012 | 0.041 | 0.085 | 0.37 |

## Use

- **IGV**, with Ssal_v3.1 loaded (chromosomes named `1`-`29`, as in Ensembl and the AQUA-FAANG tracks on salmobase):
  File > Load from URL, `https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/HeadKidney_invivo_polyIC/tracks/chrombpnet_head_kidney_polyic.contrib_counts.bw`.
- **Python**, after downloading it, with [pyBigWig](https://github.com/deeptools/pyBigWig):

```python
import pyBigWig
bw = pyBigWig.open("chrombpnet_head_kidney_polyic.contrib_counts.bw")
bw.values("25", 28950000, 28951000)  # one value per base; nan where the track has none
```

## How it was made

- **Scores:** ChromBPNet's DeepSHAP interpretation (`chrombpnet.evaluation.interpret.interpret`, the first step of
  `chrombpnet contribs_bw`, with its defaults: 20 dinucleotide shuffles of each sequence as the reference) of the
  counts head of each fold's bias-free model (`folds/fold_<k>/chrombpnet_nobias.h5` in the [model folder](../)). Each
  peak was scored by the fold model that never saw its chromosome. A base's value is the score of the genome's base
  there (the scores times the one-hot sequence, summed over the four bases), as ChromBPNet's
  `importance_hdf5_to_bigwig` makes it.
- **Run:** on Orion, NMBU's computing cluster, in December 2026, by salmo-chrombpnet's `scripts/19_contrib_tasks.sh`,
  `19_contrib_array.sbatch` and `20_contrib_merge.sbatch` (its bigWig writer was checked base for base against
  ChromBPNet's own on one chunk of 10,000 peaks).

## Licence and citation

- The track, like the models: copyright Norwegian University of Life Sciences (NMBU),
  [PolyForm Noncommercial 1.0.0](../LICENSE). Free for research, teaching and other noncommercial use; commercial use
  needs NMBU's permission.
- Please cite ChromBPNet, AQUA-FAANG and salmo-chrombpnet, as the
  [ChromBPNet README](../../../../README.html#licence-and-citation) lists them.
