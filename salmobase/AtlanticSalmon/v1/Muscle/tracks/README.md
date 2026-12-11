---
title: "Salmobase - ChromBPNet Muscle v1: contribution-score track"
---

<!-- Source: salmo-chrombpnet (https://github.com/garethgillard/salmo-chrombpnet), salmobase/AtlanticSalmon/v1/Muscle/tracks/README.md,
     written by scripts/salmobase_readmes.py and sent here by scripts/08_salmobase_readme.sh. -->

> How much each base of the Muscle ChromBPNet model's training peaks contributes to its predicted ATAC-seq accessibility
> in muscle, on Atlantic salmon Ssal_v3.1: a bigWig track for genome browsers. Free for noncommercial use.

**Trust:** the weakest of the tissue models in accuracy and fold agreement, and it kept part of the Tn5 enzyme's sequence bias; yet its allele effects agree with allelic imbalance in muscle (62%; 74% for the largest effects). The [model card](../) says what was tested and where the model is weak: read
it before using the track.

## Files

| File | Size | Contents |
|---|---|---|
| [`chrombpnet_muscle.contrib_counts.bw`](chrombpnet_muscle.contrib_counts.bw) | 3,977 MB | one value per base of the model's training peaks, on chromosomes `1`-`29` |
| [`chrombpnet_muscle.contrib_counts.bw.sha256`](chrombpnet_muscle.contrib_counts.bw.sha256) | | its checksum: `sha256sum -c chrombpnet_muscle.contrib_counts.bw.sha256` |

## Reading the track

- A base's value is its contribution to the model's predicted read count around the peak (in log units): above zero
  the base raises the predicted accessibility, below zero it lowers it, each against dinucleotide-shuffled versions of
  the same sequence.
- Bases that matter come in short runs: a transcription factor motif the model uses shows as a run of high values.
  The model folder's `motifs_fold4.txt` lists the motifs TF-MoDISco found in the model.
- It covers the model's training peaks, 2,114 bp around each summit: 624,195 of the 624,196 peaks; the other one lies too close to a chromosome end for the model's 2,114-bp input.
  Elsewhere it has no value. Where two peaks' windows overlap, each base takes the value from the nearer summit's
  window, as ChromBPNet's own bigWig writer does.
- It shows which bases of the reference genome matter, not what another allele would do: an allele that creates a
  motif doesn't show. Each SNP's predicted effect is in `scores/`, in the [model folder](../).
- The values are small:

  | Min | 0.1% | 1% | 50% | 99% | 99.9% | 99.99% | Max |
  |---|---|---|---|---|---|---|---|
  | -0.65 | -0.01 | -0.0054 | -7.2e-06 | 0.0068 | 0.018 | 0.047 | 0.25 |

## Use

- **IGV**, with Ssal_v3.1 loaded (chromosomes named `1`-`29`, as in Ensembl and the AQUA-FAANG tracks on salmobase):
  File > Load from URL, `https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Muscle/tracks/chrombpnet_muscle.contrib_counts.bw`.
- **Python**, after downloading it, with [pyBigWig](https://github.com/deeptools/pyBigWig):

```python
import pyBigWig
bw = pyBigWig.open("chrombpnet_muscle.contrib_counts.bw")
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
