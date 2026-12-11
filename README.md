# salmo-chrombpnet

ChromBPNet models of chromatin accessibility in Atlantic salmon (Ssal_v3.1), one per tissue, trained on the
AQUA-FAANG ATAC-seq at NMBU. They predict how a SNP changes accessibility, for
[salmo-snp](https://github.com/garethgillard/salmo-snp). `AGENTS.md` holds the project's plan, decisions and status;
`reports/` holds the details of each step, and [`reports/results.md`](reports/results.md) sums up the results, with
figures.

Released models (with QC, benchmark and model card): `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/<model>/` on
[salmobase](https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/), all 14 (six BodyMap tissues,
three ImmunoMap head kidney treatments, five DevMap stages). The folder's
[README](https://salmobase.org/datafiles/datasets/chrombpnet/) (source `salmobase/README.md`) introduces them.
Every release also carries the scorer, `scorer/chrombpnet_predict.py`, with each fold's null for empirical
p-values, and `benchmark/`, the model's SNP tests.
Each release's `scores/` holds the model's precomputed effects of 1,581,477 SNPs: those of salmo-snp release
atlantic_salmon-Ssal_v3.1-2026-11-26 that lie in a training peak of any of the 14 models, each scored by all five
fold models with p-values (`reports/step13_public_snps.md`). `chrombpnet_<key>.tsv.gz` is in salmo-snp's
per-variant format, from the mean of five; `chrombpnet_<key>.parquet` adds every fold's scores and p-values; the
folder's README describes the columns. salmo-snp shows them as its `chrombpnet` layer from release
atlantic_salmon-Ssal_v3.1-2026-12-07.
Each release's `tracks/` holds the model's contribution-score track, `chrombpnet_<key>.contrib_counts.bw`: how much
each base of its training peaks contributes to the predicted accessibility, as a bigWig for genome browsers
(`reports/step14_tracks.md`); the folder's README says how to read and load it.
Licence of the code, the models and the scorer: PolyForm Noncommercial 1.0.0, NMBU; commercial use needs NMBU's
permission (see [Licence](#licence)).

## Score your own SNPs

`scripts/chrombpnet_predict.py` scores SNPs with a released model, as variant-scorer scored the benchmark:

- It cuts a 2,114-bp window of Ssal_v3.1 centred on each SNP and predicts it with the ref and with the alt allele,
  on both strands.
- By default each SNP is scored by the fold model that held its chromosome out of training, so the model never saw
  that sequence. `--folds all` uses the mean of all five fold models instead.
- It runs the ONNX copies of the models with onnxruntime: Python 3.9 or newer, numpy and onnxruntime, with no
  TensorFlow needed. It works on a laptop CPU or a GPU.
- Its scores equal variant-scorer's on each release's test SNPs.

### On Orion

```bash
scripts/predict.sh my_snps.vcf.gz my_results/
```

This submits a CPU job (16 cores) with the Gill model. Options:

- `--gpu`: run on a GPU, for tens of thousands of SNPs or more;
- `--models Gill,Liver`: score with several models;
- `--all-folds`: the five-fold mean;
- `--top N`: how many SNPs get profiles and plots (default 20).

The log goes to `<results>/logs/predict-<job>.out`. Try it on `tests/example_snps.tsv`.

### Anywhere else

```bash
pip install numpy onnxruntime matplotlib          # matplotlib only for the plots
scripts/predict_download.sh Gill                  # the model and its scorer, checked against SHA256SUMS (about 150 MB)
curl -O https://salmobase.org/datafiles/genomes/AtlanticSalmon/Ssal_v3.1/sequence_Ensembl/Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz
gunzip Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz
cd chrombpnet_models/v1/Gill
python scorer/chrombpnet_predict.py --model . \
  --genome ../../../Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa --self-test   # checks this computer gives the expected scores
python scorer/chrombpnet_predict.py --model . \
  --genome ../../../Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa --variants my_snps.vcf.gz --out my_results/
```

The release carries its own copy of the scorer, `scorer/chrombpnet_predict.py`, the version that passed that
release's checks. Without this repository, download the release's files listed in its `SHA256SUMS` (all but the
`folds/` Keras models) and check them with `sha256sum -c`.

Notes:

- The genome must be uncompressed. The first run indexes it, which takes a few minutes; `samtools faidx` does the
  same.
- `--gpu` needs onnxruntime-gpu. `--threads N` sets the number of CPU cores.
- Speed on Orion's CPU nodes: one core scores about one SNP a second, and 16 cores score 1,000 SNPs in about 3
  minutes, including loading the models (`reports/step7_scorer.md`).

### Input

Any of these, plain or gzipped:

- **A VCF.** Each alt allele becomes its own row.
- **A table with a header** naming `chrom`, `pos`, `ref` and `alt`, and optionally `id`. It may be tab- or
  comma-separated.
- **Four or five columns without a header:** `chrom pos ref alt [id]`.

Positions are 1-based on Ssal_v3.1. Chromosomes are 1-29, and `1`, `chr1` and `ssa01` all work. Give alleles as ref
and alt, with ref the Ssal_v3.1 base.

Only SNPs are scored. Indels, other chromosomes, a ref that differs from the genome (the note says when the alleles
look swapped) and SNPs within 1,057 bp of a chromosome end are kept in the output, marked as not scored with the
reason.

### Output

| File | What it is |
|---|---|
| `scores.tsv` | One row per input variant and model, with the columns below. |
| `salmo-snp/chrombpnet_<model>.tsv.gz`, `salmo-snp/layers.yaml` | The scores in salmo-snp's per-variant format (`chrom pos ref alt score`, score = \|logFC\|, then `pvalue` and `jsd_pvalue` when the release has a null), and the layer entry that adds them to salmo-snp. salmo-snp then shows them in its Table, the variant card and the locus browser. |
| `variants.<model>.bed` | The scored SNPs as a genome-browser track (IGV, JBrowse): red where alt is predicted more accessible, blue where less. |
| `profiles.tsv.gz`, `plots/` | The predicted ATAC signal with each allele over the 1,000 bp around the top SNPs, as data and as plots. |
| `overview.png` | Your SNPs' \|logFC\| against 100,000 random public SNPs, and along the genome. |
| `README.txt`, `run.json` | Every column explained; versions, settings and checksums of the run. |

Columns of `scores.tsv`:

| Column | Meaning |
|---|---|
| `id`, `chrom`, `pos`, `ref`, `alt` | As given; `id` is `chrom_pos_ref_alt` when the input has none. |
| `model`, `fold` | The model, and the fold model that scored the SNP (`all` with `--folds all`). |
| `scored`, `note` | `false`, with the reason, when the variant could not be scored. |
| `ref_counts`, `alt_counts` | Predicted bias-free ATAC counts (Tn5 cuts) in the 1,000 bp around the SNP. |
| `logfc` | log2(alt_counts / ref_counts): above 0, the alt allele is predicted more accessible. |
| `abs_logfc` | The effect size, \|logFC\|. |
| `jsd` | Jensen-Shannon distance between the ref and alt predicted profiles: a change of shape, even where the counts barely change. |
| `active_allele_quantile` | Where the more accessible allele's predicted counts fall among the model's own peaks (0-1). |
| `abs_logfc_x_jsd_x_active_allele_quantile` | variant-scorer's integrative score: the three multiplied. |
| `abs_logfc_percentile`, `jsd_percentile` | The share of 100,000 random public SNPs, scored the same way, with a lower value (0.99 = top 1%). With `--folds all`, among the same SNPs' mean of five folds. |
| `logfc_pval`, `abs_logfc_pval`, `jsd_pval` | Empirical p-values against the fold model's null of 1,000,000 dinucleotide-shuffled variants, as Marderstein, Kundu et al. made them with variant-scorer (bioRxiv 2025, [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026, [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)): (null scores at least as extreme + 1) / (N + 1), both tails for logFC. With `--folds all`, the geometric mean of the five folds' p-values. A p-value ranks a SNP against shuffled sequence, not against other real SNPs. |
| `in_peak`, `nearest_summit_bp` | Whether the SNP is inside a training peak, and its distance to the nearest peak summit. |
| `logfc_sd` | With `--folds all` only: the standard deviation of logFC over the five fold models. |

### From Python

This is for salmo-snp's server, which keeps the models loaded and scores SNPs one at a time:

```python
from chrombpnet_predict import Genome, Model, score_variants
genome = Genome("Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa")
gill = Model("chrombpnet_models/v1/Gill", threads=8)
rows = score_variants(genome, gill, [("1", 133815, "T", "C", "my_snp")], progress=False)
```

`rows` holds one dict per variant, with the columns above.

### What the files in a release's `scorer/` are

| File | What it is |
|---|---|
| `fold_<k>.onnx` | Each fold's bias-free model, converted by tf2onnx. The largest difference from the Keras model on real windows is about 1e-6. |
| `peak_counts.npz` | Each fold's predicted counts over the training peaks: the reference for the active-allele quantile. |
| `background.npz` | The held-out \|logFC\| and JSD of the benchmark's 100,000 random public SNPs: the reference for the percentiles. |
| `null.npz` | Each fold's null: the logFC, \|logFC\| and JSD of 1,000,000 dinucleotide-shuffled variants, made by variant-scorer from the random public SNPs. The reference for the p-values. |
| `background_mean.npz` | The same 100,000 random public SNPs' mean of five folds: the reference for the percentiles with `--folds all`. |
| `test_variants.tsv` | Test SNPs with variant-scorer's scores and p-values, which `--self-test` compares against. |
| `manifest.json` | Folds and their test chromosomes, lengths, files, checksums and provenance. |

`scripts/09_scorer_bundle.sbatch` builds these files for each model; `07_release.sbatch` adds them to the release.
The null files come from `scripts/11_null_array.sbatch`, `12_null_summary.sbatch` and `13_null_scorer.sbatch`;
`14_null_publish.sh` adds them to the scorer files (`reports/step11_significance.md`).

## Licence

Copyright Norwegian University of Life Sciences (NMBU); author and maintainer Gareth Gillard.
[PolyForm Noncommercial 1.0.0](LICENSE) covers the code in this repository and the released models, scorer, scores and
tracks (`LICENSE_MODELS`, the same text, goes into every release folder as its LICENSE). They are free for research,
teaching and other noncommercial use, including by universities, public research institutes and government bodies.
Commercial use (for example by breeding companies) needs NMBU's permission; contact Gareth Gillard. The training data
are AQUA-FAANG's (ENA, open data); ChromBPNet and variant-scorer, which the project uses, are under the MIT licence.
Contributions are welcome by pull request: see [CONTRIBUTING.md](CONTRIBUTING.md); contributors accept the
[Contributor License Agreement](CLA.md), which keeps their copyright and gives NMBU a licence to their work.
