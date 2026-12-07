---
title: "Salmobase - ChromBPNet HeadKidney_invivo_polyIC v1: SNP scores"
---

<!-- Source: salmo-chrombpnet (https://github.com/garethgillard/salmo-chrombpnet), salmobase/AtlanticSalmon/v1/HeadKidney_invivo_polyIC/scores/README.md,
     written by scripts/salmobase_readmes.py and sent here by scripts/08_salmobase_readme.sh. -->

> The HeadKidney_invivo_polyIC ChromBPNet model's predicted effects of 1,581,477 Atlantic salmon SNPs (Ssal_v3.1) on ATAC-seq
> accessibility in head kidney after a poly I:C injection (viral mimic). Precomputed for [salmo-snp](https://github.com/garethgillard/salmo-snp); free for
> noncommercial use.

**Trust:** predicts head kidney accessibility well, but its SNP effects can't be tested in head kidney (there are no genotyped fish or caQTL for it). On the allelic imbalance of brain and liver it is right more often than chance, but less often than those tissues' own models. The [model card](../) says what was tested and where the model is weak: read
it before using the scores.

## Files

| File | Size | Contents |
|---|---|---|
| [`chrombpnet_head_kidney_polyic.tsv.gz`](chrombpnet_head_kidney_polyic.tsv.gz) | 37 MB | one row per SNP: `chrom pos ref alt score effect percentile pvalue jsd_pvalue` |
| [`chrombpnet_head_kidney_polyic.parquet`](chrombpnet_head_kidney_polyic.parquet) | 291 MB | the same rows with each fold model's values and this model's peaks (57 columns) |

Each has a `.sha256` file: `sha256sum -c chrombpnet_head_kidney_polyic.tsv.gz.sha256` checks a download.

## The SNPs

- **The set:** salmo-snp release `atlantic_salmon-Ssal_v3.1-2026-11-26` has 9,287,924 single-base SNPs (its `public_af` and `synchrosmolt_af`
  tables and its known loci). The 1,581,500 of them that lie inside a training peak of at least one of the
  14 models were scored. SNPs outside every model's peaks are not in these files.
- **Not scored:** 23, within the first 948 bp of
  chromosomes 2, 6 and 15: too close to the chromosome's start for the model's 2,114 bp input.
- **The same in every model:** all 14 models' files have the same 1,581,477 SNPs in the same order
  (chromosome 1-29, then position, ref, alt), so they line up row by row.
- **This model's own peaks:** 197,996 of the SNPs lie inside one of HeadKidney_invivo_polyIC's training peaks (`in_peak` in the
  Parquet file) and 368,938 within 500 bp of a HeadKidney_invivo_polyIC peak summit (`near_summit`). The others lie in other
  models' peaks.

## Columns

| Column | Meaning |
|---|---|
| `chrom` | chromosome, 1-29 (Ensembl names, Ssal_v3.1) |
| `pos` | position, 1-based |
| `ref`, `alt` | the alleles, exactly as in the salmo-snp release |
| `score` | \|logFC\|: the absolute log2 fold change, alt over ref, of the ATAC counts the model predicts in the 1,000 bp around the SNP; the mean of the five fold models |
| `effect` | logFC with its sign: above zero the alt allele is predicted more accessible, below zero less |
| `percentile` | the share of 100,000 random public SNPs, scored the same way, with a lower score |
| `pvalue` | the empirical p-value of `score`: each fold model's against its null of 1,000,000 dinucleotide-shuffled variants, combined as the geometric mean of the five |
| `jsd_pvalue` | the same for the JSD, the change in the shape of the predicted ATAC profile |

The Parquet file has `chrom`, `pos`, `ref`, `alt` and `percentile`, then (float32):

- `fold<k>_<value>` from fold model k (0-4); `mean_<value>`, their mean (the TSV's `score` is `mean_abs_logfc`,
  `effect` is `mean_logfc`, `pvalue` is `mean_abs_logfc_pval` and `jsd_pvalue` is `mean_jsd_pval`); and
  `heldout_<value>` from the fold model that held the SNP's chromosome out of training (`heldout_fold`).
- `<value>` is `logfc`, `abs_logfc`, `jsd`, `active_allele_quantile` (the predicted accessibility of the more
  accessible allele, as a quantile of the model's predictions over its training peaks), or one of their p-values:
  `logfc_pval` (two-tailed), `abs_logfc_pval` and `jsd_pval`.
- `in_peak` and `near_summit`, as above.

## In numbers

The share of SNPs below two p-value cut-offs, by the mean of the five fold models:

| SNPs | Number | `pvalue` < 0.01 | `pvalue` < 0.05 | `jsd_pvalue` < 0.01 | `jsd_pvalue` < 0.05 |
|---|---|---|---|---|---|
| all scored | 1,581,477 | 0.69% | 3.17% | 0.68% | 3.45% |
| in HeadKidney_invivo_polyIC's peaks | 197,996 | 1.61% | 6.58% | 1.34% | 6.94% |

## Read them

In Python, the TSV with pandas:

```python
import pandas as pd
t = pd.read_table("chrombpnet_head_kidney_polyic.tsv.gz", dtype={"chrom": str})
```

The Parquet file with [DuckDB](https://duckdb.org), straight from salmobase (it reads only the parts it needs):

```sql
SELECT chrom, pos, ref, alt, mean_logfc, mean_abs_logfc_pval, heldout_logfc, in_peak
FROM 'https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/HeadKidney_invivo_polyIC/scores/chrombpnet_head_kidney_polyic.parquet'
WHERE chrom = '25' AND pos BETWEEN 28950000 AND 29070000;  -- vgll3 and akap11
```

To score SNPs that are not here, use the model's own scorer (`scorer/` in the [model folder](../); the model card's
"Score your own SNPs").

## How they were made

- **Scoring:** [variant-scorer](https://github.com/kundajelab/variant-scorer) (commit 0e1e341) with each fold's
  bias-free model (`folds/fold_<k>/chrombpnet_nobias.h5`): the 2,114 bp of Ssal_v3.1 centred on the SNP, with each
  allele, both strands averaged. Then its `variant_summary_across_folds.py`: the mean of the five fold models, and the
  geometric mean of their p-values.
- **P-values:** against each fold model's null of 1,000,000 dinucleotide-shuffled variants (`scorer/null.npz` in the
  model folder), made as Marderstein, Kundu et al. made theirs (Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)).
- **Held out:** the mean of five includes the four fold models that trained on the SNP's chromosome. The `heldout_*`
  columns come from the one model that never saw it, as the model card's benchmark does.
- **Run:** on Orion, NMBU's computing cluster, 3-7 December 2026, by salmo-chrombpnet's
  `scripts/16_public_list.sbatch`, `17_public_array.sbatch` and `18_public_merge.sbatch`.

## Licence and citation

- The scores, like the models: copyright Norwegian University of Life Sciences (NMBU),
  [PolyForm Noncommercial 1.0.0](../LICENSE). Free for research, teaching and other noncommercial use; commercial use
  needs NMBU's permission.
- Please cite ChromBPNet, AQUA-FAANG and salmo-chrombpnet, as the
  [ChromBPNet README](../../../../README.html#licence-and-citation) lists them.
