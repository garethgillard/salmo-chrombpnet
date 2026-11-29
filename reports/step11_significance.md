# Step 11: significance, empirical p-values against a shuffled null

G's request (2026-11-29): add empirical p-values to the ChromBPNet variant scores, made exactly as Marderstein, Kundu
et al. 2025 made them with variant-scorer. The brief is salmo-snp's docs/CHROMBPNET.md, "Significance: p-values
against a shuffled null" (on salmo-snp's branch `claude/amazing-mendel-yr01wa`, c98cc9e, read 2026-11-29).

## Method

- One null per fold model, made by variant-scorer itself (commit 0e1e341, `tools/variant-scorer`), with the released
  files: `scripts/11_null.sbatch` runs
  `variant_scoring.per_chrom.py -l <the 100,000 random public SNPs> -sc chrombpnet -g <Ssal_v3.1 chr1-chr29 FASTA>
  -s <chrom sizes> -m <release>/folds/fold_<k>/chrombpnet_nobias.h5 -p <release>/training_peaks.narrowPeak.gz
  -o <out>/fold_<k> --no_hdf5 --total_shuf 1000000 --random_seed 1234 --merge` (not `-n 0`).
- The random public SNPs: `benchmark/caqtl/background.tsv.gz` (100,000; the set behind each release's
  `scorer/background.npz`), in variant-scorer's list format at `null/random_public.variants.tsv` (file order kept, so
  the null is reproducible from the list).
- variant-scorer draws the null variants from the list (with replacement, since the list is shorter than the null),
  shuffles each one's 2,114-bp window keeping its dinucleotides, with its own seed, puts the variant's two alleles at
  the centre, and scores it as the observed variants are. P-values (`get_pvals`): (null scores at least as extreme +
  1) / (N + 1); right tail for |logFC| and JSD, both tails (twice the smaller) for the signed logFC.
- Settings: `config.yaml` `null` (dir, base, total_shuf, random_seed).

## Pilot

- Gill fold 0 with `--total_shuf 10000`: job 1559124, submitted 20:49 on 29 November
  (`scripts/submit.sh --nice=1000 scripts/11_null.sbatch Gill 0 10000 <results>/null/pilot/Gill`), ran 20:59-21:48 on
  gn-0 (48 min 48 s; peak memory 7.0 GB), on the GPU MidGastrulation fold 3 freed. Output in `<results>/null/pilot/Gill/`.
- Its phases, from the log's time stamps:

  | Phase | Items | Time | Rate |
  |---|---|---|---|
  | Null variants: shuffle and predict (both alleles, both strands) | 10,000 | 155 s | 65 a second (258 predictions) |
  | Peaks, for the active-allele quantiles | 212,432 | 1,370 s | 155 a second (310 predictions) |
  | Null scores (JSD, quantiles) | 10,000 | 7 s | |
  | The random SNPs: predict and score | 100,000 | 1,385 s | 72 a second (289 predictions) |

- Checks: the random SNPs' scores equal the benchmark's fold 0 scores of the same SNPs (20,627 held out by fold 0) to
  3e-6 in logFC and 7e-7 in JSD (GPU rounding). The null's 10,000 variants come from 10,000 different random SNPs.
- With only 10,000 null variants (smallest p 1e-4), the random SNPs' shares: |logFC| P < 0.01 2.6%, P < 0.05 9.7%;
  JSD 1.1% and 5.7%; signed logFC 2.7% and 9.7%. The null's |logFC| is smaller than the random SNPs' (median 0.015
  against 0.019; 99th percentile 0.121 against 0.189), its JSD about the same (0.0093 against 0.0095).

## Estimate of the full run (21:55 on 29 November, for G)

- A fold: 1,000,000 null variants at 65 a second (4.3 h), their scores (about 15 min), the model's peaks at 155 a
  second, and the 100,000 random SNPs (23 min): 5.3 h for Gill (212,433 peaks), 5.4-5.5 h for Brain and Testis
  (275,643 and 263,642), 5.7 h for Liver (392,222) and 5.8 h for Ovary (441,527).
- All 25 folds: about 139 GPU-hours. The gill layer's 216,592 SNPs against each fold's null: about 1.3 h a fold, 6
  GPU-hours. Together about 145 GPU-hours: about 24 h on six GPUs, 72 h on two.
- Memory: about 50 GB a null job (variant-scorer keeps both alleles' 1,000-bp profiles of all 1,000,000 null variants,
  on both strands, before averaging), so the full runs ask for 80 GB. Disk: about 400 MB a fold for the null table,
  12 GB in all; `scorer/null.npz` about 60 MB a model.
- The GPUs: our training holds the six usable ones (gn-0, gn-1) until about Monday afternoon to Tuesday. The two
  can't both have them.

## The full run (G, 22:00 on 29 November: "Two GPUs now, Gill first")

- Training's array (1543178) was limited to 4 tasks at once at 22:00 (`scontrol update JobId=1543178
  ArrayTaskThrottle=4`; it was 6), so that the null runs can have two GPUs and ours stay at six in all. Running
  training tasks go on; the next two GPUs they free go to the null runs. Once training has ended, the null array can
  take all six.
- The null array: job 1559129, 25 tasks, at most 2 at once, Nice 1000:
  `scripts/submit.sh --nice=1000 --array=1-25%2 scripts/11_null_array.sbatch <results>/null/v1/tasks.tsv`.
  - Tasks 1-5: Gill folds 0-4, each followed by the gill layer's SNPs scored against the fold's new null; tasks 6-25:
    Liver, Brain, Testis and Ovary, folds 0-4 each.
  - A task runs `scripts/11_null.sbatch <model> <fold> 1000000 <results>/null/v1/<model>`, then for Gill
    `scripts/11_null.sbatch Gill <fold> sh <results>/null/v1/Gill/fold_<k>.variant_scores.shuffled.tsv
    <results>/null/v1/Gill/gill_layer <results>/null/v1/Gill/gill_layer.variants.tsv`.
  - The second run reuses the null run's peak predictions: the same model and peaks, which variant-scorer takes up
    when their peak ids match, so it doesn't predict them again.
- The gill layer's SNPs: salmo-snp's `chrombpnet_gill/variants.tsv` (the 216,592 SNPs behind the published
  `chrombpnet_gill.tsv.gz`), in variant-scorer's list format at `<results>/null/v1/Gill/gill_layer.variants.tsv`. All
  of them are scored by all five folds, so the held-out fold's scores and the mean of five come from the same runs.

## The steps after the nulls

- `scripts/12_null_summary.sbatch <model> [<layer> <published score file>]` (CPU): variant-scorer's
  `variant_summary_across_folds.py` over the five folds' scores (mean scores, geometric-mean p-values) of the random
  SNPs and of the layer's SNPs; then `scripts/null_summary.py`: each SNP's held-out p-values
  (`heldout.variant_scores.tsv.gz`), the shares with P < 0.01 and P < 0.05, the null's quantiles beside the random
  SNPs' (`summary.md`, `summary.json`), and the published score file again with `pvalue` (abs_logfc.pval) and
  `jsd_pvalue` (jsd.pval) from the held-out fold, as its score is, checked against that score.
- `scripts/13_null_scorer.sbatch <model>` (CPU): variant-scorer scores the release's 200 test SNPs again with `-sh`
  <the fold's null> (Keras on CPU, no peaks: the p-values of logFC, |logFC| and JSD don't use them); then
  `scripts/null_bundle.py` writes `scorer/null.npz`, `manifest.json` with a `null` block, `test_variants.tsv` with
  logfc_pval, abs_logfc_pval and jsd_pval, and `chrombpnet_predict.py` 1.1.0, into `<results>/null/v1/<model>/scorer/`.
  It fails unless the scorer's rule on `null.npz`, applied to variant-scorer's own scores, gives variant-scorer's
  p-values within one null variant a tail (the null rounded to float32 and to text), and unless the staged release
  passes `--self-test` with onnxruntime and Keras: the scores as before, and each p-value, the scorer's and
  variant-scorer's, inside the range the null gives the SNP's score moved by 1e-4.
- `chrombpnet_predict.py` 1.1.0: `logfc_pval`, `abs_logfc_pval` and `jsd_pval` in scores.tsv (variant-scorer's
  get_pvals against the fold's null; with `--folds all`, the geometric mean over the five folds), and `pvalue` and
  `jsd_pvalue` in its salmo-snp file, when the release has `scorer/null.npz`; releases without it score as before.
- Tested on the pilot's null (10,000 variants, used for all five folds; `<results>/null/pilot/test_Gill/`): the
  summary (job 1559136) and the scorer files (job 1559137: both backends PASS; the rule on `null.npz` within 2, 1
  and 0 null variants of variant-scorer's logFC, |logFC| and JSD p-values; the p-value run's scores within 5e-6 of
  the release's test scores).
- Gill's, queued behind its five null tasks (1559129_1-5): the summary with the gill layer and the published
  `chrombpnet_gill.tsv.gz` (sha256 88007cf6..., the salmobase copy), job 1559138; the scorer files, job 1559139.
