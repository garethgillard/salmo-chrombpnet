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

## Progress

- **Gill fold 0** (task 1, job 1559130, gn-0) ran 22:13 on 29 November to 04:22 on 30 November (6 h 9 min; peak
  memory 45 GB). Its phases, from `null/v1/Gill/fold_0.log` and `gill_layer/fold_0.log`:

  | Phase | Items | Time |
  |---|---|---|
  | Null variants: shuffle and predict | 1,000,000 | 4 h 16 min (22:13-02:29; 65 a second, as the pilot) |
  | Peaks, for the active-allele quantiles | 212,432 | 24 min |
  | Null scores (JSD, quantiles) | 1,000,000 | 11 min |
  | The random public SNPs | 100,000 | 25 min |
  | The gill layer's SNPs, with `-sh` and the null run's peak scores | 216,586 | 54 min |

  - Files: `fold_0.variant_scores.shuffled.tsv` (1,000,000 rows, 382 MB), `fold_0.variant_scores.tsv` (100,000) and
    `gill_layer/fold_0.variant_scores.tsv` (216,586: variant-scorer drops 6 of the list's 216,592, the same 6 the
    published file lacks). The layer run took up the null (1,000,000 rows) and the peak scores (212,432) without
    predicting them again.
  - A first look, fold 0's model on all the SNPs (not yet each SNP's held-out fold): random public SNPs |logFC|
    P < 0.01 2.75%, P < 0.05 9.31%, JSD 1.15% and 5.99%; the gill layer's |logFC| 2.57% and 8.24%, JSD 2.76% and
    11.66%. As in the pilot, the random SNPs' |logFC| has more small p-values than a uniform 1% and 5%: the shuffled
    null's effects are smaller than real SNPs' (the summary reports both sets' shares against it).
- **Gill fold 1** (task 2, job 1559140, gn-1) ran 23:20 to 05:13 (5 h 53 min; peak memory 44 GB): the null 4 h 4 min,
  the peaks 23 min, the null scores 11 min, the random SNPs 24 min, the gill layer 51 min. The same row counts as fold
  0 (1,000,000; 100,000; 216,586).
- **Gill fold 2** (task 3, job 1559144, gn-0) ran 04:22 to 10:29 (6 h 7 min; peak memory 52 GB): the null 4 h 13
  min, the peaks 24 min, the null scores 11 min, the random SNPs 25 min, the gill layer 53 min. The same row counts.
- **Gill fold 3** (task 4, job 1559147, gn-1) ran 05:13 to 11:06 (5 h 52 min; peak memory 38 GB): the null 4 h 3
  min, the peaks 23 min, the null scores 11 min, the random SNPs 23 min, the gill layer 51 min. The same row counts.
- **Gill fold 4** (task 5, job 1559206, gn-0) ran 10:29 to 16:37 (6 h 8 min; peak memory 42 GB): the null 4 h 14
  min, the peaks 24 min, the null scores 10 min, the random SNPs 24 min, the gill layer 53 min. The same row counts:
  all five Gill nulls are done. **Liver fold 0** (task 6, job 1559238) started 11:06 on gn-1, on Gill fold 3's GPU:
  the other models' nulls have begun.
- **The rest:** the 20 nulls of Liver, Brain, Testis and Ovary (about 5.6 h each, 112 GPU-hours) run two at a time
  until training's last tasks have started (LateSomitogenesis folds 2-4, about 13:00-14:00); after that, each GPU
  training frees goes to the null array (its limit raised step by step, ours staying at six GPUs), from about 19:00.
  They end about Tuesday 1 December, late afternoon to evening.
- **16:22: limit 3.** Training's last task (LateSomitogenesis fold 4) started at 16:17, so training holds 3 GPUs; the
  null array's limit went up from 2 to 3 (`scontrol update JobId=1559129 ArrayTaskThrottle=3`), ours staying at six. The
  third waits for a free GPU (gn-0 and gn-1 are full: ours and another user's job; gn-2 and gn-3 have no free CPUs). It
  goes to 4, 5 and 6 as LateSomitogenesis folds 2, 3 and 4 end (about 17:30 and 18:00; fold 4 about 01:00, after its 3 h
  of QC, later if it trains longer).
- **Liver fold 0** (task 6, job 1559238, gn-1) ran 11:05 to 16:29 (5 h 24 min; peak memory 38 GB): the null 4 h 3
  min, the peaks 42 min (392,221, almost twice Gill's), the null scores 15 min, the random SNPs 24 min; no layer.
  1,000,000 null rows, 100,000 random SNPs. Liver fold 1 (task 7, job 1559889) started 16:29 on its GPU, so two null
  tasks still run; the third (task 8) waits for a free GPU.
- **Three null tasks from 16:38.** Liver fold 2 (task 8, job 1559925) started 16:37 on gn-0, on Gill fold 4's GPU, and
  Liver fold 3 (task 9, job 1559930) 16:38 on gn-1, on the GPU another user's job freed: three null tasks and three
  training tasks.
- **18:19: limit 4.** LateSomitogenesis fold 2 ended at 18:18, so training holds 2 GPUs; the limit went up to 4, and
  Liver fold 4 (task 10, job 1560508) started 18:20 on gn-1: all five Liver nulls running or done.
- **21:17: limit 5.** LateSomitogenesis fold 3 ended at 21:16, so training holds 1 GPU (fold 4, the last); the limit
  went up to 5, and Brain fold 0 (task 11, job 1561629) started 21:18 on gn-0: the first of Brain's nulls. The limit
  goes to 6 when fold 4 ends (about 01:15, after its QC).
- **Liver fold 1** (task 7, job 1559889, gn-1) ran 16:29 to 21:54 (5 h 25 min; peak memory 49 GB): the null 4 h 3
  min, the peaks 43 min (392,221), the null scores 15 min, the random SNPs 24 min; no layer. 1,000,000 null rows,
  100,000 random SNPs. Brain fold 1 (task 12, job 1561731) started 21:54 on its GPU: five null tasks still run
  (Liver folds 2-4, Brain folds 0-1).
- **Liver fold 3** (task 9, job 1559930, gn-1) ran 16:38 to 21:56 (5 h 18 min; peak memory 52 GB): the null 3 h 57
  min, the peaks 41 min, the null scores 17 min, the random SNPs 23 min. 1,000,000 null rows, 100,000 random SNPs.
  Brain fold 2 (task 13, job 1561732) started 21:56 on its GPU. Liver folds 2 and 4 are left (tasks 8 and 10, about
  22:00 and 23:45). Liver's summary (job 1561733: `scripts/submit.sh --nice=1000 --time=0:30:00
  --dependency=afterok:1559129_8:1559129_10 scripts/12_null_summary.sbatch Liver`; no layer) and scorer files (job
  1561734: the same with `--time=2:00:00 ... scripts/13_null_scorer.sbatch Liver`) were queued at 22:00 behind them.
- **Liver fold 2** (task 8, job 1559925, gn-0) ran 16:37 to 22:15 (5 h 38 min; peak memory 41 GB): the null 4 h 14
  min, the peaks 44 min, the null scores 15 min, the random SNPs 25 min. 1,000,000 null rows, 100,000 random SNPs.
  Brain fold 3 (task 14, job 1561741) started 22:15 on its GPU. Liver fold 4 (task 10) is the last of Liver's, about
  23:45; then Liver's summary and scorer files.
- **Liver fold 4** (task 10, job 1560508, gn-1) ran 18:20 to 23:36 (5 h 17 min; peak memory 45 GB): the null 3 h 57
  min, the peaks 41 min, the null scores 15 min, the random SNPs 23 min. All five Liver nulls done; its summary and
  scorer files ran at once (next section). Brain fold 4 (task 15, job 1561757) started 23:37 on its GPU: all five
  Brain nulls running. Brain's summary (job 1561758) and scorer files (1561759) were queued at 23:44, as Liver's,
  with `--dependency=afterok:1559129_11:1559129_12:1559129_13:1559129_14:1559129_15`.
- **01:15 on 1 December: limit 6.** LateSomitogenesis fold 4, training's last task, ended at 01:10, so the null
  array has all six of our GPUs; the limit went up to 6, and Testis fold 0 (task 16, job 1561760) started 01:15 on
  gn-0. Left after the five Brain nulls (ending about 02:45-05:00): Testis folds 1-4 and Ovary folds 0-4, nine
  tasks, six at a time; at about 5.5 h each, the last end about 14:00-16:00 on 1 December if the GPUs stay ours.
- **Brain fold 0** (task 11, job 1561629, gn-0) ran 21:18 to 02:23 (5 h 6 min; peak memory 42 GB): the null 3 h 59
  min, the peaks 30 min (275,643), the null scores 13 min, the random SNPs 23 min. 1,000,000 null rows, 100,000
  random SNPs. Testis fold 1 (task 17, job 1561783) started 02:23 on its GPU.
- **Brain fold 2** (task 13, job 1561732, gn-1) ran 21:57 to 02:58 (5 h 1 min; peak memory 38 GB): the null 3 h 56
  min, the peaks 29 min, the null scores 12 min, the random SNPs 24 min. 1,000,000 null rows, 100,000 random SNPs.
  Testis fold 2 (task 18, job 1561787) started 02:58 on its GPU.
- **Brain fold 1** (task 12, job 1561731, gn-1) ran 21:54 to 03:04 (5 h 10 min; peak memory 39 GB): the null 4 h 4
  min, the peaks 30 min, the null scores 12 min, the random SNPs 24 min. 1,000,000 null rows, 100,000 random SNPs.
  Testis fold 3 (task 19, job 1561788) started 03:04 on its GPU. Brain folds 3 and 4 are left (about 03:20 and
  04:45); then Brain's summary and scorer files.
- **Brain fold 3** (task 14, job 1561741, gn-0) ran 22:15 to 03:38 (5 h 23 min; peak memory 42 GB): the null 4 h 14
  min, the peaks 32 min, the null scores 12 min, the random SNPs 25 min. 1,000,000 null rows, 100,000 random SNPs.
  Testis fold 4 (task 20, job 1561796), the last of Testis's, started 03:38 on its GPU. Brain fold 4 is left (about
  04:45).
- **Brain fold 4** (task 15, job 1561757, gn-1) ran 23:37 to 04:39 (5 h 2 min; peak memory 45 GB): the null 3 h 58
  min, the peaks 29 min, the null scores 12 min, the random SNPs 23 min. 1,000,000 null rows, 100,000 random SNPs. All
  five Brain nulls done; its summary (job 1561758) and scorer files (1561759) ran at once (Brain's section below).
  Ovary fold 0 (task 21, job 1561803) started 04:39 on its GPU. Testis's summary (job 1561804) and scorer files
  (1561805) were queued at 04:41, as Brain's, with
  `--dependency=afterok:1559129_16:1559129_17:1559129_18:1559129_19:1559129_20`.
- **Testis fold 0** (task 16, job 1561760, gn-0) ran 01:15 to 06:15 (5 h 1 min; peak memory 38 GB): the null 3 h 58
  min, the peaks 28 min (263,642; one dropped in scoring, as one of Gill's and Liver's was), the null scores 12 min,
  the random SNPs 23 min. 1,000,000 null rows, 100,000 random SNPs. Ovary fold 1 (task 22, job 1561821) started 06:15
  on its GPU.
- **Testis fold 1** (task 17, job 1561783, gn-0) ran 02:23 to 07:30 (5 h 6 min; peak memory 40 GB): the null 4 h 2
  min, the peaks 28 min, the null scores 12 min, the random SNPs 24 min. 1,000,000 null rows, 100,000 random SNPs.
  Ovary fold 2 (task 23, job 1561828) started 07:30 on gn-2.
- **Testis fold 2** (task 18, job 1561787, gn-1) ran 02:58 to 07:58 (5 h 0 min; peak memory 39 GB): the null 3 h 57
  min, the peaks 28 min, the null scores 12 min, the random SNPs 23 min. 1,000,000 null rows, 100,000 random SNPs.
  Ovary fold 3 (task 24, job 1561833) started 07:58 on its GPU. Ovary fold 4 (task 25) is the last task left to start.
- **Testis fold 3** (task 19, job 1561788, gn-1) ran 03:04 to 08:11 (5 h 7 min; peak memory 39 GB): the null 4 h 3
  min, the peaks 28 min, the null scores 12 min, the random SNPs 24 min. 1,000,000 null rows, 100,000 random SNPs.
  Ovary fold 4 (task 25), the array's last task, started 08:11 on its GPU: all 25 tasks have started. Ovary has the
  most peaks (441,527; Liver 392,222 took 41 min), so its runs should take about 5.5 h, as Liver's: the last end
  about 13:45 on 1 December, with Ovary's summary and scorer files a few minutes after.
- **Testis fold 4** (task 20, job 1561796, gn-0) ran 03:38 to 09:01 (5 h 23 min; peak memory 44 GB): the null 4 h
  15 min, the peaks 30 min, the null scores 12 min, the random SNPs 25 min. 1,000,000 null rows, 100,000 random SNPs.
  All five Testis nulls done; its summary (job 1561804) and scorer files (1561805) ran at once (Testis's section
  below). No task was left to take its GPU: five run now (Ovary folds 0-4). Ovary's summary (job 1561840) and scorer
  files (1561841) were queued at 09:03 with
  `--dependency=afterok:1559129_21:1559129_22:1559129_23:1559129_24:1559129_25`.
- **Ovary fold 0** (task 21, job 1561803, gn-1) ran 04:39 to 10:02 (5 h 23 min; peak memory 39 GB): the null 3 h 56
  min, the peaks 47 min (441,527; one dropped in scoring), the null scores 16 min, the random SNPs 23 min. 1,000,000
  null rows, 100,000 random SNPs. Four tasks left (Ovary folds 1-4, on four GPUs), ending about 11:40, 12:55, 13:20
  and 13:35; then Ovary's summary and scorer files.
- **Ovary fold 1** (task 22, job 1561821, gn-0) ran 06:15 to 11:40 (5 h 25 min; peak memory 39 GB): the null 3 h 58
  min, the peaks 47 min, the null scores 16 min, the random SNPs 23 min. 1,000,000 null rows, 100,000 random SNPs.
  Three tasks left (Ovary folds 2-4), ending about 12:55, 13:25 and 13:35.
- **Ovary fold 2** (task 23, job 1561828, gn-2) ran 07:30 to 12:58 (5 h 29 min; peak memory 39 GB): the null 4 h 02
  min, the peaks 47 min, the null scores 16 min, the random SNPs 23 min. 1,000,000 null rows, 100,000 random SNPs.
  Two tasks left (Ovary folds 3-4), ending about 13:25 and 13:35; then Ovary's summary (1561840) and scorer files
  (1561841).
- **Ovary fold 3** (task 24, job 1561833, gn-0) ran 07:58 to 13:25 (5 h 27 min; peak memory 43 GB): the null 4 h 00
  min, the peaks 47 min, the null scores 16 min, the random SNPs 24 min. 1,000,000 null rows, 100,000 random SNPs.
  One task left (Ovary fold 4, scoring the random SNPs since 13:17), ending about 13:40.
- **Ovary fold 4** (task 25, job 1559129, gn-1) ran 08:11 to 13:41 (5 h 30 min; peak memory 42 GB): the null 4 h 02
  min, the peaks 47 min, the null scores 16 min, the random SNPs 24 min. 1,000,000 null rows, 100,000 random SNPs.
  **The null array is done:** all 25 tasks COMPLETED, 22:12 on 29 November to 13:41 on 1 December (136 GPU-hours).

## Gill's p-values (done 16:53 on 30 November)

All five Gill nulls ran in the null array (job 1559129, tasks 1-5: jobs 1559130, 1559140, 1559144, 1559147, 1559206;
22:13 on 29 November to 16:37 on 30 November, 5 h 52 min to 6 h 9 min each), each with
`variant_scoring.per_chrom.py -l <results>/null/random_public.variants.tsv -sc chrombpnet -g <Ssal_v3.1 chr1-29> -s
<chrom sizes> -m release/v1/Gill/folds/fold_<k>/chrombpnet_nobias.h5 -p release/v1/Gill/training_peaks.narrowPeak.gz
-o null/v1/Gill/fold_<k> --no_hdf5 --total_shuf 1000000 --random_seed 1234 --merge`, then the gill layer's 216,592
SNPs with the same command, `-l gill_layer.variants.tsv -sh null/v1/Gill/fold_<k>.variant_scores.shuffled.tsv` and
no `--total_shuf`. Then (submitted with `scripts/submit.sh --nice=1000 --time=...`):

- **The summary, job 1559968** (`scripts/12_null_summary.sbatch Gill gill_layer <published chrombpnet_gill.tsv.gz>`,
  47 s). The first run, job 1559138 (52 s), gave the same numbers, but it wrote the score file back through pandas,
  which turned one row's `0` into `0.0`; `null_summary.py` now appends the two columns to each published line as it
  is (commit 5ababa6), and the rerun's first seven columns are the published file byte for byte.
- **The scorer files, job 1559969** (`scripts/13_null_scorer.sbatch Gill`, 6 min): both self-tests PASS (onnxruntime
  and Keras; p-values within 1e-5 to 1.4e-4 of variant-scorer's, all inside the null's range for a score change of
  1e-4). The first run, job 1559139, failed its own check of `null.npz` against variant-scorer: up to 12 null
  variants apart for logFC, 6 for |logFC| and 3 for JSD, where it allowed 1-2. The cause is ties: variant-scorer
  computes logFC in float32 from float32 counts, so near 0 its values lie on a grid about 1e-7 apart, and fold 0's
  1,000,000 null variants (1,000,000 distinct seeds) have only 580,477 distinct logFC values. variant-scorer compares
  the SNP's float32 score with the null's text values read back as float64, which fall either side of a tie;
  `null.npz` keeps float32, so ties count as at least as extreme (the rule as written). Replaying variant-scorer's
  comparison reproduces its p-values exactly (fold 0: 0 null variants apart for logFC and |logFC|). The check now
  allows, for each SNP, the number of null scores tied with its score (plus one; twice that for both tails): every
  difference is within it (at most 6 ties at a test score). In p-values the differences are at most 1.2e-5.

Files, in `<results>/null/v1/Gill/`:

- `gill_layer/chrombpnet_gill.tsv.gz` (sha256 b9f6fd22...; 216,586 rows): the published file (sha256 88007cf6...)
  with `pvalue` (variant-scorer's abs_logfc.pval) and `jsd_pvalue` (jsd.pval), from the fold that held each SNP's
  chromosome out, as its score is. The score equals variant-scorer's held-out |logFC| within 1e-5 (the two runs' GPU
  arithmetic and the published 6 digits); the effect's sign agrees but for 8 rows, all with |logFC| at most 3e-6.
- `scorer/`: `null.npz` (20 MB: 15 sorted float32 arrays of 1,000,000), `manifest.json` with its `null` block,
  `test_variants.tsv` with logfc_pval, abs_logfc_pval and jsd_pval for the 200 test SNPs, and
  `chrombpnet_predict.py` 1.1.0 (the repository's). No private paths in them.
- `summary.md`, `summary.json`, `heldout.variant_scores.tsv.gz` and `all.mean.variant_scores.tsv` (random SNPs; the
  same under `gill_layer/`).

The shares (held-out fold: each SNP scored by the model that did not train on its chromosome; mean of five: the
geometric mean of the five folds' p-values):

| SNPs | Score | By | n | P < 0.01 | P < 0.05 | Smallest p |
|---|---|---|---|---|---|---|
| random public SNPs | \|logFC\| | held-out fold | 100,000 | 2.74% | 9.13% | 1e-06 |
| random public SNPs | \|logFC\| | mean of five | 100,000 | 1.54% | 5.99% | 1.4e-06 |
| random public SNPs | JSD | held-out fold | 100,000 | 1.46% | 6.81% | 1.8e-05 |
| random public SNPs | JSD | mean of five | 100,000 | 0.67% | 3.88% | 3e-05 |
| random public SNPs | logFC, both tails | held-out fold | 100,000 | 2.77% | 9.25% | 2e-06 |
| random public SNPs | logFC, both tails | mean of five | 100,000 | 1.56% | 6.13% | 2.8e-06 |
| gill layer SNPs | \|logFC\| | held-out fold | 216,586 | 2.34% | 7.88% | 1e-06 |
| gill layer SNPs | \|logFC\| | mean of five | 216,586 | 1.32% | 5.15% | 3e-06 |
| gill layer SNPs | JSD | held-out fold | 216,586 | 3.13% | 12.43% | 1e-06 |
| gill layer SNPs | JSD | mean of five | 216,586 | 1.75% | 8.94% | 1.5e-06 |
| gill layer SNPs | logFC, both tails | held-out fold | 216,586 | 2.36% | 7.93% | 2e-06 |
| gill layer SNPs | logFC, both tails | mean of five | 216,586 | 1.31% | 5.14% | 4.3e-06 |

| Quantile | Null \|logFC\| | Random SNPs \|logFC\| | Null JSD | Random SNPs JSD |
|---|---|---|---|---|
| 0.5 | 0.0147 | 0.0176 | 0.0089 | 0.0091 |
| 0.9 | 0.0472 | 0.0607 | 0.0136 | 0.0145 |
| 0.99 | 0.1147 | 0.1879 | 0.0234 | 0.0254 |
| 0.999 | 0.2371 | 0.4922 | 0.0434 | 0.0446 |

- The random public SNPs have more small |logFC| p-values than a uniform 1% and 5% (2.74% and 9.13% held out): the
  shuffled null's effects are smaller than real SNPs' (99th percentile 0.115 against 0.188). So against this null,
  P < 0.01 picks out about 2.7% of random public SNPs, not 1%. Their JSD is close to the null's (1.46%).
- The gill layer's SNPs have slightly fewer small |logFC| p-values than the random SNPs (2.34% against 2.74%) and
  twice as many small JSD p-values (3.13% against 1.46%).
- The mean of five is the more conservative (each SNP's five p-values, four from models that trained on its
  chromosome).
- The random SNPs' held-out |logFC| equals the release's `background.npz` (the same SNPs, the benchmark's scoring)
  within 2.3e-6 when both are sorted.
- **Publishing: G (21:38 on 30 November): "Not yet".** The files stay in `<results>/null/v1/Gill/`; nothing is
  staged into the release or uploaded until G says so. Not asked again at each event.
- **Published 15:49 on 1 December**, from the mean of five (salmo-snp DECISIONS #82): see "The mean of five, and the
  p-value files on salmobase" below.
- No threshold is set here: salmo-snp's p-value cut-off is G's (DECISIONS #81).

## Liver's p-values (done 23:41 on 30 November)

All five Liver nulls ran in the null array (tasks 6-10: jobs 1559238, 1559889, 1559925, 1559930, 1560508; 11:05 to
23:36 on 30 November, 5 h 17 min to 5 h 38 min each), with the same commands as Gill's (`-m
release/v1/Liver/folds/fold_<k>/chrombpnet_nobias.h5 -p release/v1/Liver/training_peaks.narrowPeak.gz`), and no score
layer (salmo-snp has none for Liver). Then, queued at 22:00 with `--dependency=afterok:1559129_8:1559129_10`:

- **The summary, job 1561733** (`scripts/submit.sh --nice=1000 --time=0:30:00 ... scripts/12_null_summary.sbatch
  Liver`, 21 s).
- **The scorer files, job 1561734** (`scripts/submit.sh --nice=1000 --time=2:00:00 ... scripts/13_null_scorer.sbatch
  Liver`, 4 min 41 s): both self-tests PASS (onnxruntime and Keras; scores within 1.1e-5 of variant-scorer's; p-values
  within 1.1e-4 (onnxruntime) and 3.1e-5 (Keras), all inside the null's range for a score change of 1e-4). `null.npz`
  against variant-scorer: at most 12, 6 and 1 null variants apart (logFC, |logFC|, JSD), every one within its float32
  ties (at most 6 at a test score).

Files, in `<results>/null/v1/Liver/`: `scorer/` (`null.npz`, 22 MB, sha256 07fa4e60...; `manifest.json` with its
`null` block, provenance commit b79d92e, job 1561734; `test_variants.tsv` with the three p-values of the 200 test SNPs;
`chrombpnet_predict.py`, the repository's 1.1.0; no private paths), `summary.md`, `summary.json`,
`heldout.variant_scores.tsv.gz` and `all.mean.variant_scores.tsv`.

| SNPs | Score | By | n | P < 0.01 | P < 0.05 | Smallest p |
|---|---|---|---|---|---|---|
| random public SNPs | \|logFC\| | held-out fold | 100,000 | 1.27% | 5.07% | 1e-06 |
| random public SNPs | \|logFC\| | mean of five | 100,000 | 0.64% | 3.01% | 3.9e-06 |
| random public SNPs | JSD | held-out fold | 100,000 | 0.75% | 4.02% | 9e-06 |
| random public SNPs | JSD | mean of five | 100,000 | 0.51% | 2.74% | 6.8e-06 |
| random public SNPs | logFC, both tails | held-out fold | 100,000 | 1.28% | 5.11% | 2e-06 |
| random public SNPs | logFC, both tails | mean of five | 100,000 | 0.64% | 3.02% | 6.1e-06 |

| Quantile | Null \|logFC\| | Random SNPs \|logFC\| | Null JSD | Random SNPs JSD |
|---|---|---|---|---|
| 0.5 | 0.0189 | 0.0175 | 0.0098 | 0.0092 |
| 0.9 | 0.0768 | 0.0750 | 0.0227 | 0.0209 |
| 0.99 | 0.2402 | 0.2721 | 0.0600 | 0.0541 |
| 0.999 | 0.5674 | 0.7521 | 0.1288 | 0.1189 |

- Liver's null is close to real SNPs: 1.27% of the random public SNPs have |logFC| P < 0.01 held out and 5.07% P <
  0.05, near the nominal 1% and 5% (Gill: 2.74% and 9.13%). Its null's 99th percentile |logFC| is 0.240 against the
  random SNPs' 0.272 (Gill: 0.115 against 0.188).
- For JSD the null is slightly above the random SNPs at every quantile, so fewer than nominal reach P < 0.01 (0.75%).
- The random SNPs' held-out |logFC| equals the release's `background.npz` within 3.7e-6 when both are sorted.
- Publishing waits for G, as Gill's does.

## Brain's p-values (done 04:45 on 1 December)

All five Brain nulls ran in the null array (tasks 11-15: jobs 1561629, 1561731, 1561732, 1561741, 1561757; 21:18 on
30 November to 04:39 on 1 December, 5 h 1 min to 5 h 23 min each), with the same commands as Liver's (`-m
release/v1/Brain/folds/fold_<k>/chrombpnet_nobias.h5 -p release/v1/Brain/training_peaks.narrowPeak.gz`), and no score
layer. Then, queued at 23:44 with `--dependency=afterok:1559129_11:1559129_12:1559129_13:1559129_14:1559129_15`:

- **The summary, job 1561758** (`scripts/submit.sh --nice=1000 --time=0:30:00 ... scripts/12_null_summary.sbatch
  Brain`, 21 s).
- **The scorer files, job 1561759** (`scripts/submit.sh --nice=1000 --time=2:00:00 ... scripts/13_null_scorer.sbatch
  Brain`, 5 min 31 s): both self-tests PASS (onnxruntime and Keras; scores within 8.2e-6 of variant-scorer's; p-values
  within 1.4e-4 (onnxruntime) and 2.4e-5 (Keras), all inside the null's range for a score change of 1e-4). `null.npz`
  against variant-scorer: at most 8, 4 and 2 null variants apart (logFC, |logFC|, JSD), every one within its float32
  ties (at most 4 at a test score).

Files, in `<results>/null/v1/Brain/`: `scorer/` (`null.npz`, 23 MB, sha256 0099abde...; `manifest.json` with its
`null` block, provenance commit 1cf0aff, job 1561759; `test_variants.tsv` with the three p-values of the 200 test SNPs;
`chrombpnet_predict.py`, the repository's 1.1.0; no private paths), `summary.md`, `summary.json`,
`heldout.variant_scores.tsv.gz` and `all.mean.variant_scores.tsv`.

| SNPs | Score | By | n | P < 0.01 | P < 0.05 | Smallest p |
|---|---|---|---|---|---|---|
| random public SNPs | \|logFC\| | held-out fold | 100,000 | 1.41% | 5.88% | 1e-06 |
| random public SNPs | \|logFC\| | mean of five | 100,000 | 0.69% | 3.51% | 1.5e-05 |
| random public SNPs | JSD | held-out fold | 100,000 | 0.87% | 4.45% | 3e-06 |
| random public SNPs | JSD | mean of five | 100,000 | 0.60% | 3.10% | 9.8e-06 |
| random public SNPs | logFC, both tails | held-out fold | 100,000 | 1.43% | 5.89% | 2e-06 |
| random public SNPs | logFC, both tails | mean of five | 100,000 | 0.69% | 3.55% | 1.7e-05 |

| Quantile | Null \|logFC\| | Random SNPs \|logFC\| | Null JSD | Random SNPs JSD |
|---|---|---|---|---|
| 0.5 | 0.0290 | 0.0268 | 0.0132 | 0.0125 |
| 0.9 | 0.1041 | 0.1101 | 0.0265 | 0.0256 |
| 0.99 | 0.2800 | 0.3240 | 0.0596 | 0.0568 |
| 0.999 | 0.6593 | 0.8368 | 0.1377 | 0.1323 |

- Brain's null is near nominal too, a little looser than Liver's: 1.41% of the random public SNPs have |logFC| P <
  0.01 held out and 5.88% P < 0.05 (Liver 1.27% and 5.07%, Gill 2.74% and 9.13%). Its null's 99th percentile |logFC|
  is 0.280 against the random SNPs' 0.324.
- For JSD the null is slightly above the random SNPs at every quantile, as Liver's, so fewer than nominal reach P <
  0.01 (0.87%).
- The random SNPs' held-out |logFC| equals the release's `background.npz` within 5.2e-6 when both are sorted.
- Publishing waits for G, as Gill's and Liver's do.

## Testis's p-values (done 09:06 on 1 December)

All five Testis nulls ran in the null array (tasks 16-20: jobs 1561760, 1561783, 1561787, 1561788, 1561796; 01:15 to
09:01 on 1 December, 5 h 0 min to 5 h 23 min each), with the same commands as Brain's (`-m
release/v1/Testis/folds/fold_<k>/chrombpnet_nobias.h5 -p release/v1/Testis/training_peaks.narrowPeak.gz`), and no
score layer. Then, queued at 04:41 with `--dependency=afterok:1559129_16:1559129_17:1559129_18:1559129_19:1559129_20`:

- **The summary, job 1561804** (`scripts/submit.sh --nice=1000 --time=0:30:00 ... scripts/12_null_summary.sbatch
  Testis`, 21 s).
- **The scorer files, job 1561805** (`scripts/submit.sh --nice=1000 --time=2:00:00 ... scripts/13_null_scorer.sbatch
  Testis`, 4 min 39 s): both self-tests PASS (onnxruntime and Keras; scores within 5.0e-6 of variant-scorer's;
  p-values within 9.6e-5 (onnxruntime) and 3.5e-5 (Keras), all inside the null's range for a score change of 1e-4).
  `null.npz` against variant-scorer: at most 16, 8 and 2 null variants apart (logFC, |logFC|, JSD), every one within
  its float32 ties (at most 8 at a test score).

Files, in `<results>/null/v1/Testis/`: `scorer/` (`null.npz`, 22 MB, sha256 e69e07ad...; `manifest.json` with its
`null` block, provenance commit edf7d86, job 1561805; `test_variants.tsv` with the three p-values of the 200 test SNPs;
`chrombpnet_predict.py`, the repository's 1.1.0; no private paths), `summary.md`, `summary.json`,
`heldout.variant_scores.tsv.gz` and `all.mean.variant_scores.tsv`.

| SNPs | Score | By | n | P < 0.01 | P < 0.05 | Smallest p |
|---|---|---|---|---|---|---|
| random public SNPs | \|logFC\| | held-out fold | 100,000 | 1.63% | 5.62% | 1e-06 |
| random public SNPs | \|logFC\| | mean of five | 100,000 | 0.82% | 3.73% | 5.2e-06 |
| random public SNPs | JSD | held-out fold | 100,000 | 0.92% | 4.74% | 1e-06 |
| random public SNPs | JSD | mean of five | 100,000 | 0.55% | 2.99% | 8.5e-06 |
| random public SNPs | logFC, both tails | held-out fold | 100,000 | 1.62% | 5.65% | 2e-06 |
| random public SNPs | logFC, both tails | mean of five | 100,000 | 0.83% | 3.74% | 7.4e-06 |

| Quantile | Null \|logFC\| | Random SNPs \|logFC\| | Null JSD | Random SNPs JSD |
|---|---|---|---|---|
| 0.5 | 0.0190 | 0.0178 | 0.0092 | 0.0089 |
| 0.9 | 0.0701 | 0.0718 | 0.0166 | 0.0163 |
| 0.99 | 0.1812 | 0.2281 | 0.0343 | 0.0335 |
| 0.999 | 0.3812 | 0.6330 | 0.0726 | 0.0691 |

- Testis's null is near nominal at P < 0.05 (5.62% of the random public SNPs held out) and a little above it at P <
  0.01 (1.63%), between Brain (1.41%) and Gill (2.74%). The random SNPs' tail is heavier than the null's: at the
  99.9th percentile |logFC| is 0.633 against the null's 0.381 (99th: 0.228 against 0.181).
- For JSD the null is slightly above the random SNPs at every quantile, as Liver's and Brain's, so fewer than nominal
  reach P < 0.01 (0.92%).
- The random SNPs' held-out |logFC| equals the release's `background.npz` within 3.5e-6 when both are sorted.
- Publishing waits for G, as the others' do.

## Ovary's p-values (done 13:48 on 1 December)

All five Ovary nulls ran in the null array (tasks 21-25: jobs 1561803, 1561821, 1561828, 1561833, 1559129; 04:39 to
13:41 on 1 December, 5 h 22 min to 5 h 30 min each), with the same commands as Brain's (`-m
release/v1/Ovary/folds/fold_<k>/chrombpnet_nobias.h5 -p release/v1/Ovary/training_peaks.narrowPeak.gz`), and no
score layer. Then, queued at 09:03 with `--dependency=afterok:1559129_21:1559129_22:1559129_23:1559129_24:1559129_25`:

- **The summary, job 1561840** (`scripts/submit.sh --nice=1000 --time=0:30:00 ... scripts/12_null_summary.sbatch
  Ovary`, 23 s).
- **The scorer files, job 1561841** (`scripts/submit.sh --nice=1000 --time=2:00:00 ... scripts/13_null_scorer.sbatch
  Ovary`, 6 min 48 s): both self-tests PASS (onnxruntime and Keras; scores within 4.7e-6 of variant-scorer's;
  p-values within 7.4e-5 (onnxruntime) and 2.0e-5 (Keras), all inside the null's range for a score change of 1e-4).
  `null.npz` against variant-scorer: at most 10, 5 and 2 null variants apart (logFC, |logFC|, JSD), every one within
  its float32 ties (at most 5 at a test score).

Files, in `<results>/null/v1/Ovary/`: `scorer/` (`null.npz`, 22 MB, sha256 39036080...; `manifest.json` with its
`null` block, provenance commit 3cda662, job 1561841; `test_variants.tsv` with the three p-values of the 200 test SNPs;
`chrombpnet_predict.py`, the repository's 1.1.0; no private paths), `summary.md`, `summary.json`,
`heldout.variant_scores.tsv.gz` and `all.mean.variant_scores.tsv`.

| SNPs | Score | By | n | P < 0.01 | P < 0.05 | Smallest p |
|---|---|---|---|---|---|---|
| random public SNPs | \|logFC\| | held-out fold | 100,000 | 1.86% | 6.67% | 1e-06 |
| random public SNPs | \|logFC\| | mean of five | 100,000 | 0.97% | 4.35% | 4.1e-06 |
| random public SNPs | JSD | held-out fold | 100,000 | 0.94% | 4.72% | 4e-06 |
| random public SNPs | JSD | mean of five | 100,000 | 0.58% | 3.28% | 6.4e-06 |
| random public SNPs | logFC, both tails | held-out fold | 100,000 | 1.88% | 6.72% | 2e-06 |
| random public SNPs | logFC, both tails | mean of five | 100,000 | 1.01% | 4.36% | 6.4e-06 |

| Quantile | Null \|logFC\| | Random SNPs \|logFC\| | Null JSD | Random SNPs JSD |
|---|---|---|---|---|
| 0.5 | 0.0182 | 0.0188 | 0.0119 | 0.0114 |
| 0.9 | 0.0645 | 0.0730 | 0.0205 | 0.0200 |
| 0.99 | 0.1754 | 0.2372 | 0.0379 | 0.0374 |
| 0.999 | 0.3839 | 0.6187 | 0.0794 | 0.0763 |

- Ovary's null is a little above nominal at both levels: 1.86% of the random public SNPs held out reach P < 0.01 and
  6.67% P < 0.05, more than Liver, Brain and Testis (1.27-1.63%, 5.07-5.88%) and less than Gill (2.74%, 9.13%). The
  random SNPs' tail is heavier than the null's: at the 99.9th percentile |logFC| is 0.619 against the null's 0.384
  (99th: 0.237 against 0.175).
- For JSD the null is slightly above the random SNPs at every quantile, as Liver's, Brain's and Testis's, so fewer
  than nominal reach P < 0.01 (0.94%).
- The five folds' nulls differ a little: |logFC| medians 0.0170-0.0193, 99th percentiles 0.160 (fold 3) to 0.192
  (fold 4).
- The random SNPs' held-out |logFC| equals the release's `background.npz` within 4.2e-6 when both are sorted (JSD
  within 1.2e-6).
- Publishing waits for G, as the others' do.

## All five models (done 13:48 on 1 December)

| Model | \|logFC\| P < 0.01 held out | P < 0.05 | Mean of five, P < 0.01 | JSD P < 0.01 | Null scorer job |
|---|---|---|---|---|---|
| Gill | 2.74% | 9.13% | 1.54% | 1.46% | 1559969 |
| Liver | 1.27% | 5.07% | 0.64% | 0.75% | 1561734 |
| Brain | 1.41% | 5.88% | 0.69% | 0.87% | 1561759 |
| Testis | 1.63% | 5.62% | 0.82% | 0.92% | 1561805 |
| Ovary | 1.86% | 6.67% | 0.97% | 0.94% | 1561841 |

The 100,000 random public SNPs, each scored by the fold that held its chromosome out. Each model's p-value files are in
`<results>/null/v1/<Model>/` (`scorer/`, summaries; Gill also `gill_layer/`); on salmobase since 15:49 on 1
December (next section).

## The mean of five, and the p-value files on salmobase (2026-12-01)

G, after the cards' upload: "Upload the gill p-values to salmobase". Before staging, salmo-snp's brief was read again
(docs/CHROMBPNET.md on `claude/amazing-mendel-yr01wa`): it had changed after this run was set up (c98cc9e, read 29
November, to e71005c, 19:43 that day: DECISIONS #81 and #82). The layers and the card now use **the mean of the five
fold models**: the score file from the mean of five (`score` abs_logfc.mean, `effect` logfc.mean, `percentile` in a
new `scorer/background_mean.npz` of the random SNPs' mean of five, `pvalue` abs_logfc.mean.pval, `jsd_pvalue`
jsd.mean.pval), and `background_mean.npz` with a manifest block in each release. The files built on 30 November were
the held-out version. Asked which to publish, G: **"Mean of five first"**. Then, told that the other four would lag
behind Gill: **"Yes, rerun them for the other four. Get everything up to date, and delivered live on salmobase
datafiles for salmo-snp to use them."**

- **Code:** `null_summary.py` writes `<null dir>/background_mean.npz` (the random SNPs' mean-of-five abs_logfc and jsd,
  sorted float32) and the layer's score file from the mean of five, with the published file's SNPs in its order;
  `null_bundle.py` copies `background_mean.npz` into the bundle with a `background_mean` manifest block;
  `chrombpnet_predict.py` 1.2.0 gives `--folds all` percentiles from `background_mean.npz` (commit 4d46ebb).
  `predict_test.sbatch` gained test 5 (`--folds all`: every scored row has the mean of five, with percentiles and
  p-values when the release has their files). Cards (00ecfb0): the file list names `null.npz` and
  `background_mean.npz`, the scorer text the p-values, and the five trust sections a **P-values** bullet (the
  held-out and mean-of-five shares at P < 0.01); `release_card.py` refuses a trust text that describes a null the
  release lacks. Publishing scripts (91e529e): `14_null_publish.sh <model>` (checks the bundle against the scorer's
  manifest and test SNPs, keeps the replaced files in `<results>/scorer/v1/superseded/<model>_20261201/`, copies the
  bundle in) and `08_salmobase_layer.sh <model> <score file>` (a layer to `<model>/scores/`, salmo-snp's address).
- **Gill:** summary job 1564473 (58 s) and scorer files 1564474 (7 min; both self-tests PASS). The layer
  `gill_layer/chrombpnet_gill.tsv.gz` (sha256 0da409ca...): 216,586 rows, the published file's SNPs in its order;
  P < 0.01 for 1.32% (JSD 1.75%), P < 0.05 for 5.15%, as the summary's mean-of-five shares; its |logFC| correlates
  with the held-out one at r 0.79, so salmo-snp's gill values change. salmo-snp's reader at its current code
  (`read_variant_scores`, from the branch's `snpdata/src`) reads all 216,586 rows; it does not use `pvalue` and
  `jsd_pvalue` yet (salmo-snp's next pull request, as the brief says). Kept: the published file of 25 November
  (sha256 88007cf6...) in `gill_layer/published_20261125/` and the held-out version of 30 November (b9f6fd22...) in
  `gill_layer/superseded_heldout_20261130/`.
- **Liver, Brain, Testis, Ovary:** summaries 1564561, 1564563, 1564565, 1564567 (30-36 s; the same shares as before)
  and scorer files 1564562, 1564564, 1564566, 1564568 (5 min 47 s to 7 min 3 s; both self-tests PASS for each; the
  rule on `null.npz` within its float32 ties).
- **Into the releases:** `scripts/14_null_publish.sh <model>` for the five; releases rebuilt (Gill 1564612, Liver
  1564708, Brain 1564710, Testis 1564712, Ovary 1564715) and the scorer tests run on each (1564613, 1564709, 1564711,
  1564713, 1564716): all five tests pass for every model. Checks: against the salmobase share's copies only
  `MODEL_CARD.md` and the scorer's `chrombpnet_predict.py` (1.2.0), `manifest.json` and `test_variants.tsv` changed,
  and `null.npz` and `background_mean.npz` are new; the cards have the bullet and the file names; no private paths.
- **Upload** (login-03): dry run 15:47 (`<results>/logs/salmobase_sync_dry_null5_20261201_1547.log`), then
  `setsid -w env MODE=run scripts/08_salmobase_sync.sh Gill Liver Brain Testis Ovary`, 15:47:47-15:49:03
  (`<results>/logs/salmobase_sync_null5_20261201_1547.log`): 21.6-24.9 MB sent per model; each server copy matches
  its SHA256SUMS; nothing deleted. The layer: `MODE=run scripts/08_salmobase_layer.sh Gill
  <results>/null/v1/Gill/gill_layer/chrombpnet_gill.tsv.gz`, 15:48:26
  (`<results>/logs/salmobase_layer_Gill_20261201_1548.log`), to
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/scores/`; the server's copy matches its `.sha256`.
- **Over HTTPS:** the five SHA256SUMS equal Orion's, and `MODEL_CARD.md`, `scorer/manifest.json`,
  `test_variants.tsv`, `chrombpnet_predict.py`, `null.npz` and `background_mean.npz` of each match their lines; the
  layer is 0da409ca... A second dry run sends nothing (`<results>/logs/salmobase_sync_dry_after_null5_20261201_1549.log`).
- **For salmo-snp to do** (its repository): the `chrombpnet_gill` entry of `snpdata/layers.yaml` still describes the
  held-out fold ("Each SNP is scored by the fold model that held its chromosome out"); the file is now the mean of
  five, and its `pvalue` and `jsd_pvalue` wait for salmo-snp's reader. The card's predictions can read each release's
  `scorer/null.npz` and `background_mean.npz` (DECISIONS #82).
- **Muscle**, which the brief now lists too: null array 1564569 (`scripts/submit.sh --nice=1000 --array=1-5%5
  scripts/11_null_array.sbatch <results>/null/v1/tasks_muscle.tsv`; folds 0-4 on gn-1 and gn-2 from 15:29), its
  summary 1564570 and scorer files 1564571 queued behind it; then the same publishing. Done 21:16-21:21 (5 h 47 min-5 h
  52 min, 41-48 GB); summary 1564570 (23 s): random public SNPs |logFC| P < 0.01 2.06% held out, 1.03% mean of five
  (P < 0.05 7.09% and 4.38%); JSD 1.24% and 0.62%; logFC both tails 2.09%. Null quantiles beside the random SNPs':
  |logFC| 0.150 against 0.211 at the 99th percentile, 0.326 against 0.616 at the 99.9th. The three head kidney models
  follow once they have scorer files (the brief: "once their `scorer/` is published").
- **The head kidney and DevMap models** (G, 2026-12-01 evening: "make sure all the release data is the same for every
  model"): their benchmark scoring and scorer files first (step 6 report, last section), then the null array 1566830
  (40 tasks, `<results>/null/v1/tasks_catchup.tsv`, after the scoring array 1566829), each model's summary and scorer
  files behind its five tasks (`<results>/benchmark/chain_jobs_catchup.tsv`, columns 5 and 6); then the same
  publishing. Tasks 1-6 started 00:20 on 2 December, six at once. Tasks 5, 6, 1 and 3 (PBS folds 4, 0 and 2; polyIC
  fold 0) were done by 05:05-05:09 (4 h 46 min-4 h 49 min, 37-47 GB, 100,000 SNPs each); tasks 7-10 started as they
  ended. At that pace the last tasks end about 10:00 on Thursday 3 December.

## Muscle's p-values on salmobase (2026-12-01 21:42)

- Scorer files: 1564571 (5 min 46 s): both backends' self-tests PASS, scorer 1.2.0, no private paths.
- `scripts/14_null_publish.sh Muscle`: the manifest is the scorer's plus `null` and `background_mean`, and
  test_variants.tsv has the same 200 SNPs and scores, with p-values. The replaced files are kept in
  `<results>/scorer/v1/superseded/Muscle_20261201/`.
- Card: a P-values bullet in `cards/trust/Muscle.md` (2.1% held out, 1.0% mean of five). It adds that an effect from
  Muscle's leftover Tn5 bias can still reach a small p-value.
- Releases rebuilt at 21:31 (07_release 1567302 for Muscle; 1567304-1567308 for Gill, Liver, Brain, Testis and Ovary,
  whose cards now cite Marderstein, Kundu et al. with DOI links: bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6), from PubMed).
  - Checks against the share's copy: for Muscle, only the card and three scorer files change, and null.npz and
    background_mean.npz are new; for the other five, only MODEL_CARD.md changes (the P-values bullet).
- `predict_test.sbatch Muscle` (1567303, 6 min): self-test in Python 3.13 PASS; the table and VCF give the same
  scores; salmo-snp's reader OK; `--folds all` OK.
- Uploaded 21:40-21:42 (`<results>/logs/salmobase_sync_null_Muscle_doi5_20261201_2140.log`; G's "delivered live on
  salmobase datafiles"): Muscle 22.6 MB sent, the others about 0.4 MB each. Every server copy matches SHA256SUMS.
- Over HTTPS: the six SHA256SUMS equal Orion's. Muscle's card, three scorer files, null.npz and background_mean.npz
  match their lines, and the six cards have both DOI links. A second dry run sends nothing
  (`salmobase_sync_dry_after_null_Muscle_doi5_20261201_2143.log`).
- The chrombpnet folder's README (salmobase/README.md: the scorer and its nulls in the six BodyMap releases, the
  p-values among the outputs, folder sizes 500-650 MB) was sent at 21:43 by `scripts/08_salmobase_readme.sh`; both
  files match over HTTPS. The GitHub README now has the p-value columns, `null.npz` and `background_mean.npz`.
- All six BodyMap models now have p-values on salmobase. The eight head kidney and DevMap models follow (step 6 report,
  last section; null array 1566830).

## The head kidney and DevMap models' p-values (2026-12-02)

Each model's five nulls (array 1566830), then its summary and null scorer files (`<results>/benchmark/chain_jobs_catchup.tsv`),
then the same publishing as the BodyMap models. Their trust texts lose "no scorer" and gain a fold-agreement bullet,
their allelic-imbalance agreement on the brain and liver fish-sites (the cross-model tables, step 6 report, last
section; they have no genotyped fish or caQTL of their own) and the P-values bullet. `cards/common_trust.md` now says
so too ("the head kidney and embryo models only on the BodyMap tissues' allelic imbalance"), which changes all 14
cards. To be uploaded by tissue group: the three head kidney models together (with the six BodyMap cards rebuilt for the
shared text and both READMEs), then the five DevMap models.

- **HeadKidney_invivo_pbs:**
  - Nulls: tasks 1-5, 00:20 to 05:27 (4 h 46 min-5 h 8 min, 37-49 GB).
  - Summary 1566834 (23 s): random public SNPs |logFC| P < 0.01 0.84% held out, 0.47% mean of five (P < 0.05 3.90%
    and 2.30%); JSD 0.81% and 0.54%. Fewer than any BodyMap model (1.27-2.74% held out): the null's quantiles lie a
    little above the random SNPs' (|logFC| 0.237 against 0.221 at the 99th percentile, 0.514 against 0.490 at the
    99.9th).
  - Null scorer files 1566835 (4 min 35 s): both backends PASS, scorer 1.2.0, no private paths.
  - `scripts/14_null_publish.sh` 05:33 (replaced files in `<results>/scorer/v1/superseded/HeadKidney_invivo_pbs_20261202/`).
  - Trust text (48933e3): allelic imbalance 54.8% (53.5-56.1%) of 5,769 brain and 57.0% (55.2-58.8%) of 2,949 liver
    fish-sites; fold agreement 0.65-0.73, which the "Comparing treatments" bullet now gives as a measure of training
    noise; P-values 0.8% held out and 0.5% mean of five.
  - `predict_test.sbatch` 1570478 (5 min): self-test PASS; table and VCF the same; salmo-snp's reader OK; `--folds all`
    OK. Release rebuilt by 1570492 (05:39, card 48933e3): against the share's copy only MODEL_CARD.md changes, and
    `benchmark/` (3 files) and `scorer/` (13) are new; scorer 1.2.0; no eQTL rows; no private paths; 642 MB. Not
    uploaded yet.
- **HeadKidney_invivo_polyIC:**
  - Nulls: tasks 6-10, done 05:05-09:59 (4 h 46 min-4 h 51 min, 37-49 GB).
  - Summary 1566839 (22 s): |logFC| P < 0.01 0.83% held out, 0.49% mean of five (P < 0.05 3.82% and 2.29%); JSD
    0.78% and 0.54%. As for PBS, the null's quantiles lie a little above the random SNPs' (|logFC| 0.230 against 0.212
    at the 99th percentile).
  - Null scorer files 1566840 (4 min 31 s): both backends PASS, scorer 1.2.0, no private paths.
    `scripts/14_null_publish.sh` 10:09.
  - Trust text (ab47917): allelic imbalance 56.8% (55.5-58.0%) of brain and 56.1% (54.3-57.8%) of liver fish-sites;
    fold agreement 0.69-0.74; P-values 0.8% held out and 0.5% mean of five.
  - Release 1570672 (10:09, card ab47917), `predict_test.sbatch` 1570673 (5 min): every test passes; against the
    share only MODEL_CARD.md changes, and `benchmark/` and `scorer/` are new; 642 MB. Not uploaded yet.
- **HeadKidney_invivo_vibrio:**
  - Nulls: tasks 11-15, done 10:31-14:40 (4 h 44 min-5 h 4 min, 44-52 GB).
  - Summary 1566844 (21 s): |logFC| P < 0.01 0.85% held out, 0.49% mean of five (P < 0.05 3.84% and 2.25%); JSD
    0.77% and 0.53%; the null again a little wider than the random SNPs (0.254 against 0.237 at the 99th percentile).
  - Null scorer files 1566845 (5 min 47 s): both backends PASS, scorer 1.2.0, no private paths.
    `scripts/14_null_publish.sh` 14:48.
  - Trust text (344905e): allelic imbalance 56.4% (55.1-57.7%) of brain and 56.7% (54.9-58.5%) of liver fish-sites;
    fold agreement 0.69-0.74; P-values 0.9% held out and 0.5% mean of five.
  - Release 1571344 (14:48, card 344905e), `predict_test.sbatch` 1571345 (6 min 43 s): every test passes; against
    the share only MODEL_CARD.md changes, and `benchmark/` and `scorer/` are new.
- **The six BodyMap cards** for the new shared text: releases 1571337-1571342 (14:43, card 344905e); against the
  share only MODEL_CARD.md changes, and in it only the "Accuracy is not variant accuracy" lines.
- **Uploaded 14:58-15:01** (`<results>/logs/salmobase_sync_HK3_bodymap6_20261202_1458.log`; G's "delivered live on
  salmobase datafiles"): the three head kidney models about 154 MB each, the six BodyMap models about 0.4 MB each.
  Every server copy matches SHA256SUMS. Over HTTPS: the nine SHA256SUMS equal Orion's; the head kidney models' card,
  scorer files (with null.npz and background_mean.npz) and `benchmark/` files match their lines; the six BodyMap cards
  match. A second dry run sends nothing (`salmobase_sync_dry_after_HK3_bodymap6_20261202_1503.log`).
- **READMEs** (8553dce): the GitHub README and salmobase/README.md say the BodyMap and head kidney releases carry the
  scorer, its nulls and `benchmark/`, and the embryo models' follow; the salmobase README's checks add the head kidney
  and embryo models' tests. Sent 15:03 by `scripts/08_salmobase_readme.sh`; both files match over HTTPS.
- **LateBlastulation:**
  - Nulls: tasks 16-20, done 14:41-19:16 (4 h 39 min-5 h 0 min, 39-43 GB).
  - Summary 1566849 (26 s): |logFC| P < 0.01 0.85% held out, 0.46% mean of five (P < 0.05 4.04% and 2.73%); JSD
    0.81% and 0.52%. As for the head kidney models, the null lies a little above the random SNPs (|logFC| 0.169 against
    0.159 at the 99th percentile).
  - Null scorer files 1566850 (7 min): both backends PASS, scorer 1.2.0, no private paths.
    `scripts/14_null_publish.sh` 19:24.
  - Trust text (8e2fda7): allelic imbalance 55.8% (54.5-57.1%) of brain and 55.1% (53.3-56.9%) of liver fish-sites;
    fold agreement 0.77-0.79, which "Comparing stages" now gives as a measure of training noise; P-values 0.9% held
    out and 0.5% mean of five.
  - Release 1571572 (19:25, card 8e2fda7), `predict_test.sbatch` 1571573 (6 min 39 s): every test passes; against
    the share only MODEL_CARD.md changes, and `benchmark/` (3 files) and `scorer/` (13) are new; 640 MB. Not
    uploaded yet.
- **MidGastrulation:**
  - Nulls: tasks 21-25, done 19:18-23:53 (4 h 38 min-5 h 1 min, 41-48 GB).
  - Summary 1566854 (27 s): |logFC| P < 0.01 1.01% held out, 0.55% mean of five (P < 0.05 4.42% and 2.97%); JSD
    0.86% and 0.58%. The null lies a little above the random SNPs at the median and the 90th percentile (|logFC|
    0.0197 against 0.0174, 0.073 against 0.068), level at the 99th (0.188 both), below at the 99.9th (0.379 against
    0.418).
  - Null scorer files 1566855 (5 min 43 s): both backends PASS. `scripts/14_null_publish.sh` 00:05 on 3 December.
  - Trust text (c45e362): allelic imbalance 54.3% (53.0-55.5%) of brain and 55.4% (53.6-57.2%) of liver fish-sites;
    fold agreement 0.73-0.78; P-values 1.0% held out and 0.6% mean of five; the fold 4 Ss4R note kept.
  - Release 1571765 (00:05 on 3 December, card c45e362, 12 s), `predict_test.sbatch` 1571766 (5 min 43 s): every
    test passes; against the share only MODEL_CARD.md changes, and `benchmark/` (3 files) and `scorer/` (13) are new;
    640 MB. Not uploaded yet.
- **EarlySomitogenesis:**
  - Nulls: tasks 26-30, done 23:58-01:36 (4 h 42 min-5 h 4 min, 38-49 GB).
  - Summary 1566859 (22 s): |logFC| P < 0.01 1.30% held out, 0.77% mean of five (P < 0.05 5.04% and 3.55%); JSD
    0.91% and 0.64%. Unlike the other DevMap models so far, the null lies below the random SNPs in the top 1%
    (|logFC| 0.178 against 0.197 at the 99th percentile, 0.354 against 0.471 at the 99.9th), above them at the
    median (0.0200 against 0.0181).
  - Null scorer files 1566860 (4 min 40 s): both backends PASS. `scripts/14_null_publish.sh` 01:45.
  - Trust text (79bf314): allelic imbalance 56.9% (55.7-58.2%) of brain and 55.1% (53.3-56.9%) of liver fish-sites;
    fold agreement 0.73-0.78; P-values 1.3% held out and 0.8% mean of five, at the low end of the BodyMap models
    (1.3-2.7%), so not "fewer than any" as for LateBlastulation and MidGastrulation.
  - Release 1571771 (01:45, card 79bf314, 8 s), `predict_test.sbatch` 1571772 (5 min 11 s): every test passes;
    against the share only MODEL_CARD.md changes, and `benchmark/` (3 files) and `scorer/` (13) are new; 641 MB. Not
    uploaded yet.
- **MidSomitogenesis:**
  - Nulls: tasks 31-35, done 04:37-05:10 (4 h 42 min-4 h 50 min, 37-52 GB).
  - Summary 1566864 (22 s): |logFC| P < 0.01 1.17% held out, 0.66% mean of five (P < 0.05 4.89% and 3.24%); JSD
    0.83% and 0.58%. The null lies above the random SNPs at the median and 90th percentile (|logFC| 0.0226 against
    0.0200, 0.084 against 0.081), below them in the top 1% (0.216 against 0.227 at the 99th, 0.438 against 0.593 at
    the 99.9th).
  - Null scorer files 1566865 (4 min 27 s): both backends PASS. `scripts/14_null_publish.sh` 05:19.
  - Trust text (cfc6cc5): allelic imbalance 57.6% (56.4-58.9%) of brain and 58.0% (56.2-59.8%) of liver fish-sites;
    fold agreement 0.74-0.77; P-values 1.2% held out and 0.7% mean of five; the weaker-folds note kept.
  - Release 1571777 (05:19, card cfc6cc5, 9 s), `predict_test.sbatch` 1571778 (5 min 7 s): every test passes;
    against the share only MODEL_CARD.md changes, and `benchmark/` (3 files) and `scorer/` (13) are new; 642 MB. Not
    uploaded yet.
- **LateSomitogenesis:**
  - Nulls: tasks 36-40, done 06:40-09:44 (4 h 41 min-5 h 4 min, 36-52 GB). All 40 null tasks are done.
  - Summary 1566869 (21 s): |logFC| P < 0.01 1.20% held out, 0.66% mean of five (P < 0.05 5.19% and 3.37%); JSD
    0.80% and 0.56%. The null lies above the random SNPs at the median (|logFC| 0.0284 against 0.0252), level at the
    90th percentile (0.104 both), below them in the top 1% (0.262 against 0.279 at the 99th, 0.536 against 0.647 at
    the 99.9th).
  - Null scorer files 1566870 (4 min 29 s): both backends PASS. `scripts/14_null_publish.sh` 09:53.
  - Trust text (7b2e6f9): allelic imbalance 56.6% (55.3-57.9%) of brain and 59.4% (57.6-61.1%) of liver fish-sites;
    fold agreement 0.76-0.81; P-values 1.2% held out and 0.7% mean of five; the weaker-fold note kept.
  - Release 1571890 (09:53, card 7b2e6f9, 7 s), `predict_test.sbatch` 1571891 (5 min 3 s): every test passes;
    against the share only MODEL_CARD.md changes, and `benchmark/` (3 files) and `scorer/` (13) are new; 643 MB.
- All five DevMap releases checked together (`<scratchpad>/check_catchup_releases.sh`): OK. Dry run 09:54
  (`<results>/logs/salmobase_sync_dry_DevMap5_20261203_0954.log`): checksums OK, nothing deleted, 16 new files each.
  READMEs (fc1bb6c): every release carries the scorer and `benchmark/`; no more "the embryo models' follow".
- **Uploaded 10:01-10:03 on 3 December** (`<results>/logs/salmobase_sync_DevMap5_20261203_1001.log`; G's "delivered
  live on salmobase datafiles"): the five DevMap models, about 153 MB each; every server copy matches SHA256SUMS.
  Over HTTPS: the five SHA256SUMS equal Orion's; the card, the scorer files (with null.npz, background_mean.npz,
  onnx_check.tsv, peak_counts.npz) and the three `benchmark/` files match their lines. A second dry run sends nothing
  (`salmobase_sync_dry_after_DevMap5_20261203_1004.log`). The salmobase README sent 10:04
  (`scripts/08_salmobase_readme.sh`); README.md and README.html match over HTTPS.
- So all 14 releases now carry `scorer/` (with each fold's null and the random SNPs' mean of five), `benchmark/` and
  a card with the P-values bullet, on Orion and on salmobase. The last (tasks 37-40) end about 09:30-10:00 on 3 December.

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
