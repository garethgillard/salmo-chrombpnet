# Step 13: every public SNP's effects, precomputed for salmo-snp

G (2026-12-02 evening, answering "Start the public SNP scoring Thursday, with the mean of five for SNPs in peaks?"):
**"Yes start the public SNP scoring then"**, with salmo-snp's brief. The brief points to salmo-snp's docs/CHROMBPNET.md,
section "Every model in the portal, and precomputed effects for every public SNP"; that section is not on salmo-snp's
GitHub main yet (8b08240, read 2026-12-02), so the brief as G pasted it is the reference here.

## The brief

- The SNPs: every single-base SNP of salmo-snp release atlantic_salmon-Ssal_v3.1-2026-11-26 (`public_af.parquet` and
  `synchrosmolt_af.parquet`: 9,287,918 distinct chrom, end, ref, alt), plus the SNP rows of `catalog/known_loci.tsv`
  not among them. 1,581,498 of them lie in a training peak of at least one model.
- The models: all 14, all five folds each, scored as the nulls were (variant-scorer 0e1e341, both strands), then the
  mean of five with geometric-mean p-values against each fold's null (salmo-snp DECISIONS #81, #82).
- First: the SNP list and the work folders, a timing pilot (one model, one fold, about 100,000 SNPs), and the estimate
  to G before any long run. Proposed for G: stage 1, the in-peak SNPs with all 14 models; stage 2, the other 7.7
  million, nearest the peaks first, as G decides.
- Hand back, per model (salmo-snp's keys, `chrombpnet_brain` ... `chrombpnet_late_somitogenesis`):
  `scores/chrombpnet_<key>.tsv.gz` (chrom pos ref alt score effect percentile pvalue jsd_pvalue, from the mean of
  five), `scores/chrombpnet_<key>.parquet` (every fold's scores and p-values, the mean of five and the held-out
  fold's, float32), both into the model's salmobase folder when G says, and a summary.
- Already done, from the brief's list: the nulls of Muscle and the three head kidney models (step 11; the five DevMap
  models' end about 10:00 on 3 December), `scorer/` in all eight models that lacked one, and
  `scorer/background_mean.npz` in ten releases (the four DevMap ones still to publish get theirs with their nulls).

## The SNP list (job 1571642, 20:55-21:02, 6 min 20 s)

`scripts/16_public_list.sbatch`; settings in `config.yaml` `public`; output in `<results>/public/v1/lists/`.

- Read from the Orion copy of salmobase, each file checked against the release's SHA256SUMS: `public_af.parquet`
  (eb3ada69...), `synchrosmolt_af.parquet` (949bd085...), `catalog/known_loci.tsv` (0791fce0...).
- 9,287,924 SNPs: 9,287,918 from the two tables, as the brief counts them (5,293,969 public only, 2,278,571 in both,
  1,715,378 Synchrosmolt only), and 6 of known_loci's 35 SNP rows that are in neither. Every allele is A, C, G or T.
- In a training peak (the narrowPeak interval of `training_peaks.narrowPeak.gz`) of at least one model: 1,581,500,
  that is the brief's 1,581,498 and two known_loci SNPs (25:28980165 G/A, 26:15243390 C/T). Gill's own count, 216,592,
  is the gill layer's. Within 500 bp of a summit (ChromBPNet's output window): 3,644,686.

  | Model | Peaks | SNPs in its peaks | Within 500 bp of a summit |
  |---|---|---|---|
  | Gill | 212,433 | 216,592 | 790,334 |
  | Liver | 392,222 | 441,907 | 1,353,117 |
  | Brain | 275,643 | 416,479 | 876,696 |
  | Testis | 263,642 | 365,931 | 991,491 |
  | Ovary | 441,527 | 529,648 | 1,579,559 |
  | Muscle | 624,196 | 824,271 | 2,212,057 |
  | HeadKidney_invivo_pbs | 144,326 | 199,596 | 558,196 |
  | HeadKidney_invivo_polyIC | 149,491 | 198,002 | 563,041 |
  | HeadKidney_invivo_vibrio | 130,987 | 191,490 | 483,694 |
  | LateBlastulation | 91,294 | 180,001 | 342,875 |
  | MidGastrulation | 87,681 | 218,294 | 312,730 |
  | EarlySomitogenesis | 124,487 | 190,452 | 428,437 |
  | MidSomitogenesis | 123,990 | 201,617 | 414,684 |
  | LateSomitogenesis | 125,576 | 194,325 | 407,628 |
  | Any model | | 1,581,500 | 3,644,686 |

- Files: `snps.tsv.gz` (every SNP, its source, and bit masks of the models whose peaks and summit windows hold it, in
  models.tsv order), `all.variants.tsv` and `inpeak.variants.tsv` (variant-scorer's list format), the in-peak list in
  7 chunks of up to 250,000 (`inpeak.chunk_<c>.tsv`), `pilot.variants.tsv` (every 16th in-peak SNP, 98,844),
  `counts.tsv`, `check.txt`, SHA256SUMS.

## Scoring and merging

- `scripts/17_public_array.sbatch <task file>`: one task scores one list with one fold model against that fold's null
  (`scripts/11_null.sbatch <model> <fold> sh ...`, as the gill layer was scored), into
  `<results>/public/v1/<model>/chunk_<c>/fold_<k>.variant_scores.tsv` (removed on 8 December, once merged). Task
  files: `scripts/17_public_tasks.sh pilot|inpeak` (in-peak: 14 models x 7 chunks x 5 folds, 490 tasks, models in
  models.tsv order so the DevMap ones, whose nulls end last, come last).
- `scripts/18_public_merge.sbatch <model>`: the mean of five per chunk (variant-scorer's
  `variant_summary_across_folds.py`), then `scripts/public_merge.py`: `chrombpnet_<key>.tsv.gz` exactly as the gill
  layer's file is made (score `abs_logfc.mean`, effect `logfc.mean`, percentile against the 100,000 random SNPs' mean
  of five in `background_mean.npz`, pvalue `abs_logfc.mean.pval`, jsd_pvalue `jsd.mean.pval`), genome order; and
  `chrombpnet_<key>.parquet` (DuckDB, as the image has no pyarrow): per fold logfc, abs_logfc, jsd,
  active_allele_quantile and the three p-values, the same for the mean of five and the held-out fold (with
  heldout_fold), the percentile, and in_peak and near_summit for this model; with a summary JSON of the P < 0.01 and
  P < 0.05 shares. Keys: `config.yaml` `public.keys` (the DevMap ones, e.g. `late_somitogenesis`, follow the brief's
  pattern; salmo-snp's models.yaml with them is not on GitHub yet).

- Tested on a copy of the gill layer's five fold tables (job 1571645, 1 min 16 s; `MODEL_DIR`, `OUT_DIR`, `LISTS=-`):
  its 216,586 SNPs' `chrombpnet_gill.tsv.gz` equals the published mean-of-five file (step 11) in every row and
  column; P < 0.01 2.34% held out and 1.32% mean of five, as step 11 found; the Parquet has 57 columns (float32,
  heldout_fold TINYINT, in_peak and near_summit BOOLEAN), its held-out scores those of step 11's held-out table.
  Sizes for Gill's 216,586 SNPs: 5.1 MB TSV and 40 MB Parquet, so about 37 MB and 290 MB a model for stage 1. The
  test's files were removed.

## Timing and the estimate (about 21:05 on 2 December, for G)

- Measured: the gill layer's 216,592 SNPs against each fold's null (the same scoring) took 3,063-3,222 s a fold on
  gn-0 and gn-1 (RTX 8000), mean 3,152 s: **14.55 ms a SNP per fold model**, start-up included (step 4's 13.7 ms was
  prediction alone).
- At that rate, on six GPUs:

  | What | SNP-fold scorings | GPU-hours | On six GPUs |
  |---|---|---|---|
  | Stage 1: the 1,581,500 in-peak SNPs, all 14 models | 110.7 M | 447 | 3.1 days |
  | Each model on its own peaks only (4,368,605 SNP-models) | 21.8 M | 88 | 15 h |
  | Stage 2: the other 7,706,424 SNPs, all 14 models | 539.4 M | 2,181 | 15.1 days |
  | All 9,287,924, all 14 models | 650.2 M | 2,628 | 18.2 days |

- The brief's missing nulls (243 GPU-hours) are spent already but for the DevMap models' last 16 tasks, which end
  about 10:00 on Thursday 3 December. Stage 1 can start then and end about midday Sunday 6 December (490 tasks of
  about an hour each; the hand-back files a few hours later).
- Disk: about 600 bytes a SNP per fold in variant-scorer's tables, about 70 GB for stage 1 under `<results>/public/`,
  removable after the merge; the hand-back files about 330 MB a model, 4.6 GB for all 14 (salmobase has 1.2 TB free).
- Pilot: Gill fold 0 on the 98,844 pilot SNPs, job 1571643, queued at 21:02 to start when null tasks 31-35 have ended
  (about 05:00 on 3 December), so that our GPU jobs stay at six. It checks the timing, the memory for 250,000-SNP
  chunks, and the scores against the gill layer's for the SNPs in both.

## Stage 1 (G, 2 December, after the estimate: "Yes, stage 1")

- Queued 21:08: the array 1571647 (`scripts/submit.sh --nice=1000 --hold --array=1-490%1
  scripts/17_public_array.sbatch <results>/public/v1/tasks_inpeak.tsv`), held until the pilot checks out (timing,
  memory, its scores against the gill layer's); then released one at a time while the DevMap nulls hold the other GPUs,
  and raised as they end, so that our GPU jobs stay at six. Tasks 35m+1 to 35m+35 are the m-th model of models.tsv
  (Gill 1-35 ... LateSomitogenesis 456-490); in each, chunk by chunk, folds 0-4.
- Each model's merge, `scripts/18_public_merge.sbatch <model>` (CPU, 24 GB, a 2-hour limit for a job of minutes),
  queued afterok its 35 tasks: Gill 1571648, Liver 1571649, Brain 1571650, Testis 1571651, Ovary 1571652, Muscle
  1571653, HeadKidney_invivo_pbs 1571654, polyIC 1571655, vibrio 1571656, LateBlastulation 1571657, MidGastrulation
  1571658, EarlySomitogenesis 1571659, MidSomitogenesis 1571660, LateSomitogenesis 1571661
  (`<results>/public/v1/jobs_stage1.tsv`). Output in `<results>/public/v1/scores/`; uploads only when G says.

## The pilot (job 1571643, 3 December)

- Gill fold 0 on the 98,844 pilot SNPs against fold 0's null, 05:10-05:34 on gn-1 (24 min 8 s): 98,842 scored in
  1,447 s, **14.64 ms a SNP**, against the estimate's 14.55. Peak memory 4.9 GB.
- Not scored: 2:918 C/T and 6:714 C/T, within 1,057 bp of a chromosome's start, where variant-scorer can't take the
  model's 2,114 bp input. A few such SNPs will be missing from every model's files (the gill layer lost 6 of 216,592
  the same way).
- Against the gill layer's fold 0 scores for the 13,409 SNPs in both: logFC and |logFC| within 1.1e-6, JSD identical,
  active-allele quantile within 4.7e-6, p-values within 4.4e-5 (JSD's identical).
- So stage 1 went ahead as planned: the array's memory lowered from 48 to 24 GB (`scontrol update JobId=1571647
  MinMemoryNode=24576`), released 05:37 (`scontrol release 1571647`) at one task at a time; task 1 started 05:37 on
  gn-1, our sixth GPU beside LateSomitogenesis's five null tasks. The throttle goes up as they end, keeping our GPU
  jobs at six.
- Task 1 (Gill chunk 1, fold 0; 250,000 SNPs): 05:37-06:35 on gn-1 (57 min 56 s, 13.9 ms a SNP), peak memory 7.8 GB;
  249,990 scored, the 10 others all within 950 bp of chromosome 2's start. Task 2 started 06:35. Each task's end is
  not logged here; the throttle changes, the merges and any failures are.
- Null task 36 (LateSomitogenesis fold 0) ended 06:40; the throttle raised to 2 at 06:44 (`scontrol update
  JobId=1571647 ArrayTaskThrottle=2`); task 3 started 06:44 on gn-0.
- Tasks 1-5 done by 08:46 (58-61 min each); null task 37 ended 09:19; the throttle raised to 3 at 09:20; task 8
  started 09:20 on gn-1.
- Null task 38 ended 09:24; the throttle raised to 4 at 09:26.
- Null task 39 ended 09:31; the throttle raised to 5 at 09:32.
- Null task 40, the last, ended 09:44; the throttle raised to 6 at 09:47, where it stays (task 13 started 09:47).
- 11:42 on 3 December: 18 tasks done (56-61 min each, mean 58.1; peak memory 8.0 GB), 5 running, none failed. The
  sixth GPU went to another user's job when one of ours ended, so five run for now. Each full chunk's five fold tables
  take about 1 GB, so stage 1 needs about 95 GB under `<results>/public/` (not 70), removable after the merges. At
  58 min a task: about 410 GPU-hours left, so the end is about Sunday morning on six GPUs, Sunday evening on five.
  Gill's merge (1571648) should run about 15:00 today; `<scratchpad>/check_handback.sh <model> <key>` checks each
  model's files (checksums, columns, genome order, ranges, the Parquet's 57 columns) and Gill's against the live gill
  layer.
- 14:32 on 3 December: 26 tasks done (56-61 min each), 2 running, none failed. From 12:13 another user's array (78
  tasks of about 70 min, three at a time, 16 CPUs and 100 GB each) took three GPUs as ours ended. Its two tasks on
  gn-1 use all 32 of gn-1's CPUs, so gn-1's third GPU stands idle, and gn-2 and gn-3 each run another user's job that
  takes one GPU and all 32 CPUs. Our tasks (Nice 1000) start last, as intended, so two run, both on gn-0. At its pace
  that array ends about Friday evening (4 December); a waiting whole-node job may then take gn-1. About 400
  GPU-hours are left: the end is about Monday 7 December if we then get five or six GPUs, about Wednesday 9 December
  on three. Gill's merge moves to about 17:00 today (its last two full tasks, then five short chunk-7 tasks of about
  20 min, on two GPUs).

## Gill's files (merge 1571648, 3 December)

- Tasks 1-35 (Gill, 05:37-16:41): 30.6 GPU-hours, none failed. Merge 1571648 ran 16:41:35-16:47:04 on cn-31
  (`<results>/logs/public_merge-1571648.out`).
- 1,581,477 of the 1,581,500 listed SNPs are scored by all five folds. The other 23 lie within 1,057 bp of a
  chromosome's start (10 in chunk 1, 7 in chunk 2, 6 in chunk 4), too close for the model's 2,114 bp input.
- In `<results>/public/v1/scores/`: `chrombpnet_gill.tsv.gz` (37 MB, sha256 2e431c52...),
  `chrombpnet_gill.parquet` (292 MB, sha256 f5758932...), `chrombpnet_gill.SHA256SUMS` and
  `chrombpnet_gill.summary.json`.
- `<scratchpad>/check_handback.sh Gill gill`: the checksums match. The TSV has the nine columns, one row per SNP in
  genome order, no missing or out-of-range values, and only single-base A/C/G/T alleles. The Parquet has the same
  1,581,477 SNPs in 57 columns (50 float32, plus chrom, pos, ref, alt, heldout_fold, in_peak and near_summit), and
  its mean |logFC| equals the TSV's score within 5.2e-7.
- Against the live gill layer (216,586 SNPs, sha256 0da409ca...): every layer SNP is in the new file, and it is the
  same 216,586 that the Parquet flags in_peak. Their values match within 1.1e-6 (score, effect), 7.0e-5
  (percentile) and 3.2e-5 (p-values). 474,100 SNPs are near_summit, 210,346 of them also in a peak.
- Shares at P < 0.01 / P < 0.05, by the mean of five:
  - |logFC|: 0.86% / 3.71% of all 1,581,477; 1.32% / 5.15% of the 216,586 in Gill's peaks (as the gill layer's).
  - JSD: 0.99% / 5.66% of all; 1.75% / 8.94% in Gill's peaks.
  - By the held-out fold: |logFC| 1.67% / 6.35% of all, 2.34% / 7.88% in peaks; JSD 2.03% / 9.35% and 3.13% /
    12.43%.
- Not uploaded: G is asked before each model's upload (3 December: "Ask me first"). On salmobase the TSV would
  replace the live layer at salmo-snp's address,
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/scores/chrombpnet_gill.tsv.gz`, with the full set (the same
  values on its 216,586 SNPs); the Parquet is new. `scripts/08_salmobase_layer.sh` needs a `.sha256` beside each
  file.

## Gill's upload (3 December)

- G, 3 December: "Yes, upload Gill".
- Releases now carry `scores/` (f626949). `07_release.sbatch` copies the model's `chrombpnet_<key>.tsv.gz` and
  `.parquet` from `<results>/public/v1/scores/`, after checking them against their SHA256SUMS. It writes a `.sha256`
  beside each, which salmo-snp's reader checks. `release_card.py` adds a `scores/` line to the card's file list. So
  the model folder's SHA256SUMS lists the four files, as the brief asks.
- Gill's release rebuilt (job 1574035, 18:26, 12 s; 36 files), and its checksums pass. Against the previous release
  only `MODEL_CARD.md` changed (commit 344905e to f626949, and the `scores/` line), and the four `scores/` files are
  new.
- Dry run 18:27 (`<results>/logs/salmobase_sync_dry_Gill_scores_20261203_1827.log`): the card and SHA256SUMS
  changed, `scores/chrombpnet_gill.tsv.gz` replaced, the Parquet and its `.sha256` new, the other files' timestamps
  only, nothing deleted.
- Upload from login-03, `setsid -w env MODE=run scripts/08_salmobase_sync.sh Gill`, 18:27-18:28:20
  (`<results>/logs/salmobase_sync_Gill_scores_20261203_1827.log`): 329 MB sent, and the server copy matches
  SHA256SUMS.
  - `Gill/scores/chrombpnet_gill.tsv.gz`, the layer salmo-snp reads, now has all 1,581,477 SNPs (sha256
    2e431c52...). The replaced layer (0da409ca..., 216,586 SNPs) stays on Orion in `<results>/null/v1/Gill/gill_layer/`.
  - `chrombpnet_gill.parquet` is new.
- Over HTTPS (`<scratchpad>/check_https_scores.sh Gill`): SHA256SUMS equals Orion's, and `MODEL_CARD.md` and the
  four `scores/` files match their lines. The TSV has the nine columns and 1,581,477 rows. A second dry run sends
  nothing (`<results>/logs/salmobase_sync_dry_after_Gill_scores_20261203_1828.log`).
- Not yet: neither README (salmobase's and GitHub's) describes `scores/`. Update both when more models' scores are
  up; the salmobase README's upload needs G's go-ahead.

## Liver's files (merge 1571649, 4 December)

- Tasks 36-70 (Liver, 16:26 on 3 December to 09:30 on 4 December): 30.7 GPU-hours, none failed. Two ran at a time
  on gn-0 until 06:12. From 06:12 to 07:33 none ran: another user's two tasks took all 32 of gn-0's CPUs, leaving its
  third GPU idle. From 07:33 they ran on gn-1. Merge 1571649 ran 09:30:04-09:39:20 on cn-37
  (`<results>/logs/public_merge-1571649.out`).
- The same 1,581,477 SNPs as Gill's file are scored by all five folds; the same 23 near chromosome starts are not.
- In `<results>/public/v1/scores/`: `chrombpnet_liver.tsv.gz` (37 MB, sha256 9d5df237...),
  `chrombpnet_liver.parquet` (293 MB, sha256 c3b100a5...), `chrombpnet_liver.SHA256SUMS` and
  `chrombpnet_liver.summary.json`.
- `<scratchpad>/check_handback.sh Liver liver`: every check passes, as Gill's. The Parquet's mean |logFC| equals the
  TSV's score within 5.0e-6: the TSV keeps six significant digits, and 249 SNPs here have a mean |logFC| of 1 or more
  (up to 2.23; Gill's largest is 0.84).
- Against step 11's Liver scores of the 100,000 random public SNPs (`<results>/null/v1/Liver/fold_<k>.variant_scores.tsv`;
  `<scratchpad>/check_vs_step11.sh liver Liver`): on the 18,786 in the list, each fold's logFC matches within 4.6e-6,
  JSD within 1.4e-6 and p-values within 1.1e-4 (r 1.0). Against Gill's step 11 scores, the logFC correlation is
  0.26-0.29, so the check tells the models apart: the tasks used Liver's model.
- 441,902 SNPs are in Liver's peaks; 758,269 are near_summit, 418,196 of them also in a peak.
- Shares at P < 0.01 / P < 0.05, by the mean of five:
  - |logFC|: 0.77% / 3.80% of all 1,581,477; 1.59% / 6.86% of the 441,902 in Liver's peaks.
  - JSD: 0.77% / 3.77% of all; 1.43% / 6.32% in Liver's peaks.
  - By the held-out fold: |logFC| 1.41% / 6.07% of all, 2.58% / 9.75% in peaks; JSD 1.06% / 5.26% and 1.86% /
    8.28%.
- 09:47 on 4 December: 70 tasks done, none failed; only one of ours runs (Brain's first, task 71, on gn-1). Another
  user's array still holds three GPUs, and since about 09:10 a third user's GPU job takes the GPU we had on gn-1.
  About 370 GPU-hours are left: the end is about Tuesday 8 December if we get five or six GPUs from tonight, about
  Thursday 10 December on three.

## Liver's upload (4 December)

- Liver's release rebuilt (job 1575065, 09:48, 25 s; 37 files), and its checksums pass. Against the previous release
  only `MODEL_CARD.md` changed (commit 344905e to 2b59c5a, and the `scores/` line), and the four `scores/` files are
  new, identical to the hand-back files.
- Dry run 09:49 (`<results>/logs/salmobase_sync_dry_Liver_scores_20261204_0949.log`, and the full rsync list): the
  card and SHA256SUMS changed, `scores/` and its four files new (about 330 MB), the other 32 files' timestamps only,
  nothing deleted.
- G, 4 December: "Yes upload liver".
- Upload from login-03, `setsid -w env MODE=run scripts/08_salmobase_sync.sh Liver`, 10:43:22-10:43:45
  (`<results>/logs/salmobase_sync_Liver_scores_20261204_1043.log`): 330 MB sent, and the server copy matches
  SHA256SUMS. `Liver/scores/` is new on salmobase: `chrombpnet_liver.tsv.gz` (1,581,477 SNPs, sha256 9d5df237...)
  and `chrombpnet_liver.parquet`, each with its `.sha256`.
- Over HTTPS (`<scratchpad>/check_https_scores.sh Liver`): SHA256SUMS equals Orion's, and `MODEL_CARD.md` and the
  four `scores/` files match their lines. The TSV has the nine columns and 1,581,477 rows. A second dry run sends
  nothing (`<results>/logs/salmobase_sync_dry_after_Liver_scores_20261204_1044.log`).

## A time limit for the waiting tasks (4 December)

- From 10:26, when task 71 ended, none of our tasks ran, although gn-1 had a free GPU, 8 free CPUs and memory to
  spare. The tasks had no time limit: SLURM (sched/backfill) can fit a lower-priority job into a gap only when it
  knows the job's end, so it put their start a year away (`squeue --start`) behind other users' queued jobs.
- 61 full tasks took 56.0-61.1 min (mean 58.1) and the chunk-7 tasks at most 19.4 min: short jobs with a known run
  time, which G's rule (27 November) gives a limit. 10:50: `scontrol update JobId=1571647 TimeLimit=6:00:00` on tasks
  72-490, as held-out scoring's 6 h. Still none started: SLURM's plan holds gn-1 for another user's queued job from
  14:27 (when a running job there reaches its limit), and it seems to reserve the whole node, so only a job sure to
  end by then can start there.
- 10:58: lowered to 3 h (`TimeLimit=3:00:00`), three times the longest task; task 72 started within seconds on gn-1.
  `17_public_array.sbatch` now carries the 3 h, and its memory at 24 GB, as the array ran. A task cut off at 3 h would
  break its model's `afterok` merge: rerun the task and resubmit the merge (the watcher counts TIMEOUT as a failure).

## The rest of stage 1 (4-7 December)

G, 4 December, after Liver's upload: "Prioritize managing the jobs efficiently and quickly through the slurm queue.
When a tissue is successfully finished you can upload it to salmobase as you go. Report when salmobase has all the
results needed for salmo-snp. We will lastly update documentation and reports and push to the repo." Later the same
day: "If it makes sense you can use the CPU nodes. Don't flood the server though, be mindful and considerate of other
users", and "Use what is free though". From then on each model went up as soon as its checks passed, without asking.
The dated log of every move is `<results>/public/v1/notes_stage1.md`. Each model's arrays, task ranges and merge job
are in `<results>/public/v1/jobs_stage1.tsv`.

- **Time limits (11:31 on 4 December):** the waiting GPU tasks got 1:30 and the short chunk-7 tasks 0:45. The full
  tasks had taken 56.0-61.1 min and the chunk-7 tasks at most 19.4 min. SLURM can backfill a task only into the time
  before another job's planned start on that node, so a limit close to the run time fits more gaps. None was cut
  off. `17_public_array.sbatch` now carries 1:30.
- **CPU nodes:** the scorer runs unchanged on the orion partition (`-p orion --gres=none -c 32`).
  - Pilots on 2,000 SNPs (Brain fold 0, `<results>/public/v1/cpu_pilot/`, removed 8 December) put a full
    250,000-SNP task at about 9 h on 32 CPUs. Its scores equal the GPU's as closely as two GPU runs do: logFC within
    9.2e-6, p-values within 1.5e-4.
  - At 11:58 the five DevMap models moved to a CPU array: 1575196, 32 CPUs a task, at most 24 at once (768 of the
    partition's 2,304 CPUs).
  - Busy nodes made the full tasks take 10.2-17.6 h (mean 12.8-13.7 h a model). Peak memory was 6 GB, so the array
    ran at 10 GB.
- **Moving models between the lanes**, to balance them (polyIC and vibrio to the CPU lane on 5 December, back to the
  GPUs that evening, with LateSomitogenesis and part of MidSomitogenesis):
  - waiting tasks and their merges were cancelled by ID;
  - the same task lines were resubmitted in the other lane, with new merges;
  - nothing that had run was lost.
  - From 14:31 on 5 December the GPU lane had six GPUs, about six tasks an hour. A hand-over loop moved the GPUs from
    array 1571647 to 1579264 one task at a time, so we never ran more than six GPU tasks at once (sacct).
- **One slip:** `scontrol update MinMemoryNode` on CPU array 1575196 while it had running tasks (12:08 on 5 December)
  made SLURM resize them.
  - The array's throttle then stopped counting them, and extra tasks started on CPUs left stranded for lack of
    memory: up to 37 ran instead of 24.
  - They were left to finish. The waiting tasks were held and released one at a time by a loop, keeping us at 24.
  - Rule since then: don't update the resources of an array with running tasks; hold and release instead.
  - Task times count each task from its first start to its last end: a resized task has two sacct records.
- **Results per model** (the mean of five; P from the |logFC| p-value; every model scores the same 1,581,477 SNPs):

  | Model | Lane | Merge | SNPs in its peaks | P < 0.01, all / in its peaks | P < 0.05, all | On salmobase |
  |---|---|---|---|---|---|---|
  | Gill | GPU | 1571648 | 216,586 | 0.86% / 1.32% | 3.71% | 3 Dec 18:27 |
  | Liver | GPU | 1571649 | 441,902 | 0.77% / 1.59% | 3.80% | 4 Dec 10:43 |
  | Brain | GPU | 1571650 | 416,479 | 0.92% / 1.48% | 4.59% | 5 Dec 14:46 |
  | LateBlastulation | CPU | 1575197 | 180,001 | 0.67% / 1.31% | 3.32% | 5 Dec 15:02 |
  | Testis | GPU | 1571651 | 365,925 | 0.69% / 1.12% | 3.26% | 5 Dec 19:49 |
  | Ovary | GPU | 1571652 | 529,642 | 0.78% / 1.04% | 3.78% | 6 Dec 00:53 |
  | MidGastrulation | CPU | 1575198 | 218,294 | 0.78% / 1.39% | 3.74% | 6 Dec 01:52 |
  | Muscle | GPU | 1571653 | 824,255 | 0.84% / 0.86% | 3.94% | 6 Dec 05:46 |
  | HeadKidney_invivo_pbs | GPU | 1571654 | 199,590 | 0.72% / 1.57% | 3.34% | 6 Dec 10:32 |
  | HeadKidney_invivo_polyIC | GPU | 1579265 | 197,996 | 0.69% / 1.61% | 3.17% | 6 Dec 15:13 |
  | HeadKidney_invivo_vibrio | GPU | 1579266 | 191,485 | 0.69% / 1.69% | 3.19% | 6 Dec 19:53 |
  | EarlySomitogenesis | CPU | 1575199 | 190,452 | 0.71% / 1.36% | 3.63% | 6 Dec 20:29 |
  | LateSomitogenesis | GPU | 1579268 | 194,318 | 0.79% / 1.17% | 3.84% | 7 Dec 03:26 |
  | MidSomitogenesis | CPU and GPU | 1579267 | 201,617 | 0.71% / 1.18% | 3.51% | 7 Dec 05:16 |

- **The checks of each model, as for Gill and Liver:**
  - `check_handback.sh`: checksums, columns, rows, genome order, ranges, and the Parquet's 57 columns.
  - Against step 11's scores of the 18,786 random public SNPs in the list, each fold separately: logFC within 1e-5,
    JSD within 4e-6, p-values within 2.4e-4, r = 1.0. The CPU-scored models match the GPU's too. Against another
    model's step 11 scores (Gill's) r was 0.26-0.42, so each model's own scores were in its files.
  - The release rebuilt with `scores/`: only `MODEL_CARD.md` (the code commit and the `scores/` line) and
    SHA256SUMS changed.
  - A dry run, the upload (326-330 MB; the server's copy matches SHA256SUMS), the card and the four `scores/` files
    over HTTPS, and a second dry run that sent nothing.
- **Stage 1 complete, 05:20 on 7 December.** A final sweep found no mismatch: for all 14 models, the 56 `scores/`
  files on the server match the releases (size and `.sha256`), each answers over HTTPS with the same size, and each
  model's SHA256SUMS over HTTPS is Orion's.
- **The 23 unscored SNPs:** the same 23 in every model. They lie within 1,057 bp of the start of a chromosome, closer
  than half the model's 2,114 bp input: 2:910-948 (10), 6:620-739 (7) and 15:318-531 (6).
- **Compute** (sacct, each task from its first start to its last end; pilots and merges not counted):
  - 321.8 GPU-hours: array 1571647 ran 255 tasks, and 25 were cancelled before they started when their models moved
    lanes; array 1579264 ran 115.
  - 46,736 CPU-hours: array 1575196 ran 120 tasks at 32 CPUs.
  - Per model: 29.8-31.5 GPU-hours on the GPUs, or 12,932-13,772 CPU-hours on the CPU nodes. MidSomitogenesis took
    15.8 GPU-hours plus 6,567 CPU-hours.
  - The estimate was 447 GPU-hours, 3.1 days on six GPUs. Stage 1 ran from 05:37 on 3 December to 05:09 on
    7 December, sharing the GPUs with other users' jobs; the CPU nodes scored three models and part of a fourth.

## READMEs on salmobase (7 December)

G, 7 December: "Write appropriate readmes and add them to data directories on salmobase for this data. Then produce
me a prompt of what's available now to paste back to the salmo-snp chat to get it to look at the data now, and
integrate it into the app for the scoring and the track viewing."

- `scripts/salmobase_readmes.py` writes the release's index, `salmobase/AtlanticSalmon/v1/README.md`, and each
  model's `salmobase/AtlanticSalmon/v1/<Model>/scores/README.md` from the results. Each covers:
  - the SNP set;
  - the columns of the TSV and the Parquet;
  - the model's Trust line from its card;
  - its P < 0.01 and P < 0.05 shares;
  - how to read the files, including a DuckDB query of the Parquet over HTTPS;
  - how they were made.

  It stops unless every model scored the same number of SNPs and the unscored ones are exactly those near a
  chromosome start.
- `scripts/08_salmobase_readme.sh` renders each README with pandoc in the AQUA-FAANG README's style and sends it as
  README.md and README.html. It also sends each model folder's MODEL_CARD.md as its README.html, so the folder's page
  shows the card. The top README, `salmobase/README.md`, gained a section on the precomputed scores.
- Sent at 07:52 after a dry run (`<results>/logs/salmobase_readme_20261207_0752.log`): 46 files, whose server copies
  match the share's. Nothing else was sent, and nothing was deleted.
  - Every folder's page shows its README over HTTPS.
  - The README's DuckDB query reads Gill's Parquet straight from salmobase.
  - The READMEs sit beside the releases, and the releases' SHA256SUMS don't list them.
- The prompt for the salmo-snp chat, describing the files and what changed since its main:
  `<results>/public/v1/salmo-snp_prompt_2026-12-07.md`.

## In salmo-snp (7 December)

salmo-snp took the 14 files as one layer, `chrombpnet`: the models side by side, one row per SNP (its DECISIONS #83,
pull request #54). G then asked this chat to run that release's build on Orion.

- `atlantic_salmon-Ssal_v3.1-2026-12-07`, built from salmo-snp main 8b8f9ff, ran as follows:
  - environment 1581941;
  - build 1581943 (12 min 55 s);
  - release test 1581947, which ends `release test: ok`.

  It was published on salmobase at 21:16. Its changes since 2026-11-26 are only `layer added: chrombpnet (1,581,477
  rows)` and `layer removed: chrombpnet_gill`. The other 36 files of its SHA256SUMS are byte for byte as in
  2026-11-26 (the manifest aside), and the pool's tiers are unchanged.
- The layer was checked against these files (job 1581945, salmo-snp's logs folder):
  - the 28 inputs it fetched (14 score files, 14 training peak files) match their published sha256;
  - each model's 1,581,477 rows are in it, with `score`, `effect` and `percentile` identical and `pvalue` within
    float32;
  - each model's `in_peak` equals our Parquet's `in_peak` for every SNP.
- The hand-back to salmo-snp's chat, with the build's lines, is `/mnt/project/ELIXIR/salmo-snp/logs/handback-2026-12-07.md`.
  That chat names the release in salmo-snp's code and deploys it.

## Cleanup (8 December)

G, 8 December: "Do the clean up now".

- Removed at 09:57 from login-03 (`<results>/logs/cleanup_stage1_20261208.sh` and its `.log`), with no jobs running
  and no links inside:
  - the per-fold tables, `<results>/public/v1/<model>/chunk_1` to `chunk_7` of the 14 models, then the emptied model
    folders;
  - the two scoring pilots' folders, `public/v1/pilot/` and `public/v1/cpu_pilot/`.

  That was 1,682 files, 88.1 GB (82 GiB); `cleanup_stage1_20261208.files.tsv` there lists each with its size.
  `<results>/models/pilot/`, the training pilot, is a different folder and stays.
- Kept:
  - the scorer's 593 logs and the CPU pilot's SNP list, in `<results>/logs/stage1_scoring_logs_20261208.tar.gz`
    (413 kB, 594 files, counted against the list);
  - the merged files in `public/v1/scores/`, which are also in each release's `scores/` and on salmobase;
  - the lists and task files. `scores/` and `lists/` were unchanged.
- The merge (`public_merge.py`) reads the chunk folders, so stage 1 can't be merged again. Its merged files are the
  record, and the Parquet keeps each fold's scores and p-values.

## Left for G

- Stage 2, the release's other 7.7 million SNPs, is G's decision: 2,181 GPU-hours at the estimate's rate, or a share
  of it on the CPU nodes.
