# Step 5: models per tissue (2026-11-24)

G (2026-11-24): "One model per tissue sounds good, with the exceptions that you made for gonad (make an ovary and a
testis model), head kidney in vivo treatments, and the different devmap stages separate. (Note when doing the training
and testing, proritise the bodymap+gill and immunomap samples first to be done, dev last). I want you to see first if
the four liver models are close to being finished. If they are, we do the test of 4. If it's not close enough to be
finished (next hour give or take), then cancel those jobs, and go with the new plan [...] And we'll continue with the
plan to do all the training. Stop before predicting the public snps dataset (I'll add to it)."

## The four liver condition models: not close, so the per-condition run was stopped

Checked at 14:26. No fold was close to having all four liver conditions:
- Liver_Mature_Female: folds 0, 1, 2 and 4 finished (fold 4 was in its QC).
- Liver_Immature_Female: fold 4 (the pilot) only.
- Liver_Immature_Male folds 0-4 and Liver_Mature_Male fold 0 had been training for 2-3 hours, of about 9-10.
- Liver_Mature_Male folds 1-4 and Liver_Immature_Female folds 0-3 had not started.

The earliest fold with all four (fold 4) was at least 17 hours away, so, as G said, the per-condition run was cancelled
(array 1539942 and its TF-MoDISco jobs) and the per-tissue plan started. The finished per-condition models stay in
`<results>/models/main` (Liver_Mature_Female folds 0, 1, 2 and 4). They serve the benchmark's merged-against-per-condition
check (AGENTS.md, Evaluation, "Benchmark and QC plan", item 2).

## The models (`models.tsv`, config.yaml `train.models`, run `tissue`)

14 models x 5 folds, trained in this order: BodyMap and gill first, then ImmunoMap, DevMap last.

| Model | Conditions merged | Note |
|---|---|---|
| Liver | Liver_Immature_Female, Liver_Immature_Male, Liver_Mature_Female, Liver_Mature_Male | one model per tissue |
| Brain | the four brain conditions | |
| Muscle | the four muscle conditions | |
| Ovary | Gonad_Immature_Female, Gonad_Mature_Female | gonads split by sex |
| Testis | Gonad_Immature_Male, Gonad_Mature_Male | gonads split by sex |
| Gill | Gill_Immature_Female, Gill_Immature_Male, Gill_Mature_Male | the 2026 libraries' QC-passing replicates |
| HeadKidney_invivo_pbs, _polyIC, _vibrio | one each | in vivo treatments apart |
| LateBlastulation, MidGastrulation, EarlySomitogenesis, MidSomitogenesis, LateSomitogenesis | one each | developmental stages apart; last |

The eight single-condition models keep their condition's inputs. HeadKidney_invivo_pbs and MidGastrulation fold 4 are
the pilot's models (same inputs, settings and image), linked rather than retrained.

## Inputs of the six merged models (`scripts/05_model_inputs.sbatch`, array 1542670)

No merged BAMs are made (G: no copies of AQUA-FAANG BAMs in the project folder).

- **Cut-site bigwig:** the sum of the conditions' bigwigs (`scripts/sum_bigwigs.py`).
  - Each was made by ChromBPNet's reads_to_bigwig with the same settings and shift (+0/+0), so the sum equals the
    bigwig of all their reads together.
  - The script adds each file's intervals through a difference array per chromosome (exact for these integer counts)
    and checks that the output's total equals the inputs' total.
  - Test on chromosome 29 of two gill bigwigs: 1,853,582 cuts in both.
- **Peaks:** MACS2 on all the conditions' BAMs at once, with nf-core/atacseq 1.2.1's container and exact command, as
  for every condition (`macs2 callpeak -t <BAMs> -f BAMPE -g 2756563003 --keep-dup all --nomodel`, q < 0.05).
- **Training peaks:** the same filter as every condition's (chromosomes 1-29 renamed chr1-chr29, peaks within 1,057 bp
  of the blacklist dropped).
- **Background regions:** ChromBPNet's GC-matched non-peak regions for each fold (`scripts/02_nonpeaks.sbatch`).

Outcome (array 1542670, 2026-11-24): every summed bigwig's total equals its conditions' total exactly.

| Model | MACS2 peaks | On chr1-29 | Near the blacklist | Training peaks | Largest single condition | Cuts in the bigwig |
|---|---|---|---|---|---|---|
| Liver | 443,164 | 431,217 | 38,995 | **392,222** | 180,630 | 564,711,948 |
| Brain | 304,880 | 297,543 | 21,900 | **275,643** | 222,623 | 629,449,668 |
| Muscle | 706,512 | 687,652 | 63,456 | **624,196** | 260,075 | 515,695,724 |
| Ovary | 505,713 | 490,853 | 49,326 | **441,527** | 337,691 | 268,170,250 |
| Testis | 307,408 | 296,082 | 32,440 | **263,642** | 172,044 | 235,410,782 |
| Gill | 254,670 | 244,193 | 31,760 | **212,433** | 79,095 | 224,548,784 |

- Pooling reads finds more peaks than any single condition: MACS2 has more power with more reads. Muscle has the most
  (624,196, 2.4 times its largest condition), a low-FRiP tissue with many weak peaks.
- The background regions of Gill and Brain are GC-matched as before (difference at most 0.006 in every fold, about 1.8
  regions per peak). Liver, Testis, Ovary and Muscle needed another way: see the next section.
- **Memory:** training holds every peak and background region in memory, about 40 KB per region (the per-condition
  liver tasks used 20 GB for 506,000). Muscle's about 1.75 million regions would have needed about 70 GB, so its five
  tasks were first raised from 64 to 100 GB. With its background now matched to 150,000 peaks (next section) it has
  about 0.9 million regions, about 36 GB, so they are back at 64 GB (`train_mem_gb` cleared; `scontrol update
  JobId=1543178_<21-25> MinMemoryNode=65536`, 2026-11-24 21:05). The others need at most about 30 GB.

## Background regions of the large models: matched to sampled peaks (2026-11-24 ~21:00)

ChromBPNet's `prep nonpeaks` matches 2 background regions to every peak in the training chromosomes (1 in test), on the
same chromosome and in the same GC bin, from the genome's 2,114-bp windows that keep 1,057 bp from every peak and the
blacklist. It never ends when a chromosome has fewer matching windows than it needs; `02_nonpeaks.sbatch` stops it after
3 hours. With every peak of the merged models:

| Model | Training peaks | Outcome | GC difference (all folds) | Candidates used |
|---|---|---|---|---|
| Gill | 212,433 | done | 0.003-0.006 | 28% |
| Brain | 275,643 | done | 0.001-0.004 | 43% |
| Testis | 263,642 | done | 0.037-0.043 | 40% |
| Liver | 392,222 | done (1542670_1 fold 0, 1543312_2 folds 1-4) | 0.110-0.132; background GC 0.438-0.440, peaks 0.449 | 76% |
| Ovary | 441,527 | **failed**, 1542670_4: fold 0 at 85% after 3 h | - | 800,645 candidates |
| Muscle | 624,196 | **failed**, 1542670_3: fold 0 at 42% after 3 h | - | 547,441 candidates, fewer than its peaks |

GC difference: the total variation distance between the GC histograms (0.01 bins) of the peaks and of their background
(0 = the same, 1 = disjoint). Background poorer in GC than the peaks would teach the model that GC itself opens chromatin,
a shortcut that would bias the scores of SNPs that change G/C to A/T.

The fix, the bias pool's (`bias.foreground_peaks`, difference 0.003-0.006): for the models with a number in
`models.tsv`'s `nonpeaks` column, the background is matched to that many of their training peaks (sampled with
`bias.seed`; `<results>/nonpeaks/<model>/peaks_matched.narrowPeak`). It still keeps clear of all the model's MACS2 peaks
on chr1-29 and the blacklist (`exclude.bed`), checked again against every training peak. Every training peak is still
trained on.

| Model | Peaks matched | GC difference (all folds) | Candidates used |
|---|---|---|---|
| Liver | 150,000 | 0.002-0.003 | 29% |
| Testis | 150,000 | 0.005-0.009 | 23% |
| Ovary | 150,000 | 0.002-0.004 | 34% |
| Muscle | 150,000 (stopped after 3 folds) | 0.143-0.159 | 49% |
| Muscle | **60,000** | 0.002-0.003 | 20% |

- **Muscle needs a smaller sample.** Its peaks are much richer in GC than the sequence left between them: 55% of its
  peaks have GC 0.45 or more, against 21% of its 546,786 candidate windows. In each chromosome and 0.01 GC bin, the
  share of the demand that its own bin can't meet predicts the difference (from fold 2's candidates and matched peaks;
  0.166 predicted at 150,000, 0.143-0.159 seen): 0.108 at 125,000, 0.050 at 100,000, 0.013 at 75,000, 0.003 at 60,000,
  0.001 at 50,000. 60,000 is the largest sample about as close as the others. The 150,000 run (array task 1543863_6)
  was cancelled after folds 0-2; its output is in `<scratch>/superseded/nonpeaks_150k/Muscle/`.
- Enough background: each epoch ChromBPNet draws 0.1 background regions per training peak (`--negative-sampling-ratio`,
  default 0.1). For Muscle that is about 44,000 of the about 84,000 in its training chromosomes, so each is seen about
  every other epoch (Gill: 15,000 of about 300,000).
- What differs: the test chromosomes hold about 1 background region per 3-4 test peaks (Muscle about 1 per 10) instead
  of 1, so ChromBPNet's "peaks and background" metrics of these four models don't compare with Gill's and Brain's. Their
  peak metrics (benchmark QC) do.
- Gill and Brain keep ChromBPNet's default: their match is already as close as the bias pool's, and Gill is nearly
  trained. The defaults made for Liver and Testis are kept in scratch (`<scratch>/superseded/nonpeaks_allpeaks/`).
- Reruns: array 1543863 (`05_model_inputs.sbatch`, rows 2, 4, 5, 6; GPU-node CPUs, 32 GB): Liver, Testis and Ovary done
  in 7-8 minutes. Muscle at 60,000: 1543926_6, done in 4 minutes. The training tasks of each model now wait only for their own model's
  inputs, so Brain fold 0 (main task 6) started at once on the sixth GPU.

## Training (array 1542671)

- `scripts/05_tasks.sh` lists the 68 unfinished models from `models.tsv`, in its order. `scripts/05_submit.sh` submitted
  them at most 8 at once, after the inputs array (afterok), and a TF-MoDISco job for each model's fold 4 (jobs
  1542672-1542684).
- Each task trains with ChromBPNet's defaults and the fold's standard bias model, then runs its QC on the same GPU
  (test-chromosome metrics, Tn5 footprints; contribution scores for fold 4) and the Ss4R leakage check, as in the
  per-condition run.
- `scripts/04_train.sbatch` now reads training peaks from `<results>/peaks/<name>.narrowPeak` (the same file as
  samples.tsv's `peaks` for a condition). A merged model has no BAM; its first condition's BAM fills the `-ibam`
  argument, which the wrapper never reads (it links the bigwig instead).
- Memory: the per-condition tasks used about 20 GB (of 64 GB) for about 180,000 peaks, so the merged models fit.
- **Cost** from the training peaks, at the pilot's 7.5 s per 1,000 peaks per epoch and about 24 epochs (merged models
  may stop at a different epoch):

  | Models | Fold models | Hours per fold model | GPU-hours |
  |---|---|---|---|
  | merged | 30 | Gill 11, Testis 13, Brain 14, Liver 20, Ovary 22, Muscle 31 | about 550 |
  | head kidney | 14 | about 7 | about 100 |
  | DevMap | 24 | about 4-6 | about 130 |
  | **all** | **68** | | **about 800, plus QC** |

  That is about 4-5 days on 8 GPUs, against about 1,100 GPU-hours for the 27 condition models.
- Stops before scoring the public SNPs (G).

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1539942 | `05_train.sbatch` (the per-condition run, 131 tasks) | cancelled 2026-11-24 14:26 (G: models per tissue): tasks 1-3 completed (Liver_Mature_Female folds 0-2); task 5 (fold 4) had its model and was in its QC; tasks 6-11 cancelled while training |
| 1539943-1539965 | `04_modisco.sbatch` for the per-condition fold-4 models | cancelled (their tasks were cancelled) |
| 1542225-1542227 | `04_vt_score.sbatch Liver_Mature_Female <fold> main` (DeepFARM comparison, folds 0-2) | completed |
| 1542228, 1542229, 1542267 | `04_vt_score.sbatch` folds 3 and 4; `04_deepfarm_compare.sbatch Liver_Mature_Female` | cancelled with the per-condition run |
| 1542670 | `05_model_inputs.sbatch` (array 1-6: Liver, Brain, Muscle, Ovary, Testis, Gill) | Gill and Testis completed in 21 and 30 min; peaks and bigwigs of all six done (table above); the background regions of Liver, Brain, Muscle and Ovary still running at 15:35 |
| 1542671 | `05_train.sbatch` (run `tissue`, 68 tasks, after 1542670) | pending |
| 1542672-1542684 | `04_modisco.sbatch` for each model's fold 4 | pending |

## Gill first, at most 6 GPUs (G, 2026-11-24 ~15:45)

G: "try not to hog all the gpus if there are queued jobs. Be efficient and respectful. I'm hoping to have the training
done soon though, at least for some tissues (bodymap and gill, gill especially). Let's aim so that we can publish the
models as we go in steps."

- The array 1542671 had not started (it waited for the inputs). It was cancelled at 15:48 with its TF-MoDISco and
  benchmark jobs, and resubmitted in two waves, in `models.tsv`'s new order (Gill, Liver, Brain, Testis, Ovary, Muscle,
  then head kidney, then DevMap):
  - **gill** (array 1543176): Gill's five folds, started 15:50 on 5 GPUs (gn-0, gn-3). About 11 hours per fold, so done
    around 03:00-04:00 on 2026-11-25;
  - **main** (array 1543178): the other 63 tasks, at most 1 at once while gill trains, then 6: job 1543201 raises the
    limit when the gill array ends.
- Both run at Nice 1000, so other users' queued GPU jobs, and this project's short scoring jobs, take a freed GPU before
  the next training task. `train.max_running` is now 6 (about half of Orion's 12 GPUs). At 6 GPUs the run takes about
  5-6 days.
- Muscle's five tasks (main 21-25) get 100 GB (`models.tsv` column `train_mem_gb`, applied by `05_submit.sh`).
- `05_tasks.sh` and `05_submit.sh` now take a wave (`tasks_<wave>.tsv`, `arrays.tsv`, `modisco_jobs.tsv` in
  `<results>/models/tissue/`), and `05_train.sbatch` reads its wave's task list from `TRAIN_TASKS`.
- **My mistake:** the cancellation listed a job-ID range for the TF-MoDISco jobs (1542672-1542684). It included
  1542683, the job ID of array task 1542670_1, the Liver inputs. That task had finished its bigwig, peaks and fold 0
  background regions; the rest reran as 1543312_2 (resumable, on a GPU node's spare CPUs, since the CPU nodes were out
  of memory for other users' queued jobs). The main wave's dependency was moved to it. Lesson: cancel by explicit IDs.

| Job | Script | Outcome |
|---|---|---|
| 1542671, 1542672-1542682, 1542684, 1542973-1543002 | the first training array, its TF-MoDISco and benchmark-scoring jobs | cancelled 15:48 before starting (re-ordered) |
| 1542683 (= 1542670_1) | Liver inputs | cancelled by mistake at 1 h 13 min (see above) |
| 1543312_2 | `05_model_inputs.sbatch` (Liver, row 2 of the new `models.tsv`), on GPU-node CPUs, 32 GB | completed 18:08 (2 h 8 min); its background (GC difference 0.11-0.13) was then replaced (see above) |
| 1542670_3, 1542670_4 | Muscle and Ovary inputs | bigwigs and peaks done; background **failed** at 18:10 and 18:00: `prep nonpeaks` stopped after 3 hours (see above) |
| 1543863 | `05_model_inputs.sbatch` (array 2, 4, 5, 6: Liver, Testis, Ovary, Muscle), background matched to 150,000 peaks, GPU-node CPUs, 32 GB | Liver, Testis, Ovary completed 21:06-21:07; Muscle (_6) cancelled 21:12 after 3 folds (difference 0.14-0.16) |
| 1543926 | `05_model_inputs.sbatch` (array 6: Muscle), background matched to 60,000 peaks | completed 21:16 (4 min); no background region overlaps a training peak |
| 1543176 | `05_train.sbatch`, wave gill (5 tasks) | completed 2026-11-25 03:07, about 28 min per epoch (fold 1 31 min). Stopped early (5 epochs without improvement): **fold 2** (task 3, job 1543192) after 14 epochs, model at 22:23, QC done 22:56; **fold 4** (task 5, job 1543176) after 18, model at 23:54, QC with contribution scores done 03:05; **fold 3** (task 4, job 1543193) after 18, model at 00:17, QC done 00:53 (sections below); **fold 0** (task 1, job 1543190) after 21, model at 01:27, QC done 02:01; **fold 1** (task 2, job 1543191) after 21, model at 02:33, QC done 03:07 |
| 1543178 | `05_train.sbatch`, wave main (63 tasks) | stuck at 18:00 (DependencyNeverSatisfied, after 1542670_4 failed). From 21:00 each model's tasks wait only for their own inputs: Liver (1-5) for 1543863_2, Testis (11-15) _4, Ovary (16-20) _5, Muscle (21-25) 1543926_6 (all done by 21:16); the others none. Since then every task waits only for a GPU slot (at most 1 at once until gill ends). Brain fold 0 (task 6) running from 21:00. From 23:31 the tasks start in `models.tsv` order (Nice per model; last section); limit 2 from 23:36, and Liver fold 0 (task 1, job 1543864) running from 23:37; limit 3 from 01:28 (job 1544874), and Liver fold 1 (task 2, job 1543865) running from 01:28 on gn-3; limit 4 from 02:36 (job 1544872), and Liver fold 3 (task 4, job 1543867) running from 02:36 on gn-0 (SLURM took it before task 3); limit 6 from 03:07 (job 1543201, gill ended), and Liver folds 2 and 4 (tasks 3 and 5, jobs 1543866 and 1543868) running from 03:07 on gn-1. Brain fold 0 (task 6, job 1543879) completed 11:04 (training 21:00-10:18, QC 45 min), and Brain fold 1 (task 7, job 1543880) started at once on gn-2. Liver fold 3 (task 4, job 1543867) completed 18:03 (training 02:36-17:34, QC 28 min), and Brain fold 2 (task 8, job 1543881) started at once on gn-0. From 18:10 the queued tasks exclude gn-2 (sharing a node; main-wave section). Liver fold 2 (task 3, job 1543866) completed 20:08 (training 03:07-19:40, QC 26 min), and Brain fold 3 (task 9, job 1543882) started at once on gn-1. Liver fold 0 (task 1, job 1543864) completed 20:15 (training 23:37-19:45, QC 29 min), and Brain fold 4 (task 10, job 1543883) started at once on gn-0. Brain fold 1 (task 7, job 1543880) completed 20:27 (training 11:04-19:45, QC 41 min); Testis fold 0 (task 11, job 1543869) started 21:04 on gn-3. From 21:17 the queued tasks exclude gn-1 and gn-2, and Brain fold 3 (task 9) was requeued after 68 min (making room for a two-node job; main-wave section). Testis fold 1 (task 12, job 1543870) started 21:18 on gn-0. Liver fold 1 (task 2, job 1543865) completed 00:13 on 26 November (training 01:28-23:44, QC 28 min); its GPU went to its held-out scoring, and Testis fold 2 (task 13, job 1543871) started 01:11 on gn-3. Liver fold 4 (task 5, job 1543868) completed 04:04 (training 03:07-00:54, QC 3 h 9 min); the two-node job took gn-1 and gn-2 at once and failed after 2 min. From 04:10 the queued tasks have no node limits, and Testis fold 3 (task 14, job 1543872) started on gn-1. Testis fold 0 (task 11, job 1543869) completed 10:51 (training 21:04-10:24, QC 26 min), and Testis fold 4 (task 15, job 1543873) started at once on gn-2. Testis fold 1 (task 12, job 1543870) completed 14:01 (training 21:18-13:36, QC 24 min), and Brain fold 3 (task 9, job 1543882) restarted at 14:05 on gn-0. Brain fold 4 (task 10, job 1543883) completed 15:08 (training 20:15-11:43, QC 3 h 23 min), and Ovary fold 0 (task 16, job 1543874) started at once on gn-2. Testis fold 2 (task 13, job 1543871) completed 15:11 (training 01:11-14:43, QC 27 min), and Ovary fold 1 (task 17, job 1543875) started 15:14 on gn-2. Brain fold 2 (task 8, job 1543881) completed 15:59 (training 18:03-15:15, QC 43 min), and Ovary fold 2 (task 18, job 1543876) started at once on gn-0. Testis fold 3 (task 14, job 1543872) completed 16:20 (training 04:10-15:54, QC 26 min), and Ovary fold 3 (task 19, job 1543877) started at once on gn-1. Testis fold 4 (task 15, job 1543873) completed 23:18 (training 10:51-20:08, QC 3 h 10 min), and Ovary fold 4 (task 20, job 1543878) started at once on gn-0. Brain fold 3 (task 9, job 1543882) completed 04:27 (training 14:05-03:41 after the restart, QC 45 min), and Muscle fold 0 (task 21, job 1543179) started at once on gn-0. Ovary fold 2 (task 18, job 1543876) completed 05:59 (training 15:59-05:28, QC 30 min; Tn5 not fully corrected, main-wave section), and Muscle fold 1 (task 22, job 1543180) started at once on gn-0. Ovary fold 0 (task 16, job 1543874) completed 08:58 (training 15:08-08:28, QC 29 min; Tn5 narrowly not corrected, main-wave section), and Muscle fold 2 (task 23, job 1543181) started 08:59 on gn-1. Ovary fold 3 (task 19, job 1543877) completed 09:41 (training 16:20-09:11, QC 29 min; Tn5 not corrected, 0.004), and Muscle fold 3 (task 24, job 1543182) started 09:41 on gn-2. Ovary fold 1 (task 17, job 1543875) completed 12:31 (training 15:14-12:04, QC 27 min; Tn5 not corrected, 0.005), and Muscle fold 4 (task 25, job 1543183) started 12:31 on gn-1. Ovary fold 4 (task 20, job 1543878) completed 02:49 on 28 November (training 23:18 on 26 November to 23:40 on 27 November, QC 3 h 9 min; Tn5 not corrected, 0.005); its GPU went to Ovary fold 4's agreement scoring, and head kidney (pbs) fold 0 (task 26, job 1543884) started 02:53 on gn-0 when that ended. Muscle fold 4 (task 25, job 1543183) completed 07:17 (training 12:31 on 27 November to 04:19, QC 2 h 57 min; counts r 0.562), and head kidney (pbs) fold 1 (task 27, job 1543885) started 07:17 on gn-2. Muscle fold 3 (task 24, job 1543182) completed 08:57 (training 09:41 on 27 November to 08:37, QC 20 min; Tn5 narrowly not corrected, 0.003), and head kidney (pbs) fold 2 (task 28, job 1543889) started 08:57 on gn-2. Head kidney (pbs) fold 0 (task 26, job 1543884) completed 10:24 (training 02:53-09:59, QC 25 min; counts r 0.681), and fold 3 (task 29, job 1543890) started 10:24 on gn-0. Head kidney (pbs) fold 1 (task 27, job 1543885) completed 13:52 (training 07:17-13:31, QC 21 min; counts r 0.664), and head kidney (polyIC) fold 0 (task 30, job 1543891) started 13:52 on gn-1. Head kidney (pbs) fold 2 (task 28, job 1543889) completed 15:23 (training 08:57-14:57, QC 26 min; counts r 0.645), and head kidney (polyIC) fold 1 (task 31, job 1543892) started 15:23 on gn-1. Head kidney (pbs) fold 3 (task 29, job 1543890) and Muscle fold 0 (task 21, job 1543179) completed 16:44 (training 10:24-16:19 and 04:27 on 27 November to 16:23, QC 25 and 21 min; Muscle 0's Tn5 narrowly not corrected, 0.003); one GPU went to Muscle fold 0's scoring, and head kidney (polyIC) fold 2 (task 32, job 1543893) started 16:48 on gn-0. Muscle fold 1 (task 22, job 1543180) completed 18:04 (training 05:59 on 27 November to 17:45, QC 18 min; Tn5 narrowly not corrected, 0.003), and head kidney (polyIC) fold 3 (task 33, job 1543894) started 18:03 on gn-0. Head kidney (polyIC) fold 4 (task 34, job 1543895) started 19:26 on gn-0, on the GPU of Muscle fold 1's scoring. Muscle fold 2 (task 23, job 1543181) completed 19:40 (training 08:59 on 27 November to 19:20, QC 19 min; Tn5 narrowly not corrected, 0.003): all five Muscle folds done; its GPU went to Muscle fold 2's held-out scoring. Head kidney (vibrio) fold 0 (task 35, job 1543896) started 21:03 on gn-1, after Muscle fold 2's agreement scoring. Head kidney (polyIC) fold 0 (task 30, job 1543891) completed 21:35 (training 13:52-21:09, QC 26 min; counts r 0.676), and head kidney (vibrio) fold 1 (task 36, job 1543897) started 21:35 on gn-1. Head kidney (polyIC) fold 1 (task 31, job 1543892) completed 22:36 (training 15:23-22:14, QC 21 min; counts r 0.655), and head kidney (vibrio) fold 2 (task 37, job 1543898) started 22:36 on gn-1. Head kidney (polyIC) fold 3 (task 33, job 1543894) completed 00:16 on 29 November (training 18:03-23:49, QC 27 min; counts r 0.675), and head kidney (vibrio) fold 3 (task 38, job 1543899) started 00:16 on gn-0. Head kidney (polyIC) fold 2 (task 32, job 1543893) completed 00:56 (training 16:48-00:30, QC 26 min; counts r 0.661), and head kidney (vibrio) fold 4 (task 39, job 1543900) started 00:56 on gn-0. Head kidney (vibrio) fold 0 (task 35, job 1543896) completed 02:42 (training 21:03-02:20, QC 21 min; counts r 0.674), and LateBlastulation fold 0 (task 40, job 1543901), the first DevMap task, started 02:42 on gn-1. Head kidney (vibrio) fold 1 (task 36, job 1543897) completed 04:43 (training 21:35-04:24, QC 19 min; counts r 0.669); its GPU went to another user's job, so task 41 waits. Head kidney (polyIC) fold 4 (task 34, job 1543895) completed 05:03 (training 19:26-01:59, QC 3 h 4 min; counts r 0.667): all five polyIC folds done; its GPU also went to the other user's queue. Head kidney (vibrio) fold 2 (task 37, job 1543898) completed 06:07 (training 22:36-05:46, QC 21 min; counts r 0.653); its GPU went to the other user's queue too. LateBlastulation fold 0 (task 40, job 1543901) completed 06:17 (training 02:42-06:01, QC 15 min; counts r 0.628); its GPU went to the other user's queue at 06:20. Head kidney (vibrio) fold 3 (task 38, job 1543899) completed 06:47 (training 00:16-06:25, QC 21 min; counts r 0.667); its GPU went to the other user's queue too. Head kidney (vibrio) fold 4 (task 39, job 1543900) completed 11:15 (training 00:56-08:02, QC 3 h 12 min; counts r 0.673): all five vibrio folds done; no task of ours ran until LateBlastulation fold 1 (task 41, job 1543902) started 11:24 on gn-0; fold 2 (task 42, job 1543903) started 11:32 on gn-1, and fold 3 (task 43, job 1543904) 11:38 on gn-1. LateBlastulation fold 3 (task 43) completed 14:46 (training 11:38-14:31, QC 14 min; counts r 0.638); its GPU went to another user's job. LateBlastulation fold 4 (task 44, job 1543905) started 15:03 on gn-0. LateBlastulation fold 2 (task 42) completed 15:19 (training 11:32-15:03, QC 16 min; counts r 0.615), and MidGastrulation fold 0 (task 45, job 1543906) started 15:19 on gn-1. LateBlastulation fold 1 (task 41) completed 15:41 (training 11:24-15:27, QC 14 min; counts r 0.635), and MidGastrulation fold 1 (task 46, job 1543907) started 15:42 on gn-0. MidGastrulation fold 2 (task 47, job 1543908) started 16:20 on gn-1, and fold 3 (task 48, job 1543909) 16:41 on gn-0. EarlySomitogenesis fold 0 (task 49, job 1543910) started 16:51 on gn-1: six tasks running, the limit. LateBlastulation fold 4 (task 44) finished training at 19:07 (19 epochs). MidGastrulation fold 0 (task 45, job 1543906) completed 19:33 (training 15:19-19:16, QC 16 min; counts r 0.636), and EarlySomitogenesis fold 1 (task 50, job 1543911) started at once on gn-1. MidGastrulation fold 1 (task 46, job 1543907) completed 20:13 (training 15:42-19:58, QC 15 min; counts r 0.637), and EarlySomitogenesis fold 2 (task 51, job 1543912) started at once on gn-0. MidGastrulation fold 2 (task 47, job 1543908) completed 20:20 (training 16:20-20:04, QC 15 min; counts r 0.629), and EarlySomitogenesis fold 3 (task 52, job 1543913) started at once on gn-1. MidGastrulation fold 3 (task 48, job 1543909) completed 20:59 (training 16:41-20:43, QC 15 min; counts r 0.652): all MidGastrulation folds done; its GPU went to the significance pilot (job 1559124), and when that ended at 21:48, EarlySomitogenesis fold 4 (task 53, job 1543914) started on gn-0. At 22:00 at most 4 tasks at once (G: "Two GPUs now, Gill first", for the significance null runs, job 1559129; step 11 report). LateBlastulation fold 4 (task 44, job 1543905) completed 22:13 (training 15:03-19:07, QC 3 h 6 min; counts r 0.641): all LateBlastulation folds done; its GPU went to the first null task (1559129_1). EarlySomitogenesis fold 0 (task 49, job 1543910) completed 23:20 (training 16:51-22:59, QC 20 min; counts r 0.638); its GPU went to the second null task (1559129_2). EarlySomitogenesis fold 1 (task 50, job 1543911) completed 01:04 on 30 November (training 19:33-00:45, QC 18 min; counts r 0.613); MidSomitogenesis fold 0 (task 54, job 1543915) started on its GPU. EarlySomitogenesis fold 2 (task 51, job 1543912) completed 02:14 (training 20:13-01:55, QC 19 min; counts r 0.623); MidSomitogenesis fold 1 (task 55, job 1543916) started on its GPU. EarlySomitogenesis fold 3 (task 52, job 1543913) completed 02:30 (training 20:20-02:10, QC 19 min; counts r 0.633); MidSomitogenesis fold 2 (task 56, job 1543917) started on its GPU. MidSomitogenesis fold 0 (task 54, job 1543915) completed 07:16 (training 01:04-06:56, QC 19 min; counts r 0.624); MidSomitogenesis fold 3 (task 57, job 1543918) started on its GPU. MidSomitogenesis fold 1 (task 55, job 1543916) completed 07:31 (training 02:14-07:13, QC 17 min; counts r 0.593); MidSomitogenesis fold 4 (task 58, job 1543919) started on its GPU. EarlySomitogenesis fold 4 (task 53, job 1543914) completed 07:45 (training 21:48-04:43, QC 3 h 1 min; counts r 0.636): all EarlySomitogenesis folds done; LateSomitogenesis fold 0 (task 59, job 1543920) started on its GPU. MidSomitogenesis fold 2 (task 56, job 1543917) completed 07:53 (training 02:30-07:33, QC 19 min; counts r 0.588); LateSomitogenesis fold 1 (task 60, job 1543921) started on its GPU. MidSomitogenesis fold 3 (task 57, job 1543918) completed 13:08 (training 07:16-12:48, QC 20 min; counts r 0.634); LateSomitogenesis fold 2 (task 61, job 1543922) started on its GPU. LateSomitogenesis fold 0 (task 59, job 1543920) completed 14:39 (training 07:45-14:18, QC 20 min; counts r 0.634); LateSomitogenesis fold 3 (task 62, job 1543923) started on its GPU. LateSomitogenesis fold 1 (task 60, job 1543921) completed 16:03 (training 07:53-15:45, QC 18 min; counts r 0.613); its GPU went to another user's job, so task 63 waits. MidSomitogenesis fold 4 (task 58, job 1543919) completed 16:17 (training 07:31-13:16, QC 2 h 59 min; counts r 0.600): all MidSomitogenesis folds done; LateSomitogenesis fold 4 (task 63, job 1543178), the last task, started on its GPU, and the null array's limit went up to 3 at 16:22. LateSomitogenesis fold 2 (task 61, job 1543922) completed 18:18 (training 13:08-17:59, QC 19 min; counts r 0.620); the null array's limit went up to 4 at 18:19. LateSomitogenesis fold 3 (task 62, job 1543923) completed 21:16 (training 14:39-20:56, QC 19 min; counts r 0.608); the null array's limit went up to 5 at 21:17. LateSomitogenesis fold 4 (task 63, job 1543178) completed 01:10 on 1 December (training 16:17-22:11, QC 2 h 59 min; counts r 0.627): all 63 tasks done; the null array's limit went up to 6 at 01:15 |
| 1543201 | `05_throttle.sbatch 1543178 6`, after the gill array | completed 03:07: at most 6 tasks at once |
| 1543177, 1543184-1543189, 1543194-1543198 | `04_modisco.sbatch` for each model's fold 4 (1543190-1543193 are not among them: they are gill's array tasks 1-4) | Gill's (1543177) completed 04:17 (1 h 12 min; its motifs in `reports/step6_benchmark.md`, Gill's release); the others queued behind their tasks |

## Gill: the first finished fold model (fold 2, 2026-11-24 22:56)

Fold 2 (test chromosomes 2, 10, 14, 18, 25, 27; validation 13, 16, 28; of Gill's 212,433 peaks, 170,740 on its
training and validation chromosomes) stopped early after
14 epochs (best: epoch 9), 6 h 35 min on one RTX 8000. Its QC took 33 min: test metrics, Tn5 footprints and the Ss4R
leakage check (no contribution scores; those are fold 4's). `<results>/models/tissue/Gill/fold_2/`.

| Test regions | Counts r (Spearman) | Profile median JSD | Bias model alone: counts r / JSD |
|---|---|---|---|
| peaks (41,693) | **0.582** (0.579) | 0.555 | 0.042 / 0.562 |
| background regions (41,693) | 0.439 (0.621) | 0.622 | |

- Tn5 response of the bias-free model: 0.001-0.002, corrected.
- The per-condition pilot gill model (Gill_Immature_Male, 79,095 peaks, fold 4) had counts r 0.490 and JSD 0.616 in
  its test peaks. Fold 2 tests other chromosomes, so Gill's fold 4 gives the like-for-like comparison.
- As in the pilot gill model, the profile barely beats the bias model's (JSD 0.555 against 0.562).
- Ss4R leakage: none. Test peaks in LORe with their homeologous partner in training score lower than those with no
  partner in training (counts r 0.509 against 0.587, 7,238 and 16,934 peaks; difference -0.078, 95% CI -0.107 to
  -0.050). AORe peaks with their partner in training are a little higher (+0.036, 0.015 to 0.057), and peaks in no
  homeologous block the same (-0.001). `qc/leakage.tsv`.
- Its benchmark jobs started at 22:56 on the GPU it freed: the agreement scoring (1543219) finished in 3 min
  (11,715 SNPs, `<results>/benchmark/scores_allfolds/Gill/fold_2/`), the held-out scoring (1543218) at 23:30 (34 min,
  45,217 SNPs, `<results>/benchmark/scores/Gill/fold_2/`). With 4 gill folds, Brain fold 0 and this job, the project
  used 6 GPUs.

## Start order of the main wave, and GPUs handed over fold by fold (2026-11-24 23:30)

- **Start order.** At one Nice, the main wave would have started Brain folds 1-4 and HeadKidney_invivo_pbs folds 0-1
  first, then LateSomitogenesis fold 4 and Muscle, and only then Liver. SLURM starts pending tasks by priority, which
  grows with the time a task has been able to start ("age"):
  - those six tasks had been gaining age since 20:58 and the others had not;
  - ties go to the lowest job ID: the array's own ID, 1543178, holds task 63, and Muscle's tasks were split off at
    submission (their memory) as 1543179-1543183.

  Now each model's tasks have Nice 1000 x (its row in `models.tsv` - 1), at least 1000: Liver 1000, Brain 2000, ...,
  HeadKidney_invivo_pbs 6000, ..., LateSomitogenesis 13000 (set at 23:31). 1,000 priority points are about 17 hours of
  age (Orion: PriorityWeightAge 10000 over 7 days), so the order holds. `scripts/05_submit.sh` now sets this at every
  submission.
- **GPUs handed over fold by fold.** The main wave no longer waits for all of gill to end (job 1543201) to get more
  GPUs. It gets each GPU a gill fold frees, once that fold's held-out scoring has finished:
  - `05_throttle.sbatch <array> 6 <gill array>` sets the limit to 6 minus gill's running tasks, never lower than now;
  - jobs 1544872, 1544873, 1544874 and 1544875 run it after the scoring of gill folds 0, 1, 3 and 4 (1543214,
    1543216, 1543220, 1543222);
  - for fold 2 the limit was raised to 2 by hand at 23:36, and Liver fold 0 (task 1, job 1543864) started at 23:37
    on gn-0. No other user had a GPU job waiting.
- Training stays at 6 GPUs. When a fold ends, its scoring jobs use one more GPU for about 35 min.

| Job | Script | Outcome |
|---|---|---|
| 1544872-1544875 | `05_throttle.sbatch 1543178 6 1543176`, after bench_Gill_0, _1, _3, _4 | 1544874 completed 01:28, after fold 3's held-out scoring: limit 3 (`at most 3 tasks at once`), and Liver fold 1 started at once; 1544872 completed 02:36, after fold 0's: limit 4, and Liver fold 3 started; the others queued |

## Gill's other folds (from 2026-11-25 00:53)

Each fold's QC as it finishes, beside fold 2's (`<results>/models/tissue/Gill/fold_<k>/qc/`):

| Fold | Test chromosomes | Epochs (best) | Model; QC done | Test peaks | Counts r (Spearman) | Profile median JSD | Bias model alone: r / JSD | Tn5 response |
|---|---|---|---|---|---|---|---|---|
| 2 | 2, 10, 14, 18, 25, 27 | 14 (9) | 22:23; 22:56 | 41,693 | 0.582 (0.579) | 0.555 | 0.042 / 0.562 | 0.001-0.002 |
| 3 | 3, 13, 16, 19, 21, 28 | 18 (13) | 00:17; 00:53 | 44,428 | 0.632 (0.622) | 0.554 | 0.011 / 0.562 | 0.001 |
| 0 | 1, 4, 8, 20, 22, 24 | 21 (16) | 01:27; 02:01 | 43,839 | 0.631 (0.625) | 0.553 | -0.001 / 0.564 | 0.001-0.002 |
| 1 | 5, 7, 9, 12, 23 | 21 (16) | 02:33; 03:07 | 40,063 | 0.591 (0.598) | 0.554 | 0.037 / 0.562 | 0.001 |
| 4 | 6, 11, 15, 17, 26, 29 | 18 (13) | 23:54; 03:05 | 42,409 | 0.584 (0.575) | 0.558 | 0.070 / 0.565 | 0.001 |

Ss4R leakage: counts r in test peaks, minus that of test peaks with no partner in training (95% CI):

| Fold | LORe, partner in training | AORe, partner in training | In no homeologous block |
|---|---|---|---|
| 2 | -0.078 (-0.107 to -0.050) | +0.036 (0.015 to 0.057) | -0.001 (-0.033 to 0.028) |
| 3 | -0.080 (-0.118 to -0.045) | +0.041 (0.026 to 0.056) | +0.041 (0.014 to 0.065) |
| 0 | -0.143 (-0.222 to -0.066; only 644 peaks) | +0.031 (0.016 to 0.048) | +0.020 (-0.010 to 0.048) |
| 1 | -0.030 (-0.068 to 0.008) | +0.051 (0.031 to 0.070) | +0.029 (-0.019 to 0.074) |
| 4 | -0.038 (-0.063 to -0.013) | +0.081 (0.062 to 0.099) | +0.059 (0.026 to 0.091) |

**All five gill folds** (2026-11-25 03:07): counts r 0.58-0.63 in test peaks, where the bias model alone has
0.00-0.07; profile JSD 0.553-0.558, barely below the bias model's 0.562-0.565; Tn5 corrected in all.
- Against the per-condition pilot gill model (Gill_Immature_Male, fold 4, its own 79,095 peaks), fold 4 on the same
  test chromosomes: counts r 0.584 against 0.490, profile JSD 0.558 against 0.616.
- Ss4R leakage: none seen where it would be largest. LORe homeologs are the more similar pairs, and LORe test peaks
  with their partner in training score lower in every fold (-0.03 to -0.14). AORe test peaks with their partner in
  training score higher in every fold (+0.03 to +0.08), but so do peaks in no homeologous block, which have no
  partner at all (0.00 to +0.06). AORe is on average 0.02 above them (0.00 to 0.04 per fold; the confidence
  intervals overlap in every fold). So most of the excess comes with the region type; at most about 0.02 could come
  from the partner.

- **Fold 3:** no leakage either. LORe peaks with their partner in training again score lower, and AORe peaks with
  their partner in training score no higher than peaks in no homeologous block.
- Fold 3's benchmark jobs started at 00:53 on the GPU it freed: the agreement scoring (1543221) finished in 3 min, the
  held-out scoring (1543220) at 01:28 (35 min, 50,636 SNPs). Job 1544874 then gave that GPU to the main wave: limit 3
  (three gill tasks still run), and Liver fold 1 (task 2, job 1543865) started at 01:28 on gn-3.
- **Fold 4** stopped after 18 epochs (best 13) at 23:54. Its QC, with the contribution scores for TF-MoDISco
  (30,000 peaks, about 190 a minute), took 3 h 10 min, to 03:05. Its TF-MoDISco (1543177, 4 CPUs) started at 03:05;
  the pilot's took 1 h 20 min to 3 h 15 min.
- **Fold 0** stopped after 21 epochs (best 16) at 01:27, and its QC finished at 02:01: no leakage either (and few of
  its test peaks are LORe peaks with their partner in training). Its agreement scoring (1543215) finished in 3 min, the
  held-out scoring (1543214) at 02:36 (35 min, 52,923 SNPs). Job 1544872 then raised the main wave's limit to 4, and
  Liver fold 3 (task 4, job 1543867) started at 02:36 on gn-0.
- **Fold 1** stopped after 21 epochs (best 16) at 02:33, and its QC finished at 03:07.
- The gill array ended at 03:07, and job 1543201 raised the main wave's limit to 6 at once: Liver folds 2 and 4 (tasks 3
  and 5) started at 03:07 on gn-1. Training uses 6 GPUs; the held-out scoring of folds 1 and 4 (1543216, 1543222) uses
  2 more until about 03:42. No other user had a GPU job waiting. All five agreement-scoring jobs are done (3 min each).
- So Gill's release (1543226, after its tests 1543224 and TF-MoDISco 1543177) comes about 04:30-06:30 at the
  earliest. The earlier estimate (03:00-04:00) left out fold 4's contribution scores and TF-MoDISco.
- Training-set check: ChromBPNet's hyperparameter step reads the peaks on the training and validation chromosomes
  only (fold 3: 168,005 peaks; its test chromosomes' 44,428 are read separately for the test metrics).

## The main wave: Liver, Brain, Testis and Ovary (from 2026-11-25)

Brain folds 1-4 start as GPUs free up (tasks 7-10).

| Fold | Test chromosomes | Epochs (best) | Model; QC done | Test peaks | Counts r (Spearman) | Profile median JSD | Bias model alone: r / JSD | Tn5 response |
|---|---|---|---|---|---|---|---|---|
| Brain 0 | 1, 4, 8, 20, 22, 24 | 22 (17) | 10:18; 11:04 | 56,890 | 0.651 (0.607) | 0.387 | 0.068 / 0.482 | 0.002 |
| Liver 3 | 3, 13, 16, 19, 21, 28 | 18 (13) | 17:34; 18:03 | 81,924 | 0.651 (0.584) | 0.463 | 0.134 / 0.486 | 0.001 |
| Liver 2 | 2, 10, 14, 18, 25, 27 | 20 (15) | 19:40; 20:08 | 76,526 | 0.634 (0.590) | 0.461 | 0.164 / 0.486 | 0.001 |
| Liver 0 | 1, 4, 8, 20, 22, 24 | 24 (19) | 19:45; 20:15 | 83,587 | 0.655 (0.602) | 0.460 | 0.109 / 0.489 | 0.001 |
| Brain 1 | 5, 7, 9, 12, 23 | 14 (9) | 19:45; 20:27 | 52,408 | 0.637 (0.593) | 0.389 | 0.070 / 0.475 | 0.002 |
| Liver 1 | 5, 7, 9, 12, 23 | 25 (20) | 23:44; 00:13 | 74,247 | 0.643 (0.595) | 0.462 | 0.154 / 0.486 | 0.001 |
| Liver 4 | 6, 11, 15, 17, 26, 29 | 25 (20) | 00:54; 04:04 | 75,937 | 0.646 (0.588) | 0.465 | 0.167 / 0.488 | 0.001 |
| Testis 0 | 1, 4, 8, 20, 22, 24 | 24 (19) | 10:24; 10:51 | 53,972 | 0.678 (0.639) | 0.532 | 0.117 / 0.555 | 0.002 |
| Testis 1 | 5, 7, 9, 12, 23 | 26 (21) | 13:36; 14:01 | 49,289 | 0.660 (0.618) | 0.532 | 0.136 / 0.551 | 0.001 |
| Brain 4 | 6, 11, 15, 17, 26, 29 | 26 (21) | 11:43; 15:08 | 56,175 | 0.650 (0.607) | 0.392 | 0.097 / 0.474 | 0.002 |
| Testis 2 | 2, 10, 14, 18, 25, 27 | 23 (18) | 14:43; 15:11 | 52,708 | 0.661 (0.615) | 0.533 | 0.135 / 0.550 | 0.001 |
| Brain 2 | 2, 10, 14, 18, 25, 27 | 36 (31) | 15:15; 15:59 | 54,648 | 0.654 (0.611) | 0.388 | 0.054 / 0.474 | 0.002 |
| Testis 3 | 3, 13, 16, 19, 21, 28 | 21 (16) | 15:54; 16:20 | 54,666 | 0.680 (0.634) | 0.533 | 0.118 / 0.552 | 0.002 |
| Testis 4 | 6, 11, 15, 17, 26, 29 | 16 (11) | 20:08; 23:18 | 53,006 | 0.653 (0.593) | 0.535 | 0.157 / 0.553 | 0.001 |
| Brain 3 | 3, 13, 16, 19, 21, 28 | 21 (16) | 03:41; 04:27 | 55,522 | 0.666 (0.616) | 0.388 | 0.065 / 0.474 | 0.002 |
| Ovary 2 | 2, 10, 14, 18, 25, 27 | 14 (9) | 05:28; 05:59 | 88,069 | 0.645 (0.622) | 0.538 | 0.024 / 0.553 | **0.005: not corrected** |
| Ovary 0 | 1, 4, 8, 20, 22, 24 | 18 (13) | 08:28; 08:58 | 91,426 | 0.672 (0.653) | 0.535 | -0.014 / 0.556 | **0.003: not corrected** |
| Ovary 3 | 3, 13, 16, 19, 21, 28 | 18 (13) | 09:11; 09:41 | 90,360 | 0.673 (0.654) | 0.537 | -0.002 / 0.553 | **0.004: not corrected** |
| Ovary 1 | 5, 7, 9, 12, 23 | 21 (16) | 12:04; 12:31 | 82,580 | 0.657 (0.636) | 0.537 | 0.027 / 0.553 | **0.005: not corrected** |
| Ovary 4 | 6, 11, 15, 17, 26, 29 | 26 (21) | 23:40; 02:49 | 89,091 | 0.662 (0.629) | 0.540 | 0.047 / 0.555 | **0.005: not corrected** |
| Muscle 4 | 6, 11, 15, 17, 26, 29 | 12 (7) | 04:19; 07:17 | 123,675 | 0.562 (0.596) | 0.468 | -0.065 / 0.484 | 0.002 |
| Muscle 3 | 3, 13, 16, 19, 21, 28 | 17 (12) | 08:37; 08:57 | 128,613 | 0.614 (0.645) | 0.465 | -0.120 / 0.481 | **0.003: not corrected** |
| HeadKidney_invivo_pbs 0 | 1, 4, 8, 20, 22, 24 | 23 (18) | 09:59; 10:24 | 29,843 | 0.681 (0.647) | 0.530 | 0.162 / 0.551 | 0.002 |
| HeadKidney_invivo_pbs 1 | 5, 7, 9, 12, 23 | 19 (14) | 13:31; 13:52 | 26,858 | 0.664 (0.625) | 0.529 | 0.193 / 0.548 | 0.002 |
| HeadKidney_invivo_pbs 2 | 2, 10, 14, 18, 25, 27 | 19 (14) | 14:57; 15:23 | 29,096 | 0.645 (0.599) | 0.530 | 0.202 / 0.547 | 0.002 |
| HeadKidney_invivo_pbs 3 | 3, 13, 16, 19, 21, 28 | 19 (14) | 16:19; 16:44 | 29,922 | 0.674 (0.624) | 0.530 | 0.196 / 0.549 | 0.002 |
| Muscle 0 | 1, 4, 8, 20, 22, 24 | 25 (20) | 16:23; 16:44 | 130,436 | 0.628 (0.647) | 0.463 | -0.109 / 0.485 | **0.003: not corrected** |
| Muscle 1 | 5, 7, 9, 12, 23 | 26 (21) | 17:45; 18:04 | 117,594 | 0.601 (0.644) | 0.465 | -0.089 / 0.481 | **0.003: not corrected** |
| Muscle 2 | 2, 10, 14, 18, 25, 27 | 25 (20) | 19:20; 19:40 | 123,877 | 0.599 (0.639) | 0.465 | -0.098 / 0.480 | **0.003: not corrected** |
| HeadKidney_invivo_polyIC 0 | 1, 4, 8, 20, 22, 24 | 23 (18) | 21:09; 21:35 | 30,737 | 0.676 (0.649) | 0.515 | 0.198 / 0.543 | 0.002 |
| HeadKidney_invivo_polyIC 1 | 5, 7, 9, 12, 23 | 21 (16) | 22:14; 22:36 | 27,826 | 0.655 (0.627) | 0.518 | 0.229 / 0.541 | 0.002 |
| HeadKidney_invivo_polyIC 3 | 3, 13, 16, 19, 21, 28 | 18 (13) | 23:49; 00:16 | 31,161 | 0.675 (0.628) | 0.518 | 0.240 / 0.540 | 0.002 |
| HeadKidney_invivo_polyIC 2 | 2, 10, 14, 18, 25, 27 | 22 (17) | 00:30; 00:56 | 30,069 | 0.661 (0.629) | 0.516 | 0.250 / 0.539 | 0.002 |
| HeadKidney_invivo_vibrio 0 | 1, 4, 8, 20, 22, 24 | 18 (13) | 02:20; 02:42 | 26,944 | 0.674 (0.655) | 0.521 | 0.203 / 0.555 | 0.002 |
| HeadKidney_invivo_vibrio 1 | 5, 7, 9, 12, 23 | 24 (19) | 04:24; 04:43 | 24,427 | 0.669 (0.648) | 0.521 | 0.235 / 0.552 | 0.002 |
| HeadKidney_invivo_polyIC 4 | 6, 11, 15, 17, 26, 29 | 20 (15) | 01:59; 05:03 | 29,697 | 0.667 (0.621) | 0.520 | 0.233 / 0.542 | 0.002 |
| HeadKidney_invivo_vibrio 2 | 2, 10, 14, 18, 25, 27 | 26 (21) | 05:46; 06:07 | 26,450 | 0.653 (0.637) | 0.519 | 0.244 / 0.550 | 0.001 |
| HeadKidney_invivo_vibrio 3 | 3, 13, 16, 19, 21, 28 | 22 (17) | 06:25; 06:47 | 27,443 | 0.667 (0.654) | 0.523 | 0.238 / 0.552 | 0.002 |
| HeadKidney_invivo_vibrio 4 | 6, 11, 15, 17, 26, 29 | 23 (18) | 08:02; 11:15 | 25,722 | 0.673 (0.646) | 0.522 | 0.227 / 0.552 | 0.002 |
| LateBlastulation 0 | 1, 4, 8, 20, 22, 24 | 16 (11) | 06:01; 06:17 | 18,379 | 0.628 (0.620) | 0.581 | 0.230 / 0.619 | 0.002 |
| LateBlastulation 1 | 5, 7, 9, 12, 23 | 20 (15) | 15:27; 15:41 | 16,994 | 0.635 (0.627) | 0.581 | 0.251 / 0.614 | 0.002 |
| LateBlastulation 2 | 2, 10, 14, 18, 25, 27 | 18 (13) | 15:03; 15:19 | 18,563 | 0.615 (0.606) | 0.581 | 0.244 / 0.613 | 0.001 |
| LateBlastulation 3 | 3, 13, 16, 19, 21, 28 | 14 (9) | 14:31; 14:46 | 18,515 | 0.638 (0.633) | 0.580 | 0.244 / 0.613 | 0.002 |
| LateBlastulation 4 | 6, 11, 15, 17, 26, 29 | 19 (14) | 19:07; 22:13 | 18,843 | 0.641 (0.619) | 0.586 | 0.290 / 0.616 | 0.002 |
| MidGastrulation 0 | 1, 4, 8, 20, 22, 24 | 21 (16) | 19:16; 19:33 | 17,909 | 0.636 (0.610) | 0.550 | 0.206 / 0.604 | 0.002 |
| MidGastrulation 1 | 5, 7, 9, 12, 23 | 22 (17) | 19:58; 20:13 | 16,250 | 0.637 (0.607) | 0.551 | 0.206 / 0.599 | 0.002 |
| MidGastrulation 2 | 2, 10, 14, 18, 25, 27 | 20 (15) | 20:04; 20:20 | 17,711 | 0.629 (0.606) | 0.554 | 0.196 / 0.598 | 0.001 |
| MidGastrulation 3 | 3, 13, 16, 19, 21, 28 | 21 (16) | 20:43; 20:59 | 17,628 | 0.652 (0.625) | 0.549 | 0.217 / 0.598 | 0.001 |
| EarlySomitogenesis 0 | 1, 4, 8, 20, 22, 24 | 22 (17) | 22:59; 23:20 | 25,433 | 0.638 (0.595) | 0.600 | 0.146 / 0.640 | 0.002 |
| EarlySomitogenesis 1 | 5, 7, 9, 12, 23 | 19 (14) | 00:45; 01:04 | 23,117 | 0.613 (0.566) | 0.603 | 0.154 / 0.637 | 0.002 |
| EarlySomitogenesis 2 | 2, 10, 14, 18, 25, 27 | 21 (16) | 01:55; 02:14 | 24,708 | 0.623 (0.579) | 0.601 | 0.147 / 0.634 | 0.002 |
| EarlySomitogenesis 3 | 3, 13, 16, 19, 21, 28 | 22 (17) | 02:10; 02:30 | 24,898 | 0.633 (0.586) | 0.600 | 0.160 / 0.635 | 0.002 |
| EarlySomitogenesis 4 | 6, 11, 15, 17, 26, 29 | 26 (21) | 04:43; 07:45 | 26,331 | 0.636 (0.594) | 0.606 | 0.180 / 0.637 | 0.002 |
| MidSomitogenesis 0 | 1, 4, 8, 20, 22, 24 | 22 (17) | 06:56; 07:16 | 25,213 | 0.624 (0.578) | 0.592 | 0.136 / 0.643 | 0.002 |
| MidSomitogenesis 1 | 5, 7, 9, 12, 23 | 18 (13) | 07:13; 07:31 | 23,015 | 0.593 (0.551) | 0.597 | 0.137 / 0.640 | 0.001 |
| MidSomitogenesis 2 | 2, 10, 14, 18, 25, 27 | 19 (14) | 07:33; 07:53 | 24,814 | 0.588 (0.538) | 0.596 | 0.134 / 0.638 | 0.002 |
| MidSomitogenesis 3 | 3, 13, 16, 19, 21, 28 | 21 (16) | 12:48; 13:08 | 24,901 | 0.634 (0.585) | 0.593 | 0.146 / 0.638 | 0.002 |
| MidSomitogenesis 4 | 6, 11, 15, 17, 26, 29 | 22 (17) | 13:16; 16:17 | 26,047 | 0.600 (0.554) | 0.599 | 0.169 / 0.639 | 0.001 |
| LateSomitogenesis 0 | 1, 4, 8, 20, 22, 24 | 24 (19) | 14:18; 14:39 | 25,830 | 0.634 (0.591) | 0.568 | 0.148 / 0.638 | 0.002 |
| LateSomitogenesis 1 | 5, 7, 9, 12, 23 | 29 (24) | 15:45; 16:03 | 23,418 | 0.613 (0.565) | 0.574 | 0.152 / 0.634 | 0.002 |
| LateSomitogenesis 2 | 2, 10, 14, 18, 25, 27 | 18 (13) | 17:59; 18:18 | 25,032 | 0.620 (0.573) | 0.574 | 0.138 / 0.631 | 0.002 |
| LateSomitogenesis 3 | 3, 13, 16, 19, 21, 28 | 23 (18) | 20:56; 21:16 | 25,375 | 0.608 (0.562) | 0.571 | 0.156 / 0.632 | 0.002 |
| LateSomitogenesis 4 | 6, 11, 15, 17, 26, 29 | 22 (17) | 22:11; 01:10 | 25,920 | 0.627 (0.575) | 0.574 | 0.170 / 0.633 | 0.002 |

Ss4R leakage: counts r in test peaks minus that of the peaks whose homeolog is not in training (95% CI):

| Fold | LORe, partner in training | AORe, partner in training | In no homeologous block |
|---|---|---|---|
| Brain 0 | +0.033 (-0.013 to 0.075; 874 peaks) | +0.020 (0.009 to 0.031) | +0.011 (-0.013 to 0.033) |
| Liver 3 | +0.005 (-0.016 to 0.026; 5,162 peaks) | +0.013 (0.002 to 0.025) | -0.002 (-0.026 to 0.019) |
| Liver 2 | -0.007 (-0.023 to 0.010; 11,936 peaks) | +0.016 (0.003 to 0.028) | +0.028 (0.005 to 0.052) |
| Liver 0 | -0.056 (-0.111 to -0.010; 1,262 peaks) | +0.003 (-0.008 to 0.013) | -0.010 (-0.032 to 0.013) |
| Brain 1 | -0.002 (-0.026 to 0.023; 3,899 peaks) | +0.014 (0.002 to 0.026) | +0.017 (-0.013 to 0.046) |
| Liver 1 | +0.011 (-0.011 to 0.035; 4,769 peaks) | +0.019 (0.007 to 0.031) | +0.014 (-0.015 to 0.039) |
| Liver 4 | +0.005 (-0.009 to 0.018; 16,939 peaks) | +0.010 (-0.004 to 0.022) | +0.003 (-0.021 to 0.026) |
| Testis 0 | -0.085 (-0.161 to -0.020; 791 peaks) | +0.022 (0.009 to 0.034) | +0.022 (-0.005 to 0.045) |
| Testis 1 | +0.013 (-0.019 to 0.043; 2,878 peaks) | +0.038 (0.023 to 0.053) | +0.050 (0.019 to 0.083) |
| Brain 4 | +0.029 (0.016 to 0.042; 14,374 peaks) | +0.018 (0.002 to 0.031) | -0.008 (-0.036 to 0.019) |
| Testis 2 | -0.002 (-0.023 to 0.019; 9,324 peaks) | +0.024 (0.008 to 0.040) | -0.011 (-0.038 to 0.017) |
| Brain 2 | +0.021 (0.006 to 0.036; 10,380 peaks) | +0.012 (0.000 to 0.025) | -0.003 (-0.028 to 0.022) |
| Testis 3 | -0.019 (-0.048 to 0.010; 3,645 peaks) | +0.019 (0.004 to 0.032) | -0.002 (-0.026 to 0.024) |
| Testis 4 | -0.007 (-0.025 to 0.011; 12,778 peaks) | +0.030 (0.013 to 0.046) | +0.047 (0.019 to 0.075) |
| Brain 3 | +0.013 (-0.007 to 0.034; 3,865 peaks) | +0.011 (-0.001 to 0.021) | +0.001 (-0.022 to 0.022) |
| Ovary 2 | -0.047 (-0.061 to -0.030; 16,098 peaks) | +0.015 (0.004 to 0.026) | -0.005 (-0.025 to 0.016) |
| Ovary 0 | -0.067 (-0.107 to -0.028; 1,531 peaks) | +0.020 (0.010 to 0.030) | +0.011 (-0.010 to 0.029) |
| Ovary 3 | -0.016 (-0.038 to 0.004; 6,113 peaks) | +0.028 (0.018 to 0.038) | +0.006 (-0.012 to 0.024) |
| Ovary 1 | +0.005 (-0.018 to 0.029; 5,185 peaks) | +0.046 (0.035 to 0.058) | +0.011 (-0.014 to 0.036) |
| Ovary 4 | -0.005 (-0.018 to 0.008; 21,411 peaks) | +0.037 (0.025 to 0.049) | +0.017 (-0.004 to 0.038) |
| Muscle 4 | -0.015 (-0.027 to -0.003; 28,981 peaks) | +0.054 (0.043 to 0.065) | +0.026 (0.006 to 0.044) |
| Muscle 3 | -0.038 (-0.059 to -0.018; 8,185 peaks) | +0.032 (0.022 to 0.041) | -0.011 (-0.031 to 0.006) |
| HeadKidney_invivo_pbs 0 | -0.155 (-0.272 to -0.055; 462 peaks) | +0.026 (0.009 to 0.044) | +0.015 (-0.022 to 0.050) |
| HeadKidney_invivo_pbs 1 | +0.031 (-0.006 to 0.069; 1,553 peaks) | +0.041 (0.022 to 0.060) | +0.027 (-0.021 to 0.073) |
| HeadKidney_invivo_pbs 2 | +0.009 (-0.016 to 0.035; 5,421 peaks) | +0.029 (0.008 to 0.049) | +0.001 (-0.038 to 0.037) |
| HeadKidney_invivo_pbs 3 | -0.049 (-0.083 to -0.015; 2,085 peaks) | +0.013 (-0.004 to 0.029) | +0.009 (-0.024 to 0.038) |
| Muscle 0 | -0.103 (-0.142 to -0.063; 1,876 peaks) | +0.023 (0.014 to 0.032) | -0.020 (-0.040 to 0.001) |
| Muscle 1 | +0.006 (-0.018 to 0.029; 7,260 peaks) | +0.056 (0.044 to 0.067) | +0.046 (0.022 to 0.069) |
| Muscle 2 | -0.038 (-0.052 to -0.024; 22,092 peaks) | +0.008 (-0.003 to 0.019) | -0.014 (-0.032 to 0.005) |
| HeadKidney_invivo_polyIC 0 | -0.078 (-0.167 to -0.004; 410 peaks) | +0.010 (-0.005 to 0.025) | +0.011 (-0.026 to 0.047) |
| HeadKidney_invivo_polyIC 1 | +0.027 (-0.009 to 0.062; 1,689 peaks) | +0.027 (0.008 to 0.045) | +0.035 (-0.006 to 0.074) |
| HeadKidney_invivo_polyIC 3 | -0.020 (-0.053 to 0.012; 2,094 peaks) | +0.025 (0.011 to 0.041) | -0.001 (-0.035 to 0.032) |
| HeadKidney_invivo_polyIC 2 | +0.014 (-0.008 to 0.038; 5,636 peaks) | +0.031 (0.013 to 0.048) | +0.016 (-0.019 to 0.048) |
| HeadKidney_invivo_vibrio 0 | -0.115 (-0.220 to -0.020; 359 peaks) | +0.016 (0.001 to 0.033) | +0.028 (-0.007 to 0.058) |
| HeadKidney_invivo_vibrio 1 | +0.006 (-0.034 to 0.043; 1,397 peaks) | +0.040 (0.022 to 0.057) | +0.035 (-0.009 to 0.076) |
| HeadKidney_invivo_polyIC 4 | +0.010 (-0.009 to 0.029; 7,141 peaks) | +0.030 (0.011 to 0.048) | +0.012 (-0.022 to 0.045) |
| HeadKidney_invivo_vibrio 2 | -0.006 (-0.031 to 0.017; 4,723 peaks) | +0.014 (-0.004 to 0.032) | +0.002 (-0.038 to 0.037) |
| HeadKidney_invivo_vibrio 3 | -0.024 (-0.063 to 0.014; 1,813 peaks) | +0.023 (0.006 to 0.040) | +0.006 (-0.029 to 0.038) |
| HeadKidney_invivo_vibrio 4 | +0.015 (-0.007 to 0.035; 6,141 peaks) | +0.022 (0.003 to 0.040) | +0.028 (-0.007 to 0.062) |
| LateBlastulation 0 | +0.029 (-0.052 to 0.096; 301 peaks) | +0.016 (-0.002 to 0.034) | +0.057 (0.023 to 0.087) |
| LateBlastulation 1 | -0.015 (-0.063 to 0.030; 988 peaks) | +0.006 (-0.015 to 0.026) | +0.045 (-0.003 to 0.087) |
| LateBlastulation 2 | +0.000 (-0.027 to 0.026; 3,688 peaks) | +0.003 (-0.018 to 0.022) | +0.025 (-0.014 to 0.062) |
| LateBlastulation 3 | -0.012 (-0.046 to 0.020; 1,537 peaks) | +0.008 (-0.012 to 0.027) | -0.002 (-0.047 to 0.040) |
| LateBlastulation 4 | +0.027 (0.005 to 0.048; 4,942 peaks) | +0.011 (-0.012 to 0.034) | +0.022 (-0.017 to 0.057) |
| MidGastrulation 0 | +0.008 (-0.080 to 0.083; 289 peaks) | +0.026 (0.007 to 0.046) | +0.056 (0.021 to 0.087) |
| MidGastrulation 1 | +0.005 (-0.045 to 0.047; 893 peaks) | +0.024 (0.004 to 0.043) | +0.061 (0.016 to 0.102) |
| MidGastrulation 2 | +0.013 (-0.013 to 0.037; 3,517 peaks) | -0.002 (-0.023 to 0.019) | +0.030 (-0.011 to 0.066) |
| MidGastrulation 3 | +0.004 (-0.029 to 0.036; 1,471 peaks) | +0.013 (-0.005 to 0.033) | +0.019 (-0.021 to 0.056) |
| EarlySomitogenesis 0 | +0.032 (-0.036 to 0.095; 465 peaks) | +0.038 (0.022 to 0.057) | +0.028 (-0.008 to 0.067) |
| EarlySomitogenesis 1 | -0.019 (-0.061 to 0.020; 1,387 peaks) | +0.018 (-0.001 to 0.036) | +0.058 (0.019 to 0.097) |
| EarlySomitogenesis 2 | -0.007 (-0.031 to 0.017; 4,641 peaks) | -0.024 (-0.043 to -0.005) | +0.021 (-0.010 to 0.051) |
| EarlySomitogenesis 3 | -0.006 (-0.041 to 0.029; 2,041 peaks) | +0.018 (0.001 to 0.034) | +0.016 (-0.019 to 0.049) |
| EarlySomitogenesis 4 | +0.016 (-0.005 to 0.035; 6,640 peaks) | +0.018 (-0.001 to 0.036) | +0.033 (-0.000 to 0.068) |
| MidSomitogenesis 0 | +0.006 (-0.076 to 0.076; 415 peaks) | +0.029 (0.011 to 0.046) | +0.029 (-0.005 to 0.063) |
| MidSomitogenesis 1 | -0.007 (-0.050 to 0.035; 1,419 peaks) | +0.014 (-0.005 to 0.033) | +0.055 (0.010 to 0.096) |
| MidSomitogenesis 2 | -0.002 (-0.024 to 0.023; 4,682 peaks) | -0.012 (-0.030 to 0.009) | +0.036 (0.000 to 0.070) |
| MidSomitogenesis 3 | -0.020 (-0.055 to 0.016; 1,980 peaks) | +0.014 (-0.003 to 0.030) | +0.008 (-0.026 to 0.042) |
| MidSomitogenesis 4 | +0.016 (-0.005 to 0.037; 6,633 peaks) | +0.018 (-0.003 to 0.040) | +0.039 (0.001 to 0.072) |
| LateSomitogenesis 0 | +0.003 (-0.078 to 0.071; 348 peaks) | +0.021 (0.004 to 0.039) | +0.026 (-0.006 to 0.058) |
| LateSomitogenesis 1 | -0.004 (-0.041 to 0.033; 1,558 peaks) | +0.019 (0.001 to 0.037) | +0.043 (-0.000 to 0.082) |
| LateSomitogenesis 2 | -0.002 (-0.027 to 0.021; 4,796 peaks) | +0.004 (-0.014 to 0.023) | +0.037 (0.001 to 0.069) |
| LateSomitogenesis 3 | +0.002 (-0.031 to 0.038; 1,956 peaks) | +0.018 (0.001 to 0.035) | +0.005 (-0.040 to 0.042) |
| LateSomitogenesis 4 | +0.015 (-0.004 to 0.035; 6,697 peaks) | -0.003 (-0.022 to 0.017) | +0.006 (-0.028 to 0.040) |

- **Brain fold 0** (job 1543879, gn-2) trained 21:00-10:18: it stopped after 22 epochs (best 17) and passed QC by
  11:04.
  - It predicts its test chromosomes well: counts r 0.651, against 0.068 for the bias model alone. Profile JSD is
    0.387, against the bias model's 0.482.
  - Tn5 bias is corrected (at most 0.002).
  - There is no sign of leakage. LORe peaks with their partner in training score +0.03 (CI includes 0, 874 peaks),
    close to the no-block reference (+0.01), as in Gill.
  - Brain's JSD can't be compared with Gill's 0.55 (other data and peak sets); its gap to the bias model can.
- **Liver fold 3** (job 1543867, gn-0) trained 02:36-17:34: it stopped after 18 epochs (best 13), and its QC took 28
  min (done 18:03).
  - Counts r 0.651 in its test peaks, against 0.134 for the bias model alone.
  - Profile JSD 0.463, against the bias model's 0.486: a smaller gain than Brain's (0.10) but larger than Gill's (0.01).
  - Tn5 bias is corrected (0.001).
  - No sign of leakage: LORe peaks with their partner in training score +0.005 (CI includes 0, 5,162 peaks), and
    peaks in no homeologous block -0.002.
- **Liver fold 2** (job 1543866, gn-1) trained 03:07-19:40: it stopped after 20 epochs (best 15), and its QC took 26
  min (done 20:08).
  - Counts r 0.634 in its test peaks (bias model alone 0.164); profile JSD 0.461 (bias model 0.486); Tn5 corrected
    (0.001).
  - No sign of leakage: LORe peaks with their partner in training score -0.007 (CI includes 0, 11,936 peaks), and
    peaks in no homeologous block +0.028.
- **Liver fold 0** (job 1543864, gn-0) trained from 23:37 the evening before to 19:45: it stopped after 24 epochs (best
  19), and its QC took 29 min (done 20:15).
  - Counts r 0.655 in its test peaks (bias model alone 0.109); profile JSD 0.460 (bias model 0.489); Tn5 corrected
    (0.001).
  - No sign of leakage: LORe peaks with their partner in training score lower, not higher (-0.056, 1,262 peaks), and
    peaks in no homeologous block -0.010.
- **Brain fold 1** (job 1543880, gn-2) trained 11:04-19:45: it stopped after 14 epochs (best 9), and its QC took 41
  min (done 20:27).
  - Counts r 0.637 in its test peaks (bias model alone 0.070); profile JSD 0.389 (bias model 0.475); Tn5 corrected
    (0.002).
  - Stopping sooner did not leave it worse: fold 0 scored 0.651 and 0.387 after 22 epochs.
  - No sign of leakage: LORe peaks with their partner in training score -0.002 (CI includes 0, 3,899 peaks).
- **Liver fold 1** (job 1543865, gn-3) trained 01:28-23:44: it stopped after 25 epochs (best 20), and its QC took 28
  min (done 00:13 on 26 November).
  - Counts r 0.643 in its test peaks (bias model alone 0.154); profile JSD 0.462 (bias model 0.486); Tn5 corrected
    (0.001).
  - No sign of leakage: LORe peaks with their partner in training score +0.011 (CI includes 0, 4,769 peaks), close
    to the no-block reference (+0.014).
- **Liver fold 4** (job 1543868, gn-1) trained 03:07-00:54: it stopped after 25 epochs (best 20). Its QC, with
  contribution scores on 30,000 peaks for TF-MoDISco, took 3 h 9 min (done 04:04 on 26 November).
  - Counts r 0.646 in its test peaks (bias model alone 0.167); profile JSD 0.465 (bias model 0.488); Tn5 corrected
    (0.001).
  - No sign of leakage, in the fold with the most LORe exposure: LORe peaks with their partner in training score
    +0.005 (CI includes 0, 16,939 peaks).
  - Against the per-condition pilot liver model (Liver_Immature_Female, fold 4, its own peaks), on the same test
    chromosomes: counts r 0.646 against 0.630, profile JSD 0.465 against 0.532.
- **All five Liver folds done (04:04 on 26 November):** counts r 0.634-0.655 in test peaks (bias model alone
  0.109-0.167), profile JSD 0.460-0.465 (bias model 0.486-0.489), Tn5 corrected, no leakage. TF-MoDISco (1543184)
  runs from 04:04 on cn-37; then Liver's tests (1543238), scorer files (1547333) and release (1547334) follow on
  their own.
- **Testis fold 0** (job 1543869, gn-3), the first Testis model, trained 21:04-10:24: it stopped after 24 epochs (best
  19), and its QC took 26 min (done 10:51 on 26 November).
  - Counts r 0.678 in its test peaks (bias model alone 0.117), the highest of any fold so far; profile JSD 0.532 (bias
    model 0.555); Tn5 corrected (at most 0.002).
  - No sign of leakage: LORe peaks with their partner in training score lower, not higher (-0.085, 791 peaks), and AORe
    peaks (+0.022) no higher than those in no homeologous block (+0.022).
- **Testis fold 1** (job 1543870, gn-0) trained 21:18-13:36: it stopped after 26 epochs (best 21), and its QC took 24
  min (done 14:01 on 26 November).
  - Counts r 0.660 in its test peaks (bias model alone 0.136); profile JSD 0.532 (bias model 0.551); Tn5 corrected
    (0.001).
  - No sign of leakage: LORe and AORe peaks with their partner in training score +0.013 and +0.038, below the
    no-block reference (+0.050).
- **Brain fold 4** (job 1543883, gn-0) trained 20:15-11:43: it stopped after 26 epochs (best 21). Its QC, with
  contribution scores on 30,000 peaks for TF-MoDISco, took 3 h 23 min (done 15:08 on 26 November).
  - Counts r 0.650 in its test peaks (bias model alone 0.097); profile JSD 0.392 (bias model 0.474); Tn5 corrected
    (0.002).
  - **A weak hint of the pattern Ss4R leakage would give, in peaks only.** LORe peaks with their partner in training
    score +0.029 (0.016 to 0.042; 14,374 peaks), AORe peaks +0.018 (0.002 to 0.031) and peaks in no homeologous block
    -0.008 (-0.036 to 0.019); LORe's error is slightly lower (MSE 0.496 against 0.514).
    - Unlike the pilot's MidGastrulation (LORe peaks +0.035 and LORe background +0.056), the background regions do
      not show it (LORe -0.027, AORe +0.056), and the profile does not improve (JSD 0.393 against 0.394).
    - Folds 0 and 1 have few LORe peaks with the partner in training (874 and 3,899) and show nothing clear.
    - At most this lifts fold 4's held-out counts r on LORe peaks by about 0.03; it does not change the variant
      scores. As the pilot recommended (`reports/step4_pilot.md`), it gets this note. Holding LORe partners out in a
      rerun would be G's decision.
- **Testis fold 2** (job 1543871, gn-3) trained 01:11-14:43: it stopped after 23 epochs (best 18), and its QC took 27
  min (done 15:11). Counts r 0.661 in its test peaks (bias model alone 0.135); profile JSD 0.533 (bias model 0.550); Tn5
  corrected (0.001). No sign of leakage: LORe peaks with their partner in training score -0.002 (9,324 peaks).
- **Brain fold 2** (job 1543881, gn-0) trained 18:03-15:15: it stopped after 36 epochs (best 31), the most so far, and
  its QC took 43 min (done 15:59). Counts r 0.654 in its test peaks (bias model alone 0.054); profile JSD 0.388 (bias
  model 0.474); Tn5 corrected (0.002).
  - The same weak pattern as Brain fold 4, in peaks: LORe +0.021 (0.006 to 0.036; 10,380 peaks), AORe +0.012 (0.000
    to 0.025), no block -0.003 (-0.028 to 0.022). So in Brain, the two folds with many LORe peaks both show LORe
    test peaks predicted about 0.02-0.03 better (counts r) when their partner was in training. Liver and Testis folds
    show nothing like it. The note under fold 4 applies (G's call whether a rerun is wanted).
- **Testis fold 3** (job 1543872, gn-1) trained 04:10-15:54: it stopped after 21 epochs (best 16), and its QC took 26
  min (done 16:20). Counts r 0.680 in its test peaks (bias model alone 0.118), with Testis fold 0 the best so far;
  profile JSD 0.533 (bias model 0.552); Tn5 corrected (0.002). No sign of leakage: LORe -0.019 (3,645 peaks).
- **Brain's TF-MoDISco** (fold 4; job 1543185, cn-34, 16:14-17:44, 1 h 30 min): 40 motifs from 21,107 seqlets in
  30,000 test peaks, 4% of them in a Tn5-like motif (pattern 8; the bias-free model's Tn5 footprint is corrected,
  0.002). The largest, by their best known match: CTCF (5,165 seqlets), VEZF1/MAZ (1,922), NFY (1,321), NEUROD1
  (987), a CTCFL-like one (903), RFX (852), SP1 (836), NFI (820), ASCL1 (727, a weak match) and NRF1 (726). NEUROD1,
  ASCL1 and RFX are the neural regulators expected in brain. Brain's release waits for fold 3 (restarted 14:05).
- **Testis fold 4** (job 1543873, gn-2) trained 10:51-20:08: it stopped after 16 epochs (best 11), and its QC with
  contribution scores took 3 h 10 min (done 23:18). Counts r 0.653 in its test peaks (bias model alone 0.157); profile
  JSD 0.535 (bias model 0.553); Tn5 corrected (0.001). No sign of leakage: LORe peaks with their partner in training
  score -0.007 (12,778 peaks). AORe (+0.030) and no-block peaks (+0.047) score above the reference, as in Testis fold
  1; peaks in no block have no partner, so this is not leakage.
  - All five Testis folds are done. At 23:18 its held-out scoring (bench_Testis_4, job 1543262, gn-3), agreement
    scoring (1543263, done 23:21) and TF-MoDISco (job 1543186, cn-33) started; its tests (1543264), scorer files
    (1547337) and release (1547338) follow. Ovary fold 4 (task 20, job 1543878) took the GPU at once, on gn-0.
- **Testis's TF-MoDISco** (fold 4; job 1543186, cn-33, 23:18-01:31, 2 h 12 min): 54 motifs from 28,565 seqlets,
  2% in Tn5-like motifs; SP/KLF, CTCF, NFY, NR5A2 and DMRT1 among the largest (DMRT1 and the NR5A family are the gonad
  regulators expected in testis). Testis's release was built at 01:31 (`reports/step6_benchmark.md`).
- **Brain fold 3** (job 1543882, gn-0) trained 14:05-03:41 after its restart: it stopped after 21 epochs (best 16),
  and its QC took 45 min (done 04:27). Counts r 0.666 in its test peaks (bias model alone 0.065), the best Brain fold;
  profile JSD 0.388 (bias model 0.474); Tn5 corrected (0.002).
  - Leakage: LORe peaks with their partner in training score +0.013 (-0.007 to 0.034; 3,865 peaks), AORe +0.011
    (-0.001 to 0.021) and peaks in no block +0.001 (-0.022 to 0.022). That is the same order as Brain folds 2 and 4,
    but smaller, and no interval excludes zero. The note under fold 4 still applies.
  - All five Brain folds are done. At 04:27 its held-out scoring (bench_Brain_3, job 1543247) and agreement scoring
    (1543248) started on gn-3; its tests (1543251), scorer files (1547335), release (1547336) and the cross-model test
    (1543252) follow. Muscle fold 0 (task 21, job 1543179) took the GPU at once, on gn-0.
- **Ovary fold 2** (job 1543876, gn-0) trained 15:59-05:28: it stopped after 14 epochs (best 9), and its QC took 30
  min (done 05:59). Counts r 0.645 in its test peaks (Spearman 0.622; bias model alone 0.024); profile JSD 0.538 (bias
  model 0.553). Ovary has the most test peaks of any fold so far (88,069).
  - **The Tn5 bias is not fully removed: the first fold of any model to fail ChromBPNet's Tn5 check.** The check
    inserts each of five Tn5 motifs into 29,911 test background regions and needs the bias-free model's largest
    response to every one below 0.003 (a flat profile is 0.001). Ovary fold 2 gives 0.005, 0.002, 0.002, 0.003 and
    0.003. The plot of the first motif (`qc/evaluation/chrombpnet_nobias.tn5_1.footprint.png`) shows a sharp Tn5
    footprint at the insertion, about 0.0047 against 0.001 around it; the control motif's plot is flat.
  - Every other fold so far gives 0.001-0.002 for every motif (Gill, Liver, Brain and Testis), including Liver, Brain
    and Testis fold 2, which use the same fold-2 bias model. So it is Ovary's model, not the bias model alone.
  - What it means: the bias-free model still carries a little of Tn5's sequence preference, so a SNP that makes or
    breaks a Tn5-like sequence could get a small spurious effect.
  - Next: whether Ovary's other four folds show it (their QC ends from about 07:45 to 13:00), and whether Ovary's
    TF-MoDISco (fold 4) finds a Tn5-like motif. Then what to do is G's call. The fallbacks in AGENTS.md (from
    ChromBPNet's FAQ) are about the bias model: a lower bias threshold factor, then fewer pooled datasets, then the
    group's own bias model.
  - No sign of leakage: LORe peaks with their partner in training score -0.047 (-0.061 to -0.030; 16,098 peaks),
    below the reference; AORe +0.015 (0.004 to 0.026), no block -0.005 (-0.025 to 0.016).
  - At 05:59 its held-out scoring (bench_Ovary_2, job 1543271) started on gn-3, and its agreement scoring (1543272)
    was done at 06:02. Muscle fold 1 (task 22, job 1543180) took the GPU at once, on gn-0.
- **Ovary fold 0** (job 1543874, gn-2) trained 15:08-08:28: it stopped after 18 epochs (best 13), and its QC took 29
  min (done 08:58). Counts r 0.672 in its test peaks (Spearman 0.653; bias model alone -0.014); profile JSD 0.535 (bias
  model 0.556); 91,426 test peaks.
  - **The Tn5 bias is not fully removed here either, but only just.** Its largest responses to the five Tn5 motifs
    are 0.003, 0.003, 0.001, 0.003 and 0.003. ChromBPNet rounds each to three decimals before comparing it with
    0.003 (`marginal_footprinting.py`), so in effect a motif fails from 0.0025. The first motif's plot peaks at about
    0.0026 at the insertion (fold 2's at about 0.0047). So two of Ovary's five folds fail: fold 2 clearly, fold 0
    narrowly. Every fold of the other tissues stays at 0.001-0.002, below 0.0025.
  - No sign of leakage: LORe peaks with their partner in training score -0.067 (-0.107 to -0.028; 1,531 peaks),
    below the reference; AORe +0.020 (0.010 to 0.030), no block +0.011 (-0.010 to 0.029).
  - At 08:59 its held-out scoring (bench_Ovary_0, job 1543267) and agreement scoring (1543268, done in 3 min)
    started on gn-3. Muscle fold 2 (task 23, job 1543181) started at 08:59 on gn-1.
- **Ovary fold 3** (job 1543877, gn-1) trained 16:20-09:11: it stopped after 18 epochs (best 13), and its QC took 29
  min (done 09:41). Counts r 0.673 in its test peaks (Spearman 0.654; bias model alone -0.002); profile JSD 0.537 (bias
  model 0.553); 90,360 test peaks.
  - **Tn5 not fully removed: 0.004** for the first motif (the others 0.002). So three of Ovary's four finished folds
    fail the check (fold 2 0.005, fold 3 0.004, fold 0 0.003), always worst on the first Tn5 motif.
  - No sign of leakage: LORe -0.016 (-0.038 to 0.004; 6,113 peaks), AORe +0.028 (0.018 to 0.038), no block +0.006
    (-0.012 to 0.024).
  - At 09:41 its held-out scoring (bench_Ovary_3, job 1543273) started on gn-1 and its agreement scoring (1543274)
    on gn-2. Muscle fold 3 (task 24, job 1543182) started at 09:41 on gn-2.
- **Ovary fold 1** (job 1543875, gn-2) trained 15:14-12:04: it stopped after 21 epochs (best 16), and its QC took 27
  min (done 12:31). Counts r 0.657 in its test peaks (Spearman 0.636; bias model alone 0.027); profile JSD 0.537 (bias
  model 0.553); 82,580 test peaks.
  - **Tn5 not fully removed: 0.005** for the first motif, whose plot peaks at about 0.0047 at the insertion, as fold
    2's does; motifs 3-5 give 0.003 and motif 2 0.002. So all four finished Ovary folds fail the check (folds 1 and 2
    0.005, fold 3 0.004, fold 0 0.003), always worst on the first Tn5 motif.
  - No leakage where it would be largest: LORe peaks with their partner in training score +0.005 (-0.018 to 0.029;
    5,185 peaks). AORe peaks score +0.046 (0.035 to 0.058), the highest in the main wave so far, and 0.035 above peaks
    in no homeologous block (+0.011, -0.014 to 0.036; the intervals barely overlap). The pilot gill folds had AORe 0.00
    to 0.04 above no-block peaks, so this is at the top of that range. The background regions give LORe +0.056 (-0.008
    to 0.118; 1,556 regions) and AORe +0.053 (0.024 to 0.081); without a LORe excess in peaks this is not the
    MidGastrulation pattern (LORe high in both).
  - At 12:31 its held-out scoring (bench_Ovary_1, job 1543269) started on gn-3, and its agreement scoring (1543270)
    was done at 12:34. Muscle fold 4 (task 25, job 1543183) started at 12:31 on gn-1.
- **Ovary fold 4** (job 1543878, gn-0) trained from 23:18 on 26 November to 23:40 on 27 November: it stopped after 26
  epochs (best 21). Its QC, with contribution scores on 30,000 peaks for TF-MoDISco, took 3 h 9 min (done 02:49 on
  28 November).
  - Counts r 0.662 in its test peaks (Spearman 0.629; bias model alone 0.047); profile JSD 0.540 (bias model 0.555);
    89,091 test peaks.
  - **Tn5 not fully removed: 0.005**, this time on the fourth motif (0.004, 0.004, 0.002, 0.005 and 0.002); its plot
    peaks at about 0.0048 at the insertion. So **all five Ovary folds fail the check** (folds 1, 2 and 4 0.005, fold 3
    0.004, fold 0 0.003), while every fold of Gill, Liver, Brain and Testis passes.
  - No sign of leakage: LORe peaks with their partner in training score -0.005 (-0.018 to 0.008; 21,411 peaks), AORe
    +0.037 (0.025 to 0.049), no block +0.017 (-0.004 to 0.038); in the background regions LORe is lower still
    (-0.057).
  - All five Ovary folds are done: counts r 0.645-0.673 in test peaks (bias model alone -0.014 to 0.047), profile JSD
    0.535-0.540 (bias model 0.553-0.556). At 02:49 its held-out scoring (bench_Ovary_4, job 1543275, gn-2), agreement
    scoring (1543276, gn-0) and TF-MoDISco (job 1543187, cn-37) started; its tests (1543277), cross-model test
    (1543278), scorer files (1547339) and release (1547340) follow. The GPU it freed went to the agreement scoring;
    head kidney (pbs) fold 0 (task 26, job 1543884) started when that ended, at 02:53 on gn-0. Ovary's tests (03:50):
    allelic-imbalance direction 67.1% on 82 significant fish-sites (`reports/step6_benchmark.md`).
- **Ovary's TF-MoDISco** (fold 4; job 1543187, cn-37, 02:49-04:18 on 28 November, 1 h 29 min): 43 motifs from
  22,622 seqlets, **22% in Tn5-like motifs**, against 2-4% for Gill, Liver, Brain and Testis. The second-largest
  pattern (3,809 seqlets; best match TN5_2, q 0.09) and the sixth (1,159; TN5_1, q 0.009) are Tn5-like. So the
  failed Tn5 check is not marginal: the bias-free model has learnt part of Tn5's preference as if it were a
  regulatory motif. The others, by their best known match: SP/VEZF1 (3,818), a pattern with no good match (3,320;
  CEBPE and NRF1 at q 1), CTCF (3,064), NR5A2 (1,873), NFY (784), GATA4/TAL1 (713), ETS (400), ONECUT (360) and NFI
  (274). NR5A2 and GATA4 are gonad regulators.
- **Muscle fold 4** (job 1543183, gn-1) trained from 12:31 on 27 November to 04:19 on 28 November: it stopped after
  12 epochs (best 7). Its QC, with contribution scores for TF-MoDISco, took 2 h 57 min (done 07:17).
  - Counts r 0.562 in its test peaks (Spearman 0.596; bias model alone -0.065); profile JSD 0.468 (bias model 0.484);
    Tn5 corrected (0.002). Muscle has the most test peaks of any fold (123,675).
  - **The lowest counts r of any fold so far:** the main wave's others give 0.634-0.680 and the pilot Gill folds
    0.582-0.632. It is also the only fold with Spearman above Pearson, and it stopped earliest (best at epoch 7).
    Muscle's other folds (from about 09:00) will show whether this is the tissue or the fold.
  - No sign of leakage where it would be largest: LORe peaks with their partner in training score lower (-0.015,
    -0.027 to -0.003; 28,981 peaks). AORe +0.054 (0.043 to 0.065), the highest so far, is 0.029 above peaks in no
    homeologous block (+0.026, 0.006 to 0.044), within the pilot Gill folds' 0.00-0.04.
  - At 07:17 its held-out scoring (bench_Muscle_4, job 1543288) and agreement scoring (1543289) started on gn-1, and
    TF-MoDISco (job 1543188) on cn-37. Head kidney (pbs) fold 1 (task 27, job 1543885) started at 07:17 on gn-2.
- **Muscle's TF-MoDISco** (fold 4; job 1543188, cn-37, 07:17-08:32, 1 h 15 min): 36 motifs from 20,618 seqlets,
  **30% in Tn5-like motifs**, more than Ovary's 22% (Gill, Liver, Brain and Testis 2-4%). The second-largest pattern
  (3,106 seqlets; best match TN5_2, q 0.0007) and the fourth (2,826; TN5_2 and TN5_1 at q 0.004, tied with SP3) are
  Tn5-like. **Yet fold 4 passes ChromBPNet's Tn5 footprint check** (0.002 for every motif), so the footprint check
  alone does not catch this. The others, by their best known match: SP/VEZF1/MAZ (4,076), MYOG (2,831), CTCF (1,546),
  SIX1/SIX2 (845), NRF1 (822, weak), NFI (800 and 445), MEF2 (583) and a FOX/NFY one (563). MYOG, MEF2 and SIX1 are
  the muscle regulators expected.
- **Muscle fold 3** (job 1543182, gn-2) trained from 09:41 on 27 November to 08:37 on 28 November: it stopped after 17
  epochs (best 12), and its QC took 20 min (done 08:57).
  - Counts r 0.614 in its test peaks (Spearman 0.645; bias model alone -0.120); profile JSD 0.465 (bias model 0.481);
    128,613 test peaks. Better than fold 4 (0.562), but below every Liver, Brain, Testis and Ovary fold (0.634-0.680).
  - **Tn5 narrowly not corrected: 0.003** for the first motif (the others 0.002); its plot peaks at about 0.0027 at
    the insertion (fails from 0.0025, as for Ovary fold 0).
  - No sign of leakage: LORe peaks with their partner in training score lower (-0.038, -0.059 to -0.018; 8,185 peaks);
    AORe +0.032 (0.022 to 0.041), no block -0.011 (-0.031 to 0.006).
  - At 08:57 its held-out scoring (bench_Muscle_3, job 1543286) started on gn-1, and its agreement scoring (1543287)
    was done at 09:00. Head kidney (pbs) fold 2 (task 28, job 1543889) started at 08:57 on gn-2.
- **Head kidney (pbs) fold 0** (job 1543884, gn-0) trained 02:53-09:59 on 28 November: it stopped after 23 epochs
  (best 18), and its QC took 25 min (done 10:24). Its fold 4 is the pilot's model (counts r 0.657), so folds 0-3 are
  trained here (tasks 26-29).
  - Counts r 0.681 in its test peaks (Spearman 0.647; bias model alone 0.162), the highest of any fold so far; profile
    JSD 0.530 (bias model 0.551); Tn5 corrected (0.002). A single condition, so far fewer test peaks (29,843).
  - No sign of leakage: LORe peaks with their partner in training score lower (-0.155, -0.272 to -0.055; only 462
    peaks); AORe +0.026 (0.009 to 0.044), no block +0.015 (-0.022 to 0.050).
  - Head kidney has no benchmark (no genotyped fish or caQTL for it) and no scorer files yet; its release (1547343)
    waits for folds 1-3. Head kidney (pbs) fold 3 (task 29, job 1543890) started at 10:24 on gn-0.
- **Head kidney (pbs) fold 1** (job 1543885, gn-2) trained 07:17-13:31: it stopped after 19 epochs (best 14), and its
  QC took 21 min (done 13:52). Counts r 0.664 in its test peaks (Spearman 0.625; bias model alone 0.193); profile JSD
  0.529 (bias model 0.548); Tn5 corrected (0.002); 26,858 test peaks.
  - No clear leakage: LORe peaks with their partner in training score +0.031 (-0.006 to 0.069; 1,553 peaks), AORe
    +0.041 (0.022 to 0.060), no block +0.027 (-0.021 to 0.073); all three are close, and the intervals overlap.
  - Head kidney (polyIC) fold 0 (task 30, job 1543891) started at 13:52 on gn-1.
- **Head kidney (pbs) fold 2** (job 1543889, gn-2) trained 08:57-14:57: it stopped after 19 epochs (best 14), and its
  QC took 26 min (done 15:23). Counts r 0.645 in its test peaks (Spearman 0.599; bias model alone 0.202); profile JSD
  0.530 (bias model 0.547); Tn5 corrected (0.002); 29,096 test peaks.
  - No sign of leakage: LORe peaks with their partner in training score +0.009 (-0.016 to 0.035; 5,421 peaks), AORe
    +0.029 (0.008 to 0.049), no block +0.001 (-0.038 to 0.037).
  - Head kidney (polyIC) fold 1 (task 31, job 1543892) started at 15:23 on gn-1.
- **Head kidney (pbs) fold 3** (job 1543890, gn-0) trained 10:24-16:19: it stopped after 19 epochs (best 14), and its
  QC took 25 min (done 16:44). Counts r 0.674 in its test peaks (Spearman 0.624; bias model alone 0.196); profile JSD
  0.530 (bias model 0.549); Tn5 corrected (0.002). No sign of leakage: LORe -0.049 (-0.083 to -0.015; 2,085 peaks),
  AORe +0.013 (-0.004 to 0.029), no block +0.009 (-0.024 to 0.038).
  - All five head kidney (pbs) folds are done (fold 4 the pilot's): counts r 0.645-0.681 (bias model alone
    0.162-0.202), profile JSD 0.529-0.532, Tn5 corrected in all; TF-MoDISco (the pilot's, fold 4) 1% Tn5-like. Its
    release (1547343) was built at 16:44 (`reports/step6_benchmark.md`).
- **Muscle fold 0** (job 1543179, gn-0) trained from 04:27 on 27 November to 16:23 on 28 November: it stopped after 25
  epochs (best 20), and its QC took 21 min (done 16:44).
  - Counts r 0.628 in its test peaks (Spearman 0.647; bias model alone -0.109); profile JSD 0.463 (bias model 0.485);
    130,436 test peaks.
  - **Tn5 narrowly not corrected: 0.003** for the first motif (the others 0.002); its plot peaks at about 0.00253, just
    over the 0.0025 that rounds to 0.003. So two of Muscle's three finished folds fail the footprint check narrowly
    (folds 0 and 3), and fold 4, which passes it, has 30% Tn5-like seqlets in TF-MoDISco.
  - No sign of leakage: LORe peaks with their partner in training score lower (-0.103, -0.142 to -0.063; 1,876
    peaks); AORe +0.023 (0.014 to 0.032), no block -0.020 (-0.040 to 0.001).
  - At 16:44 its held-out scoring (bench_Muscle_0, job 1543280) and agreement scoring (1543281, done in 3 min) started
    on gn-0. Head kidney (polyIC) fold 2 (task 32, job 1543893) started at 16:48 on gn-0, after the agreement scoring.
- **Muscle fold 1** (job 1543180, gn-0) trained from 05:59 on 27 November to 17:45 on 28 November: it stopped after 26
  epochs (best 21), and its QC took 18 min (done 18:04). Counts r 0.601 in its test peaks (Spearman 0.644; bias model
  alone -0.089); profile JSD 0.465 (bias model 0.481); 117,594 test peaks.
  - **Tn5 narrowly not corrected: 0.003** for three motifs (0.003, 0.003, 0.002, 0.002, 0.003). So three of Muscle's
    four finished folds fail the footprint check narrowly (folds 0, 1 and 3), and the fourth (fold 4) has 30% Tn5-like
    seqlets in TF-MoDISco.
  - No sign of leakage: LORe +0.006 (-0.018 to 0.029; 7,260 peaks); AORe +0.056 (0.044 to 0.067), about the same as
    peaks in no block (+0.046, 0.022 to 0.069).
  - At 18:04 its held-out scoring (bench_Muscle_1, job 1543282) started on gn-0; its agreement scoring (1543283) waits
    for a GPU. Head kidney (polyIC) fold 3 (task 33, job 1543894) took the freed GPU at 18:03, on gn-0.
- **Muscle fold 2** (job 1543181, gn-1) trained from 08:59 on 27 November to 19:20 on 28 November: it stopped after 25
  epochs (best 20), and its QC took 19 min (done 19:40). Counts r 0.599 in its test peaks (Spearman 0.639; bias model
  alone -0.098); profile JSD 0.465 (bias model 0.480); 123,877 test peaks.
  - **Tn5 narrowly not corrected: 0.003** for two motifs (0.002, 0.003, 0.002, 0.002, 0.003).
  - No sign of leakage: LORe peaks with their partner in training score lower (-0.038, -0.052 to -0.024; 22,092
    peaks); AORe +0.008 (-0.003 to 0.019), no block -0.014 (-0.032 to 0.005).
  - **All five Muscle folds are done:** counts r 0.562-0.628 in test peaks (bias model alone -0.120 to -0.065), the
    lowest of the tissues (the others 0.634-0.681), with Spearman above Pearson in every fold; profile JSD
    0.463-0.468 (bias model 0.480-0.485). Folds 0-3 fail the Tn5 footprint check narrowly (0.003), and fold 4 passes
    it but has 30% Tn5-like seqlets in TF-MoDISco. No sign of leakage in any fold.
  - At 19:40 its held-out scoring (bench_Muscle_2, job 1543284) started on gn-1; its agreement scoring (1543285)
    waits for a GPU. Muscle's tests (1543290), cross-model test (1543291), scorer files (1547341) and release
    (1547342) follow. The GPU of Muscle fold 1's scoring went to head kidney (polyIC) fold 4 (task 34, job 1543895) at
    19:26, on gn-0.
- **Head kidney (polyIC) fold 0** (job 1543891, gn-1) trained 13:52-21:09: it stopped after 23 epochs (best 18), and
  its QC took 26 min (done 21:35). Counts r 0.676 in its test peaks (Spearman 0.649; bias model alone 0.198); profile
  JSD 0.515 (bias model 0.543); Tn5 corrected (0.002); 30,737 test peaks. No sign of leakage: LORe -0.078 (-0.167 to
  -0.004; only 410 peaks), AORe +0.010 (-0.005 to 0.025), no block +0.011 (-0.026 to 0.047).
  - Head kidney (vibrio) fold 0 (task 35, job 1543896) had started at 21:03 on gn-1, when Muscle fold 2's agreement
    scoring ended; fold 1 (task 36, job 1543897) took this GPU at 21:35.
- **Head kidney (polyIC) fold 1** (job 1543892, gn-1) trained 15:23-22:14: it stopped after 21 epochs (best 16), and
  its QC took 21 min (done 22:36). Counts r 0.655 in its test peaks (Spearman 0.627; bias model alone 0.229); profile
  JSD 0.518 (bias model 0.541); Tn5 corrected (0.002); 27,826 test peaks. No sign of leakage: LORe +0.027 (-0.009 to
  0.062; 1,689 peaks) and AORe +0.027 (0.008 to 0.045), no higher than peaks in no block (+0.035, -0.006 to 0.074).
  Head kidney (vibrio) fold 2 (task 37, job 1543898) took its GPU at 22:36.
- **Head kidney (polyIC) fold 3** (job 1543894, gn-0) trained 18:03-23:49 on 28 November: it stopped after 18 epochs
  (best 13), and its QC took 27 min (done 00:16 on 29 November). Counts r 0.675 in its test peaks (Spearman 0.628;
  bias model alone 0.240); profile JSD 0.518 (bias model 0.540); Tn5 corrected (0.002); 31,161 test peaks. No sign of
  leakage: LORe -0.020 (-0.053 to 0.012; 2,094 peaks), AORe +0.025 (0.011 to 0.041), no block -0.001 (-0.035 to
  0.032). Head kidney (vibrio) fold 3 (task 38, job 1543899) took its GPU at 00:16.
- **Head kidney (polyIC) fold 2** (job 1543893, gn-0) trained from 16:48 on 28 November to 00:30 on 29 November: it
  stopped after 22 epochs (best 17), and its QC took 26 min (done 00:56). Counts r 0.661 in its test peaks (Spearman
  0.629; bias model alone 0.250); profile JSD 0.516 (bias model 0.539); Tn5 corrected (0.002); 30,069 test peaks. No
  sign of leakage: LORe +0.014 (-0.008 to 0.038; 5,636 peaks), AORe +0.031 (0.013 to 0.048), no block +0.016 (-0.019
  to 0.048). Head kidney (vibrio) fold 4 (task 39, job 1543900) took its GPU at 00:56.
- **Head kidney (vibrio) fold 0** (job 1543896, gn-1) trained from 21:03 on 28 November to 02:20 on 29 November: it
  stopped after 18 epochs (best 13), and its QC took 21 min (done 02:42). Counts r 0.674 in its test peaks (Spearman
  0.655; bias model alone 0.203); profile JSD 0.521 (bias model 0.555); Tn5 corrected (0.002); 26,944 test peaks. No
  sign of leakage: LORe -0.115 (-0.220 to -0.020; only 359 peaks), AORe +0.016 (0.001 to 0.033), no block +0.028
  (-0.007 to 0.058).
  - The DevMap models start: LateBlastulation fold 0 (task 40, job 1543901) took its GPU at 02:42, on gn-1.
- **Head kidney (vibrio) fold 1** (job 1543897, gn-1) trained from 21:35 on 28 November to 04:24 on 29 November: it
  stopped after 24 epochs (best 19), and its QC took 19 min (done 04:43). Counts r 0.669 in its test peaks (Spearman
  0.648; bias model alone 0.235); profile JSD 0.521 (bias model 0.552); Tn5 corrected (0.002); 24,427 test peaks. No
  sign of leakage: LORe +0.006 (-0.034 to 0.043; 1,397 peaks), AORe +0.040 (0.022 to 0.057), no block +0.035 (-0.009
  to 0.076).
  - Its GPU went to another user's job (an nf-core/rnaseq task, 12-hour limit), which had waited; our next task
    (LateBlastulation fold 1, task 41) waits for the next free GPU. The two free GPUs on gn-2 and gn-3 sit on nodes
    whose CPUs or memory are fully booked. Left as it is.
- **Head kidney (polyIC) fold 4** (job 1543895, gn-0) trained from 19:26 on 28 November to 01:59 on 29 November: it
  stopped after 20 epochs (best 15). Its QC, with contribution scores for TF-MoDISco, took 3 h 4 min (done 05:03).
  Counts r 0.667 in its test peaks (Spearman 0.621; bias model alone 0.233); profile JSD 0.520 (bias model 0.542); Tn5
  corrected (0.002); 29,697 test peaks. No sign of leakage: LORe +0.010 (-0.009 to 0.029; 7,141 peaks), AORe +0.030
  (0.011 to 0.048), no block +0.012 (-0.022 to 0.045).
  - All five head kidney (polyIC) folds are done: counts r 0.655-0.676 (bias model alone 0.198-0.250), profile JSD
    0.515-0.520, Tn5 corrected in all. Its TF-MoDISco (job 1543189, cn-37) started at 05:03; the release (1547344)
    follows.
  - Its GPU, like vibrio fold 1's, went to the other user's nf-core/rnaseq run, which has 38 short GPU tasks queued
    (2-8 min each) at a much higher priority than ours (our Nice 9000 for LateBlastulation). Our next tasks start
    when that queue has drained, probably within an hour or two. Left as it is.
- **Head kidney (vibrio) fold 2** (job 1543898, gn-1) trained from 22:36 on 28 November to 05:46 on 29 November: it
  stopped after 26 epochs (best 21), and its QC took 21 min (done 06:07). Counts r 0.653 in its test peaks (Spearman
  0.637; bias model alone 0.244); profile JSD 0.519 (bias model 0.550); Tn5 corrected (0.001); 26,450 test peaks. No
  sign of leakage: LORe -0.006 (-0.031 to 0.017; 4,723 peaks), AORe +0.014 (-0.004 to 0.032), no block +0.002 (-0.038
  to 0.037).
  - Its GPU also went to the other user's nf-core/rnaseq run (37 of its tasks still queued at 06:12), so task 41
    still waits. LateBlastulation fold 0 finished training at 06:01 (16 epochs, best 11) and is in its QC.
- **LateBlastulation fold 0** (job 1543901, gn-1), the first DevMap fold, trained from 02:42 to 06:01 on 29 November:
  it stopped after 16 epochs (best 11), at 13 min an epoch, and its QC took 15 min (done 06:17). Counts r 0.628 in its
  test peaks (Spearman 0.620; bias model alone 0.230); profile JSD 0.581 (bias model 0.619); Tn5 corrected (0.002);
  18,379 test peaks. No sign of leakage: LORe +0.029 (-0.052 to 0.096; only 301 peaks), AORe +0.016 (-0.002 to 0.034),
  no block +0.057 (0.023 to 0.087).
  - Its profile JSD is the highest of any fold so far (the others 0.46-0.56), and so is its bias model's (0.619; the
    others up to 0.565), so the embryo profiles are harder to predict for both models, not only for this one.
  - Its GPU went to the other user's nf-core/rnaseq run at 06:20, as the last three did. Those tasks have a much
    higher priority, so SLURM holds a freed GPU for the next one. Our training tasks have no time limit, so SLURM
    can't fit them in before it.
- **Head kidney (vibrio) fold 3** (job 1543899, gn-0) trained from 00:16 to 06:25 on 29 November: it stopped after
  22 epochs (best 17), and its QC took 21 min (done 06:47). Counts r 0.667 in its test peaks (Spearman 0.654; bias
  model alone 0.238); profile JSD 0.523 (bias model 0.552); Tn5 corrected (0.002); 27,443 test peaks. No sign of
  leakage: LORe -0.024 (-0.063 to 0.014; 1,813 peaks), AORe +0.023 (0.006 to 0.040), no block +0.006 (-0.029 to
  0.038).
  - Only vibrio fold 4 is left of head kidney (vibrio) (can stop from about 07:30, then 3 h of QC, TF-MoDISco and the
    release). Fold 3's GPU went to the other user's run as well (36 of its tasks still queued at 06:48), so only one
    of our training tasks runs.
- **Head kidney (vibrio) fold 4** (job 1543900, gn-0) trained from 00:56 to 08:02 on 29 November: it stopped after
  23 epochs (best 18). Its QC, with contribution scores for TF-MoDISco, took 3 h 12 min (done 11:15). Counts r 0.673
  in its test peaks (Spearman 0.646; bias model alone 0.227); profile JSD 0.522 (bias model 0.552); Tn5 corrected
  (0.002); 25,722 test peaks. No sign of leakage: LORe +0.015 (-0.007 to 0.035; 6,141 peaks), AORe +0.022 (0.003 to
  0.040), no block +0.028 (-0.007 to 0.062).
  - All five head kidney (vibrio) folds are done: counts r 0.653-0.674 (bias model alone 0.203-0.244), profile JSD
    0.519-0.523, Tn5 corrected in all. Its TF-MoDISco (job 1543194, cn-37) started at 11:15; the release (1547345)
    follows. All three head kidney models are now trained.
  - None of our training tasks runs now: all six usable GPUs (gn-0 and gn-1; gn-2 and gn-3 have a GPU free but no
    CPUs) are taken by other users' jobs, and another user's job (priority 162,326) waits ahead of ours. The other
    user's nf-core/rnaseq queue has drained. Task 41's pending reason was JobArrayTaskLimit although none of the
    array's tasks ran (SLURM evaluated it at 11:16), but it started at 11:24 on gn-0 when a GPU freed, so that label
    was stale; the remaining tasks now show Resources.
- **LateBlastulation fold 3** (job 1543904, gn-1) trained from 11:38 to 14:31 on 29 November: it stopped after 14
  epochs (best 9), at 12 min an epoch, and its QC took 14 min (done 14:46). Counts r 0.638 in its test peaks
  (Spearman 0.633; bias model alone 0.244); profile JSD 0.580 (bias model 0.613); Tn5 corrected (0.002); 18,515 test
  peaks. No sign of leakage: LORe -0.012 (-0.046 to 0.020; 1,537 peaks), AORe +0.008 (-0.012 to 0.027), no block
  -0.002 (-0.047 to 0.040).
  - Its GPU went to another user's job (higher priority) at 14:46; LateBlastulation fold 4 (task 44) is next.
- **LateBlastulation fold 2** (job 1543903, gn-1) trained from 11:32 to 15:03 on 29 November: it stopped after 18
  epochs (best 13), and its QC took 16 min (done 15:19). Counts r 0.615 in its test peaks (Spearman 0.606; bias model
  alone 0.244); profile JSD 0.581 (bias model 0.613); Tn5 corrected (0.001); 18,563 test peaks. No sign of leakage:
  LORe +0.000 (-0.027 to 0.026; 3,688 peaks), AORe +0.003 (-0.018 to 0.022), no block +0.025 (-0.014 to 0.062).
  - MidGastrulation fold 0 (task 45, job 1543906) took its GPU at 15:19, on gn-1.
- **LateBlastulation fold 1** (job 1543902, gn-0) trained from 11:24 to 15:27 on 29 November: it stopped after 20
  epochs (best 15), and its QC took 14 min (done 15:41). Counts r 0.635 in its test peaks (Spearman 0.627; bias model
  alone 0.251); profile JSD 0.581 (bias model 0.614); Tn5 corrected (0.002); 16,994 test peaks. No sign of leakage:
  LORe -0.015 (-0.063 to 0.030; 988 peaks), AORe +0.006 (-0.015 to 0.026), no block +0.045 (-0.003 to 0.087).
  - LateBlastulation folds 0-3 are done: counts r 0.615-0.638 (bias model alone 0.230-0.251), profile JSD 0.580-0.581,
    Tn5 corrected in all; fold 4 trains. MidGastrulation fold 1 (task 46, job 1543907) took fold 1's GPU at 15:42, on
    gn-0.
- - **MidGastrulation fold 0** (job 1543906, gn-1) trained from 15:19 to 19:16 on 29 November: it stopped after 21
  epochs (best 16), at 11 min an epoch, and its QC took 16 min (done 19:33). Counts r 0.636 in its test peaks (Spearman
  0.610; bias model alone 0.206); profile JSD 0.550 (bias model 0.604); Tn5 corrected (0.002); 17,909 test peaks. No
  sign of leakage: LORe +0.008 (-0.080 to 0.083; only 289 peaks), AORe +0.026 (0.007 to 0.046), no block +0.056 (0.021
  to 0.087).
  - Its counts r is as LateBlastulation's (0.615-0.638), and its profile JSD lower (0.550 against 0.580-0.581), as is
    its bias model's (0.604 against 0.613-0.619). EarlySomitogenesis fold 1 (task 50, job 1543911) took its GPU at
    19:33, on gn-1. LateBlastulation fold 4 finished training at 19:07 (19 epochs, best 14) and is in its QC with
    contribution scores, done about 22:10.
- - **MidGastrulation fold 1** (job 1543907, gn-0) trained from 15:42 to 19:58 on 29 November: it stopped after 22
  epochs (best 17), at 12 min an epoch, and its QC took 15 min (done 20:13). Counts r 0.637 in its test peaks (Spearman
  0.607; bias model alone 0.206); profile JSD 0.551 (bias model 0.599); Tn5 corrected (0.002); 16,250 test peaks. No
  sign of leakage: LORe +0.005 (-0.045 to 0.047; 893 peaks), AORe +0.024 (0.004 to 0.043), no block +0.061 (0.016 to
  0.102).
  - EarlySomitogenesis fold 2 (task 51, job 1543912) took its GPU at 20:13, on gn-0. MidGastrulation fold 2 finished
    training at 20:04 (20 epochs, best 15) and is in its QC.
- - **MidGastrulation fold 2** (job 1543908, gn-1) trained from 16:20 to 20:04 on 29 November: it stopped after 20
  epochs (best 15), at 11 min an epoch, and its QC took 15 min (done 20:20). Counts r 0.629 in its test peaks (Spearman
  0.606; bias model alone 0.196); profile JSD 0.554 (bias model 0.598); Tn5 corrected (0.001); 17,711 test peaks. No
  sign of leakage: LORe +0.013 (-0.013 to 0.037; 3,517 peaks), AORe -0.002 (-0.023 to 0.019), no block +0.030 (-0.011 to
  0.066).
  - EarlySomitogenesis fold 3 (task 52, job 1543913) took its GPU at 20:20, on gn-1. Only MidGastrulation fold 3 is left
    of MidGastrulation (its fold 4 is the pilot's); its release (1547347) follows it.
- **MidGastrulation fold 3** (job 1543909, gn-0) trained from 16:41 to 20:43 on 29 November: it stopped after 21 epochs
  (best 16), at 12 min an epoch, and its QC took 15 min (done 20:59). Counts r 0.652 in its test peaks (Spearman 0.625;
  bias model alone 0.217); profile JSD 0.549 (bias model 0.598); Tn5 corrected (0.001); 17,628 test peaks. No sign of
  leakage: LORe +0.004 (-0.029 to 0.036; 1,471 peaks), AORe +0.013 (-0.005 to 0.033), no block +0.019 (-0.021 to 0.056).
  - All five MidGastrulation folds are done (fold 4 is the pilot's, trained 2026-11-23): counts r 0.629-0.653 (bias
    model alone 0.196-0.244), profile JSD 0.549-0.559, Tn5 corrected in all. The pilot's fold 4 has a weak hint of the
    LORe leakage pattern, as Brain folds 2 and 4 had: LORe +0.035 (0.011 to 0.057), AORe +0.004, no block +0.011. Its
    release (job 1547347) was built at once (step 6 report).
  - Its GPU went to the significance pilot (job 1559124, step 11 report) at 20:59, as planned: five training tasks run
    until the pilot ends.
- **LateBlastulation fold 4** (job 1543905, gn-0) trained from 15:03 to 19:07 on 29 November: it stopped after 19 epochs
  (best 14), at 13 min an epoch. Its QC, with contribution scores for TF-MoDISco, took 3 h 6 min (done 22:13). Counts r
  0.641 in its test peaks (Spearman 0.619; bias model alone 0.290); profile JSD 0.586 (bias model 0.616); Tn5 corrected
  (0.002); 18,843 test peaks. No clear leakage: LORe +0.027 (0.005 to 0.048; 4,942 peaks) is above zero but about level
  with no block (+0.022 (-0.017 to 0.057)); AORe +0.011 (-0.012 to 0.034).
  - All five LateBlastulation folds are done: counts r 0.615-0.641 (bias model alone 0.230-0.290), profile JSD
    0.580-0.586, Tn5 corrected in all. Its TF-MoDISco (job 1543195, cn-37) started at 22:13; the release (1547346)
    follows.
  - Its GPU went to the first null run (job 1559129_1, Gill fold 0; step 11 report) at 22:13, as G chose ("Two GPUs now,
    Gill first").
- **EarlySomitogenesis fold 0** (job 1543910, gn-1) trained from 16:51 to 22:59 on 29 November: it stopped after 22
  epochs (best 17), at 17 min an epoch, and its QC took 20 min (done 23:20). Counts r 0.638 in its test peaks (Spearman
  0.595; bias model alone 0.146); profile JSD 0.600 (bias model 0.640); Tn5 corrected (0.002); 25,433 test peaks. No
  sign of leakage: LORe +0.032 (-0.036 to 0.095; 465 peaks), AORe +0.038 (0.022 to 0.057), no block +0.028 (-0.008 to
  0.067).
  - Its profile JSD, 0.600, is the highest of any fold so far (LateBlastulation 0.580-0.586, MidGastrulation
    0.549-0.559), and so is its bias model's (0.640): the somitogenesis profiles are the hardest to predict for both.
  - Its GPU went to the second null task (1559129_2, Gill fold 1) at 23:20. Four training tasks now run, the new limit,
    so the next GPU freed goes to MidSomitogenesis fold 0 (task 54).
- **EarlySomitogenesis fold 1** (job 1543911, gn-1) trained from 19:33 on 29 November to 00:45 on 30 November: it
  stopped after 19 epochs (best 14), at 16 min an epoch, and its QC took 18 min (done 01:04). Counts r 0.613 in its test
  peaks (Spearman 0.566; bias model alone 0.154); profile JSD 0.603 (bias model 0.637); Tn5 corrected (0.002); 23,117
  test peaks. No sign of leakage: LORe -0.019 (-0.061 to 0.020; 1,387 peaks), AORe +0.018 (-0.001 to 0.036), no block
  +0.058 (0.019 to 0.097).
  - Its profile JSD, 0.603, is a little above fold 0's 0.600, so the somitogenesis profiles stay the hardest to predict;
    its counts r is the lowest of the DevMap folds so far (0.613; LateBlastulation and MidGastrulation 0.615-0.652).
  - Its GPU went to MidSomitogenesis fold 0 (task 54, job 1543915) at 01:04.
- **EarlySomitogenesis fold 2** (job 1543912, gn-0) trained from 20:13 on 29 November to 01:55 on 30 November: it
  stopped after 21 epochs (best 16), at 16 min an epoch, and its QC took 19 min (done 02:14). Counts r 0.623 in its test
  peaks (Spearman 0.579; bias model alone 0.147); profile JSD 0.601 (bias model 0.634); Tn5 corrected (0.002); 24,708
  test peaks. No sign of leakage: LORe -0.007 (-0.031 to 0.017; 4,641 peaks), AORe -0.024 (-0.043 to -0.005), no block
  +0.021 (-0.010 to 0.051).
  - Its GPU went to MidSomitogenesis fold 1 (task 55, job 1543916) at 02:14.
- **EarlySomitogenesis fold 3** (job 1543913, gn-1) trained from 20:20 on 29 November to 02:10 on 30 November: it
  stopped after 22 epochs (best 17), at 16 min an epoch, and its QC took 19 min (done 02:30). Counts r 0.633 in its test
  peaks (Spearman 0.586; bias model alone 0.160); profile JSD 0.600 (bias model 0.635); Tn5 corrected (0.002); 24,898
  test peaks. No sign of leakage: LORe -0.006 (-0.041 to 0.029; 2,041 peaks), AORe +0.018 (0.001 to 0.034), no block
  +0.016 (-0.019 to 0.049).
  - EarlySomitogenesis folds 0-3 are done (counts r 0.613-0.638, bias model alone 0.146-0.160; profile JSD 0.600-0.603;
    Tn5 corrected in all); fold 4, the one with contribution scores for TF-MoDISco, is still training.
  - Its GPU went to MidSomitogenesis fold 2 (task 56, job 1543917) at 02:30.
- **MidSomitogenesis fold 0** (job 1543915, gn-1) trained from 01:04 to 06:56 on 30 November: it stopped after 22 epochs
  (best 17), at 16 min an epoch, and its QC took 19 min (done 07:16). Counts r 0.624 in its test peaks (Spearman 0.578;
  bias model alone 0.136); profile JSD 0.592 (bias model 0.643); Tn5 corrected (0.002); 25,213 test peaks. No sign of
  leakage: LORe +0.006 (-0.076 to 0.076; 415 peaks), AORe +0.029 (0.011 to 0.046), no block +0.029 (-0.005 to 0.063).
  - Its GPU went to MidSomitogenesis fold 3 (task 57, job 1543918) at 07:16.
- **MidSomitogenesis fold 1** (job 1543916, gn-0) trained from 02:14 to 07:13 on 30 November: it stopped after 18 epochs
  (best 13), at 17 min an epoch, and its QC took 17 min (done 07:31). Counts r 0.593 in its test peaks (Spearman 0.551;
  bias model alone 0.137); profile JSD 0.597 (bias model 0.640); Tn5 corrected (0.001); 23,015 test peaks. No sign of
  leakage: LORe -0.007 (-0.050 to 0.035; 1,419 peaks), AORe +0.014 (-0.005 to 0.033), no block +0.055 (0.010 to 0.096).
  - Its counts r, 0.593, is the lowest of any DevMap fold so far, below EarlySomitogenesis fold 1's 0.613 on the same
    test chromosomes (5, 7, 9, 12, 23), and among the lowest of any model (Muscle 0.562-0.628): one for the card's
    warnings.
  - Its GPU went to MidSomitogenesis fold 4 (task 58, job 1543919) at 07:31.
- **EarlySomitogenesis fold 4** (job 1543914, gn-0) trained from 21:48 on 29 November to 04:43 on 30 November: it
  stopped after 26 epochs (best 21), at 16 min an epoch. Its QC, with contribution scores for TF-MoDISco, took 3 h 1 min
  (done 07:45). Counts r 0.636 in its test peaks (Spearman 0.594; bias model alone 0.180); profile JSD 0.606 (bias model
  0.637); Tn5 corrected (0.002); 26,331 test peaks. No sign of leakage: LORe +0.016 (-0.005 to 0.035; 6,640 peaks),
  below no block (+0.033 (-0.000 to 0.068)); AORe +0.018 (-0.001 to 0.036).
  - All five EarlySomitogenesis folds are done: counts r 0.613-0.638 (bias model alone 0.146-0.180), profile JSD
    0.600-0.606, Tn5 corrected in all. Its TF-MoDISco (job 1543196, cn-37) started at 07:45; the release (1547348)
    follows.
  - Its GPU went to LateSomitogenesis fold 0 (task 59, job 1543920) at 07:45: the last DevMap model has started.
- **MidSomitogenesis fold 2** (job 1543917, gn-1) trained from 02:30 to 07:33 on 30 November: it stopped after 19 epochs
  (best 14), at 16 min an epoch, and its QC took 19 min (done 07:53). Counts r 0.588 in its test peaks (Spearman 0.538;
  bias model alone 0.134); profile JSD 0.596 (bias model 0.638); Tn5 corrected (0.002); 24,814 test peaks. No sign of
  leakage: LORe -0.002 (-0.024 to 0.023; 4,682 peaks), AORe -0.012 (-0.030 to 0.009), no block +0.036 (0.000 to 0.070).
  - Its counts r, 0.588, is lower still than fold 1's 0.593: MidSomitogenesis's three finished folds (0.588-0.624) are
    weaker than EarlySomitogenesis's (0.613-0.638), though their profile JSD is a little better (0.592-0.597 against
    0.600-0.606). One for the card's warnings.
  - Its GPU went to LateSomitogenesis fold 1 (task 60, job 1543921) at 07:53.
- **MidSomitogenesis fold 3** (job 1543918, gn-1) trained from 07:16 to 12:48 on 30 November: it stopped after 21 epochs
  (best 16), at 16 min an epoch, and its QC took 20 min (done 13:08). Counts r 0.634 in its test peaks (Spearman 0.585;
  bias model alone 0.146); profile JSD 0.593 (bias model 0.638); Tn5 corrected (0.002); 24,901 test peaks. No sign of
  leakage: LORe -0.020 (-0.055 to 0.016; 1,980 peaks), AORe +0.014 (-0.003 to 0.030), no block +0.008 (-0.026 to 0.042).
  - Its counts r, 0.634, is the best of MidSomitogenesis's four finished folds (0.588-0.634), close to
    EarlySomitogenesis fold 3's 0.633 on the same test chromosomes: the low r is in folds 1 and 2, not the whole model.
  - Its GPU went to LateSomitogenesis fold 2 (task 61, job 1543922) at 13:08.
- **LateSomitogenesis fold 0** (job 1543920, gn-0) trained from 07:45 to 14:18 on 30 November: it stopped after 24
  epochs (best 19), at 16 min an epoch, and its QC took 20 min (done 14:39). Counts r 0.634 in its test peaks (Spearman
  0.591; bias model alone 0.148); profile JSD 0.568 (bias model 0.638), lower (better) than any Early- or
  MidSomitogenesis fold (0.592-0.606); Tn5 corrected (0.002); 25,830 test peaks. No sign of leakage: LORe +0.003 (-0.078 to 0.071; 348
  peaks), AORe +0.021 (0.004 to 0.039), no block +0.026 (-0.006 to 0.058).
  - Its counts r, 0.634, is level with MidSomitogenesis fold 0's 0.624 and EarlySomitogenesis fold 0's 0.638 on the same
    test chromosomes.
  - Its GPU went to LateSomitogenesis fold 3 (task 62, job 1543923) at 14:39.
- **LateSomitogenesis fold 1** (job 1543921, gn-1) trained from 07:53 to 15:45 on 30 November: it stopped after 29
  epochs (best 24), the most of any DevMap fold, at 16 min an epoch, and its QC took 18 min (done 16:03). Counts r 0.613
  in its test peaks (Spearman 0.565; bias model alone 0.152); profile JSD 0.574 (bias model 0.634); Tn5 corrected
  (0.002); 23,418 test peaks. No sign of leakage: LORe -0.004 (-0.041 to 0.033; 1,558 peaks), AORe +0.019 (0.001 to
  0.037), no block +0.043 (-0.000 to 0.082).
  - On the same test chromosomes (5, 7, 9, 12, 23) EarlySomitogenesis fold 1 has 0.613 and MidSomitogenesis fold 1
    0.593: fold 1's chromosomes are harder for all three somitogenesis models.
  - Its GPU went to another user's job (1559674) at 16:04, so LateSomitogenesis fold 4 (task 63) waits for the next
    free GPU.
- **MidSomitogenesis fold 4** (job 1543919, gn-0) trained from 07:31 to 13:16 on 30 November: it stopped after 22 epochs
  (best 17), at 16 min an epoch. Its QC, with contribution scores for TF-MoDISco, took 2 h 59 min (done 16:17). Counts
  r 0.600 in its test peaks (Spearman 0.554; bias model alone 0.169); profile JSD 0.599 (bias model 0.639); Tn5
  corrected (0.001); 26,047 test peaks. No sign of leakage: LORe +0.016 (-0.005 to 0.037; 6,633 peaks), below no block
  (+0.039 (0.001 to 0.072)); AORe +0.018 (-0.003 to 0.040).
  - All five MidSomitogenesis folds are done: counts r 0.588-0.634 (bias model alone 0.134-0.169), profile JSD
    0.592-0.599, Tn5 corrected in all, no leakage. Three folds (1, 2 and 4: 0.588-0.600) are below EarlySomitogenesis
    on the same chromosomes (0.613-0.636); one for the card's warnings. Its TF-MoDISco (job 1543197, cn-34) started at
    16:19; the release (1547349) follows.
  - Its GPU went to LateSomitogenesis fold 4 (task 63, job 1543178), the last training task, at 16:17.
- **LateSomitogenesis fold 2** (job 1543922, gn-1) trained from 13:08 to 17:59 on 30 November: it stopped after 18
  epochs (best 13), at 16 min an epoch, and its QC took 19 min (done 18:18). Counts r 0.620 in its test peaks
  (Spearman 0.573; bias model alone 0.138); profile JSD 0.574 (bias model 0.631); Tn5 corrected (0.002); 25,032 test
  peaks. No sign of leakage: LORe -0.002 (-0.027 to 0.021; 4,796 peaks), AORe +0.004 (-0.014 to 0.023), no block
  +0.037 (0.001 to 0.069).
  - On the same test chromosomes EarlySomitogenesis fold 2 has 0.623 and MidSomitogenesis fold 2 0.588.
  - Its GPU went to the null array: its limit went up to 4 at 18:19, and Liver fold 4's null (1559129_10) started on
    it at 18:20 (step 11 report).
- **LateSomitogenesis fold 3** (job 1543923, gn-0) trained from 14:39 to 20:56 on 30 November: it stopped after 23
  epochs (best 18), at 16 min an epoch, and its QC took 19 min (done 21:16). Counts r 0.608 in its test peaks
  (Spearman 0.562; bias model alone 0.156); profile JSD 0.571 (bias model 0.632); Tn5 corrected (0.002); 25,375 test
  peaks. No sign of leakage: LORe +0.002 (-0.031 to 0.038; 1,956 peaks), AORe +0.018 (0.001 to 0.035), no block
  +0.005 (-0.040 to 0.042) (from `qc/leakage.tsv`'s four decimals; the card's, from full precision, may differ in the
  last digit).
  - On the same test chromosomes EarlySomitogenesis fold 3 has 0.633 and MidSomitogenesis fold 3 0.634: LateSomitogenesis
    is the lower one here, as MidSomitogenesis was on folds 1, 2 and 4.
  - Its GPU went to the null array: its limit went up to 5 at 21:17, and Brain fold 0's null (1559129_11, job
    1561629) started on it at 21:18 (step 11 report).
- **LateSomitogenesis fold 4** (task 63, job 1543178, gn-0), the last training task, trained from 16:17 to 22:11 on
  30 November: it stopped after 22 epochs (best 17), at 16 min an epoch. Its QC, with contribution scores for
  TF-MoDISco, took 2 h 59 min (done 01:10 on 1 December). Counts r 0.627 in its test peaks (Spearman 0.575; bias model
  alone 0.170); profile JSD 0.574 (bias model 0.633); Tn5 corrected (0.002); 25,920 test peaks. No sign of leakage:
  LORe +0.015 (-0.004 to 0.035; 6,697 peaks), AORe -0.003 (-0.022 to 0.017), no block +0.006 (-0.028 to 0.040) (from
  `qc/leakage.tsv`'s four decimals, as fold 3's).
  - On the same test chromosomes EarlySomitogenesis fold 4 has 0.636 and MidSomitogenesis fold 4 0.600.
  - All five LateSomitogenesis folds are done: counts r 0.608-0.634 (bias model alone 0.138-0.170), profile JSD
    0.568-0.574 (the best of the three somitogenesis models: Early 0.600-0.606, Mid 0.592-0.599), Tn5 corrected in all,
    no leakage. Fold 3 (0.608) is below Early- and MidSomitogenesis on its chromosomes (0.633-0.634); one for the
    card's warnings. Its TF-MoDISco (job 1543198, cn-37) started at 01:10; the release (1547350) follows.
  - **Training is over:** all 63 tasks of the main wave (job 1543178) are done, 14 models × 5 folds with the pilot's.
  - Its GPU went to the null array: its limit went up to 6 at 01:15, and Testis fold 0's null (1559129_16, job
    1561760) started on it at once (step 11 report).
- **Estimate of the rest (14:15 on 29 November, for G).** Left: LateBlastulation folds 1-3 (running) and 4,
  MidGastrulation folds 0-3 (its fold 4 is the pilot's), and Early-, Mid- and LateSomitogenesis folds 0-4: 20 tasks
  still to start.
  - Minutes an epoch scale with the number of peaks: about 12 for LateBlastulation (91,294 peaks) now, so about 12 for
    MidGastrulation (87,681) and 17 for the three somitogenesis models (about 124,000-126,000 each). With 16-25
    epochs, 20 min of QC, and 3 h more for each fold 4's contribution scores: 100-146 GPU-hours for the 20 tasks.
  - The GPUs: only gn-0 and gn-1's six are usable (a long job of another user on each of gn-2 and gn-3 holds all their
    CPUs), and other users' jobs, at higher priority, have held about half of those today.
  - So training ends about Tuesday 1 December, 01:30-11:00, with 3-4 GPUs and 20 epochs (Monday evening to Tuesday
    evening over 16-25 epochs); about 15:00 on Monday with all six. The last models' TF-MoDISco and releases add
    about 3 h after that.
- **G's decision (2026-11-27, 08:58): "We'll just give warnings for how well the models work in the end, how much
  they can be trusted."** So Ovary's Tn5 result is not a reason to retrain: it goes into the warnings on Ovary's card,
  written when all the models are done. Ovary's other folds' Tn5 checks and its TF-MoDISco (fold 4) are still
  recorded as they come, for that warning.
- **Running, as of 08:20 on 1 December.** No training: all 63 tasks are done. LateSomitogenesis's TF-MoDISco
  (1543198, cn-37) ran 01:10-02:24 and its release (1547350) was built 02:24 (step 6 report). The null array (step 11
  report) has all six GPUs: 1559129_20 to _25 (Testis fold 4, Ovary folds 0-4), its last six tasks.

  - Muscle trains slowest so far, 80-87 min an epoch, and head kidney (pbs) fastest, 19; Ovary 56-63 (Testis 34-41, Brain
    35-40, Liver 50-54).
  - The QC takes 25-45 min (Liver folds 3 and 2: 28 and 26 min; Brain folds 0 and 3: 45 min each). Fold 4's takes
    about 3 hours, since it also computes contribution scores (Liver, Brain and Testis fold 4: 3 h 9 min, 3 h 23 min
    and 3 h 10 min).
- **Sharing the GPUs (18:10; corrected 20:35).** Another user's job had waited since 15:13, while our 6 training tasks
  were spread over all four GPU nodes.
  - gn-2 held only Brain fold 1, so at 18:10 all 101 of our queued GPU jobs (training tasks 9-63 and the scoring
    jobs) were set to exclude it (`scontrol update jobid=<id> ExcNodeList=gn-2`). Nothing was cancelled, and the
    start order is unchanged.
  - My misreading: the job needs two whole nodes (3 GPUs, 16 CPUs and 128 GB on each, so 6 of the 12 GPUs), not one.
    gn-2 has been empty since 20:27, but the job also needs gn-0 or gn-1 empty (gn-3 runs a third user's 5-day job).
  - Our running jobs have no time limit, so SLURM cannot plan a start for it. It starts only if two nodes happen to
    be empty at once, and our queue keeps refilling them.
  - Holding gn-2 costs us little: the other nodes have 8 GPUs we can use, enough for 6 training tasks and 2 scoring
    jobs; anything more waits for a slot. It stays held until G decides between two options:
    - making room: requeue Brain fold 3 (25 min in) so that gn-1 empties when Liver fold 4 ends (about 00:40 at the
      earliest). Our jobs then share gn-0 and gn-3 (5 GPUs) while that job runs;
    - releasing gn-2 to our queue (`ExcNodeList=` with nothing after it).
  - **G (about 21:15): "Make room".** Done at 21:17:
    - All 92 queued GPU jobs (training tasks 12-63 and 40 scoring jobs) exclude gn-1 and gn-2.
    - Brain fold 3 (task 9, job 1543882) was requeued: `scontrol requeuehold`, then `ExcNodeList=gn-1,gn-2`, then
      `scontrol release`. It had run 68 min by then (not the 25 min of my estimate), about 1.5 epochs, which are
      lost: it restarts from scratch on gn-0 or gn-3. The requeue also reset its queue age, so it now starts after
      Testis folds 2-4 (their queue age outweighs their larger Nice, 3000 against its 2000) but before Ovary. The
      order is left as it is (G: don't tune it).
    - gn-1 now runs only Liver fold 4. That fold improved again at epoch 20, so it can stop from 00:56 and, after
      its 3-hour QC, ends about 04:00 at the earliest. Then the waiting job can start on gn-1 and gn-2. A third
      user's two 1-GPU jobs (4-hour limit) on gn-2 end by 01:15; jobs with time limits do not hold it up.
    - Until that job ends, our jobs share gn-0 and gn-3: 5 GPUs, for training and scoring.
    - Once it has started (or is gone), lift both exclusions: `scontrol update jobid=<id> ExcNodeList=` for each
      queued GPU job, the array as `1543178_[<first>-63]`.
  - **Outcome (26 November):** the job started at 04:04:43 on gn-1 and gn-2, as soon as Liver fold 4 ended, and
    failed at 04:06:45 (its own error). No other job waited for these GPUs, so at 04:10 both exclusions were lifted
    from all 87 queued GPU jobs. Liver fold 4's scoring jobs and Testis fold 3 started at once on gn-1.
  - **14:10, another waiting job, no room made:** a third user's job asks for 1 GPU and all 32 CPUs of a node, so it
    needs a node with nothing else on it (all four run other users' jobs or ours). SLURM ranks it far below our
    queued tasks (priority 3,733 against about 51,000), and a node emptied for it would leave its other 2 GPUs idle.
