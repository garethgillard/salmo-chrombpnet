# Step 14: contribution-score tracks

G (2026-12-08): **"Run the cross-species pilot, but only select conditions. Start with bodymap liver and brain for
testing. Do in parallel the contribution-score tracks. Then if there's room on the cluster do the LD-expanded gill
eQTL test too. These 3 tasks are the priority before other work."**

The genome-wide track of hand-back item 7 (AGENTS.md): for each of the 14 models, how much each base of its training
peaks contributes to the predicted accessibility, as one bigWig per model for salmobase's trackhub and salmo-snp's
locus browser. A track shows which reference bases matter; it does not show what another allele would do (an allele
that creates a motif doesn't show).

## What is computed

- **Peaks:** each model's training peaks (`<results>/peaks/<model>.narrowPeak`), every one scored by the bias-free
  model (`chrombpnet_nobias.h5`, Tn5 bias removed) of the fold that held its chromosome out, so no value comes from a
  model that was trained on that chromosome.
- **Scores:** ChromBPNet's own interpret (`chrombpnet.evaluation.interpret.interpret`, the first half of
  `chrombpnet contribs_bw`) with its defaults: DeepSHAP on the counts head against 20 dinucleotide shuffles of each
  2,114-bp window centred on the summit. The track value of a base is its contribution times the one-hot reference,
  summed over the four bases, as ChromBPNet's `importance_hdf5_to_bigwig` does.
- **Writing:** all of a model's windows together, with ChromBPNet's rule for overlaps (in sorted order, a window ends
  half-way between its summit and the next overlapping window's summit), as fixed-step entries
  (`scripts/contrib_merge.py`). Unlike ChromBPNet's writer, the end never moves backwards when three or more windows
  overlap closely, which would write a position twice. Bases outside the peaks have no value. Chromosomes are named
  1-29, as in Ensembl and the AQUA-FAANG trackhub.

## Tasks (`scripts/19_contrib_tasks.sh`)

`<results>/tracks/v1/tasks.tsv`: each model's peaks on each fold's test chromosomes, in chunks of up to 10,000
(`tracks.chunk`), one task per chunk: 351 tasks, 3,187,495 peaks.

| Model | Tasks | Task numbers | Peaks |
|---|---|---|---|
| Gill | 25 | 1-25 | 212,433 |
| Liver | 42 | 26-67 | 392,222 |
| Brain | 30 | 68-97 | 275,643 |
| Testis | 29 | 98-126 | 263,642 |
| Ovary | 47 | 127-173 | 441,527 |
| Muscle | 65 | 174-238 | 624,196 |
| HeadKidney_invivo_pbs | 15 | 239-253 | 144,326 |
| HeadKidney_invivo_polyIC | 18 | 254-271 | 149,491 |
| HeadKidney_invivo_vibrio | 15 | 272-286 | 130,987 |
| LateBlastulation | 10 | 287-296 | 91,294 |
| MidGastrulation | 10 | 297-306 | 87,681 |
| EarlySomitogenesis | 15 | 307-321 | 124,487 |
| MidSomitogenesis | 15 | 322-336 | 123,990 |
| LateSomitogenesis | 15 | 337-351 | 125,576 |
| All | 351 | | 3,187,495 |

## Jobs

| Job | What | Ran |
|---|---|---|
| 1582031 | `19_contrib_array.sbatch`, tasks 1-6 (timing), one GPU each | 11:16-12:11, 20 min 44 s to 54 min 20 s a task |
| 1582044 | the same, tasks 7-351, five at a time (four while the cross-species pilot had GPU jobs, back to five at 13:38, six from 16:11), 1 h 30 min limit a task | from 12:10; Gill's last task ended 15:41, Liver's 21:41, Brain's 01:28 (9 December), Testis's 05:38, Ovary's 12:06, Muscle's 21:37, HeadKidney_invivo_pbs's 23:42, HeadKidney_invivo_polyIC's 02:32 (10 December), HeadKidney_invivo_vibrio's 06:28, LateBlastulation's 09:22, MidGastrulation's 11:54, EarlySomitogenesis's 15:31, MidSomitogenesis's 19:12, LateSomitogenesis's 22:47; all 351 tasks COMPLETED |
| 1582724 | `20_contrib_merge.sbatch Gill` with CHECK=1, 2 CPUs, cn-37 | 15:42:17-15:47:29 (5 min 13 s), peak memory 5.8 GiB |
| 1583497 | `20_contrib_merge.sbatch Liver`, 2 CPUs. Submitted 21:42 with the script's `--mem=96G` and no time limit, it waited: every orion node's memory was nearly all booked (at most 23,324 MB free). At 21:50 it was given `--time=0:30:00` and `--mem=20G` and allowed the overflow partition (open to all accounts); cn-36. The script now asks for 16G and both partitions | 21:52:09-21:59:33 (7 min 25 s), peak memory 10.2 GiB |
| 1583809 | `20_contrib_merge.sbatch Brain`, 2 CPUs, 16G, `--time=0:30:00`; started at once in overflow, cn-36 | 01:28:47-01:34:15 on 9 December (5 min 29 s), peak memory 7.6 GiB |
| 1583882 | `20_contrib_merge.sbatch Testis`, the same settings; started at once in orion, cn-37 | 05:39:29-05:45:50 (6 min 22 s), peak memory 7.2 GiB |
| 1584257 | `20_contrib_merge.sbatch Ovary` with `--mem=24G` and `--time=0:45:00`; started at once in orion, cn-37 | 12:08:37-12:16:55 (8 min 19 s), peak memory 11.5 GiB |
| 1586876 | `20_contrib_merge.sbatch Muscle` with `--mem=32G` and `--time=0:45:00`; started at once in orion, cn-37 | 21:38:17-21:49:47 (11 min 30 s), peak memory 15.2 GiB |
| 1587432 | `20_contrib_merge.sbatch HeadKidney_invivo_pbs`, 16G, `--time=0:30:00`; started at once in orion, cn-37 | 23:44:28-23:47:29 (3 min 1 s), peak memory 2.1 GiB (sampled every 30 s, so a job this short may have peaked higher) |
| 1588153 | `20_contrib_merge.sbatch HeadKidney_invivo_polyIC`, the same settings; started at once in orion, cn-37 | 02:33:06-02:36:15 on 10 December (3 min 9 s), peak memory 4.3 GiB |
| 1589144 | `20_contrib_merge.sbatch HeadKidney_invivo_vibrio`, the same settings; started at once in orion, cn-37 | 06:29:45-06:32:30 (2 min 45 s), peak memory 3.8 GiB |
| 1589809 | `20_contrib_merge.sbatch LateBlastulation`, the same settings; started at once in orion, cn-37 | 09:24:06-09:26:01 (1 min 55 s), peak memory 1.4 GiB (sampled every 30 s) |
| 1589870 | `20_contrib_merge.sbatch MidGastrulation`, the same settings; started at once in orion, cn-37 | 11:54:47-11:56:43 (1 min 56 s), peak memory 1.4 GiB (sampled every 30 s) |
| 1590137, 1590138 | `20_contrib_merge.sbatch EarlySomitogenesis`: failed at once, on cn-37 and then on cn-31 (`--exclude=cn-37`). The container could not start: `/mnt/archiveprojects`, which Orion's `apptainer.conf` binds into every container, gave "stale file handle", on the login node too. `in_image` (`scripts/lib.sh`) now skips that mount (`--no-mount /mnt/archiveprojects`); nothing here reads it | 15:34:16-15:34:17 and 15:35:00-15:35:03 |
| 1590139 | the same merge with the fix; orion, cn-37 | 15:37:33-15:40:12 (2 min 39 s), peak memory 3.6 GiB |
| 1590231 | `20_contrib_merge.sbatch MidSomitogenesis`, 16G, `--time=0:30:00`; started at once in orion, cn-37 | 19:15:09-19:18:18 (3 min 9 s), peak memory 3.6 GiB |
| 1590244 | `20_contrib_merge.sbatch LateSomitogenesis`, the same settings; started at once in orion, cn-37 | 22:47:40-22:50:20 (2 min 40 s), peak memory 3.6 GiB |

- **Speed:** a task of 10,000 peaks took 52 min 28 s to 54 min 20 s (RTX 8000s on gn-1 and gn-2). Gill's 25 tasks
  took 18.9 GPU-hours for 212,433 peaks, 0.32 s a peak; Liver's 42 took 34.9 for 392,222 (0.320 s a peak, half on
  each node); Brain's 30 took 24.5 for 275,643 (0.320 s a peak); Testis's 29 took 23.5 for 263,642 (0.321 s a
  peak); Ovary's 47 took 39.3 for 441,527 (0.321 s a peak); Muscle's 65 took 56.1 for 624,196 (0.324 s a peak,
  34 tasks on gn-1 and 31 on gn-2); HeadKidney_invivo_pbs's 15 took 12.8 for 144,326 (0.320 s a peak);
  HeadKidney_invivo_polyIC's 18 took 13.4 for 149,491 (0.322 s a peak); HeadKidney_invivo_vibrio's 15 took 11.7
  for 130,987 (0.323 s a peak, all on gn-2); LateBlastulation's 10 took 8.2 for 91,294 (0.323 s a peak, all on
  gn-2); MidGastrulation's 10 took 7.9 for 87,681 (0.323 s a peak, all on gn-2); EarlySomitogenesis's 15 took 11.2
  for 124,487 (0.323 s a peak, all on gn-2); MidSomitogenesis's 15 took 11.1 for 123,990 (0.323 s a peak, all on
  gn-2); LateSomitogenesis's 15 took 11.2 for 125,576 (0.322 s a peak, 12 tasks on gn-2 and 3 on gn-1). All 351
  tasks (1582031 and 1582044) took 284.8 GPU-hours.
- **The rest:** at that rate all 351 tasks take about 283 GPU-hours (the plan said about 290). At 22:02, with Gill,
  Liver and Brain's first two tasks done, about 228 GPU-hours were left: some 38 hours at six GPUs, so the last tasks
  end about midday on Thursday 10 December. At 21:50 on 9 December, with Muscle done, the other 8 models' 113 tasks
  (239-351) held 977,832 peaks: about 88 GPU-hours at Muscle's rate, some 4 of them already run, so about 14 hours
  at six GPUs: still about midday on Thursday. But from 00:56 on 10 December another user's job (no time limit) held
  all 32 CPUs of gn-1, and the GPU partition's other two nodes (gn-0, gn-3) were full too, so only gn-2's three GPUs
  were left for the array; the waiting tasks wait on "Resources". At 02:37 the last 80 tasks (272-351) held 684,015
  peaks, about 61 GPU-hours: some 10 hours on six GPUs, 20 on three, so the last tasks end between about 13:00 and
  23:00 on Thursday, depending on when GPUs free up. At 06:33 gn-0, gn-1 and gn-3 were still full; the five DevMap
  models' 65 tasks (287-351) held 553,028 peaks, about 49 GPU-hours still to run: about 16 hours on three GPUs, so
  about 23:00 unless more GPUs free up. At 09:26 still only gn-2 was free; the last four models' 55 tasks (297-351)
  had about 40 GPU-hours to run: still about 23:00. At 11:57 the same; the last three models' 45 tasks (307-351) had
  about 33 GPU-hours to run. At 15:40 the same; the last two models' 30 tasks (322-351) had about 21 GPU-hours to
  run: still about 23:00. At 19:18 the same; LateSomitogenesis's 15 tasks (337-351; three running, started 18:59 to
  19:12) had about 11 GPU-hours to run: still about 23:00. At 21:52 gn-1's three GPUs freed up and took the last three
  tasks (349-351); the last task ended 22:47.
- **Storage:** the chunks' scores stay on scratch (`<scratch>/tracks/v1/<model>/`) until the tracks are checked: Gill's
  25 take 6.2 GB, so all 14 models about 93 GB (`du -sh` at 22:52 on 10 December: 93G). They hold more than the
  tracks: the scores of all four bases at each position (`shap/seq` in each `.counts_scores.h5`, ChromBPNet's
  "hypothetical" scores), which motif calling with the TF-MoDISco motifs would need (see Not done).

## Gill

`<results>/tracks/v1/Gill/chrombpnet_gill.contrib_counts.bw`, 1,590,853,466 bytes, sha256
`0f9c17a6ea986336862ca705a4cc1e8eb9e0021551bb97261877276e6008959e` (rechecked after the merge), with
`.summary.json`.

- **Writer check:** fold 0's first chunk was written both with ChromBPNet's own `write_bigwig` and with ours, and every
  position compared: 18,761,093 positions, 0 differ.
- **Peaks:** 212,433 listed, 212,432 interpreted. The one left out, `chr15:300-566` (summit at 534; fold 4,
  task 22), sits so close to the chromosome start that its 2,114-bp window would begin 523 bp before it, and
  ChromBPNet's interpret skips such windows.
- **Coverage:** 395,913,371 bases written (about 1,864 per peak, as overlapping windows are split) on all 29
  chromosomes, with the sizes of `genome/chrom.sizes`.
- **Values:** ChromBPNet's quantiles of the written values are in the table under "Merged tracks".
- **Spot check** (pyBigWig in the image): the strongest Gill peak of fold 0's first chunk (chr1:1,171,925-1,172,751,
  summit 1,172,556) has a value at all 500 bases around its summit, the highest (0.07) and the next four within 35 to
  107 bp of the summit; a 10-kb stretch between two peaks 139 kb apart has no data. `scripts/contrib_spot_check.py`
  now makes this check for every model; rerun on Gill it gives the same peak and values.

## Merged tracks

Each track is checked as it is merged:
- its `.sha256` is rechecked;
- the summary's peaks, bases and chromosomes are read;
- `scripts/contrib_spot_check.py` (pyBigWig in the image) checks three things:
  - the strongest peak of fold 0's first chunk has a value at all 500 bases around its summit;
  - the middle 10 kb of the longest gap between neighbouring chr1 peaks has no data;
  - the header has chromosomes 1-29, with the sizes of `genome/chrom.sizes`.

| Model | Bytes | sha256 (start) | Peaks interpreted | Bases written | Spot check |
|---|---|---|---|---|---|
| Gill | 1,590,853,466 | `0f9c17a6ea98` | 212,432 of 212,433 | 395,913,371 (1,864 a peak) | OK |
| Liver | 2,749,757,561 | `e415ba4a90fb` | 392,221 of 392,222 | 683,133,337 (1,742 a peak) | OK |
| Brain | 2,094,764,683 | `c6988e9681ba` | 275,643 of 275,643 | 516,729,079 (1,875 a peak) | OK |
| Testis | 1,974,007,205 | `255454e9a388` | 263,641 of 263,642 | 489,965,805 (1,858 a peak) | OK |
| Ovary | 3,083,087,898 | `f29d366cc349` | 441,526 of 441,527 | 767,826,546 (1,739 a peak) | OK |
| Muscle | 3,976,597,543 | `09e8cc436a1a` | 624,195 of 624,196 | 995,617,100 (1,595 a peak) | OK |
| HeadKidney_invivo_pbs | 1,152,354,473 | `b70134fbde62` | 144,325 of 144,326 | 284,568,347 (1,972 a peak) | OK |
| HeadKidney_invivo_polyIC | 1,178,002,694 | `09d0ea4ed097` | 149,490 of 149,491 | 290,884,452 (1,946 a peak) | OK |
| HeadKidney_invivo_vibrio | 1,049,682,616 | `98c9dde105da` | 130,986 of 130,987 | 259,020,525 (1,977 a peak) | OK |
| LateBlastulation | 750,331,248 | `85caedfbd40e` | 91,294 of 91,294 | 184,412,425 (2,020 a peak) | OK |
| MidGastrulation | 734,146,715 | `546fb0552ec5` | 87,681 of 87,681 | 180,065,957 (2,054 a peak) | OK |
| EarlySomitogenesis | 997,004,993 | `e00969a0ce6d` | 124,487 of 124,487 | 244,975,638 (1,968 a peak) | OK |
| MidSomitogenesis | 996,113,101 | `7800d8382761` | 123,990 of 123,990 | 244,749,096 (1,974 a peak) | OK |
| LateSomitogenesis | 1,004,557,220 | `eb1ba0b6a48f` | 125,575 of 125,576 | 246,711,821 (1,965 a peak) | OK |
| All 14 | 23,331,261,416 (23.3 GB) | | 3,187,486 of 3,187,495 | 5,784,573,499 | |

Values (ChromBPNet's quantiles of the written values):

| Model | Min | 0.1% | 1% | 50% | 99% | 99.9% | 99.99% | Max |
|---|---|---|---|---|---|---|---|---|
| Gill | -0.435 | -0.0107 | -0.0045 | -0.000015 | 0.0057 | 0.0168 | 0.0383 | 0.162 |
| Liver | -0.722 | -0.0117 | -0.0053 | -0.0000057 | 0.0107 | 0.0384 | 0.0958 | 0.360 |
| Brain | -0.582 | -0.0147 | -0.0070 | 0.000031 | 0.0172 | 0.0552 | 0.139 | 0.426 |
| Testis | -0.523 | -0.0100 | -0.0047 | -0.000010 | 0.0094 | 0.0289 | 0.0637 | 0.261 |
| Ovary | -0.468 | -0.0115 | -0.0056 | -0.0000040 | 0.0086 | 0.0273 | 0.0659 | 0.250 |
| Muscle | -0.648 | -0.0104 | -0.0054 | -0.0000072 | 0.0068 | 0.0183 | 0.0473 | 0.251 |
| HeadKidney_invivo_pbs | -0.0749 | -0.0109 | -0.0054 | -0.0000064 | 0.0116 | 0.0396 | 0.0842 | 0.332 |
| HeadKidney_invivo_polyIC | -0.156 | -0.0105 | -0.0053 | -0.0000087 | 0.0118 | 0.0406 | 0.0854 | 0.369 |
| HeadKidney_invivo_vibrio | -0.130 | -0.0115 | -0.0057 | -0.0000065 | 0.0134 | 0.0455 | 0.0949 | 0.426 |
| LateBlastulation | -0.103 | -0.0093 | -0.0052 | -0.000036 | 0.0135 | 0.0341 | 0.0638 | 0.179 |
| MidGastrulation | -0.118 | -0.0104 | -0.0054 | -0.000011 | 0.0147 | 0.0380 | 0.0714 | 0.217 |
| EarlySomitogenesis | -0.218 | -0.0099 | -0.0052 | -0.0000077 | 0.0132 | 0.0346 | 0.0673 | 0.198 |
| MidSomitogenesis | -0.188 | -0.0124 | -0.0064 | 0 | 0.0152 | 0.0396 | 0.0798 | 0.226 |
| LateSomitogenesis | -0.194 | -0.0142 | -0.0071 | 0.0000090 | 0.0179 | 0.0468 | 0.0989 | 0.322 |

- **Liver** (`<results>/tracks/v1/Liver/chrombpnet_liver.contrib_counts.bw`, sha256
  `e415ba4a90fbdd4af501a07f3e47caee4f0f1318bcf6309529523341a9877974`):
  - The one peak left out, `chr15:323-563` (summit at 411; fold 4, task 61), is at the same spot as Gill's: its
    window would begin 646 bp before the start of chr15.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:4,782,806-4,783,211 (summit 4,782,992). Its five
    highest values (0.094 down to 0.063) lie 31 to 41 bp left of the summit.
  - The longest chr1 gap (1.34 Mb) has no data in its middle 10 kb.
- **Brain** (`<results>/tracks/v1/Brain/chrombpnet_brain.contrib_counts.bw`, sha256
  `c6988e9681ba9735bac3ce418a95982be575f692e8063a8f1098dc8f48570ab4`):
  - Every peak was interpreted: none lies close enough to a chromosome end for its window to run off it.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:73,926,674-73,927,263 (summit 73,926,955). Its
    highest value (0.165) is 101 bp right of the summit, and the next four (0.126 down to 0.111) 25 to 35 bp left of
    it.
  - The longest chr1 gap (1.33 Mb) has no data in its middle 10 kb.
- **Testis** (`<results>/tracks/v1/Testis/chrombpnet_testis.contrib_counts.bw`, sha256
  `255454e9a3882025d1f8d503cef69ebdeb0d90f3377320d873e7325b569089d0`):
  - The one peak left out, `chr15:315-561` (summit at 536; fold 4, task 122), is again at the start of chr15: its
    window would begin 521 bp before it.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:47,294,781-47,295,484 (summit 47,295,235). Its
    five highest values (0.079 down to 0.057) lie 108 to 112 bp left and 63 to 100 bp right of the summit.
  - The longest chr1 gap (1.71 Mb) has no data in its middle 10 kb.
- **Ovary** (`<results>/tracks/v1/Ovary/chrombpnet_ovary.contrib_counts.bw`, sha256
  `f29d366cc3495a8d36b4cb0bdafcb454c04c2162153f0efe8e878d413cbb39fb`):
  - The one peak left out, `chr15:297-548` (summit at 395; fold 4, task 167), is again at the start of chr15: its
    window would begin 662 bp before it.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:45,083,078-45,083,729 (summit 45,083,347). Its
    five highest values (0.037 down to 0.032) all lie right of the summit: four 29 to 51 bp from it, one 202 bp.
  - The longest chr1 gap (1.02 Mb) has no data in its middle 10 kb.
- **Muscle** (`<results>/tracks/v1/Muscle/chrombpnet_muscle.contrib_counts.bw`, sha256
  `09e8cc436a1a2c46b7a6efbb545bf004d6979f8bc9e854362c62fd7cfb59f0e5`):
  - The one peak left out, `chr15:282-563` (summit at 341; fold 4, task 228), is again at the start of chr15: its
    window would begin 716 bp before it.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:26,371,621-26,372,154 (summit 26,371,783). Its
    five highest values (0.033 down to 0.025) lie within 56 bp of the summit: two right of it (16 and 35 bp), three
    left (33 to 56 bp).
  - The longest chr1 gap (1.34 Mb) has no data in its middle 10 kb.
- **HeadKidney_invivo_pbs** (`<results>/tracks/v1/HeadKidney_invivo_pbs/chrombpnet_head_kidney_pbs.contrib_counts.bw`,
  sha256 `b70134fbde623c633478a15b97070fbfd69c41e027e54e410e5ec864ff77f036`):
  - The one peak left out, `chr15:295-556` (summit at 524; fold 4, task 251), is again at the start of chr15: its
    window would begin 533 bp before it.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:151,143,757-151,144,527 (summit 151,144,086). Its
    five highest values (0.097 down to 0.056) lie within 88 bp of the summit: four right of it (27 to 88 bp), one
    11 bp left.
  - The longest chr1 gap (2.17 Mb) has no data in its middle 10 kb.
  - Its lowest value (-0.075) is much nearer zero than the other models' (-0.44 to -0.72), while its 0.1% and 1%
    quantiles are like theirs.
- **HeadKidney_invivo_polyIC** (`<results>/tracks/v1/HeadKidney_invivo_polyIC/chrombpnet_head_kidney_polyic.contrib_counts.bw`,
  sha256 `09d0ea4ed097bb3f7e00af200d4867cbdbb61cf5103c91ebf0b19108f0c83080`):
  - The one peak left out, `chr15:309-556` (summit at 404; fold 4, task 269), is again at the start of chr15: its
    window would begin 653 bp before it.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:151,143,786-151,144,480, with the same summit
    (151,144,086) as PBS's. Its five highest values (0.071 down to 0.051) all lie right of the summit, 27 to 91 bp
    from it.
  - The longest chr1 gap (1.34 Mb) has no data in its middle 10 kb.
  - Its lowest value (-0.156) is, like PBS's, much nearer zero than those of the six models before them.
- **HeadKidney_invivo_vibrio** (`<results>/tracks/v1/HeadKidney_invivo_vibrio/chrombpnet_head_kidney_vibrio.contrib_counts.bw`,
  sha256 `98c9dde105da74bffd34391cb074ed622ddf363db9900c57d27dce309cba46d8`):
  - The one peak left out, `chr15:376-550` (summit at 530; fold 4, task 284), is again at the start of chr15: its
    window would begin 527 bp before it.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:151,143,775-151,144,656, with the same summit
    (151,144,086) as PBS's and polyIC's. Its five highest values (0.060 down to 0.048) lie within 30 bp of the
    summit: four right of it (27 to 30 bp), one 8 bp left.
  - The longest chr1 gap (1.32 Mb) has no data in its middle 10 kb.
  - Its lowest value (-0.130) is, like the other two head kidney models', much nearer zero than those of the six
    models before them.
- **LateBlastulation** (`<results>/tracks/v1/LateBlastulation/chrombpnet_late_blastulation.contrib_counts.bw`,
  sha256 `85caedfbd40e737a768434fb4b43080fa6794ed729461ef594474f7607368b6e`):
  - Every peak was interpreted, as for Brain.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:97,816,106-97,816,821 (summit 97,816,308). Its
    five highest values (0.061 down to 0.037) all lie left of the summit: four 152 to 155 bp from it, one 28 bp.
  - The longest chr1 gap (2.17 Mb) has no data in its middle 10 kb.
  - Its lowest value (-0.103) is, like the head kidney models', much nearer zero than those of the first six models.
- **MidGastrulation** (`<results>/tracks/v1/MidGastrulation/chrombpnet_mid_gastrulation.contrib_counts.bw`,
  sha256 `546fb0552ec5f635a0c8d8a4df782092e94e3043ddc82364ac9757164d89d649`):
  - Every peak was interpreted.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:87,380,895-87,382,081 (summit 87,381,603). Its
    five highest values (0.070 down to 0.040) all lie left of the summit: three 170 to 173 bp from it, two 244 to
    245 bp.
  - The longest chr1 gap (1.71 Mb) has no data in its middle 10 kb.
  - Its lowest value (-0.118) is near zero too.
- **EarlySomitogenesis** (`<results>/tracks/v1/EarlySomitogenesis/chrombpnet_early_somitogenesis.contrib_counts.bw`,
  sha256 `e00969a0ce6d8fae62704ec433c9a898f6b91ec14a7b75379bcbc3de9a4344b2`):
  - Every peak was interpreted.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:21,099,969-21,100,423 (summit 21,100,170). Of its
    five highest values (0.081 down to 0.052), three lie 7 to 10 bp right of the summit and two 88 to 89 bp left.
  - The longest chr1 gap (2.17 Mb) has no data in its middle 10 kb.
  - Its lowest value (-0.218) lies between the first six models' (-0.44 to -0.72) and those of the head kidney and
    the other DevMap models so far (-0.075 to -0.156).
- **MidSomitogenesis** (`<results>/tracks/v1/MidSomitogenesis/chrombpnet_mid_somitogenesis.contrib_counts.bw`,
  sha256 `7800d8382761dfd0f6ea81b18cc7cda4526ea51f43bc62632b14d2f5eb7ae7d1`):
  - Every peak was interpreted.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:171,796,131-171,796,801 (summit 171,796,257). Its
    five highest values (0.066 down to 0.049) all lie left of the summit: three 29 to 31 bp from it, two 78 to 79 bp.
  - The longest chr1 gap (1.03 Mb) has no data in its middle 10 kb.
  - Its lowest value (-0.188), like EarlySomitogenesis's, lies between the first six models' (-0.44 to -0.72) and the
    head kidney and earlier DevMap models' (-0.075 to -0.156).
  - Its median is exactly 0 (the other models' are within 0.00004 of it).
- **LateSomitogenesis** (`<results>/tracks/v1/LateSomitogenesis/chrombpnet_late_somitogenesis.contrib_counts.bw`,
  sha256 `eb1ba0b6a48f9a5dfe63cbe216f0c93e95738be6735cc452900f81bcea317d05`):
  - The one peak left out, `chr6:514-815` (summit at 709; fold 4, task 351), is the first not at the start of chr15,
    but for the same reason: its window would begin 348 bp before the start of chr6.
  - Spot check: the strongest peak of fold 0's first chunk is chr1:106,465,630-106,466,377 (summit 106,465,835). Its
    five highest values (0.065 down to 0.044) lie within 61 bp of the summit: three right of it (3, 56 and 61 bp),
    two left (2 and 5 bp).
  - The longest chr1 gap (1.03 Mb) has no data in its middle 10 kb.
  - Its lowest value (-0.194) is like the other two somitogenesis models'.

## Status

All 14 tracks are merged, checked and, since 14:09 on 11 December, on salmobase (see To salmobase).

| Model | Tasks | bigWig |
|---|---|---|
| Gill | done 15:41 | merged 15:47, checked |
| Liver | done 21:41 | merged 21:59, checked |
| Brain | done 01:28 (9 December) | merged 01:34, checked |
| Testis | done 05:38 | merged 05:46, checked |
| Ovary | done 12:06 | merged 12:17, checked |
| Muscle | done 21:37 | merged 21:50, checked |
| HeadKidney_invivo_pbs | done 23:42 | merged 23:47, checked |
| HeadKidney_invivo_polyIC | done 02:32 (10 December) | merged 02:36, checked |
| HeadKidney_invivo_vibrio | done 06:28 | merged 06:33, checked |
| LateBlastulation | done 09:22 | merged 09:26, checked |
| MidGastrulation | done 11:54 | merged 11:57, checked |
| EarlySomitogenesis | done 15:31 | merged 15:40 (third try, see Jobs), checked |
| MidSomitogenesis | done 19:12 | merged 19:18, checked |
| LateSomitogenesis | done 22:47 | merged 22:50, checked |

## To salmobase

G (2026-12-08): **"Tell me when the final data that salmo-snp is waiting on is ready, and we can push it to salmobase,
and collect the rest of the results into reports just for the salmo-chrombpnet repo/project"**; **"Yes just the
contribution-score tracks are left that could go into salmo-snp"**.

- **Packaging** (commit fe03356): each release gets `tracks/` (the bigWig and its checked `.sha256`) and a line on its
  card (`07_release.sbatch`, `release_card.py`); `salmobase_readmes.py` writes each `tracks/README.md` (what the values
  are, how to load the file, how it was made, the licence) and adds a track column and section to the release README.
- **Tested on Gill** (release job 1582853, 22 s): against the published release only `MODEL_CARD.md` changed (the
  tracks line, and the commit line), and `tracks/` is new. Its README renders with pandoc.
- **When all 14 are merged and checked:** rebuild the 14 releases, compare each with the share, dry run
  (`08_salmobase_sync.sh`), then G's word; upload, check the server's copies against `SHA256SUMS` over HTTPS, then the
  READMEs (`salmobase_readmes.py`, `08_salmobase_readme.sh`). The 14 tracks take 23.3 GB (the estimate at Gill's size
  per peak was about 24 GB).
- **All 14 merged and checked at 22:52 on 10 December.**
- **Releases rebuilt** (jobs 1590245-1590258, `07_release.sbatch`, 22:54-22:55 on cn-37, 38 s to 1 min 8 s each;
  the cards name commit 0fb2131). Each was compared with the share's copy, what salmobase has
  (`release.salmobase_share`: `/mnt/project/ELIXIR/salmobase/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/<model>/`),
  file by file through `SHA256SUMS`. Every one differs only as Gill's test did:
  - `tracks/` is new: the bigWig and its `.sha256`, the same `.sha256` as in `<results>/tracks/v1/<model>/`;
  - `MODEL_CARD.md` has the new tracks line and the new commit;
  - every other file is unchanged. The releases now take 1.7 GB (the DevMap models) to 4.7 GB (Muscle).
- **READMEs tested** in scratch (`salmobase_readmes.py`): 14 `tracks/README.md` (peaks and size of each track); the
  v1 README gains a track column and a section on the tracks; the 14 `scores/README.md` are unchanged. They go into the
  repo's `salmobase/` and onto the server after the upload.
- **Dry run** (`MODE=dry scripts/08_salmobase_sync.sh` with the 14 models, login-03, ended 22:58; log
  `<results>/logs/salmobase_dry_tracks_20261210.log`): every release passes its own `SHA256SUMS`; for each model
  rsync would create `tracks/` and its two files and delete nothing. It lists all of each release's files (37.4 GB in
  all), as the rebuild gave every file a new time; rsync's delta transfer sends only the changes of the unchanged
  ones, so the new data is the tracks' 23.3 GB. The server's `/data` had 592 GB free (10 TB, 95% used).
- **Ready for G's word** (22:58 on 10 December). G, 2026-12-11: **"Push data to salmobase and make the documentation
  and git up to date. This will be all the work for now."**
- **Uploaded** (`MODE=run scripts/08_salmobase_sync.sh` with the 14 models, login-03, 13:35-14:09 on 11 December; log
  `<results>/logs/salmobase_sync_tracks_20261211_1335.log`): each release was staged in the share and sent to the
  server's `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/<model>/`. 23.3 GB went in all, at 20 to 48 MB/s, and no
  rsync was stopped. Every server copy matches its `SHA256SUMS` (checked on the server by the script).
- **Over HTTPS** (14:20; `<results>/logs/https_check_tracks_20261211.sh` and its `.log`), for all 14 models:
  - the bigWig, its `.sha256`, `MODEL_CARD.md` and `SHA256SUMS` answer HTTP 200 with the local size;
  - `SHA256SUMS`, the card and the `.sha256` are the local ones, byte for byte;
  - MidGastrulation's whole bigWig, downloaded, has the right sha256.

  No problems.
- **Second dry run** (log `<results>/logs/salmobase_dry2_tracks_20261211.log`): nothing to send for any model. The
  server's `/data` then had 571 GB free.
- **READMEs** (14:22; `salmobase_readmes.py`, then `08_salmobase_readme.sh`, dry run first; log
  `<results>/logs/salmobase_readme_20261211.log`): 74 files sent, and the server's copies match the share's.
  - 28 are new: each model's `tracks/README.md` and its `.html`.
  - 18 are updated: the top README (now with a section on the tracks), the v1 index (with a track column) and each
    model folder's card page.
  - The 28 `scores/` pages are unchanged but for their time.

  Over HTTPS every `tracks/` page shows its README, every model page lists `tracks/`, and the v1 page lists the 14
  bigWigs. The generator now says "all N peaks" when a track left none out.
- **Done: all 14 tracks on salmobase** (11 December, 14:22).

## Not done

- **Motif sites:** item 7's optional BED of motif sites called from the tracks with the TF-MoDISco motifs is not
  planned yet. It would need the chunks' four-base scores (`shap/seq`), kept in `<scratch>/tracks/v1/` (93 GB; G,
  2026-12-11: "Keep them for now").
- **Trackhub:** the tracks are not in salmobase's trackhub (a `trackDb` entry for each bigWig); G, 2026-12-11: "Don't
  worry about the track hub unless I ask for it". salmo-snp knows of them and is preparing a build with them; a web
  browser can read them from salmobase directly (byte ranges and cross-site requests are allowed, as for the
  AQUA-FAANG bigWigs; checked on 11 December by reading Liver's track over HTTPS).
- **The tracks at the benchmark SNPs** (AGENTS.md, "On hold"): not started; G, 2026-12-09: "don't run tests yet, focus
  on finishing the tracks".
