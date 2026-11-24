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
- The background regions are GC-matched as before (Gill: difference 0.003-0.006 in every fold, about 1.8 regions per
  peak).
- **Memory:** training holds every peak and background region in memory, about 40 KB per region (the per-condition
  liver tasks used 20 GB for 506,000). Muscle's about 1.75 million regions need about 70 GB, so its five tasks were
  raised from 64 to 100 GB (`scontrol update JobId=1542671_<11-15> MinMemoryNode=102400`). The others need at most
  about 50 GB.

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
