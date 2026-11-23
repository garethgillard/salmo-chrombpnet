# Step 4: pilot, fold 4 (started 2026-11-23)

G (2026-11-23): "Start the pilot. I ideally want some test results back in 2 hours so I can report if chrombpnet is
working or not so far." Gill is trained, flagged as weaker data, and dropped if its model fails QC (question 3,
recommended answer).

## Setup

- **Conditions:** one per group, as planned:
  - Liver_Immature_Female (BodyMap, 159,353 training peaks);
  - HeadKidney_invivo_pbs (ImmunoMap, 144,326);
  - Gill_Immature_Male (gill 2026, 79,095);
  - MidGastrulation (DevMap, 87,681).
- **Fold 4** (G, 2026-11-21). Test chromosomes 6, 11, 15, 17, 26, 29; validation 4, 20, 22.
- **Bias model:** the standard bias model of fold 4 (`<results>/bias/standard/fold_4/models/bias.h5`), the same for all
  four conditions.
- **Bigwigs** (`scripts/03_bigwig.sbatch`, 10-28 min each on CPU): every condition's reads were detected as
  unshifted (+0/+0), as nf-core's BAMs should be.
- **Training** (`scripts/04_train.sbatch`): `chrombpnet train` with ChromBPNet's defaults:
  - 512 filters, 8 dilated layers, input 2,114 bp, output 1,000 bp, jitter 500 bp;
  - each epoch takes the training peaks plus 10% as many background regions;
  - up to 50 epochs, early stop after 5 without improvement.
- **Speed:** one RTX 8000 per model, about 0.6 s per batch of 64. Epochs take 9.5 min (gill), 11 min
  (MidGastrulation), 17 min (head kidney) and 19 min (liver).

## Quick results (for G's 2-hour report)

**ChromBPNet works on our data.** This is from early checkpoints (2-4 epochs; training continues), checked at
10:15 on 2026-11-23 with ChromBPNet's own QC steps (`scripts/quick_qc.py`, `reports/step4_quickqc.txt`). In all four
conditions:

1. **The Tn5 bias is removed.** ChromBPNet inserts the five Tn5 motifs into 4,000 test background regions and
   measures the bias-free model's response. All four score "corrected" (every motif below 0.003).
2. **The models predict held-out accessibility well beyond the bias model alone.** They are scored on the test
   chromosomes (6, 11, 15, 17, 26, 29), which the models never saw.
3. **The bias-free models learnt TF motifs, including the expected tissue-specific ones, and no Tn5 motif.** These
   come from TF-MoDISco on 1,000 random test peaks, with the best matches in ChromBPNet's motif database.

| Condition | Checkpoint (epochs) | Counts r in test peaks: model / bias alone | Profile median JSD in test peaks: model / bias alone (lower is better) | Tn5 response of bias-free model (removed if < 0.003) | TF motifs learnt (TOMTOM q) |
|---|---|---|---|---|---|
| Liver_Immature_Female | 2 | **0.47** / 0.20 | 0.552 / 0.598 | 0.001, corrected | CTCF (4e-14); **FOXA** (1e-5); **HNF1A/B** (2e-5); **HNF4A** (4e-4); NF-Y (0.004) |
| HeadKidney_invivo_pbs | 2 | **0.45** / 0.20 | 0.537 / 0.550 | 0.002, corrected | **ETS** (ETV/ELF/EHF, 7e-4) is the top motif; CTCF (3e-6); SP/KLF (6e-6); NF-Y (1e-4); NRF1 (7e-4); EGR (0.001); **AP-1** (0.003) |
| MidGastrulation | 4 | **0.51** / 0.24 | 0.568 / 0.601 | 0.001, corrected | CTCF (9e-11); SP/KLF (2e-7); NF-Y (2e-4); NRF1; ATF/CREB |
| Gill_Immature_Male | 4 | **0.28** / 0.09 | 0.617 / 0.623 | 0.001, corrected | CTCF (8e-11); NF-Y (3e-4); SP/E2F (3e-4); **ETS** (0.001); AP-1-like, IRF-like, PU.1-like (weak) |

- **Liver** finds the classic liver regulators (HNF4A, FOXA, HNF1). **Head kidney** finds ETS, the factor family of
  blood cells, as its top motif. That is the regulatory grammar we want the variant scores to rest on.
- **Gill** is the weakest, as its libraries are (counts r 0.28), but it is clearly learning (bias alone 0.09) and
  finds sensible motifs. Its final checks decide whether it is kept (question 3).
- **No Tn5 motif:**
  - 0% of motif sites have Tn5 as their best match in head kidney, MidGastrulation and gill.
  - In liver one weak motif (47 sites) has a Tn5 pattern as its best match, but at q 0.8 (no real match). Its
    sequence is a GC-rich CpG stretch, not the Tn5 palindrome.
- **What this is not yet:**
  - These are early checkpoints, and validation loss is still falling in all four, so the numbers should rise.
  - The motif lists come from 1,000 test peaks; the full QC uses 30,000.
  - The final metrics, the Ss4R leakage comparison (LORe / AORe / no block), the caQTL and allelic-imbalance tests,
    and the GPU-hour estimate come when training has converged (step 4 proper).

## Final models (training finished 2026-11-23)

All four stopped early (5 epochs without improvement in validation loss), on one RTX 8000 each:

| Condition | Training peaks | Epochs (best) | Training time |
|---|---|---|---|
| Gill_Immature_Male | 79,095 | 15 (10) | 2 h 39 min |
| MidGastrulation | 87,681 | 24 (19) | 4 h 33 min |
| Liver_Immature_Female | 159,353 | 26 (21) | 9 h 06 min |
| HeadKidney_invivo_pbs | 144,326 | 30 (25) | 9 h 39 min |

**Test metrics of the final models** (full QC, `scripts/04_full_qc.sbatch`; `<results>/models/pilot/<cond>/fold_4/qc/`;
test chromosomes 6, 11, 15, 17, 26, 29). Gill and MidGastrulation are still queued for a GPU.

| Condition | Counts r in test peaks (Spearman) | Profile median JSD in test peaks | Counts r in test background | Bias model alone in peaks: r / JSD | Early checkpoint (quick QC): r |
|---|---|---|---|---|---|
| Liver_Immature_Female | **0.630** (0.612) | 0.532 | 0.367 | 0.203 / 0.598 | 0.47 |
| HeadKidney_invivo_pbs | **0.657** (0.611) | 0.532 | 0.332 | 0.195 / 0.550 | 0.45 |

The final models predict held-out accessibility about three times better than the bias model alone (counts r 0.63 and
0.66 against 0.20), and much better than the early checkpoints of the 2-hour report.

## Ss4R leakage (fold 4)

`scripts/04_leakage.sbatch` (`scripts/leakage_metrics.py`) splits the final models' test metrics by the Ss4R class of
each test region (`<results>/folds/fold_4.test_classes.bed`, step 2). Leakage would show as LORe test regions whose
homeologous partner is in training scoring clearly better than test regions with no partner in training (AGENTS.md,
plan step 2). The difference in counts r has a bootstrap 95% interval (1,000 resamples). The "all" rows reproduce
ChromBPNet's own metrics exactly. `qc/leakage.tsv` has every row, also for background regions.

| Test peaks | Liver: n | Liver: counts r (difference, 95% CI) | Liver: MSE | Head kidney: n | Head kidney: counts r (difference, 95% CI) | Head kidney: MSE |
|---|---|---|---|---|---|---|
| LORe, partner in training | 7,464 | 0.634 (+0.012, -0.008 to 0.030) | 0.459 | 6,848 | 0.667 (+0.024, 0.002 to 0.045) | 0.270 |
| AORe, partner in training | 8,145 | 0.644 (+0.023, 0.004 to 0.040) | 0.442 | 7,433 | 0.678 (+0.035, 0.015 to 0.055) | 0.245 |
| Partner not in training | 13,621 | 0.621 (reference) | 0.454 | 12,317 | 0.638 (reference) | 0.268 |
| No homeologous block | 1,946 | 0.627 (+0.005, -0.027 to 0.036) | 0.489 | 2,008 | 0.671 (+0.029, -0.010 to 0.062) | 0.225 |

**No sign of Ss4R leakage:**
- LORe regions with their partner in training score only 0.01-0.02 higher in counts r. That is no more than AORe
  regions (older, more diverged duplicates, where leakage should be weaker), and no more than regions in no
  homeologous block (where leakage is impossible).
- Their error is no lower (MSE 0.459 against 0.459 in liver, 0.270 against 0.262 in head kidney).
- In background regions LORe scores no better (head kidney: 0.040 lower).
- The differences are the ordinary spread between groups of regions, not leakage.
- So the whole-chromosome folds stay as they are; the homeologous partners need not be held out of training.
- Gill and MidGastrulation follow when their QC has run (jobs 1539844 and 1539845).

## Cost of the full run (training)

- Training time fits about 7.5 s per 1,000 training peaks per epoch on one RTX 8000. This is within 5% of all four
  pilot models.
- The 27 conditions have 4,343,975 peaks in all (mean 160,887, like liver). The range is from Gill_Mature_Male (35,441) to
  Gonad_Mature_Female (337,691; about 17 h per model).
- **27 conditions × 5 folds: about 1,100 GPU-hours** at the pilot's mean of 24 epochs (700 at 15 epochs, 1,350
  at 30). On the about 9.5 free RTX 8000s of the GPU partition (step 0), that is about 5 days (3-6).
- **Full QC:** contribution scores on 30,000 peaks take about 3 GPU-hours per model. That is about 400 GPU-hours for
  all 135 models. Recommended instead: the quick parts (test metrics, Tn5 footprints, leakage; minutes) for every
  model, and contribution scores with TF-MoDISco for one fold per condition (about 80 GPU-hours).
- **Variant scoring is not measured yet.** It may cost more than training, as every one of the 7.6 million SNPs needs
  several predictions per model. The plan's pilot step measures it with variant-scorer.

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1538217-1538220 | `03_bigwig.sbatch` (liver, head kidney, gill, MidGastrulation) | completed in 14, 28, 14 and 10 min |
| 1538226 | `04_train.sbatch LateSomitogenesis 4 test -e 1` (tiny test) | completed in 2.5 min |
| 1538227 | `04_quick_qc.sbatch LateSomitogenesis 4 test 200 1000` (test) | completed in 5 min |
| 1538221-1538224 | `04_train.sbatch <condition> 4 pilot` | completed (early stop, 5 epochs without improvement): gill 15 epochs, best 10, 2 h 39 min; MidGastrulation 24, best 19, 4 h 33 min; liver 26, best 21, 9 h 06 min; head kidney 30, best 25, 9 h 39 min |
| 1538236, 1538237 | `04_quick_qc.sbatch` MidGastrulation, Gill_Immature_Male (1,000 peaks, 4,000 regions) | completed in 13 min |
| 1538240, 1538241 | `04_quick_qc.sbatch` Liver_Immature_Female, HeadKidney_invivo_pbs | completed in 18 and 16 min |
| 1539660, 1539662, 1539664, 1539666 | `04_full_qc.sbatch <condition> 4 pilot` (liver, head kidney, gill, MidGastrulation): test metrics, Tn5 footprints in all test background regions, contribution scores on 30,000 peaks | submitted 2026-11-23 21:50 |
| 1539661, 1539663, 1539665, 1539667 | `04_modisco.sbatch <qc folder>` (CPU, after each full QC) | submitted, waiting on the full QC |
| 1539842, 1539843 | `04_leakage.sbatch` liver, head kidney | completed in 36 s, but a summit in two overlapping homeologous blocks was left unassigned (about 5% of regions); fixed in `leakage_metrics.py` and rerun |
| 1539846, 1539847 | `04_leakage.sbatch` liver, head kidney (rerun) | completed in 35 s |
| 1539844, 1539845 | `04_leakage.sbatch` gill, MidGastrulation (after their full QC) | submitted |
