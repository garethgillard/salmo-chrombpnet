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
