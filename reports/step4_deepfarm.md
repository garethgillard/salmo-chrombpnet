# Step 4: ChromBPNet against DeepFARM (2026-11-24)

G (2026-11-24): "Next we need to do a comparison to deepfarm".

## Bottom line

- **Allelic imbalance, the test of the allele itself: ChromBPNet is clearly better.**
  - On chromosome 25, which neither model was trained on, ChromBPNet predicts the more open allele at 79% of the 56
    significant fish-sites in the 12 fish. DeepFARM is at chance (48%). Only ChromBPNet was right at 19 of them, only
    DeepFARM at 2 (exact McNemar p = 0.0002).
  - There, ChromBPNet's predicted effect sizes follow the observed ones (Pearson r 0.59); DeepFARM's don't (-0.06).
  - On fold 4's six test chromosomes (542 fish-sites), where DeepFARM was trained and ChromBPNet was not, ChromBPNet
    still wins: 69% against 61% (p = 0.008), r 0.40 against 0.11. Its largest predictions are its most reliable (89%
    right in the top quarter, against 55% for DeepFARM).
- **caQTL leads mostly measure the region, and there DeepFARM looks better, but only because it knows the region.**
  - DeepFARM's |delta| separates leads from matched controls better than ChromBPNet's |logFC| (AUC 0.69 against 0.51).
  - But DeepFARM's predicted openness alone, with no allele at all, does nearly as well (AUC 0.66), and so does
    ChromBPNet's (0.67). A change in a peak probability is large only where the region is open, so DeepFARM's score
    mostly says "open region", as salmo-snp's chromatin layer does.
  - Within peaks (11 leads), the two cannot be told apart. On chromosome 25 alone there are 13 leads, too few to
    separate the models (AUC 0.50 against 0.62, difference -0.12, -0.30 to 0.05).
- **Speed:** DeepFARM scores a SNP in 1.5 ms on 16 CPU cores, about 100 times faster than ChromBPNet on CPU and 9 times
  faster than ChromBPNet on a GPU. It is a much smaller network and reads one strand.
- **So** ChromBPNet is the better predictor of what an allele does, which is what the `chrombpnet` layer is for.
  DeepFARM's scores add little beyond the region evidence salmo-snp already has.

## DeepFARM

- **What it is** (Nguyen DT, Knutsen TM, Sandve SR, Lien S, Grønvold L; bioRxiv 2025, doi:10.1101/2025.02.21.639224):
  - a DanQ network: one convolution layer (320 filters of 26 bp), a bidirectional LSTM and two dense layers;
  - 1,000 bp of Ssal_v3.1 in, and for each of 301 tracks the probability that the central 200 bp is in a peak;
  - 48 tracks are ATAC-seq: gill, gonad, liver and muscle, immature and mature, female and male, one track per fish
    (three per condition). The other 253 are ChIP-seq;
  - it held out chromosome 25 for testing and 21 for validation, and was trained on all others.
- **Files** (`scripts/04_deepfarm_fetch.sbatch`, job 1542215; config.yaml `tools.deepfarm*`):
  - code: github.com/datngu/DeepFARM at `c6f2a7d`, as a tarball in `<results>/tools/deepfarm/DeepFARM`. It has no
    licence file, so it is only read;
  - model: `salmon_DanQ.h5` from github.com/datngu/data release v.0.0.4 (556 MB, sha256 `739ff66c…`), saved by
    Keras 2.10. It loads in the ChromBPNet image's TensorFlow 2.8 (`scripts/deepfarm_inspect.py` first checked that
    it has no Lambda layer, which could carry code);
  - DeepFARM's reported test AUROC per track: github.com/datngu/DeepFARM_paper at `3aed669`,
    `data/model_evals/salmon/DanQ_model_0.00005_eval.csv` (the published model's learning rate).
- **Its scoring, reimplemented** (`scripts/deepfarm_score.py`, from its `bin/predict_impact_vcf.py`):
  - 1,000 bp starting 500 bp before the SNP (the SNP is the 501st base); one-hot A, C, G, T; the forward strand only;
  - the score is the change in each track's probability. Here delta = P(alt) - P(ref), so a positive delta means the
    alt allele is predicted more open, the same sense as ChromBPNet's logFC. DeepFARM's script reports P(ref) - P(alt).
- **Check that the inputs match its training** (job 1542222): windows on 2,000 Liver_Mature_Female peak summits
  against 2,000 random windows at least 1 kb from those peaks, on chromosome 25 (its test chromosome). The 12 liver
  ATAC tracks give AUROC 0.897-0.907, against DeepFARM's reported 0.888-0.918 for the same tracks. A wrong base
  order or window would fall towards 0.5.
- **Speed:** 1.50 ms per SNP (both alleles, one strand) on 16 cores of an AMD EPYC 9684X (jobs 1542223 and 1542224).
  ChromBPNet takes 179 ms on the same CPUs and 13.7 ms on an RTX 8000 (four predictions per SNP, `reports/step4_variant_tests.md`).

## Design

- **The same SNPs as the earlier tests** (`reports/step4_variant_tests.md`): the liver caQTL leads with 10 matched
  controls each and the 100,000-SNP background (`<results>/variant_tests/fold_4/`), and the allelic-imbalance sites
  of the 12 fish (`<results>/allelic_imbalance/Liver/`: 2,949 significant fish-sites).
- **ChromBPNet scores:**
  - first read: the pilot's Liver_Immature_Female fold 4 model, from the earlier tests, on fold 4's test chromosomes
    (6, 11, 15, 17, 26, 29) only, where it is held out;
  - the fair test: the full run's Liver_Mature_Female fold 2 model on chromosome 25, which both models held out
    (`scripts/04_deepfarm.sbatch chrombpnet_cpu`: on CPU, because no GPU was free, and so without the active-allele
    quantile);
  - next: Liver_Mature_Female's five folds, each SNP scored by the fold that held it out (`scripts/04_deepfarm_lists.sh`,
    `04_vt_score.sbatch`, jobs 1542225-1542229, waiting for GPUs). That adds chromosome 21 (fold 3) and the
    active-allele quantiles.
- **DeepFARM scores** (jobs 1542223, 1542224), from its liver ATAC tracks: the mean delta of the matching condition's
  three fish, of all 12 liver tracks, and of each fish's own condition (allelic imbalance); and the largest |delta|
  over the 48 ATAC tracks and over all 301 tracks (DeepFARM's own summary takes the largest change).
- **Controls without allele information:** ChromBPNet's predicted counts for the ref allele, and DeepFARM's P(ref)
  over the liver ATAC tracks. They only say how open the region is predicted to be.
- **Tests** (`scripts/deepfarm_compare.py`, `04_deepfarm_compare.sbatch`), the same as the earlier ones:
  - caQTL leads: AUC with bootstrap 95% intervals (1,000 resamples, seed 1), the top 10% and 1% of the background,
    and the paired AUC difference on the same resamples; all SNPs and within the condition's training peaks;
  - allelic imbalance: direction agreement with Wilson intervals, by quartile of each score's size, Pearson and
    Spearman with the observed log2 ratio, and an exact McNemar test between the two models on the same fish-sites.

## Results

### Chromosome 25: both models held out (the fair test; job 1542258)

`<results>/variant_tests/deepfarm/compare_Liver_Mature_Female_chrombpnet_cpu.ai.tsv` and `.caqtl.tsv`. ChromBPNet:
the full run's Liver_Mature_Female fold 2 model, which held chromosome 25 out, scored on CPU without the active-allele
quantile. DeepFARM: chromosome 25 is its test chromosome.

**Allelic imbalance** (56 significant fish-sites):

| Score | Direction agreement (95% CI) | By quarter of predicted size, smallest to largest | Pearson r | Spearman |
|---|---|---|---|---|
| ChromBPNet logFC (Liver_Mature_Female) | **78.6%** (66.2-87.3) | 57%, 64%, 92%, **100%** | **0.59** | **0.45** |
| DeepFARM delta, Liver_Mature_Female's three fish | 48.2% (35.7-61.0) | 36%, 36%, 62%, 60% | -0.06 | -0.08 |
| DeepFARM delta, all 12 liver tracks | 60.7% (47.6-72.4) | 86%, 36%, 54%, 67% | 0.01 | 0.01 |
| DeepFARM delta, each fish's own condition | 55.4% (42.4-67.6) | 64%, 36%, 50%, 71% | -0.03 | -0.03 |

- Each quarter holds about 14 fish-sites, so the quarters are rough.
- Paired, on the same fish-sites: only ChromBPNet right 19, only DeepFARM right 2 (exact McNemar p = 0.0002).
  Against all liver tracks, 13 and 3 (p = 0.02); against each fish's own condition, 15 and 2 (p = 0.002).

**caQTL leads** (13 leads, 63 matched controls):

| Score | AUC (95% CI) |
|---|---|
| ChromBPNet \|logFC\| | 0.50 (0.33-0.67) |
| DeepFARM \|delta\|, Liver_Mature_Female's fish | 0.62 (0.44-0.80) |
| DeepFARM \|delta\|, all liver tracks | 0.62 (0.43-0.79) |
| DeepFARM largest \|delta\|, 48 ATAC tracks | 0.62 (0.44-0.77) |
| DeepFARM largest \|delta\|, all 301 tracks | 0.63 (0.49-0.77) |
| Control: ChromBPNet predicted counts, ref allele | 0.61 (0.40-0.79) |
| Control: DeepFARM P(ref), liver tracks | 0.58 (0.41-0.74) |

- Paired AUC difference, ChromBPNet |logFC| minus DeepFARM |delta|: -0.12 (-0.30 to 0.05). With 13 leads, no
  difference can be detected.
- Within the training peaks there are 3 leads and 2 controls, too few to test.

### Fold 4's six test chromosomes: ChromBPNet held out, DeepFARM trained on them (job 1542251)

`<results>/variant_tests/deepfarm/compare_pilot_Liver_Immature_Female.ai.tsv` and `.caqtl.tsv`.

**Allelic imbalance** (542 significant fish-sites):

| Score | Direction agreement (95% CI) | By quarter of predicted size, smallest to largest | Pearson r | Spearman |
|---|---|---|---|---|
| ChromBPNet logFC (Liver_Immature_Female) | **68.8%** (64.8-72.6) | 53%, 57%, 77%, **89%** | **0.40** | **0.35** |
| DeepFARM delta, Liver_Immature_Female's three fish | 61.3% (57.1-65.3) | 60%, 54%, 75%, 55% | 0.11 | 0.10 |
| DeepFARM delta, all 12 liver tracks | 60.5% (56.3-64.5) | 58%, 57%, 71%, 56% | 0.11 | 0.10 |
| DeepFARM delta, each fish's own condition | 61.1% (56.9-65.1) | 59%, 59%, 70%, 56% | 0.10 | 0.10 |

Paired, on the same fish-sites: only ChromBPNet right 133, only DeepFARM right 92 (exact McNemar p = 0.008; 135 against
90, p = 0.003, against all liver tracks; 132 against 90, p = 0.006, against each fish's own condition).

**caQTL leads** (62 leads, 566 matched controls on these chromosomes):

| Score | AUC (95% CI) | Top 10% of background: enrichment (95% CI) |
|---|---|---|
| ChromBPNet \|logFC\| | 0.51 (0.43-0.59) | 0.88 (0.42-1.82) |
| ChromBPNet \|logFC\| x JSD x active-allele quantile | 0.62 (0.55-0.69) | 1.78 (1.07-2.95) |
| DeepFARM \|delta\|, Liver_Immature_Female's fish | 0.69 (0.62-0.75) | 2.74 (1.73-4.33) |
| DeepFARM \|delta\|, all liver tracks | 0.68 (0.61-0.75) | 2.74 (1.73-4.33) |
| DeepFARM largest \|delta\|, 48 ATAC tracks | 0.64 (0.56-0.71) | 2.32 (1.43-3.75) |
| DeepFARM largest \|delta\|, all 301 tracks | 0.70 (0.62-0.76) | 2.56 (1.57-4.18) |
| Control: ChromBPNet predicted counts, ref allele | 0.67 (0.60-0.73) | 2.34 (1.55-3.55) |
| Control: DeepFARM P(ref), liver tracks | 0.66 (0.59-0.73) | 2.28 (1.44-3.62) |

- Paired AUC difference, ChromBPNet |logFC| minus DeepFARM |delta| (Liver_Immature_Female): -0.18 (-0.25 to -0.10);
  ChromBPNet |logFC| x JSD x quantile minus the same: -0.07 (-0.12 to -0.01).
- Within Liver_Immature_Female's training peaks (11 leads, 14 controls), every score has an AUC of 0.56-0.65 with
  intervals about ±0.24, so the models cannot be told apart there.

## What this does and does not show

- The caQTL leads were called on these same liver ATAC data, and a lead is often only near the causal variant. So
  the test rewards knowing where the open regions are. That is region evidence, which salmo-snp's chromatin layer
  already gives (4x enrichment, `reports/step4_variant_tests.md`). DeepFARM's |delta| carries it because a change in
  probability is large only where the probability is not near zero. ChromBPNet's |logFC| is a ratio, so it does not.
- Allelic imbalance compares the two alleles in the same fish, region and reads, so the region cancels out. That is
  the test of what the `chrombpnet` layer is meant to add, and ChromBPNet wins it.
- All of this is liver, one model per test, and so far one chromosome for the fully fair comparison.
- Still to come: Liver_Mature_Female's five folds on every chromosome (with the active-allele quantile), which adds
  chromosome 21 (DeepFARM's validation chromosome) to the fair comparison. Its scoring jobs wait for GPUs, and
  `04_deepfarm_compare.sbatch Liver_Mature_Female` is queued to run after them (job 1542267).

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1542215 | `04_deepfarm_fetch.sbatch` | completed in 30 s: code at `c6f2a7d`, model 556 MB (sha256 recorded); loads in TensorFlow 2.8, no Lambda layer |
| 1542222 | `04_deepfarm.sbatch check Liver_Mature_Female chr25` | completed in 11 s: liver ATAC AUROC 0.897-0.907 against DeepFARM's reported 0.888-0.918 |
| 1542223 | `04_deepfarm.sbatch score` (caQTL list and background, 103,293 SNPs) | completed in 3 min 1 s: 103,291 scored (2 skipped: the genome's base differs or too near a chromosome end), 1.50 ms per SNP |
| 1542224 | `04_deepfarm.sbatch score` (allelic-imbalance list, 22,279 SNPs) | completed in 48 s: all scored, 1.60 ms per SNP |
| 1542225-1542229 | `04_vt_score.sbatch Liver_Mature_Female <fold> main` (folds 0-4, the comparison's SNPs on each fold's test chromosomes) | pending: every GPU busy (folds 3 and 4 also wait for their models, training array tasks 4 and 5) |
| 1542245, 1542247, 1542250, 1542251 | `04_deepfarm_compare.sbatch pilot` | completed in 6-7 s each; reruns added the region controls, a fixed row order for a reproducible bootstrap, and fixed a header check that dropped a score |
| 1542249 | `04_deepfarm.sbatch chrombpnet_cpu Liver_Mature_Female 2 chr25` | completed in 11 min 1 s on cn-37 (16 CPUs): 2,924 SNPs |
| 1542258 | `04_deepfarm_compare.sbatch Liver_Mature_Female chrombpnet_cpu` | completed in 7 s: the chromosome 25 results |
| 1542267 | `04_deepfarm_compare.sbatch Liver_Mature_Female` (after jobs 1542225-1542229) | queued |
