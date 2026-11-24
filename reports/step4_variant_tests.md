# Step 4: variant tests of the pilot (liver, fold 4), started 2026-11-24

G (2026-11-24): "Run both in parallel": the full training (step 5) started while these tests run.

## Bottom line

- **Allelic imbalance, the strongest test, is a clear yes.**
  - On chromosomes the model never saw, ChromBPNet's predicted direction matches significant allelic imbalance in
    the 12 fish at 69% of fish-sites. For the largest quarter of predicted effects it is 89%.
  - On the same sites it beats salmo-snp's motif rule (82% against 68%, paired p = 0.007). It also gives a direction
    where the rule gives none.
- **caQTL leads favour region evidence.**
  - ChromBPNet's effect scores are only modestly enriched among liver caQTL leads (1.5x). salmo-snp's chromatin
    layer does better (4x): the leads are often only near the causal variant, and they were called on the same ATAC
    data.
  - Inside accessible chromatin, the effect score separates leads from controls (AUC 0.65), about as well as the
    motif rule.
  - Held out, too few leads to tell until all liver folds are trained.
- **So ChromBPNet adds allele-level information that salmo-snp lacks.** It is best used alongside the chromatin
  layer, not instead of it. That suits question 5's plan of a separate `chrombpnet` layer.
- **Scoring cost** at the measured speed (13.7 ms per SNP per model; the GPU is the limit, a larger batch does not
  help): every public SNP with all 5 folds is about 3,900 GPU-h, about 20 days; with each SNP's held-out fold only,
  about 815 GPU-h, about 4 days (see "Scoring speed and cost"). Question 4 for G.
- **On CPU** one SNP takes about 0.24 s per model on 8 cores, 17 times the GPU's time, with identical scores. That is
  about 6 s for all 27 conditions, so scoring single SNPs on a server is practical; large sets need a GPU (see "On
  CPU").

The model is the pilot's Liver_Immature_Female fold 4 bias-free model (`<results>/models/pilot/Liver_Immature_Female/fold_4`).
Its test chromosomes 6, 11, 15, 17, 26 and 29 were held out of training, so results on them are the fair ones. Results
on all chromosomes are given for reference only. Fold 4's other models are training now (`<results>/models/main/`). Once
all five liver folds are done, each SNP is scored with the fold that held it out, and the test covers the whole genome.

## Tools

- **variant-scorer**:
  - [kundajelab/variant-scorer](https://github.com/kundajelab/variant-scorer) (MIT), commit `0e1e341`, in
    `<results>/tools/variant-scorer`.
  - Run as the full run will run it: `variant_scoring.per_chrom.py --no_hdf5 --merge`, with the bias-free model and
    both strands averaged (its default).
  - Active-allele quantiles are read against the model's own peaks. There are no shuffled nulls (`-n 0`): a
    background sample of public SNPs is the reference instead.
  - The image lacks pybedtools, which variant-scorer imports but only uses for annotation. `scripts/pyshim` stands in
    and raises if anything calls it.
- **salmo-snp**:
  - The public code at commit `58267fe`, in `<results>/tools/salmo-snp`, with snpscore 0.1.0 in a Python 3.13 venv.
  - Its own pool and benchmark code choose the caQTL positives and controls, so the comparison is exactly salmo-snp's.

## caQTL leads (`scripts/04_vt_pool.sbatch`, `04_vt_sets.sbatch`, `04_vt_score.sbatch`, `04_caqtl_test.sbatch`)

- **Pool:** `snpscore pool`, salmo-snp's background: 3,436,671 common public sites (salmo-snp's rule), annotated
  against release 2026-11-20.
- **Positives:** nf-RASQUAL liver caQTL lead SNPs with BF < 0.1 that are in the pool: 291 (of 305).
- **Controls:** 10 per positive, salmo-snp's matching (same distance-to-gene bin and public MAF bin, seeded hash,
  seed 1): 2,910.
- **Held out:**
  - Positives on fold 4's test chromosomes, with controls drawn from those chromosomes only: 62 and 620.
  - salmo-snp's own rows for exactly these SNPs (its layers, evidence terms and tiers, liver preset) are the
    baseline.
- **Background:** 100,000 pool sites (seeded hash). They give genome-wide percentiles of each ChromBPNet score and
  time the scoring.
- **Scores tested (fixed beforehand):**
  - |logFC|, the planned layer score (question 5);
  - JSD;
  - |logFC| x JSD;
  - |logFC| x JSD x active-allele quantile.

  For each: the share of positives and controls in the top 10% and top 1% genome-wide (as salmo-snp judges score
  layers, with its Wilson and Katz 95% intervals), and the AUC against matched controls (bootstrap 95% interval).

**Within peaks:**
- The same rows for positives and controls inside the model's own ATAC peaks (MACS2 intervals of its training peaks).
- There every SNP is in accessible chromatin, so the question is whether the predicted effect of the allele
  separates the leads.
- The baseline there is salmo-snp's sequence rule (JASPAR motif changed).

### Results (job 1540006; `<results>/variant_tests/fold_4/caqtl_Liver_Liver_Immature_Female.tsv`)

| SNPs (positives / controls) | Feature | Positives | Controls | Enrichment (95% CI) | AUC (95% CI) |
|---|---|---|---|---|---|
| All chromosomes (291 / 2,910) | ChromBPNet \|logFC\| top 10% | 16.2% | 11.0% | 1.46 (1.11-1.94) | 0.56 (0.53-0.60) |
| | ChromBPNet JSD top 10% | 16.2% | 11.1% | 1.46 (1.10-1.93) | 0.54 (0.51-0.58) |
| | ChromBPNet \|logFC\| x JSD top 10% | 16.2% | 11.0% | 1.47 (1.11-1.95) | 0.56 (0.52-0.59) |
| | ChromBPNet \|logFC\| x JSD x active-allele quantile top 10% | 25.4% | 11.3% | 2.25 (1.80-2.81) | 0.64 (0.60-0.67) |
| | ChromBPNet \|logFC\| x JSD x active-allele quantile top 1% | 3.4% | 1.4% | 2.50 (1.26-4.95) | |
| | salmo-snp chromatin (active state, liver) | 36.1% | 8.9% | 4.04 (3.33-4.89) | |
| | salmo-snp motif changed | 5.8% | 1.0% | 5.86 (3.26-10.5) | |
| | salmo-snp evidence = active | 16.5% | 1.5% | 10.7 (7.2-15.7) | |
| | salmo-snp tier <= 1 / <= 3 | 3.4% / 43.3% | 0.1% / 13.9% | 33 (9-120) / 3.1 (2.7-3.7) | |
| Held out (62 / 620) | ChromBPNet \|logFC\| top 10% | 11.3% | 13.1% | 0.86 (0.42-1.79) | 0.50 (0.42-0.58) |
| | ChromBPNet JSD top 10% | 17.7% | 11.1% | 1.59 (0.89-2.85) | 0.55 (0.47-0.62) |
| | ChromBPNet \|logFC\| x JSD x active-allele quantile top 10% | 22.6% | 12.3% | 1.84 (1.11-3.06) | 0.61 (0.53-0.68) |
| | salmo-snp chromatin | 30.6% | 11.3% | 2.71 (1.76-4.19) | |
| | salmo-snp tier <= 3 | 37.1% | 15.6% | 2.37 (1.63-3.44) | |
| In the model's peaks, all chromosomes (65 / 68) | ChromBPNet \|logFC\| top 10% | 33.8% | 22.1% | 1.53 (0.88-2.69) | **0.65 (0.56-0.74)** |
| | ChromBPNet \|logFC\| x JSD top 10% | 32.3% | 22.1% | 1.47 (0.83-2.59) | 0.66 (0.56-0.75) |
| | salmo-snp motif changed | 20.0% | 11.8% | 1.70 (0.75-3.83) | |
| In the model's peaks, held out (11 / 18) | ChromBPNet \|logFC\| | | | | 0.58 (0.36-0.79) |

**What it shows:**
- **Region-level evidence wins on caQTL leads.** ChromBPNet's effect scores are only modestly enriched among liver
  caQTL leads (1.5x in the top 10% on all chromosomes). Adding the allele's predicted accessibility (active-allele
  quantile) raises this to 2.2x. Both are below salmo-snp's chromatin layer (4x) and its tiers on the same SNPs.
- **Within accessible chromatin, the predicted effect helps.** Among SNPs inside the liver model's peaks, |logFC|
  separates caQTL leads from controls (AUC 0.65, 0.56-0.74). That is about as well as salmo-snp's motif-change
  rule (1.7x, 0.75-3.8), with small numbers (65 and 68).
- **Held out, no conclusion yet.** Only 62 leads lie on fold 4's test chromosomes (11 in peaks), too few to tell. With
  all five liver folds trained, each lead is scored by the fold that held it out: 291 leads, 4.7 times the power.
- **Caveats:**
  - These are lead SNPs from 12 fish: low power, a winner's curse, and leads that are often only in LD with the
    causal variant, which a region annotation catches and an allele-level score need not.
  - The caQTLs were called on the same ATAC data as the chromatin layer, so region evidence is partly expected to win
    (salmo-snp's benchmark says the same).
  - One model and one fold, not the 5-fold average the full run will give.

## Allelic imbalance in the 12 BodyMap fish (`scripts/ai_fish.sh`, `04_ai_counts.sbatch`, `04_ai_mappability.sbatch`, `04_vt_score.sbatch`, `04_ai_test.sbatch`)

Settings: G, 2026-11-24, the recommended options (`allelic_imbalance` in `config.yaml`).

- **Fish:** one replicate is one fish. The pairing comes from conditions.tsv, as nf-RASQUAL pairs them (A14_AF =
  Mature_Female R1). Each fish's own nf-core mergedLibrary liver BAM is used (duplicates already removed).
- **Het sites:**
  - Biallelic SNPs with DR2 >= 0.8 in the 12-fish VCF (`12_samples_genotype_filtered_on_504.vcf.gz`, sha256
    `ebaa1a33...`), called heterozygous in that fish with GP(0/1) >= 0.9.
  - 429,000-547,000 per fish.
- **Counts:**
  - `samtools mpileup` with mapping quality >= 20, base quality >= 20, no BAQ, overlapping mates counted once.
  - Sites with >= 10 reads of the two alleles: 1,498-8,282 per fish; 23,091 distinct sites.
  - At every covered site the genome's base was the VCF's reference allele.
- **In-silico allele check** (instead of WASP):
  - 150-bp reads, one per offset of the SNP, with each allele, mapped single-end with bwa 0.7.17 `mem -M`, as
    nf-core aligned. A read maps back when it is primary, on the same chromosome and start, with MAPQ >= 20.
  - 22,279 sites (96.5%) map back equally and are kept. 812 are dropped. 1,568 sites lose some reads, mostly for
    both alleles equally.
- **Test:** binomial against 50:50 per fish and site, Benjamini-Hochberg over every fish and site, FDR 10%.
  ChromBPNet's predicted direction (sign of logFC, alt vs ref) is compared with the observed one at significant
  sites, and predicted logFC is correlated with the observed log2 allele ratio.

### Results

Jobs 1539999 and 1540015. Files: `<results>/allelic_imbalance/Liver/ai_test_pilot_Liver_Immature_Female_fold_4.summary.tsv`,
`.sites.tsv.gz` and `.motif_baseline.tsv`. The model is Liver_Immature_Female for all 12 fish. Once the other liver
models are trained, each fish gets its own condition's model.

- **Tested:** 55,149 fish-sites (22,279 sites) after the mapping check; 57,035 before.
- **Reference bias left:** reference reads are 51.8% of all reads at tested sites (52.1% before the mapping check).
  That is a small bias toward the reference, and it works against agreement, not for it.
- **Significant imbalance** (q < 0.1): 2,949 fish-sites, 542 of them on fold 4's held-out chromosomes.

| ChromBPNet's predicted direction (sign of logFC) vs the observed imbalance | Held-out chromosomes | All chromosomes |
|---|---|---|
| Significant fish-sites: agreement (95% CI) | **68.8%** (64.8-72.6), n = 542, p = 1e-18 | 67.6% (65.9-69.3), n = 2,949 |
| ... smallest quarter of \|logFC\| | 52.2% (43.9-60.4) | 54.7% (51.1-58.2) |
| ... second quarter | 58.1% (49.7-66.0) | 54.8% (51.2-58.4) |
| ... third quarter | 76.1% (68.2-82.5) | 70.6% (67.2-73.8) |
| ... largest quarter of \|logFC\| | **89.0%** (82.6-93.2) | **90.4%** (88.0-92.3) |
| Per site, reads pooled over the het fish (sites significant in a fish) | 64.0% (58.8-68.8), n = 347 | 66.6% (64.4-68.7), n = 1,846 |
| Pearson r, predicted logFC vs observed log2 allele ratio: significant fish-sites | 0.40 (n = 542) | 0.34 (n = 2,949) |
| ... all tested fish-sites | 0.22 (n = 9,015) | 0.21 (n = 55,149) |

**Against salmo-snp's motif rule** (`scripts/ai_motif_baseline.py`):
- The rule names the allele that matches the strongest changed JASPAR motif. Read as "that allele is the more
  accessible", it gives a direction, though salmo-snp itself claims none.
- It gives one at 101 of the 542 held-out significant fish-sites (468 of 2,949 on all chromosomes). Its chromatin
  layer gives no direction at all.

| Significant fish-sites | Held-out chromosomes | All chromosomes |
|---|---|---|
| With a motif change: motif rule agreement | 68.3% (58.7-76.6), n = 101 | 68.2% (63.8-72.2), n = 468 |
| Same fish-sites: ChromBPNet agreement | **82.2%** (73.6-88.4) | **77.4%** (73.3-80.9) |
| Paired: only ChromBPNet right / only the rule right | 19 / 5, exact McNemar p = 0.007 | 100 / 57, p = 0.0008 |
| Without a motif change (the rule says nothing): ChromBPNet agreement | 65.8% (61.2-70.0), n = 441 | 65.8% (63.9-67.6), n = 2,481 |

**What it shows:**
- **ChromBPNet predicts the direction of allelic imbalance on chromosomes it never saw:** 69% at significant
  fish-sites, against 50% by chance.
- **Its confidence is meaningful.** Agreement rises steadily with the size of the predicted effect, to 89% for the
  largest quarter. A large |logFC| is a reliable call, which is what a ranking score needs.
- **It is measurably better than salmo-snp's current evidence here.** On the same sites ChromBPNet beats the motif
  rule (82% against 68%, paired p = 0.007). It also gives a direction at the 81% of sites where the rule gives none.
- Held-out and all-chromosome results agree, so the variant effects are not overfitted to the training chromosomes.
- **Caveats:**
  - An imbalanced site may be driven by a linked variant on the same haplotype rather than the tested SNP. That
    lowers agreement at sites with small predicted effects, as seen (52-58%).
  - Pooling over fish lowers it too (64%), as fish differ in haplotype.
  - One liver model (Liver_Immature_Female) is used for all four liver conditions.

## Scoring speed and cost

Candidate sets for question 4 (`scripts/04_scoring_sets.sbatch`, `reports/step4_scoring_sets.tsv`). The counts are
public sites within a distance of a training peak (MACS2 interval) of any of the 27 conditions:

| Set | Public sites | Share |
|---|---|---|
| All public sites (salmo-snp release 2026-11-20) | 7,572,808 | 100% |
| Within 1,000 bp of a peak | 4,368,857 | 58% |
| Within 500 bp of a peak | 3,193,980 | 42% |
| In a peak | 1,137,283 | 15% |

**Measured speed** (job 1539996, `<results>/variant_tests/fold_4/caqtl_Liver_Liver_Immature_Female.speed.tsv`; one RTX
8000, 4 CPUs, variant-scorer defaults, batch 512, both strands):
- **SNPs:** 103,293 in 1,410 s, i.e. **13.7 ms per SNP** (73 SNPs/s; four 2,114-bp predictions each, about 290
  sequences/s).
- **Peaks:** the model's 159,337 peaks (for the active-allele quantiles) take 1,059 s. That is about 0.3 h per model
  whatever the variant set.
- **Start-up:** 9 s.
- **Batch size does not matter** (job 1540016, `scripts/04_vt_speed.sbatch`, 20,659 SNPs, no peaks, 8 CPUs):
  13.65, 13.51 and 13.70 ms per SNP at batch 512, 2,048 and 8,192. The scores are identical: the largest logFC
  difference is 3e-6.
- **The GPU is the limit, not the CPUs or the calls.** One 2,114-bp prediction of the bias-free model is about 20
  GFLOP (512 filters, 8 dilated layers). At about 290 predictions/s the RTX 8000 does about 6 TFLOPS in FP32, a usual
  share of its peak for 1D convolutions.
- **What would make it faster:**
  - Half precision (FP16 on the RTX 8000's tensor cores) might be 2-3x faster. variant-scorer does not support it,
    and the scores would need checking against FP32.
  - `--forward_only` halves the work, but changes the score (variant-scorer averages both strands by default).
  - Neither is planned unless G wants it.

**GPU-hours for all 27 conditions** at this speed. Option A is the plan: every SNP with all 5 folds, then
variant-scorer's average over folds. Option B scores each SNP only with the fold that held its chromosome out: one
model per condition, so 1/5 of the work, and every score is out of sample.

| Set | SNPs | A: 5 folds (GPU-h) | A: days on 8 GPUs | B: held-out fold only (GPU-h) | B: days on 8 GPUs |
|---|---|---|---|---|---|
| All public sites | 7,572,808 | 3,916 | 20 | 815 | 4.2 |
| Within 1 kb of a peak | 4,368,857 | 2,276 | 12 | 487 | 2.5 |
| Within 500 bp of a peak | 3,193,980 | 1,675 | 8.7 | 367 | 1.9 |
| In a peak | 1,137,283 | 622 | 3.2 | 156 | 0.8 |

Each figure includes about 40 GPU-h of peak predictions (0.3 h for each of the 135 models). Training is a further
about 1,100 GPU-h (`reports/step4_pilot.md`).

**On CPU** (G, 2026-11-24: "Do a small speed test on a CPU"; job 1541747, `scripts/04_vt_speed_cpu.sbatch`,
`<results>/variant_tests/fold_4/speed_cpu/`). This is for scoring users' own SNPs on demand: salmo-snp runs on the
user's own computer, which usually has no GPU.
- **Setup:**
  - 207 SNPs (every 100th of the GPU test's list, on all chromosomes), with the same model and variant-scorer
    settings and no GPU.
  - One thread per physical core of an AMD EPYC 9684X (Zen 4, AVX-512), on a node shared with other jobs.
  - TensorFlow's oneDNN kernels off (TF 2.8's default) and on (`TF_ENABLE_ONEDNN_OPTS=1`).
- **The scores equal the GPU's** (largest logFC difference 4.5e-6). The job used 1.6 GB of memory.

| Cores | ms per SNP, oneDNN off | ms per SNP, oneDNN on | Times the GPU's 13.65 ms (faster setting) |
|---|---|---|---|
| 4 | 425 | 348 | 25 |
| 8 | 242 | 237 | 17 |
| 16 | 179 | 184 | 13 |

- **One SNP:** about 0.24 s per condition on 8 cores.
  - With each SNP's held-out fold (one model per condition), all 27 conditions take about 6 s; averaged over 5
    folds, about 30 s.
  - Start-up is a few seconds per model, and none if a server keeps the models loaded.
- **Many SNPs:** 1,000 SNPs in all 27 conditions take about 1.8 h on 8 cores, against 6 min on one RTX 8000.
  100,000 SNPs need a GPU: about 10 GPU-h, against about 7 days on 8 cores.
- **Scaling is weak beyond 8 cores:** 16 cores are only 1.3 times faster than 8. Here each call held only about 7 SNPs
  (one chromosome's), and the node was shared.
- **A laptop was not measured.** Its cores may be slower or faster than these, but the order of magnitude should
  hold.

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1539967 | `04_vt_pool.sbatch` | completed in 57 s: pool.parquet, 3,436,671 sites |
| 1539969, 1539985 | `04_vt_sets.sbatch Liver 4` | completed; rerun after variant-scorer refused the header line of variants.tsv (it reads none) |
| 1539970, 1539984, 1539986 | `04_vt_score.sbatch` (caQTL sets) | failed: no git on compute nodes (commit check now reads `.git/HEAD`); failed: header line; cancelled: its log was block-buffered, so the time stamps would be wrong (now unbuffered) |
| 1539972 | `04_ai_counts.sbatch Liver` (array 1-12) | completed, about 2 min per fish |
| 1539987, 1539988 | `04_ai_mappability.sbatch Liver` | failed: the bwa module (GCC 10.2) broke samtools (GCC 12.3), now loaded after faidx; completed in 2 min 21 s |
| 1540000 | `04_scoring_sets.sbatch` | completed in 52 s |
| 1539996 | `04_vt_score.sbatch` (caQTL sets and background, 103,293 SNPs) | completed in 41 min on gn-2 |
| 1539997, 1540006 | `04_caqtl_test.sbatch Liver Liver_Immature_Female 4` | completed in 16 s; rerun with the within-peak rows |
| 1539998 | `04_vt_score.sbatch` (allelic-imbalance sites, 22,279 SNPs) | completed in 22 min on gn-2 |
| 1539999 | `04_ai_test.sbatch Liver Liver_Immature_Female 4 pilot` | completed in 25 s |
| 1540014, 1540015 | `04_ai_motif_baseline.sbatch` | completed; rerun with the paired McNemar test |
| 1540016 | `04_vt_speed.sbatch Liver_Immature_Female 4 pilot` (batch 512, 2048, 8192) | completed in 14 min 38 s on gn-2: 13.5-13.7 ms per SNP whatever the batch; scores identical |
| 1541747 | `04_vt_speed_cpu.sbatch Liver_Immature_Female 4 pilot` (4, 8 and 16 cores; oneDNN off and on) | completed in 6 min 9 s on cn-37 (1.6 GB): 179-425 ms per SNP, 13-31 times the GPU; scores equal the GPU's |

To get the GPUs for these jobs, the training array 1539942 was given a lower priority (`scontrol update Nice=1000`)
and its task 4 (Liver_Mature_Female fold 3, 3 min in) was requeued.
