# Results

What salmo-chrombpnet found, as of 11 December 2026. It covers the 14 ChromBPNet models of Atlantic salmon chromatin
accessibility, how well they predict accessibility and SNP effects, what went to salmo-snp, and the rainbow trout pilot.
Each section names the step report that holds the details (jobs, files, settings). `AGENTS.md` holds the plan and the
decisions.

Figures 1-4 are made from the benchmark tables in `<results>/benchmark/results/` by `scripts/results_figures.py`
(`scripts/27_results_figures.sbatch`, job 1583382). The same job writes every number the figures show, with intervals
and counts, to `<results>/report/figures.tsv`. The trout figures are step 15's. All figures are in `reports/figures/`.

## In short

- **14 models, 70 fold models.** One ChromBPNet model was trained for each of these parts of AQUA-FAANG's salmon
  ATAC-seq:
  - six BodyMap tissues: gill, liver, brain, testis, ovary and muscle;
  - three head kidney treatments, in vivo (ImmunoMap);
  - five embryo stages (DevMap).

  Each model is five fold models, and each fold holds out whole chromosomes. All of them use one standard Tn5 bias
  model per fold.
- **Accessibility.** On chromosomes a fold model never saw, its predicted counts in peaks correlate with the observed
  counts at r 0.60-0.67. The bias model alone gets -0.10 to 0.25 (figure 1). The motifs the models learned include
  the known regulators of liver, brain, testis and muscle, and an interferon-response motif (IRF) in head kidney after
  poly(I:C) (section 2).
- **SNP effects.** The 12 genotyped BodyMap fish show which allele their own ATAC reads favour at heterozygous sites. At
  the sites where that imbalance is significant, the model predicts the favoured allele at 70% of sites in liver and 62%
  in brain and muscle. For the largest quarter of predicted effects this rises to 88% in liver and 80% in brain
  (figure 2).
  - Each tissue's own model does best on its own sites, except in testis; in ovary it ties with the Testis model
    (figure 3).
  - ChromBPNet does better than DeepFARM on this test. In liver it is right at 70% of sites against DeepFARM's 60%.
    On chromosomes 21 and 25, which DeepFARM did not train on, it is right at 72% against 55%.
- **caQTL and eQTL leads** differ from matched control SNPs mostly by where they are, not by the allele's predicted
  effect (figure 4). Predicted openness alone, with no allele, separates caQTL leads from controls better than
  ChromBPNet's |logFC|. Gill eQTL SNPs fine-mapped as likely barely differ from unlikely SNPs of the same genes: AUC
  0.52 with every model. These eQTL results are internal.
- **Handed to salmo-snp:**
  - every model's scorer and its shuffled nulls for p-values;
  - every model's effects, with p-values, on the 1,581,477 public SNPs that lie in a training peak of any model;
  - every model's contribution-score track: a bigWig of how much each base of its training peaks contributes to the
    predicted accessibility.

  The scores are salmo-snp's `chrombpnet` layer from release atlantic_salmon-Ssal_v3.1-2026-12-07. The tracks went to
  salmobase on 11 December, in each release's `tracks/`; salmo-snp has yet to show them (section 7).
- **Rainbow trout.** The salmon Liver and Brain models predict trout accessibility about 95% as well as salmon's: counts
  r 0.62 on trout peaks against 0.66 on held-out salmon peaks (section 8).
- **Compute:** 1,926 GPU-hours, and 43,820 CPU-hours for the public SNP scores that ran on CPU nodes (section 9).

## 1. The models (steps 1-5; `reports/step5_tissue_models.md`)

| Model | Data | Conditions | Libraries | Reads (M) | Training peaks | Counts r, held out | Bias model alone | Fold agreement |
|---|---|---|---|---|---|---|---|---|
| Gill | BodyMap gill, 2026 libraries | 3 | 6 | 231 | 212,433 | 0.604 | 0.032 | 0.674 |
| Liver | BodyMap | 4 | 12 | 576 | 392,222 | 0.646 | 0.146 | 0.749 |
| Brain | BodyMap | 4 | 12 | 641 | 275,643 | 0.652 | 0.071 | 0.774 |
| Testis | BodyMap | 2 | 6 | 242 | 263,642 | 0.666 | 0.133 | 0.666 |
| Ovary | BodyMap | 2 | 6 | 275 | 441,527 | 0.662 | 0.017 | 0.716 |
| Muscle | BodyMap | 4 | 12 | 530 | 624,196 | 0.601 | -0.096 | 0.591 |
| Head kidney, pbs | ImmunoMap | 1 | 6 | 238 | 144,326 | 0.664 | 0.189 | 0.696 |
| Head kidney, polyIC | ImmunoMap | 1 | 6 | 251 | 149,491 | 0.667 | 0.230 | 0.721 |
| Head kidney, vibrio | ImmunoMap | 1 | 6 | 220 | 130,987 | 0.667 | 0.229 | 0.717 |
| Late blastulation | DevMap | 1 | 3 | 80 | 91,294 | 0.631 | 0.252 | 0.780 |
| Mid gastrulation | DevMap | 1 | 3 | 86 | 87,681 | 0.641 | 0.214 | 0.758 |
| Early somitogenesis | DevMap | 1 | 3 | 64 | 124,487 | 0.629 | 0.157 | 0.754 |
| Mid somitogenesis | DevMap | 1 | 3 | 57 | 123,990 | 0.608 | 0.144 | 0.760 |
| Late somitogenesis | DevMap | 1 | 3 | 52 | 125,576 | 0.620 | 0.153 | 0.781 |

What the columns mean:

- **Conditions:** the AQUA-FAANG conditions merged into the model. Liver, brain and muscle merge two sexes at two
  maturities, and the gonads are split by sex (`models.tsv`).
- **Libraries and reads:** the replicates used and their reads, as listed on each model card.
- **Counts r, held out:** the Pearson r between predicted and observed log counts in the test peaks of each fold's
  held-out chromosomes, as the mean of five folds. Figure 1a shows the folds, and each release's `qc.tsv` lists them.
- **Bias model alone:** the same measure for the Tn5 bias model, which knows only the enzyme's sequence preference.
- **Fold agreement:** the mean Pearson r of predicted logFC on 11,715 SNPs, over the 10 pairs of fold models
  (figure 1b).

![Figure 1](figures/fig1_models.png)

**Figure 1.** (a) Every model predicts accessibility on chromosomes its fold models never saw (r 0.60-0.67), far above
what Tn5's sequence preference alone gives. (b) The five fold models of a model agree on SNP effects at r 0.59-0.78.
Muscle agrees least and the embryo models most.

- **Tn5 bias.** In 12 of the 14 models the bias-free models show no Tn5 footprint in any fold. Ovary (all five folds)
  and Muscle (four of five) kept part of Tn5's sequence preference. In their fold 4, 22% and 30% of the TF-MoDISco motif
  instances are Tn5-like, against 0-4% in the other models. Their cards warn that SNPs that make or break a Tn5-like
  sequence may get spurious effects (`reports/step12_card_trust.md`).
- **Ss4R leakage.** A test chromosome's duplicated partner from the salmonid genome duplication can sit in the training
  set, but this did not inflate the scores. In test regions of LORe blocks, the most similar duplicates, the counts r
  differs from that in test regions with no partner by -0.07 to +0.02 (each model's mean over its folds). The
  difference's confidence interval is above zero in 5 of the 70 fold models and below zero in 16
  (`reports/step4_pilot.md`, and the step 5 and step 6 reports).
- **One model per tissue.** Merging a tissue's conditions into one model was checked against per-condition models in
  liver. On 2,240 significant allelic-imbalance sites, the merged Liver model predicts the observed direction at 70.8%,
  against 66.9% for Liver_Mature_Female's own model (exact McNemar p 0.0004; `reports/step6_benchmark.md`).
- **How far to trust each model**, as its card puts it:
  - Liver: the best supported model.
  - Brain: well supported for large effects.
  - Muscle: the weakest model in accuracy and fold agreement, and it kept part of Tn5's bias; yet it agrees with
    muscle's allelic imbalance.
  - Ovary: promising, but its test rests on 82 sites, and it kept part of Tn5's bias.
  - Testis: the weakest support, close to chance except for the largest effects.
  - Gill: predicts gill accessibility fairly well, but its SNP effects are untested, because the gill libraries were
    too shallow for the allelic-imbalance test and there is no gill caQTL set.
  - The head kidney and embryo models predict their own accessibility well, but their SNP effects can't be tested in
    their own tissue. On liver and brain allelic imbalance they are right more often than chance, but less often than
    those tissues' own models.

## 2. What the models learned (`reports/step5_tissue_models.md`, `reports/step6_benchmark.md`)

TF-MoDISco was run on the contribution scores of 30,000 test peaks of fold 4. The table lists the largest motifs,
largest first, among the 12 largest patterns whose best TOMTOM match has q < 0.05. The step reports call out the
regulators in bold as the ones expected in that tissue. Each release's `motifs_fold4.txt` has every pattern with its
matches.

| Model | Largest motifs, by their best known match |
|---|---|
| Gill | SP/KLF, CTCF, ETS, NFY, grainyhead (GRHL1, GRHL2), p53 family, Tn5-like |
| Liver | CTCF, NFY, **HNF4**, SP/KLF, **FOXA**, NFI, VEZF1/MAZ, ETS, ZNF384 |
| Brain | CTCF, VEZF1/MAZ, NFY, **NEUROD1**, **RFX**, SP/KLF, NFI, Tn5-like, NRF1 (**ASCL1** a weak match) |
| Testis | SP/KLF, CTCF, SP2, NFY, **NR5A2**, **DMRT** |
| Ovary | SP/KLF, CTCF, NR5A2, Tn5-like, NFY, TAL1, ETS, ONECUT, NFI |
| Muscle | SP/KLF, Tn5-like (two patterns), **MYOG**, CTCF, **SIX1**, NFI, **MEF2**, FOX |
| Head kidney, pbs | ETS, CTCF, SP/KLF, NFY, CEBP, a DNase I bias motif |
| Head kidney, polyIC | ETS, CTCF, EGR, ATF/AP-1, NFY, ZNF384, CEBP, **IRF**, ATF4 |
| Head kidney, vibrio | ETS, SP/KLF, CTCF, NFY, BACH2, ONECUT, USF, IRF |
| Late blastulation | SP/KLF, CTCF, NFY, AP-1, T-box, ETS, NRF1, SOX |
| Mid gastrulation | CTCF, SP/KLF, NFY, CTCFL, AP-1, ETS, SOX, NRF1, USF, ZNF143 |
| Early somitogenesis | CTCF, SP/KLF, NFY, AP-1, ETS, ZNF143, NRF1, USF |
| Mid somitogenesis | SP/KLF, CTCF, NFY, ZNF320, NR2F, ETS, AP-1, ZNF143 |
| Late somitogenesis | SP/KLF, CTCF, NFY, bHLH, AP-1, ETS, ZNF331, NRF1, NR2F |

IRF makes up 2.0% of polyIC's motif instances, against 1.6% in vibrio and 1.3% in pbs. This fits the interferon
response that poly(I:C) causes.

## 3. SNP effects against measured allele effects (`reports/step4_variant_tests.md`, `reports/step6_benchmark.md`)

### Allelic imbalance in the genotyped fish (the main test)

How the test works:

- Each BodyMap library comes from one of the 12 genotyped fish. At the sites where that fish is heterozygous, its ATAC
  reads of each allele are counted.
- Sites where the two alleles map unequally in an in-silico check are dropped. Each fish and site with at least 10
  reads is tested with a binomial test against 50:50, and the significant ones are those at 10% FDR over all fish and
  sites.
- Every site is scored by the fold model that held its chromosome out. The predicted direction is the sign of logFC,
  and it is compared with the allele the reads favour.

| Model | Fish | Fish-sites tested | Significant | Direction right (95% CI) | Largest quarter of \|logFC\| | Pearson r, significant sites | DeepFARM, direction right |
|---|---|---|---|---|---|---|---|
| Liver | 12 | 55,149 | 2,949 | 0.701 (0.684-0.717) | 0.885 | 0.355 | 0.597 |
| Brain | 12 | 134,748 | 5,769 | 0.619 (0.606-0.631) | 0.798 | 0.205 | no brain ATAC |
| Muscle | 12 | 13,985 | 282 | 0.617 (0.559-0.672) | 0.742 | 0.241 | 0.511 |
| Ovary | 6 | 13,525 | 82 | 0.671 (0.563-0.763) | 0.667 | 0.208 | 0.524 |
| Testis | 5 | 12,183 | 336 | 0.545 (0.491-0.597) | 0.655 | 0.135 | 0.542 |
| Gill | 6 | 1,899 | 10 | 0.500 (0.237-0.763) | (3 sites) | 0.150 | 0.500 |

Notes on the table:

- Testis leaves out one library: fish A22's mature testis library doesn't match A22's genotypes
  (`reports/step6_benchmark.md`).
- The gill libraries are too shallow for the test: 10 significant sites.
- Each model is scored on its own sites. Figure 3 scores each tissue's sites with all 14 models.

![Figure 2](figures/fig2_ai_by_effect.png)

**Figure 2.** The larger the predicted effect, the more often its direction is right. In liver it rises from 58% of the
smallest quarter of predicted effects to 88% of the largest, and in brain from 53% to 80%. Muscle and testis rise too,
from smaller sets of sites. Ovary has about 20 sites per quarter, too few to show a trend.

![Figure 3](figures/fig3_ai_tissue.png)

**Figure 3.** The tissue's own model is the best predictor of its sites in liver (0.70; the next best, 0.59), brain
(0.62 against 0.58) and muscle (0.62 against 0.57). In ovary it ties with the Testis model (0.67). In testis four other
models do slightly better than its own (0.55-0.58 against 0.54), so the Testis model's allele effects have the weakest
support.

- **Against DeepFARM**, the published salmon model of the same tissues' ATAC (`reports/step4_deepfarm.md`):
  - DeepFARM held out chromosomes 21 and 25, and ChromBPNet holds out every site's chromosome by fold. On those two
    chromosomes the Liver model predicts the favoured allele at 72% of 116 significant fish-sites and DeepFARM at 55%
    (exact McNemar p 0.011).
  - Over all chromosomes, ChromBPNet is ahead in liver (70% against 60%, p 8e-20), muscle (62% against 51%) and
    ovary (67% against 52%), and level in testis (54% both).
  - The pilot found the same on chromosome 25 alone: 79% against 48%.

### caQTL leads

The caQTL leads come from the 12 BodyMap fish, with 10 matched controls per lead (`reports/step4_deepfarm.md`, step 6).
Gonad caQTLs are scored with both gonad models.

![Figure 4](figures/fig4_caqtl.png)

**Figure 4.** ChromBPNet's |logFC| separates caQTL leads from matched controls weakly: AUC 0.47-0.57 over all leads,
and 0.44-0.61 inside the model's training peaks. Predicted openness with no allele at all does better: 0.63-0.68 over
all leads, and 0.58-0.67 inside the peaks. DeepFARM's |delta| falls between the two. So a lead differs from its
controls mostly by lying in open chromatin, which salmo-snp's chromatin layer already captures. Liver is the one model
whose |logFC| is clearly above chance inside peaks: 0.61 (0.54-0.68). variant-scorer's integrative score, which
includes how open the active allele is predicted to be, reaches 0.65 there, about the level of openness alone.

### Synchrosmolt gill eQTLs (internal)

The data are the fine-mapped gill eQTLs of 2,732 fish (github.com/celiand/eQTL_WGD_salmo). The test compares likely
causal SNPs (posterior probability >= 0.9) with unlikely ones in the same 765 genes. The repository has no licence, so
these results stay internal until its authors agree (`reports/step6_benchmark.md`).

- Every model's |logFC| gives an AUC of 0.515-0.530. Gill's is 0.523 (0.515-0.534).
- For Gill, predicted openness without an allele gives 0.559, and DeepFARM 0.547.
- **LD-expanded test** (run 8 December): each fine-mapped SNP becomes a block of the parent SNPs in strong LD with it,
  since the fine-mapping saw only imputed SNPs. This gave no gain: the largest |logFC| in a block has AUC 0.504
  (0.480-0.530), and the fine-mapped SNP alone 0.524.
- So the fine-mapped SNP is usually a marker for a variant the eQTL analysis never tested. A fair test would need the
  authors' fine-mapping run again on offspring genotypes imputed to the parents' SNPs.

### Fold agreement and the mean of five

- The five fold models of a model agree on SNP effects at r 0.59-0.78 (figure 1b).
- For Gill, each SNP's held-out fold agrees with the mean of the other four at r 0.77, and on the sign at 73% of SNPs.
- salmo-snp's layers use the mean of the five fold models (salmo-snp DECISIONS #81 and #82). The scorer still offers
  each SNP's held-out fold model.

## 4. P-values against a shuffled null (`reports/step11_significance.md`)

- **How the nulls were made:** every fold model has a null of 1,000,000 dinucleotide-shuffled variants, made by
  variant-scorer as Marderstein, Kundu et al. made theirs (bioRxiv 2025,
  [doi:10.1101/2025.02.18.638922](https://doi.org/10.1101/2025.02.18.638922); Nat Genet 2026,
  [doi:10.1038/s41588-026-02619-6](https://doi.org/10.1038/s41588-026-02619-6)).
- **How a SNP's p-value is computed:** p = (null scores at least as extreme + 1) / (N + 1). With the mean of five,
  the five folds' p-values are combined by their geometric mean, which is the more conservative choice.
- **What it ranks against:** a p-value ranks a SNP against shuffled sequence, not against other real SNPs.
- **Results on 100,000 random public SNPs**, each scored by its held-out fold: 1.3-2.7% have |logFC| P < 0.01 in the
  first five models with nulls (Gill, Liver, Brain, Testis, Ovary). With the mean of five it is 0.6-1.5%. Each
  release's `scorer/null.npz` holds its five nulls.

## 5. Every public SNP, precomputed for salmo-snp (`reports/step13_public_snps.md`)

**What was scored:**

- The release: salmo-snp atlantic_salmon-Ssal_v3.1-2026-11-26, which has 9,287,918 distinct single-base SNPs.
- Stage 1 took the 1,581,477 SNPs that lie in a training peak of at least one model and scored each with all 14 models
  and all five folds.
- Each release's `scores/` holds the results in salmo-snp's per-variant format (from the mean of five), plus a Parquet
  file with every fold's scores and p-values.

| Model | SNPs in its own peaks | \|logFC\| P < 0.01, all / in its peaks | P < 0.05, all |
|---|---|---|---|
| Gill | 216,586 | 0.86% / 1.32% | 3.71% |
| Liver | 441,902 | 0.77% / 1.59% | 3.80% |
| Brain | 416,479 | 0.92% / 1.48% | 4.59% |
| Testis | 365,925 | 0.69% / 1.12% | 3.26% |
| Ovary | 529,642 | 0.78% / 1.04% | 3.78% |
| Muscle | 824,255 | 0.84% / 0.86% | 3.94% |
| Head kidney, pbs | 199,590 | 0.72% / 1.57% | 3.34% |
| Head kidney, polyIC | 197,996 | 0.69% / 1.61% | 3.17% |
| Head kidney, vibrio | 191,485 | 0.69% / 1.69% | 3.19% |
| Late blastulation | 180,001 | 0.67% / 1.31% | 3.32% |
| Mid gastrulation | 218,294 | 0.78% / 1.39% | 3.74% |
| Early somitogenesis | 190,452 | 0.71% / 1.36% | 3.63% |
| Mid somitogenesis | 201,617 | 0.71% / 1.18% | 3.51% |
| Late somitogenesis | 194,318 | 0.79% / 1.17% | 3.84% |

**Checks:** each model's files match its step 11 scores of the same SNPs (logFC within 1e-5). The SNPs scored on GPU
and on CPU nodes agree as closely as two GPU runs do.

**Where it stands:** all 14 have been on salmobase since 7 December, and salmo-snp shows them as its `chrombpnet` layer
from release atlantic_salmon-Ssal_v3.1-2026-12-07. Stage 2, the release's other 7.7 million SNPs, waits for G's
decision. It would take about 2,181 GPU-hours, or part of that on the CPU nodes.

## 6. Scoring other SNPs (`reports/step7_scorer.md`)

- `scripts/chrombpnet_predict.py` scores any SNP on Ssal_v3.1 with a released model. It runs ONNX copies of the fold
  models, so it needs no TensorFlow, and it works on a laptop CPU or a GPU.
- Its scores equal variant-scorer's on each release's test SNPs. The ONNX models differ from the Keras ones by about
  1e-6.
- On Orion's CPU nodes, 16 cores score 1,000 SNPs in about 3 minutes. On 8 cores of an AMD EPYC 9684X, one SNP
  takes about 0.24 s per model (job 1541747), or about 3.5 s for all 14 with the models kept loaded: fast enough for
  salmo-snp's server to score a SNP on demand.
- Every release carries the scorer and its reference files: peak predictions for the active-allele quantile, random
  public SNPs for percentiles, and the nulls for p-values. The README explains how to use it.

## 7. Contribution-score tracks (`reports/step14_tracks.md`)

**What a track is:** per-base contribution scores of each model's counts head over its training peaks, with each peak
scored by the fold that held its chromosome out (DeepSHAP, 20 dinucleotide shuffles). Each model gets one bigWig, for
salmobase's trackhub and salmo-snp's locus browser. A track shows which reference bases matter, not what another
allele would do.

- **All 14 done** (10 December, 22:50): 351 tasks of up to 10,000 peaks, 285 GPU-hours (0.32 s a peak). Other jobs
  left this project only three GPUs for most of 10 December, so the last tasks ended about 11 hours later than first
  planned.
- **Peaks:** the tracks hold 3,187,486 of the 14 models' 3,187,495 training peaks. Each of the other 9 lies too close
  to a chromosome start for its 2,114-bp window: one each in Gill, Liver, Testis, Ovary, Muscle and the three head
  kidney models, all at the start of chr15, and one in LateSomitogenesis at the start of chr6.
- **Size:** 23.3 GB of bigWigs, from 0.73 GB (MidGastrulation) to 3.98 GB (Muscle).
- **Checks** on each track:
  - its checksum;
  - its peaks, bases and chromosomes (1-29, with the genome's sizes);
  - the strongest peak of fold 0's first chunk has a value at all 500 bases around its summit;
  - the middle of the longest gap between chr1 peaks has none.

  On Gill's first chunk our bigWig writer matched ChromBPNet's own at all 18.8 million positions.
- **Values** are small: in every model 98% of them lie between -0.008 and 0.018. The lowest values differ by group:
  -0.44 to -0.72 in the six BodyMap models, -0.07 to -0.16 in the head kidney models and the first two embryo stages,
  and about -0.2 in the three somitogenesis stages.
- **On salmobase** (11 December): each release's `tracks/` holds the bigWig, its checksum and a README on reading and
  loading it. The rest of each release is unchanged except its card, which gains a line on the track and names the
  new code commit. The tracks are not yet in salmobase's trackhub or in salmo-snp's locus browser.

## 8. Rainbow trout (`reports/step15_crossspecies.md`)

The salmon Liver and Brain models were run on rainbow trout, using AQUA-FAANG's trout BodyMap ATAC. The trout data
were never used in training.

- **Test 1, how open trout peaks are.** Predicted against observed counts at 30,000 peaks gives counts r 0.624 for
  Liver and 0.615 for Brain. Only folds that never saw the salmon ortholog were used. On held-out salmon peaks the r is
  0.659 and 0.655, so the trout r is about 95% of it.
- **Test 2, which copy is open.** In copy pairs where one copy is open in the tissue and the other is not, the model
  picks the open copy of a trout duplicate pair at 0.665 (Liver) and 0.716 (Brain) balanced accuracy. For the two
  salmon copies it is 0.688 and 0.707. A GC-content baseline gets 0.53-0.55, and each tissue's own model beats the
  other on every pair type.
- **Predicted tracks over one 10-Mb region and its trout ortholog:**
  - At peaks, the predicted trout tracks match trout data as well as salmon's predicted tracks match salmon data: r
    0.589 against 0.639 for liver, and 0.553 against 0.547 for brain.
  - Along the whole track they are flatter than real ATAC.
  - They keep the tissue differences: liver-only places are told from brain-only places at AUROC 0.79 in trout and
    0.82 in salmon.
- **Against published human-mouse transfer:** keeping about 95% of the salmon r is about what human-mouse models keep
  of their performance on the other species (93.5-96.4% of auROC for liver enhancer classifiers; Basenji's CAGE r 0.73
  against 0.75). The measures differ, so this compares sizes, not a ranking. Salmon and trout separated about 21
  million years ago, human and mouse about 90. The step 15 report compares the studies, with their DOIs.

![Trout test 1](figures/crossspecies_test1.png)

**Figure 5.** Test 1: predicted against observed counts, at salmon peaks held out by fold 0 and at trout peaks.

![Trout test 2](figures/crossspecies_test2.png)

**Figure 6.** Test 2: balanced accuracy of picking the open copy, by pair type, with the GC and CpG baselines.

![Trout tracks](figures/crossspecies_tracks.png)

**Figure 7.** Observed and predicted tracks over 200 kb of salmon chr9 and its trout ortholog. Trout has no gill data
here. AQUA-FAANG's trout gill ATAC is not usable (G, 8 December).

**What happened after the pilot:**

- G kept the pilot at this level for the final reports (8 December).
- An estimate for scoring the trout public SNPs in trout peaks with the salmon models is in the step 15 report: 810-856
  GPU-hours with all 14 models, or 231-244 with each model on its own tissue's peaks.
- Training on trout, or on both species, is in the plan for later (`AGENTS.md`, Evaluation, items 8 and 9).

## 9. Compute

GPU-hours on Orion's RTX 8000 GPUs, from SLURM's accounting of this project's jobs, 21 November to 10 December:

| Step | GPU-hours | Notes |
|---|---|---|
| 3, the standard bias model | 27 | five folds |
| 4, the pilot | 42 | four condition models on fold 4, their QC and the variant tests |
| 5, training | 843 | the 14 models: 788; the per-condition run, stopped after G chose one model per tissue: 55 |
| 6, benchmark scoring | 46 | |
| 11, nulls for p-values | 358 | 70 fold models × 1,000,000 shuffled variants |
| 13, the public SNPs | 322 | plus 43,820 CPU-hours on the CPU nodes, mostly for three DevMap models and part of a fourth |
| 14, contribution-score tracks | 285 | 351 tasks, 0.32 s a peak |
| 15, the trout pilot | 3 | |
| All | 1,926 | |

## 10. Not done, or left for later

- **Tracks:**
  - They are not yet in salmobase's trackhub, nor in salmo-snp's locus browser (salmo-snp's work).
  - Motif sites called from them with the TF-MoDISco motifs, as a BED track, are not planned. The four-base scores that
    would need (93 GB) are kept on Orion's scratch until G decides.
  - Reading the tracks at the benchmark SNPs, beside the scores, is on hold (G, 9 December: "don't run tests yet").
- **Stage 2 of the public SNPs** (7.7 million SNPs outside every training peak): G's decision.
- **Trout SNP scores** with the salmon models: estimated, not started (G's decision). Trout gill ATAC is left out of
  every trout plan.
- **Later benchmark tests** (`AGENTS.md`, Evaluation):
  - a trout-trained model against the salmon-trained one, on trout (item 8);
  - a model trained on both species against single-species models (item 9). Its design goes to G first.
- **Synchrosmolt eQTLs:** the results stay internal until the authors agree. A sharper test needs their fine-mapping
  run again on offspring genotypes imputed to the parents' SNPs, and to know which allele their slopes refer to.

## The step reports

There are no reports numbered 8-10. Their work is logged in the step 6 report (the salmobase uploads,
`08_salmobase_*`) and the step 7 report (the scorer files and `predict.sh`, `09_*` and `10_*`).

| Report | What it holds |
|---|---|
| `step0_setup.md` | Orion: the GPUs, storage, the ChromBPNet image, network and git |
| `step1_inventory.md` | The 27 conditions' BAMs, their QC and `samples.tsv` |
| `step2_inputs.md` | Reference, training peaks, the five folds and their Ss4R exposure, background regions, the variant sites (2b) |
| `step3_tn5_check.md` | Whether the four groups of data share one Tn5 bias (they do) |
| `step3_bias.md` | The standard bias model: pooled data, training and checks |
| `step4_pilot.md` | The fold 4 pilot of four conditions: QC, Ss4R leakage, TF-MoDISco, cost of the full run |
| `step4_variant_tests.md` | The pilot's caQTL and allelic-imbalance tests, and scoring speed |
| `step4_deepfarm.md` | ChromBPNet against DeepFARM |
| `step5_tissue_models.md` | The 14 models: inputs, background regions, training, per-condition against merged |
| `step6_benchmark.md` | Each model's benchmark and release, the salmobase uploads, the LD-expanded eQTL test |
| `step7_scorer.md` | The scorer of your own SNPs: ONNX export, reference files, tests |
| `step11_significance.md` | The shuffled nulls and p-values |
| `step12_card_trust.md` | The model cards' trust and warnings sections |
| `step13_public_snps.md` | Every public SNP in a peak, scored for salmo-snp |
| `step14_tracks.md` | The contribution-score tracks: tasks, checks, values and the upload |
| `step15_crossspecies.md` | The salmon models on rainbow trout |
| `results.md` | This summary |
