# Step 4: variant tests of the pilot (liver, fold 4), started 2026-11-24

G (2026-11-24): "Run both in parallel": the full training (step 5) started while these tests run.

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

RESULTS_CAQTL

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

RESULTS_AI

## Scoring speed and cost

Candidate sets for question 4 (`scripts/04_scoring_sets.sbatch`, `reports/step4_scoring_sets.tsv`). The counts are
public sites within a distance of a training peak (MACS2 interval) of any of the 27 conditions:

| Set | Public sites | Share |
|---|---|---|
| All public sites (salmo-snp release 2026-11-20) | 7,572,808 | 100% |
| Within 1,000 bp of a peak | 4,368,857 | 58% |
| Within 500 bp of a peak | 3,193,980 | 42% |
| In a peak | 1,137,283 | 15% |

RESULTS_SPEED

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1539967 | `04_vt_pool.sbatch` | completed in 57 s: pool.parquet, 3,436,671 sites |
| 1539969, 1539985 | `04_vt_sets.sbatch Liver 4` | completed; rerun after variant-scorer refused the header line of variants.tsv (it reads none) |
| 1539970, 1539984, 1539986 | `04_vt_score.sbatch` (caQTL sets) | failed: no git on compute nodes (commit check now reads `.git/HEAD`); failed: header line; cancelled: its log was block-buffered, so the time stamps would be wrong (now unbuffered) |
| 1539972 | `04_ai_counts.sbatch Liver` (array 1-12) | completed, about 2 min per fish |
| 1539987, 1539988 | `04_ai_mappability.sbatch Liver` | failed: the bwa module (GCC 10.2) broke samtools (GCC 12.3), now loaded after faidx; completed in 2 min 21 s |
| 1540000 | `04_scoring_sets.sbatch` | completed in 52 s |
