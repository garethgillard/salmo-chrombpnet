# Step 2: inputs for ChromBPNet (2026-11-21)

## Summary

- **Chromosome names:** ChromBPNet's inputs name the chromosomes `chr1` to `chr29`. ChromBPNet reads BED and
  sizes files with pandas, which turns "1" into the integer 1. Its `prep splits` then failed, its fold filtering
  would have matched nothing, and pyfaidx would have looked sequences up by record index (the wrong chromosome,
  silently). Scores go back to salmo-snp as "1" to "29". The BAMs keep their names; nothing is copied.
- **Reference:** chromosome sizes (chr1-chr29, 2,499,322,922 bp), a plain FASTA of chromosomes 1-29 (same
  upper-case MD5 per chromosome as the Ensembl FASTA) and the AQUA-FAANG blacklist (4,365 regions, 360 Mb;
  identical to the salmo-snp release's).
- **Peaks:** one training peak file per condition, from the MACS2 peaks called on exactly the chosen replicates:
  35,441 (Gill_Mature_Male) to 337,691 (Gonad_Mature_Female). Gill_Immature_Female was re-called from R2 and R3.
- **Folds:** five folds of whole chromosomes; each chromosome is a test chromosome in exactly one fold. Test 19-20%,
  validation 10%, training 70% of chromosomes 1-29 (`folds.tsv`).
- **Ss4R exposure:** 3% (fold 0) to 27% (fold 4) of the test sequence is in LORe regions whose homeologous partner
  is a training chromosome. See "Folds" for what this means for the pilot.
- **Background regions:** 135 GC-matched sets (27 conditions × 5 folds), made by ChromBPNet's own tool: 1.79-1.81
  per peak, none overlapping a peak or blacklist window. 1.5 GB in `<results>/nonpeaks/`.
- **Variant sites (step 2b):** the 504-fish panel's 7,572,808 sites with their raw allele counts, made from the
  salmobase VCFs the way salmo-snp does. Identical to the release's `public_af` in every value.
- **salmo-snp tables** are read with DuckDB (G's choice), and jobs run under the SLURM account `biovit_elixir`.

## Reference (`scripts/02_reference.sbatch`, `<results>/genome/reference_check.txt`)

| File in `<results>` | Content |
|---|---|
| `genome/chrom.sizes` | chr1-chr29, 2,499,322,922 bp; no unplaced scaffolds, no MT (AGENTS.md) |
| `genome/Ssal_v3.1.chr1-29.fa` (+ `.fai`) | chromosomes 1-29 of the Ensembl FASTA, renamed, uncompressed (2.5 GB). The image has no Biopython, so its pyfaidx can't read bgzip. Checked: same upper-case MD5 per chromosome as the Ensembl FASTA |
| `genome/AtlanticSalmon_blacklist.bed` | as published on salmobase: 4,365 regions, 360,447,300 bp (14% of chromosomes 1-29), md5 `18012f5cde3a6d7af26416fbd7bbc622`; identical to the release's `blacklist.parquet` |
| `genome/AtlanticSalmon_blacklist.chr.bed` | the same, renamed |
| `salmo-snp/data-2026-11-20/` | the salmo-snp data release (35 files, all match its `SHA256SUMS`; tar sha256 `dc6ed3b0…`), plus TSV copies of `synteny`, `lore`, `ss4r` and `blacklist` |

**The salmo-snp release** (`scripts/02_salmosnp.sbatch`, `<results>/salmo-snp/check.txt`). Its tables are
zstd-compressed Parquet:
- Orion's R `arrow` (R/4.5.3 and 4.6.1) was built without zstd.
- The first conversion used G's own pyarrow 10.0.1 from `~/.local`. The session's safety check had blocked
  downloading DuckDB.
- G then chose DuckDB (2026-11-21). The job now downloads DuckDB's official command-line tool once, v1.1.3, zip
  sha256 `efd0fccd…`, into `<results>/tools/duckdb-1.1.3/`.
- It converts `synteny`, `lore`, `ss4r` and `blacklist` to TSV. The DuckDB TSVs are byte-identical to the pyarrow
  ones, and the pyarrow step is gone.

## Peaks (`scripts/02_peaks.sbatch`, `reports/step2_peaks.tsv`)

Source (samples.tsv `peaks_from`): the MACS2 narrowPeak called on exactly the condition's chosen replicates, the
same rule as for the BAMs:
- 24 conditions: nf-core's merged-replicate peaks.
- Gill_Mature_Male: nf-core's R3 peaks.
- Gill_Immature_Female: called again from our R2+R3 merge (job 1533814). It used nf-core's container and exact
  command (`macs2 callpeak -f BAMPE -g 2756563003 --keep-dup all --nomodel`, MACS2 2.2.7.1, q < 0.05, one summit
  per peak; the command is in nf-core's `_peaks.xls` headers). Result: 61,345 peaks, against 70,073 with all three
  replicates.

Then (ChromBPNet's preprocessing):
1. keep chromosomes 1-29 and rename them;
2. drop peaks within 1,057 bp (half the 2,114 bp input) of a blacklist region (`bedtools slop -b 1057` on the
   blacklist, then `intersect -v`);
3. sort.

| Condition | Source | MACS2 peaks | on chr 1-29 | near blacklist | training peaks | median width (bp) |
|---|---|---|---|---|---|---|
| Brain_Immature_Female | nf-core merged | 214,857 | 210,173 | 14,239 | 195,934 | 402 |
| Brain_Immature_Male | nf-core merged | 243,471 | 238,343 | 15,720 | 222,623 | 385 |
| Brain_Mature_Female | nf-core merged | 243,020 | 237,770 | 16,321 | 221,449 | 387 |
| Brain_Mature_Male | nf-core merged | 206,770 | 201,855 | 14,771 | 187,084 | 375 |
| Gonad_Immature_Female | nf-core merged | 194,437 | 186,351 | 22,732 | 163,619 | 232 |
| Gonad_Immature_Male | nf-core merged | 161,621 | 155,078 | 16,772 | 138,306 | 268 |
| Gonad_Mature_Female | nf-core merged | 388,502 | 376,776 | 39,085 | 337,691 | 242 |
| Gonad_Mature_Male | nf-core merged | 205,094 | 196,245 | 24,201 | 172,044 | 250 |
| Liver_Immature_Female | nf-core merged | 179,854 | 174,698 | 15,345 | 159,353 | 268 |
| Liver_Immature_Male | nf-core merged | 204,593 | 197,622 | 20,258 | 177,364 | 236 |
| Liver_Mature_Female | nf-core merged | 206,617 | 200,134 | 19,504 | 180,630 | 278 |
| Liver_Mature_Male | nf-core merged | 182,923 | 177,259 | 16,553 | 160,706 | 199 |
| Muscle_Immature_Female | nf-core merged | 293,922 | 283,931 | 30,974 | 252,957 | 201 |
| Muscle_Immature_Male | nf-core merged | 249,475 | 240,237 | 27,618 | 212,619 | 165 |
| Muscle_Mature_Female | nf-core merged | 306,078 | 294,826 | 34,751 | 260,075 | 211 |
| Muscle_Mature_Male | nf-core merged | 192,480 | 184,386 | 22,822 | 161,564 | 208 |
| Gill_Immature_Female | own call (R2+R3) | 61,345 | 57,548 | 9,959 | 47,589 | 249 |
| Gill_Immature_Male | nf-core merged | 101,903 | 95,841 | 16,746 | 79,095 | 205 |
| Gill_Mature_Male | nf-core R3 | 44,679 | 42,038 | 6,597 | 35,441 | 216 |
| HeadKidney_invivo_pbs | nf-core merged | 173,923 | 165,794 | 21,468 | 144,326 | 279 |
| HeadKidney_invivo_polyIC | nf-core merged | 177,205 | 169,682 | 20,191 | 149,491 | 269 |
| HeadKidney_invivo_vibrio | nf-core merged | 154,146 | 147,710 | 16,723 | 130,987 | 302 |
| LateBlastulation | nf-core merged | 108,097 | 103,478 | 12,184 | 91,294 | 432 |
| MidGastrulation | nf-core merged | 101,174 | 97,266 | 9,585 | 87,681 | 602 |
| EarlySomitogenesis | nf-core merged | 143,944 | 138,620 | 14,133 | 124,487 | 363 |
| MidSomitogenesis | nf-core merged | 139,142 | 135,075 | 11,085 | 123,990 | 406 |
| LateSomitogenesis | nf-core merged | 138,060 | 134,760 | 9,184 | 125,576 | 409 |

Note: the nf-core peaks are standard MACS2 peaks (q < 0.05), not the relaxed peaks of ChromBPNet's examples
(AGENTS.md left this open). The counts look reasonable for training, so they are kept; calling relaxed peaks is
still an option if the pilot asks for it.

## Folds (`scripts/02_folds.sbatch`, `folds.tsv`, `<results>/folds/`)

- Test groups: chromosomes 1-29 in 5 groups of near-equal length (longest first, each into the group with the
  fewest bp). Fold k tests group k.
- Validation: from group k+1, the chromosomes whose length is closest to 10% of chromosomes 1-29.
- Training: the rest. `chrombpnet prep splits` wrote `fold_<k>.json`.

| Fold | Test | Validation | Test, valid, train (% bp) |
|---|---|---|---|
| 0 | 1,20,4,22,24,8 | 12,5,23 | 20.2, 9.9, 70.0 |
| 1 | 9,12,5,7,23 | 14,2,25 | 19.1, 10.1, 70.8 |
| 2 | 10,14,2,18,25,27 | 13,16,28 | 20.3, 10.1, 69.6 |
| 3 | 13,3,16,19,21,28 | 15,6,29 | 20.2, 10.0, 69.8 |
| 4 | 11,15,6,17,26,29 | 20,4,22 | 20.2, 10.1, 69.7 |

**Ss4R leakage exposure** (salmo-snp `synteny` blocks and `lore` regions, `reports/step2_fold_leakage.tsv`). Each
test base, and each condition's test peak summit, is put in one class:
- in a LORe region, with its homeologous block's partner on a training chromosome;
- in another homeologous block (AORe) with its partner on a training chromosome;
- in a block whose partner is a validation or test chromosome;
- in no block.

| Fold | LORe, partner in training | AORe, partner in training | partner not in training | no block | test peaks in LORe with partner in training (27 conditions) |
|---|---|---|---|---|---|
| 0 | 3.1% | 49.1% | 38.7% | 9.2% | 1.5% (1.2-1.8%) |
| 1 | 7.3% | 48.9% | 35.7% | 8.1% | 6.3% (5.2-7.6%) |
| 2 | 20.6% | 39.4% | 29.3% | 10.7% | 18.7% (17.5-21.0%) |
| 3 | 7.4% | 48.2% | 34.2% | 10.2% | 6.8% (6.1-8.2%) |
| 4 | 26.8% | 24.1% | 40.3% | 8.8% | 24.6% (23.2-26.4%) |

`<results>/folds/fold_<k>.test_classes.bed` holds these classes, so the pilot can compare test metrics between
them (AGENTS.md: if LORe test regions score clearly better, keep the partners out of training).

**For the pilot (G to decide before step 4):** AGENTS.md says fold 0, but fold 0 has the least LORe exposure.
- Fold 0: only about 1.5% of test peaks (about 300-500 per condition) are in LORe with the partner in training,
  too few to measure leakage well.
- Fold 4: 24.6% (about 4,000-7,500). Fold 2: 18.7%.
- Recommended: run the pilot on fold 4 (or make it fold 0 by renumbering).

## Background regions (`scripts/02_nonpeaks.sbatch`, `<results>/nonpeaks/<condition>/fold_<k>_negatives.bed`)

`chrombpnet prep nonpeaks`, one array task per condition, all five folds. It uses ChromBPNet's defaults:
- input length 2114 and stride 1000;
- 2 background regions per peak on training chromosomes, 1:1 on test;
- seed 1234;
- peaks and blacklist widened by 1,057 bp are excluded.

ChromBPNet ignores the exit codes of its own bedtools calls, so each task checks its output: background regions
exist, and none overlap the excluded regions.

| Condition | Training peaks | Background regions, folds 0-4 | Per peak |
|---|---|---|---|
| Brain_Immature_Female | 195,934 | 351,548-354,669 | 1.79-1.81 |
| Brain_Immature_Male | 222,623 | 399,368-403,163 | 1.79-1.81 |
| Brain_Mature_Female | 221,449 | 397,257-400,973 | 1.79-1.81 |
| Brain_Mature_Male | 187,084 | 335,731-338,674 | 1.79-1.81 |
| Gonad_Immature_Female | 163,619 | 293,288-296,744 | 1.79-1.81 |
| Gonad_Immature_Male | 138,306 | 248,212-250,930 | 1.79-1.81 |
| Gonad_Mature_Female | 337,691 | 605,781-612,139 | 1.79-1.81 |
| Gonad_Mature_Male | 172,044 | 308,307-312,019 | 1.79-1.81 |
| Liver_Immature_Female | 159,353 | 285,211-288,612 | 1.79-1.81 |
| Liver_Immature_Male | 177,364 | 317,421-321,518 | 1.79-1.81 |
| Liver_Mature_Female | 180,630 | 323,577-327,243 | 1.79-1.81 |
| Liver_Mature_Male | 160,706 | 287,570-291,183 | 1.79-1.81 |
| Muscle_Immature_Female | 252,957 | 453,680-458,370 | 1.79-1.81 |
| Muscle_Immature_Male | 212,619 | 381,383-385,265 | 1.79-1.81 |
| Muscle_Mature_Female | 260,075 | 466,250-471,355 | 1.79-1.81 |
| Muscle_Mature_Male | 161,564 | 289,783-293,060 | 1.79-1.81 |
| Gill_Immature_Female | 47,589 | 85,277-86,210 | 1.79-1.81 |
| Gill_Immature_Male | 79,095 | 141,900-143,291 | 1.79-1.81 |
| Gill_Mature_Male | 35,441 | 63,615-64,258 | 1.79-1.81 |
| HeadKidney_invivo_pbs | 144,326 | 258,728-261,792 | 1.79-1.81 |
| HeadKidney_invivo_polyIC | 149,491 | 267,819-271,154 | 1.79-1.81 |
| HeadKidney_invivo_vibrio | 130,987 | 234,529-237,545 | 1.79-1.81 |
| LateBlastulation | 91,294 | 163,745-165,594 | 1.79-1.81 |
| MidGastrulation | 87,681 | 157,179-159,112 | 1.79-1.81 |
| EarlySomitogenesis | 124,487 | 222,643-225,857 | 1.79-1.81 |
| MidSomitogenesis | 123,990 | 221,933-224,965 | 1.79-1.81 |
| LateSomitogenesis | 125,576 | 225,230-227,732 | 1.79-1.81 |

All 135 sets are in `reports/step2_nonpeaks.tsv`.

## Step 2b: variant sites and raw allele counts (`scripts/02_variants.sbatch`, `<results>/variants/`)

G asked for a step that gets the SNP counts from the datasets the way salmo-snp does, rather than only reading the
release. salmo-snp's `snpdata fetch` and `build` (its `snpdata/README.md`, `layers.yaml` and `build.py`) make
`public_af` like this, and the script does the same:
1. **sites only:** stream each VCF from salmobase and keep the first 8 columns with only the INFO keys used. Genotypes
   and sample names are dropped as the file streams, so they never reach the disk.
   - The 504-fish panel (`ALL_chrome_phased_filtered_HWE_1e6_biSNPs_MAF_0.01.vcf.gz`, 975 MB): AF, MAF, AC, AN, NS.
     7,572,808 sites; `panel504.sites.vcf.gz`, 88 MB, md5 `a6a85021…`.
   - The 12 AQUA-FAANG fish (`12_samples_genotype_filtered_on_504.vcf.gz`): AF and DR2. 1,622,674 sites;
     `aquafaang12.sites.vcf.gz`, md5 `3996ea03…`.
2. **build:** chrom, start (pos − 1), end (pos), upper-case ref and alt, af, maf, ac, an and ns from the panel.
   They are left-joined with the 12 fish's AF and DR2 (`aquafaang12_af`, `aquafaang12_dr2`), with salmo-snp's SQL
   casts. Result: `public_af.parquet`.
3. **check against the release's `public_af.parquet`:**
   - The same 7,572,808 rows: no site only in ours, none only in theirs.
   - No differing value at any shared site.
   - vgll3 Met54Thr (25:28996360 C/T): af 0.480159, ac 484, an 1008, ns 504, aquafaang12_af 0.67, as in salmo-snp's
     README.
   - Every site is on chromosomes 1-29, one record per position.
   - 268 records are equal-length multi-base substitutions, not single-base SNPs (for example `AT>AA`, mostly in
     microsatellites). salmo-snp keeps them too, so they stay; variant-scorer can score them. Worth a note under
     question 4.
   - Took 2 min 35 s.

Not done yet: salmo-snp's `count_gt` path, which counts AC, AN and NS from genotypes for VCFs without counts. The
Synchrosmolt parents need it, but they are not in the planned variant set. Add it if G wants them.

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1533813 | `02_reference.sbatch` | failed: Orion's R module wrapper needs folders under `TMPDIR` (fixed in `lib.sh`'s `use_module`) |
| 1533814 | `02_call_peaks.sbatch Gill_Immature_Female` | completed in 6 min: 61,345 peaks |
| 1533819 | `02_reference.sbatch` | failed: R `arrow` without zstd |
| 1533820 | `01_inventory.sbatch` | completed: samples.tsv gains `peaks_from` and `peaks` |
| 1533821, 1533823 | `02_peaks.sbatch` | cancelled (their reference job had failed) |
| 1533822 | `02_reference.sbatch` | failed: Python 3.9 f-string syntax in my conversion line |
| 1533824 | `02_reference.sbatch` | completed (numeric chromosome names) |
| 1533825 | `02_peaks.sbatch` | completed (numeric names; superseded) |
| 1533826 | `02_folds.sbatch` | failed: `prep splits` with numeric names (see Summary) |
| 1533828 | `02_reference.sbatch` | completed in 1 min 10 s (chr names) |
| 1533829 | `02_peaks.sbatch` | completed in 1 min 32 s |
| 1533830 | `02_folds.sbatch` | completed in 3 min 17 s |
| 1533831 | `02_nonpeaks.sbatch` (array 1-27, 9 at a time) | completed: 27 of 27 tasks, 3 to 47 min each (the most peaks took longest) |
| 1534058 | `02_salmosnp.sbatch` (DuckDB, `biovit_elixir`) | completed: release checked, four tables identical to the pyarrow ones |
| 1534061 | `02_variants.sbatch` | completed in 2 min 35 s: identical to the release's `public_af` |
