# Step 3: the standard bias model (2026-11-21 to 2026-11-23)

G's decision (2026-11-21): "go ahead with one standard bias model from all condition". Read as one bias model,
trained on reads pooled from all 27 conditions and used for all 27 (the reasons are in
`reports/step3_tn5_check.md`).

## Summary

- **Done:** five bias models, one per fold, in `<results>/bias/standard/fold_<k>/models/bias.h5`. All five pass
  ChromBPNet's own quality checks:

  | Check (ChromBPNet's bias report) | Required | Folds 0-4 |
  |---|---|---|
  | counts Pearson r, test background regions | above 0 (higher is better) | 0.22 to 0.34 |
  | counts Pearson r, test peaks | above −0.3 (else AT bias) | 0.04 to 0.09 |
  | TF-MoDISco on the profile contribution scores | the first 3-5 motifs are the enzyme's; no TF motif | top 4-5 are Tn5 in every fold; 90-96% of seqlets in Tn5 motifs; no TF motif |
  | cut-site motif of the input (`bw_shift_qc.png`) | looks like the Tn5 motif | yes, centred |

- **The counts head learnt sequence composition, not TF motifs.** A/T tracts raise its predicted background
  counts; long G or C runs, CT, GA, CA and CAG repeats and CpG-rich stretches lower them. That is the library's
  composition bias, which a bias model's counts are meant to absorb. Some of these get weak TF names from TOMTOM
  (ZNF384 for poly-A, MAZ, VEZF1, SP2 and SP5 for G/C runs), but by their own sequence none is a TF motif.
- **GPU timing:** training took 15-17 min per fold (about 53 s per epoch on an RTX 8000). Each job ran 5.2-5.5 h
  in all: contribution scores on 30,000 peaks (about 70 min on the GPU), then TF-MoDISco (about 3 h on one CPU
  core) while the job still held its GPU. For the 135 main models, run training on GPUs and the QC (contribution
  scores, TF-MoDISco) separately, so GPUs don't sit idle.
- **Next:** step 4, the pilot on fold 4. Its ChromBPNet models will show whether this bias model corrects each
  group's data: the bias-corrected model should have no Tn5 motif left and should show TF motifs.

## The pooled dataset (`scripts/03_pool.sbatch`, `<results>/bias/standard/pool.tsv`)

All 27 conditions (`bias.pool_datasets` in `config.yaml`), the same number of reads from each:
- **Reads:** 25 M reads (both mates count) on chromosomes 1-29 per condition, taken with
  `samtools view --subsample` (seed 42), which keeps mates together: 675,050,384 reads, 24.99 to 25.01 M each.
- **Storage:** on scratch only (`<scratch>/work/bias_pool/`: 37 GB of BAM pieces, a 21 GB tagAlign). Nothing from
  AQUA-FAANG is copied into the project folder; `scripts/03_pool.sbatch` remakes the pool from the seed.

| Group | Conditions | Reads in the pool (M) | Share | Fraction of each condition's reads taken |
|---|---|---|---|---|
| BodyMap | 16 | 400.0 | 59% | 0.14-0.22 |
| DevMap | 5 | 125.0 | 19% | 0.30-0.49 |
| gill 2026 | 3 | 75.0 | 11% | 0.21-0.68 |
| ImmunoMap | 3 | 75.0 | 11% | 0.10-0.12 |
| all | 27 | 675.1 | 100% | |

## Peaks and background regions (`scripts/03_pool_peaks.sbatch`, `scripts/02_nonpeaks.sbatch`)

- **Peaks:** MACS2 on the 27 pieces together, with nf-core's container and command, as for the conditions: 553,308
  peaks. The conditions' training-peak filter (`training_peaks` in `scripts/lib.sh`) dropped 51,222 within 1,057 bp
  of the blacklist: **502,086 training peaks**, median width 299 bp (`peaks.narrowPeak`).
- **First attempt failed:** `chrombpnet prep nonpeaks` with all 502,086 peaks never finished (jobs 1534283 and
  1534284 ran 24 h; cancelled).
  - It needs 2 GC-matched background regions per training peak, about 700,000.
  - Outside the pool's peaks and the blacklist (1,345 Mb excluded), chromosomes 1-29 have only 696,000 candidate
    windows, and they are AT-richer than the peaks (mean GC 0.42 against 0.45).
  - The tool then searches for regions that don't exist: it has no stop.
- **Fix:**
  - **Foreground:** 150,000 training peaks sampled with seed 42 (`bias.foreground_peaks`,
    `peaks_foreground.narrowPeak`). The background regions are GC-matched to these, and the bias pipeline's peak
    input (`-p`) is this file. ChromBPNet uses the peaks for two things here: its count cut-off (from the peaks'
    1% quantile) and its QC.
  - **Exclusion:** background regions keep 1,057 bp from every one of the pool's 553,308 MACS2 peaks and the
    blacklist (`exclude.bed`), not just from the sample.
  - **Result:** 269,171 to 271,413 regions per fold. The GC distributions differ by 0.003 to 0.006 (0 =
    identical), using 39% of the candidates.
  - **Guard:** `scripts/02_nonpeaks.sbatch` now stops the tool after 3 hours, and records the GC match of every
    run.

## Cut-site bigwigs, made once (`scripts/03_bigwig.sbatch`, `scripts/chrombpnet_with_bigwig.py`)

ChromBPNet's pipelines begin by turning the reads into a bigwig of Tn5 cut sites. That does not depend on the fold,
so it is done once per dataset on a CPU node:
- `scripts/03_bigwig.sbatch` writes the reads of chromosomes 1-29 as a tagAlign with `chr` names on scratch, then
  runs ChromBPNet's own `reads_to_bigwig`. ChromBPNet drops reads whose chromosome is not in its FASTA, and the
  BAMs say "1".
- `scripts/chrombpnet_with_bigwig.py` runs the stock `chrombpnet` command with that first step replaced by a link to
  the finished bigwig.
- **Pool** (job 1534282, 1 h): shift estimated +0/+0 (unshifted, as nf-core's BAMs should be), then +4/−4 applied.
  29 chromosomes, 675,050,384 cut sites (the read count exactly), 1.6 GB: `<results>/bigwigs/pool_unstranded.bw`.
- **LateSomitogenesis** (job 1534285, 9 min; a test, kept for its own model): shift +0/+0, 51,017,046 cut sites.

## Bias models (`scripts/03_bias_train.sbatch`)

`chrombpnet bias pipeline` on the pool's bigwig, foreground peaks and background regions, per fold: ChromBPNet's
defaults (128 filters, 4 dilated layers, input 2114 bp, output 1000 bp), bias threshold factor 0.5 (its recommended
start for ATAC), on one RTX 8000 each.

| Fold | Count cut-off (reads per region) | Background regions trained on | Epochs (best) | Counts r: background / peaks | Profile median JSD: background / peaks | Profile motifs: seqlets in Tn5 motifs |
|---|---|---|---|---|---|---|
| 0 | 99.0 | 52,526 | 17 (12) | 0.22 / 0.04 | 0.54 / 0.46 | 90% |
| 1 | 100.0 | 52,101 | 18 (13) | 0.28 / 0.08 | 0.55 / 0.45 | 96% |
| 2 | 99.5 | 51,564 | 18 (13) | 0.29 / 0.08 | 0.55 / 0.45 | 92% |
| 3 | 98.5 | 51,883 | 18 (13) | 0.28 / 0.06 | 0.54 / 0.45 | 91% |
| 4 | 100.0 | 49,228 | 19 (14) | 0.34 / 0.09 | 0.55 / 0.46 | 92% |

The metrics are on each fold's test chromosomes, which the model never saw.

### Motifs

Full lists: `reports/step3_bias_motifs.txt` (TOMTOM matches) and `reports/step3_bias_motif_sequences.txt` (each
motif's consensus, GC fraction and longest single-base run). The reports are in
`<results>/bias/standard/fold_<k>/evaluation/overall_report.html`.

- **Profile contribution scores** (what shapes the predicted cut-site pattern, and what ChromBPNet's report asks to
  check):
  - The top motifs are the palindromic Tn5 insertion motif, e.g. `GCACAGcTCTACACTGTGC` (fold 4, 13,035 seqlets),
    best match TN5_1 to TN5_4.
  - The rest are Tn5 variants or simple repeats (CA and CT repeats).
  - One motif (fold 4, 180 seqlets) has a TF as its best match (Znf423, q 0.004), but its sequence is the same
    `GCAC…GTGC` Tn5 palindrome. ChromBPNet's report counts a TF match only when q ≤ 0.0001.
- **Counts contribution scores** (what sets the predicted total in a region):

  | Fold | A/T-rich | base runs | G/C-rich | other |
  |---|---|---|---|---|
  | 0 | 69% | 3% | 6% | 22% |
  | 1 | 73% | 6% | 3% | 18% |
  | 2 | 42% | 45% | 4% | 9% |
  | 3 | 69% | 10% | 5% | 17% |
  | 4 | 63% | 5% | 5% | 26% |

  - The "other" motifs with many seqlets are dinucleotide or trinucleotide repeats (CT, GA, CA, GT, CAG) and
    CpG-rich stretches.
  - Every motif TOMTOM named after a TF at q < 0.05 was read by its sequence. All are poly-A, G or C runs, GA or
    CAG repeats, or CpG stretches, except:
    - one weak G/C-rich pattern in fold 0 (681 seqlets; matched to P53). Its logo has a tenth of the Tn5 motif's
      weight, spread out, without p53's strong `CATG` core;
    - a 27-seqlet MAF-like pattern in fold 1.
- If in doubt about a motif, ChromBPNet's advice is a marginal footprint of it with the bias model
  (`chrombpnet footprints`). Not needed on this evidence; the pilot's corrected models are the real check.

## Tests of the pipeline (2026-11-21)

`chrombpnet bias pipeline` on LateSomitogenesis, fold 4, with a tenth or a twentieth of its peaks and background
regions:
- **Result:** the whole pipeline ran through to the HTML report.
- **Speed on CPU nodes:** 2.2 s per training step on 32 CPUs; 1.06 s with oneDNN (`TF_ENABLE_ONEDNN_OPTS=1`); 0.79 s
  on 64 CPUs. Contribution scores: about 200 sequences a minute.
- **GPU comparison:** 0.076 s per step and about 860 sequences a minute, so a GPU is 10× faster for training and 4×
  for contribution scores.
- The test folders were removed after they had been read.

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1534280 | `03_pool.sbatch` | completed in 16 min: 675,050,384 reads |
| 1534281 | `03_pool_peaks.sbatch` | completed in 46 min: 553,308 peaks, 502,086 training peaks |
| 1534282 | `03_bigwig.sbatch pool pool` | completed in 1 h |
| 1534283, 1534284 | `02_nonpeaks.sbatch` on all 502,086 peaks | cancelled after 24 h: the tool cannot finish (see above) |
| 1534285 | `03_bigwig.sbatch LateSomitogenesis` | completed in 9 min |
| 1534288 | `02_peaks.sbatch` (shared filter) | completed: all 27 peak files identical |
| 1534316, 1534356 | pipeline tests (timing) | cancelled once their timing was read |
| 1534355, 1534415 | pipeline tests, to the end | completed in 4 h and 45 min |
| 1534419, 1534545 | fold-4 bias model, CPU and GPU twins | cancelled with the stuck background-region jobs |
| 1537247 | `03_pool_peaks.sbatch` (foreground sample, exclusion list) | completed in 8 s (MACS2 kept) |
| 1537248, 1537249 | `02_nonpeaks.sbatch` (fold 4; folds 0-3) | completed in 1 and 4 min |
| 1537250 | `03_bias_train.sbatch 4` (GPU) | completed in 5 h 32 min |
| 1537383-1537386 | `03_bias_train.sbatch 0` to `3` (GPU) | completed in 5 h 9 min to 5 h 27 min |
| 1537251 | `00_gpu_test.sbatch` (rerun; step 0) | completed: RTX 8000, driver 615.71.09, CUDA 13.4 |
