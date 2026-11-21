# Step 3: the standard bias model (in progress; status of 2026-11-21 22:40)

G's decision (2026-11-21): "go ahead with one standard bias model from all condition". Read as one bias model,
trained on reads pooled from all 27 conditions and used for all 27 (`reports/step3_tn5_check.md` has the reasons).

## Summary

- **Done:** the pool (675 M reads, 25 M from each of the 27 conditions) and its peaks (502,086 training peaks).
- **Running when this was written:** the pool's cut-site bigwig (job 1534282) and its background regions (jobs
  1534283 for fold 4 and 1534284 for folds 0-3).
- **Tested:** ChromBPNet's bias pipeline runs with our inputs on a CPU node through training, prediction and
  contribution scores. Its last stages (motif discovery and the HTML report) were still running in the tests.
- **Queued, starts by itself:** the fold-4 bias model, twice. Keep whichever finishes first and cancel the other.
  - On a CPU node (job 1534419): starts when the bigwig and fold-4 background regions are done; about 1.5 to 2 days.
  - On a GPU (job 1534545): a few hours, once a GPU is free. It does nothing if the CPU run has already finished.
- **Not started on purpose:** folds 0-3. They wait until fold 4's QC report has been looked at, in case the
  threshold or the pool has to change.
- **GPUs:** all 12 are still held by the same three jobs. The two GPU test jobs from step 0 (1533769, 1533771) are
  still queued, so TensorFlow on the GPU is still unverified.

## The pooled dataset (`scripts/03_pool.sbatch`, `<results>/bias/standard/pool.tsv`)

All 27 conditions (`bias.pool_datasets` in `config.yaml`), the same number of reads from each:
- **Reads:** `bias.reads_per_condition` = 25 M reads (both mates count) on chromosomes 1-29, taken with
  `samtools view --subsample` (seed 42), which keeps mates together. Result: 675,050,384 reads, 24.99 to
  25.01 M per condition.
- **Form:** one BAM piece per condition (for MACS2) and one tagAlign with `chr` names (for the bigwig).
- **Storage:** on scratch only (`<scratch>/work/bias_pool/`, 37 GB of BAM pieces and a 21 GB tagAlign). Nothing from
  AQUA-FAANG is copied into the project folder; `scripts/03_pool.sbatch` remakes the pool from the seed.

| Group | Conditions | Reads in the pool (M) | Share | Fraction of each condition's reads taken |
|---|---|---|---|---|
| BodyMap | 16 | 400.0 | 59% | 0.14-0.22 |
| DevMap | 5 | 125.0 | 19% | 0.30-0.49 |
| gill 2026 | 3 | 75.0 | 11% | 0.21-0.68 |
| ImmunoMap | 3 | 75.0 | 11% | 0.10-0.12 |
| all | 27 | 675.1 | 100% | |

To pool only some datasets (for example BodyMap and DevMap), change `bias.pool_datasets` and rerun the pool, its
peaks, background regions and bigwig.

## Peaks and background regions of the pool (`scripts/03_pool_peaks.sbatch`, `scripts/02_nonpeaks.sbatch`)

- **Peaks:** MACS2 on the 27 BAM pieces together, with nf-core's container and command (as for the conditions):
  553,308 peaks. After the training-peak filter (`training_peaks` in `scripts/lib.sh`, the same as for the
  conditions): 51,222 within 1,057 bp of the blacklist dropped, **502,086 training peaks**, median width 299 bp.
  - That is more than any single condition has (35,441 to 337,691), because the pool sees every tissue's peaks.
  - Files: `<results>/bias/standard/macs2/` and `peaks.narrowPeak`.
- **Background regions:** `chrombpnet prep nonpeaks` on the pool's peaks, per fold, into
  `<results>/bias/standard/nonpeaks/` (running). With 502,086 peaks the tool needs about 850,000 GC-matched
  background regions per fold. **To check when it is done:** that the regions' GC content still matches the
  peaks'; if not, give the tool fewer background regions per peak (`-npr 1`).
- The shared filter was checked: rerunning `scripts/02_peaks.sbatch` with it (job 1534288) reproduced all 27
  conditions' peak files byte for byte.

## Cut-site bigwigs, made once (`scripts/03_bigwig.sbatch`, `scripts/chrombpnet_with_bigwig.py`)

ChromBPNet's pipelines begin by converting the reads to a bigwig of Tn5 cut sites. That does not depend on the
fold, so it is done once per dataset on a CPU node, not in every (GPU) job:
- `scripts/03_bigwig.sbatch` writes the reads on chromosomes 1-29 as a tagAlign with `chr` names on scratch, then
  runs ChromBPNet's own `reads_to_bigwig` on it. (ChromBPNet drops reads whose chromosome is not in its FASTA, and
  the BAMs say "1".)
- `scripts/chrombpnet_with_bigwig.py` runs the stock `chrombpnet` command with that first step replaced by a link
  to the finished bigwig.
- **Test on LateSomitogenesis** (job 1534285, 9 min): the tool estimated the reads' shift as +0/+0, so nf-core's
  BAMs are unshifted, as expected, and it applied +4/−4. The bigwig has 29 chromosomes and 51,017,046 cut sites,
  exactly the number of reads. It is kept: `<results>/bigwigs/LateSomitogenesis_unstranded.bw` (209 MB), needed
  for that condition's model anyway.
- **The pool's bigwig** (job 1534282): running; `<results>/bigwigs/pool_unstranded.bw`. **To check:** the shift in
  `pool.log` is +0/+0, and the bigwig's total is 675,050,384.

## Test of the bias pipeline on a small set

`chrombpnet bias pipeline` on LateSomitogenesis, fold 4, with a tenth of its peaks and background regions (12,557
and 22,523), on CPU nodes:
- **Works:** ChromBPNet's region filter (cut-off 15.5 reads per region; 13,968 of 19,931 training and validation
  regions kept), training, prediction and contribution scores.
- **Not seen yet:** motif discovery (TF-MoDISco) and the HTML report. Jobs 1534355 and 1534415 (a smaller set
  that gets there sooner) were still running.
- **Speed on CPU** (batch of 64 regions):

  | Setting | Seconds per training step |
  |---|---|
  | 32 CPUs, TensorFlow default | 2.2 |
  | 32 CPUs, oneDNN on (`TF_ENABLE_ONEDNN_OPTS=1`) | 1.06 |
  | 64 CPUs, oneDNN on | 0.79 |

  Contribution scores: about 200 sequences a minute. `scripts/03_bias_train.sbatch` now turns oneDNN on for CPU runs.
- The test runs write to `<results>/bias/standard/test_*`; delete those folders once they have been looked at.

## Training (`scripts/03_bias_train.sbatch`)

`scripts/03_bias_train.sbatch <fold>` runs ChromBPNet's bias pipeline on the pool with its defaults and bias
threshold factor 0.5, works in scratch and copies the finished run to `<results>/bias/standard/fold_<k>/`.

**When fold 4 has finished, check** (`fold_4/` or `fold_4_gpu/`, whichever is done):
1. `logs/`: the count cut-off and how many background regions were kept for training. If most were filtered
   out, the threshold is too low for this pool (ChromBPNet FAQ 2).
2. `evaluation/overall_report.html`: the model has learned the Tn5 motif and **no TF motif** (TF-MoDISco on the
   contribution scores), and `bw_shift_qc.png` shows the Tn5 pattern at the cut sites.
3. If a TF motif shows up: lower `bias.threshold_factor` by 0.1 and retrain, as the FAQ says.

Then: cancel the other fold-4 job, rename `fold_4_gpu` to `fold_4` if the GPU run is the one kept, train folds 0-3
(GPU), and go on to the pilot (step 4) with fold 4.

Expected time for one fold with 502,086 peaks (about 350,000 to 560,000 training regions): on a CPU node about
1.2 to 1.9 hours per epoch, so 1.5 to 2 days with the QC; on a GPU a few hours (not measured yet).

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1534280 | `03_pool.sbatch` | completed in 16 min: 675,050,384 reads |
| 1534281 | `03_pool_peaks.sbatch` | completed in 46 min: 553,308 peaks, 502,086 training peaks |
| 1534282 | `03_bigwig.sbatch pool pool` | running at 22:40 |
| 1534283, 1534284 | `02_nonpeaks.sbatch bias_standard …` (fold 4; folds 0-3) | running at 22:40 |
| 1534285 | `03_bigwig.sbatch LateSomitogenesis` | completed in 9 min |
| 1534288 | `02_peaks.sbatch` (shared filter) | completed: all 27 files identical |
| 1534316 | `03_bias_train.sbatch 4 test_small -e 3` (CPU, default TensorFlow) | cancelled after its timing was read (2.2 s per step) |
| 1534355 | same, `-e 1`, oneDNN, 32 CPUs | running at 22:40 (contribution scores) |
| 1534356 | same, `-e 1`, oneDNN, 64 CPUs | cancelled after its timing was read (0.79 s per step) |
| 1534415 | `03_bias_train.sbatch 4 test_tiny -e 2` (smaller set) | running at 22:40 |
| 1534419 | `03_bias_train.sbatch 4` on a CPU node (64 CPUs) | queued behind 1534282 and 1534283 |
| 1534545 | `03_bias_train.sbatch 4 fold_4_gpu` on a GPU | queued behind them and for a GPU |
