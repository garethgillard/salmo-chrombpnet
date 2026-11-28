# Step 7: scoring your own SNPs (started 2026-11-25)

G (2026-11-25): "Can you now prepare the git repo to be ready to use to run the prediction function on user data for
the gill model and output simple clear results for downstream analysis and visualization by the user and by the
salmo-snp portal".

This is the scorer part of Plan step 7 (AGENTS.md, "What to hand back to salmo-snp", items 6, 8 and 9):

- the bias-free models in ONNX;
- a reference scorer that gives variant-scorer's scores without TensorFlow;
- test SNPs with their expected scores.

Gill comes first. The other BodyMap models get the same files as their benchmark scoring finishes.

Still open:

- Question 10: the server for single-SNP scoring, privacy there, and the contribution-score track.
- salmo-snp's own parts (item 9): the server page and the snpscore option.

## What was built

- **`scripts/chrombpnet_predict.py`**, the scorer (CLI and Python API):
  - **Rules** (variant-scorer 0e1e341, `variant_scoring.per_chrom.py`):
    - a 2,114-bp window centred on the SNP (1-based pos at 0-based index 1,057), predicted with ref and alt on both
      strands;
    - counts are the mean of exp(log counts) over the strands, and profiles the mean of the logits;
    - logFC = log2(alt/ref);
    - JSD = scipy's `jensenshannon(softmax(alt), softmax(ref), base=2)`;
    - allele quantile = max(share of the fold's peak predictions below the counts, 1/n), and the active allele is
      the larger of the two.
  - **Folds:** each SNP by its held-out fold by default; `--folds all` gives the mean of the five, as
    `variant_summary_across_folds.py` does.
  - **Backends:** onnxruntime (numpy and onnxruntime only, Python 3.9 or newer, CPU or GPU) or Keras (`--backend
    keras`, in the ChromBPNet image).
  - **Input checks:**
    - VCF, a table with a header, or bare columns;
    - chromosome names `1`, `chr1` and `ssa01`;
    - SNPs only;
    - ref must be the Ssal_v3.1 base (variant-scorer does not check this for SNPs);
    - the window must fit on the chromosome;
    - the genome's chromosome lengths must match Ssal_v3.1.

    Rows that can't be scored stay in the output, with the reason.
  - **Outputs:**
    - `scores.tsv`;
    - `salmo-snp/chrombpnet_<model>.tsv.gz` (`chrom pos ref alt score`, score = |logFC|) with its `layers.yaml`
      entry;
    - `variants.<model>.bed`;
    - `profiles.tsv.gz` and `plots/` for the top SNPs, and `overview.png`;
    - `README.txt`, which explains every column, and `run.json`.
  - **Python API:** `Genome`, `Model` and `score_variants`. These are for salmo-snp's server: it keeps the models
    loaded and scores one SNP at a time.
- **`scripts/09_scorer_bundle.sbatch`** and **`scorer_bundle.py`** build one model's scorer files, in
  `<results>/scorer/v1/<model>/`:
  - `fold_<k>.onnx`: tf2onnx 1.16.1, opset 13;
  - `onnx_check.tsv`;
  - `peak_counts.npz`: variant-scorer's peak predictions per fold, from the benchmark's `peak_scores.tsv`;
  - `background.npz`: the held-out |logFC| and JSD of the benchmark's 100,000 random public SNPs, which the
    percentiles are taken from;
  - `test_variants.tsv`: per fold, 30 random background SNPs and the 10 with the largest |logFC|, each with
    variant-scorer's scores;
  - `manifest.json`.

  The job fails unless both backends reproduce variant-scorer's scores of the test SNPs.
- **On Orion:**
  - `scripts/predict.sh [--gpu] [--models ...] [--all-folds] <variants> <out dir>` submits `10_predict.sbatch`. It
    runs on 16 CPU cores with onnxruntime, or on one GPU with Keras.
  - `scripts/predict_test.sbatch` runs the tests below.
- **Elsewhere:** `scripts/predict_download.sh <model>` fetches a release from salmobase and checks every file
  against its SHA256SUMS.
- **Releases:**
  - `07_release.sbatch` copies the scorer files into each release as `scorer/`.
  - The model card gains a "Score your own SNPs" section and the published AQUA-FAANG citation (Baudement et al.,
    Nat Ecol Evol 2026, as in salmo-snp's layers.yaml).
  - `06_bench_submit.sh` now queues the scorer job in each model's chain.
- **Docs and tools:**
  - `README.md` (new) and `tests/example_snps.tsv` (public SNPs plus edge cases).
  - Tools are pinned in config.yaml: `tools.onnx_py39` (tf2onnx 1.16.1, onnx 1.12.0 and onnxruntime 1.19.2 for the
    image's Python 3.9) and `tools.scorer_venv` (Python 3.13.1, numpy 2.2.6, onnxruntime 1.22.0).

Choices made here are technical, not biology. Each is stated in the outputs:

- **Default fold:** the held-out fold, as in the benchmark and the model card.
- **Percentile reference:** the benchmark's random public SNPs. The public table isn't scored yet (G adds to the SNP
  set first), and the background is a random sample of it.
- **salmo-snp score:** |logFC| by default, the first choice in hand-back item 1. Which scores go into salmo-snp
  releases is still G's call (question 5).

## Jobs

| Job | What | Outcome |
|---|---|---|
| 1547329 | `09_scorer_bundle.sbatch Gill` (cn-37, 8 CPUs) | Completed 09:16 in 5 min 27 s; `<results>/scorer/v1/Gill/`, 125 MB. ONNX against Keras, and both backends against variant-scorer: below. onnxruntime's thread-pinning errors in the log are harmless; the script now sets its threads. |
| 1547332 | `predict_test.sbatch Gill` (cn-37, 16 CPUs) | Completed 09:24 in 5 min 25 s: all four tests pass ("Tests", below) |
| 1547353 | `07_release.sbatch Gill`: the release rebuilt with `scorer/` and the new card (commit c2ef6e8) | Completed 09:25 in 8 s: 29 files. Against the copy on salmobase, only MODEL_CARD.md changed; the other 19 files are byte-identical, and the 10 scorer files are new. |
| 1547354 | `predict_test.sbatch Gill` again, on the rebuilt release with the final scorer | Completed 09:31 in 4 min 56 s: all four tests pass; 1,000 SNPs on 16 cores in 160 s |
| 1547355 | `scripts/predict.sh --top 5 tests/example_snps.tsv <results>/scorer/tests/Gill/wrapper_example` | Completed in 4 s: 9 scored, 4 not scored, each with its reason |
| 1547333, 1547335, 1547337, 1547339, 1547341 | `09_scorer_bundle.sbatch` for Liver, Brain, Testis, Ovary and Muscle | Queued after each model's five held-out scoring jobs (`chain_jobs.tsv`, column 5). Liver's (1547333) completed 05:10 on 26 November in 6 min 34 s: "Liver's scorer files". Testis's (1547337) completed 00:03 on 27 November in 4 min 56 s: "Testis's scorer files". Brain's (1547335) completed 05:14 on 27 November in 5 min 15 s: "Brain's scorer files". Ovary's (1547339) completed 03:53 on 28 November in 5 min 15 s: "Ovary's scorer files". Muscle's (1547341) completed 21:03 on 28 November in 3 min 51 s: "Muscle's scorer files" |
| 1547334, 1547336, 1547338, 1547340, 1547342-1547350 | The 13 release jobs, resubmitted with the new `07_release.sbatch` | They keep their dependencies, plus `afterany` on the model's scorer job. They replace 1547182-1547194, which were cancelled by ID: SLURM keeps a job's script as it was at submission. |

## Gill's scorer files (job 1547329)

ONNX against Keras (TensorFlow, CPU), on 104 windows per fold (64 test-peak summits and the fold's 40 test SNPs):

| Fold | Largest difference, profile logits | Largest difference, log counts |
|---|---|---|
| 0 | 1.9e-6 | 3.8e-6 |
| 1 | 1.9e-6 | 2.2e-6 |
| 2 | 1.9e-6 | 2.2e-6 |
| 3 | 1.9e-6 | 3.3e-6 |
| 4 | 1.9e-6 | 3.3e-6 |

The scorer against variant-scorer's benchmark scores (GPU) on the 200 test SNPs. "Allowed" is the manifest's
tolerance; counts are compared relatively, the rest absolutely.

| Score | onnxruntime | Keras | Allowed |
|---|---|---|---|
| ref counts | 2.9e-6 | 2.9e-6 | 1e-3 |
| alt counts | 2.8e-6 | 2.1e-6 | 1e-3 |
| logFC | 4.7e-6 | 5.0e-6 | 1e-3 |
| JSD | 2.5e-7 | 2.6e-7 | 1e-3 |
| active-allele quantile | 4.7e-6 | 4.7e-6 | 1e-3 |

The largest quantile difference, 4.7e-6, is one peak in 212,413 crossed through rounding. The background has
100,000 SNPs and each fold's peak reference 212,413 peaks.

## Liver's scorer files (job 1547333, 2026-11-26)

Built at 05:04-05:10 (6 min 34 s, cn-37), right after Liver's last held-out scoring: `<results>/scorer/v1/Liver/`,
127 MB. ONNX against Keras, on 104 windows per fold:

| Fold | Largest difference, profile logits | Largest difference, log counts |
|---|---|---|
| 0 | 3.8e-6 | 7.2e-6 |
| 1 | 3.8e-6 | 4.3e-6 |
| 2 | 3.8e-6 | 2.9e-6 |
| 3 | 2.9e-6 | 2.9e-6 |
| 4 | 5.7e-6 | 3.8e-6 |

The scorer against variant-scorer's benchmark scores on the 200 test SNPs:

| Score | onnxruntime | Keras | Allowed |
|---|---|---|---|
| ref counts | 6.1e-6 | 4.8e-6 | 1e-3 |
| alt counts | 4.6e-6 | 4.4e-6 | 1e-3 |
| logFC | 1.1e-5 | 1.0e-5 | 1e-3 |
| JSD | 3.7e-7 | 3.7e-7 | 1e-3 |
| active-allele quantile | 7.7e-6 | 7.7e-6 | 1e-3 |

Tests on Liver's release (`scripts/predict_test.sbatch Liver`, job 1548096, cn-31, 07:25-07:31, 5 min 30 s):

| Test | Outcome |
|---|---|
| 1. `--self-test` in Python 3.13 with numpy and onnxruntime only | PASS (logFC within 1.1e-5) |
| 2. `tests/example_snps.tsv` as a table and as a VCF | 13 shared rows, 0 differ; the edge cases are refused with their reasons |
| 3. salmo-snp's reader (`read_variant_scores`) on the salmo-snp file | OK: 8 rows |
| 4. speed | 1,000 SNPs on 16 cores in 167 s; 100 SNPs on 1 core in 96 s (with model loading) |

## Testis's scorer files (job 1547337, 2026-11-26)

Built at 23:58-00:03 (4 min 56 s, cn-33), right after Testis's last held-out scoring: `<results>/scorer/v1/Testis/`,
125 MB. ONNX against Keras, on 104 windows per fold:

| Fold | Largest difference, profile logits | Largest difference, log counts |
|---|---|---|
| 0 | 3.8e-6 | 2.6e-6 |
| 1 | 1.9e-6 | 3.3e-6 |
| 2 | 3.8e-6 | 3.8e-6 |
| 3 | 3.8e-6 | 2.9e-6 |
| 4 | 1.9e-6 | 2.9e-6 |

The scorer against variant-scorer's benchmark scores on the 200 test SNPs: PASS with both backends.

| Score | onnxruntime | Keras | Allowed |
|---|---|---|---|
| ref counts | 2.9e-6 | 2.1e-6 | 1e-3 |
| alt counts | 3.1e-6 | 2.5e-6 | 1e-3 |
| logFC | 4.7e-6 | 5.0e-6 | 1e-3 |
| JSD | 3.4e-7 | 3.4e-7 | 1e-3 |
| active-allele quantile | 3.8e-6 | 3.8e-6 | 1e-3 |

Tests on Testis's release (`scripts/predict_test.sbatch Testis`, job 1552972, cn-33, 01:35-01:41, 5 min 39 s):

| Test | Outcome |
|---|---|
| 1. `--self-test` in Python 3.13 with numpy and onnxruntime only | PASS (logFC within 4.7e-6) |
| 2. `tests/example_snps.tsv` as a table and as a VCF | 13 shared rows, 0 differ; the edge cases are refused with their reasons |
| 3. salmo-snp's reader (`read_variant_scores`) on the salmo-snp file | OK: 8 rows |
| 4. speed | 1,000 SNPs on 16 cores in 182 s; 100 SNPs on 1 core in 95 s (with model loading) |

Again on the release rebuilt without A22's testis library in its tests (job 1554259, cn-32, 10:41-10:49, 7 min 16 s; the same scorer files): all four pass, with the same results (logFC within 4.7e-6; 13 shared rows, 0 differ; 8 rows read), and 1,000 SNPs on 16 cores in 229 s, 100 on 1 core in 126 s (a busier node).

## Brain's scorer files (job 1547335, 2026-11-27)

Built at 05:09-05:14 (5 min 15 s, cn-37), right after Brain's last held-out scoring: `<results>/scorer/v1/Brain/`,
126 MB. ONNX against Keras, on 104 windows per fold:

| Fold | Largest difference, profile logits | Largest difference, log counts |
|---|---|---|
| 0 | 3.8e-6 | 3.8e-6 |
| 1 | 3.3e-6 | 2.4e-6 |
| 2 | 1.9e-6 | 3.8e-6 |
| 3 | 3.8e-6 | 3.8e-6 |
| 4 | 2.9e-6 | 5.7e-6 |

The scorer against variant-scorer's benchmark scores on the 200 test SNPs: PASS with both backends.

| Score | onnxruntime | Keras | Allowed |
|---|---|---|---|
| ref counts | 5.7e-6 | 4.2e-6 | 1e-3 |
| alt counts | 5.9e-6 | 3.6e-6 | 1e-3 |
| logFC | 8.2e-6 | 7.1e-6 | 1e-3 |
| JSD | 2.7e-7 | 2.9e-7 | 1e-3 |
| active-allele quantile | 7.3e-6 | 7.3e-6 | 1e-3 |

Tests on Brain's release (`scripts/predict_test.sbatch Brain`, job 1553650, cn-37, 05:15-05:21, 6 min 3 s):

| Test | Outcome |
|---|---|
| 1. `--self-test` in Python 3.13 with numpy and onnxruntime only | PASS (logFC within 8.2e-6) |
| 2. `tests/example_snps.tsv` as a table and as a VCF | 13 shared rows, 0 differ; the edge cases are refused with their reasons |
| 3. salmo-snp's reader (`read_variant_scores`) on the salmo-snp file | OK: 8 rows |
| 4. speed | 1,000 SNPs on 16 cores in 174 s; 100 SNPs on 1 core in 100 s (with model loading) |

## Ovary's scorer files (job 1547339, 2026-11-28)

Built at 03:48-03:53 (5 min 15 s, cn-37), right after Ovary's last held-out scoring: `<results>/scorer/v1/Ovary/`,
127 MB. ONNX against Keras, on 104 windows per fold:

| Fold | Largest difference, profile logits | Largest difference, log counts |
|---|---|---|
| 0 | 1.9e-6 | 2.6e-6 |
| 1 | 3.8e-6 | 2.4e-6 |
| 2 | 1.9e-6 | 2.4e-6 |
| 3 | 1.9e-6 | 3.8e-6 |
| 4 | 3.8e-6 | 3.5e-6 |

The scorer against variant-scorer's benchmark scores on the 200 test SNPs: PASS with both backends.

| Score | onnxruntime | Keras | Allowed |
|---|---|---|---|
| ref counts | 2.5e-6 | 2.5e-6 | 1e-3 |
| alt counts | 2.4e-6 | 2.2e-6 | 1e-3 |
| logFC | 4.2e-6 | 4.7e-6 | 1e-3 |
| JSD | 2.7e-7 | 3.2e-7 | 1e-3 |
| active-allele quantile | 4.5e-6 | 4.5e-6 | 1e-3 |

Tests on Ovary's release (`scripts/predict_test.sbatch Ovary`, job 1556665, cn-37, 04:22-04:27, 5 min 14 s):

| Test | Outcome |
|---|---|
| 1. `--self-test` in Python 3.13 with numpy and onnxruntime only | PASS (logFC within 4.2e-6) |
| 2. `tests/example_snps.tsv` as a table and as a VCF | 13 shared rows, 0 differ; the edge cases are refused with their reasons |
| 3. salmo-snp's reader (`read_variant_scores`) on the salmo-snp file | OK: 8 rows |
| 4. speed | 1,000 SNPs on 16 cores in 168 s; 100 SNPs on 1 core in 94 s (with model loading) |

## Muscle's scorer files (job 1547341, 2026-11-28)

Built at 21:00-21:03 (3 min 51 s, cn-37), right after Muscle's last held-out scoring: `<results>/scorer/v1/Muscle/`,
128 MB. ONNX against Keras, on 104 windows per fold:

| Fold | Largest difference, profile logits | Largest difference, log counts |
|---|---|---|
| 0 | 3.8e-6 | 3.3e-6 |
| 1 | 3.8e-6 | 2.9e-6 |
| 2 | 3.8e-6 | 2.4e-6 |
| 3 | 3.8e-6 | 2.4e-6 |
| 4 | 3.8e-6 | 1.9e-6 |

The scorer against variant-scorer's benchmark scores on the 200 test SNPs: PASS with both backends.

| Score | onnxruntime | Keras | Allowed |
|---|---|---|---|
| ref counts | 3.3e-6 | 3.8e-6 | 1e-3 |
| alt counts | 7.6e-6 | 6.6e-6 | 1e-3 |
| logFC | 1.2e-5 | 1.3e-5 | 1e-3 |
| JSD | 2.8e-7 | 2.9e-7 | 1e-3 |
| active-allele quantile | 3.2e-6 | 3.2e-6 | 1e-3 |

Tests on Muscle's release (`scripts/predict_test.sbatch Muscle`, job 1557020, cn-37, 21:09-21:14, 4 min 58 s):

| Test | Outcome |
|---|---|
| 1. `--self-test` in Python 3.13 with numpy and onnxruntime only | PASS (logFC within 1.2e-5) |
| 2. `tests/example_snps.tsv` as a table and as a VCF | 13 shared rows, 0 differ; the edge cases are refused with their reasons |
| 3. salmo-snp's reader (`read_variant_scores`) on the salmo-snp file | OK: 8 rows |
| 4. speed | 1,000 SNPs on 16 cores in 151 s; 100 SNPs on 1 core in 95 s (with model loading) |
## Tests (job 1547332, `scripts/predict_test.sbatch Gill`)

1. **Self-test in Python 3.13.1** with numpy 2.2.6 and onnxruntime 1.22.0 only (no TensorFlow installed), as salmo-snp
   would run it: PASS, with the same differences as above (logFC 4.7e-6).
2. **`tests/example_snps.tsv` as a table and as a VCF** (plus one multi-allelic row, which became two rows): the 13
   shared rows have identical scores.
   - Nine rows were scored, including the `ssa25` and `chr2` chromosome names and lower-case alleles.
   - Four were reported with their reasons: swapped alleles ("ref is T, but Ssal_v3.1 has C ... may be swapped"), an
     indel, MT, and position 500.
   - The three `strong_in_peak` SNPs reproduce their benchmark scores. For example, 22:60384449 G>C has logFC -0.460,
     JSD 0.070, active-allele quantile 0.985 and |logFC| percentile 99.9.
3. **salmo-snp's own reader** (`snpdata.build.read_variant_scores`, salmo-snp 58267fe, with duckdb 2.0.1) read the
   score file: 8 rows (the 9 scored rows less one duplicate), with salmo-snp's percentiles.
4. **Speed**, with onnxruntime on cn-37, model loading included:
   - 1,000 random background SNPs on 16 cores: 181 s, about 5.5 SNPs a second;
   - 100 SNPs on 1 core: 94 s, about 1 s per SNP.

## Gill's release with the scorer (2026-11-25 09:25)

- `<results>/release/v1/Gill/scorer/` holds the files above. The card gains "Score your own SNPs" and the published
  AQUA-FAANG citation.
- Dry run of `scripts/08_salmobase_sync.sh Gill` (login-03, 09:27):
  - 11 new entries (`scorer/` and its 10 files), nothing deleted; 651 MB in all.
  - rsync would also refresh the 20 earlier files, because the rebuild gave them new modification times. Their
    contents are unchanged, so rsync's delta transfer sends almost nothing for them.
- **Uploaded** (G, 2026-11-25: "Yes, upload it"): `MODE=run scripts/08_salmobase_sync.sh Gill` on login-03, as a
  background task, 09:56. The log is `<results>/logs/salmobase_sync_Gill_20261125_0956.log`.
  - 131 MB sent: the scorer files, plus rsync's delta checks of the 20 unchanged files. The server's copy matches
    SHA256SUMS.
  - All files are 644 and folders 755. A second dry run sends nothing.
  - <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/scorer/> is public.
- **The path outside Orion, on the published files** (job 1547392, 1 min 12 s on 8 CPUs):
  - `scripts/predict_download.sh Gill` fetched the 19 files the ONNX scorer needs (13 s, every file checked against
    SHA256SUMS; the Keras models are skipped as designed).
  - The self-test then ran in Python 3.13 without TensorFlow, on the Ensembl-named FASTA (`1`-`29` plus 3,982
    scaffolds and MT, as users download it): PASS, logFC within 4.7e-6.
  - `tests/example_snps.tsv` gave the same scores as on Orion. With no matplotlib in that environment the plots were
    skipped, as designed, and `run.json` says so.
- **Fix:** a genome without a `.fai` in a read-only folder could not be indexed when no output folder was given
  (`--self-test`). The index now falls back to the user's cache (`~/.cache/salmo-chrombpnet/`, named with the
  FASTA's size). This was tested on a small FASTA in a read-only folder.

## The scorer in the releases (G, 2026-11-25: "Add the scorer script to the releases under the same licence")

- `scripts/chrombpnet_predict.py` (scorer 1.0.1) changes:
  - its header carries the release LICENSE's `Required Notice:` line (Copyright 2026 NMBU), PolyForm Noncommercial
    1.0.0, as PolyForm asks of every copy;
  - it credits variant-scorer (MIT License, Copyright (c) 2022 Kundaje Lab) for the scoring rules it reimplements;
  - its docstring is written for users of a release: install, then run from the release folder.
- Each model's `scorer/` now carries `chrombpnet_predict.py`, the version that passed that model's checks.
  - `scorer_bundle.py` copies it in. The queued scorer jobs (Liver, Brain, Testis, Ovary, Muscle) read that file
    when they start, so they needed no resubmission.
  - For Gill it was copied into `<results>/scorer/v1/Gill/` directly.
- The card points to `scorer/chrombpnet_predict.py` with install and run commands. Its licence section covers the
  models and the scorer, with the variant-scorer credit. The scorer's README.txt now wraps its licence and citation
  paragraph.

| Job | What | Outcome |
|---|---|---|
| 1547401, 1547403, 1547408 | `07_release.sbatch Gill` (commits a78e777, bf49db6, da081d9; the last is the release) | Completed in 5-6 s each: 30 files, now with `scorer/chrombpnet_predict.py` |
| 1547404, 1547409 | The release's own copy of the script, run from the release folder as the card says (Python 3.13 without TensorFlow, Ensembl FASTA) | Completed in 59 s each. Release checksums OK; the copy equals the repository's (da081d9); self-test PASS (logFC within 4.7e-6); the example SNPs give the same scores as before |

Dry run of `scripts/08_salmobase_sync.sh Gill` (login-03, 10:16):

- release checksums OK;
- one new file (`scorer/chrombpnet_predict.py`), nothing deleted;
- MODEL_CARD.md and SHA256SUMS change;
- the other files differ only in their modification times (rsync's `..t`), so their contents aren't sent again.

**Uploaded** (G, 2026-11-25: "Yes, upload it"): `MODE=run scripts/08_salmobase_sync.sh Gill` on login-03, as a
background task, 10:17. The log is `<results>/logs/salmobase_sync_Gill_20261125_1017.log`.

- 452 KB sent (the script, the card, SHA256SUMS, and rsync's delta checks). The server's copy matches SHA256SUMS.
- All files are 644 and folders 755. A second dry run sends nothing.
- Over HTTPS, <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/scorer/chrombpnet_predict.py>
  and the card match their checksums, and the public SHA256SUMS is identical to Orion's.
