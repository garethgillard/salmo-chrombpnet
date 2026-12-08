# Step 6: benchmark and QC (started 2026-11-24)

G (2026-11-24): "Continue with v3.1, as all our other data for testing is to that genome. Decide the next steps and
what can be run in parallel."

The plan is AGENTS.md's "Benchmark and QC plan" (Evaluation). It runs in the training order (BodyMap and gill first,
then ImmunoMap, DevMap last), on the per-tissue models of step 5 (`reports/step5_tissue_models.md`). Everything that
does not need the new models was started while they train.

## Preparation, in parallel with the training

- **Allelic imbalance in the 12 fish, for every BodyMap tissue and gill** (`scripts/ai_fish.sh`,
  `04_ai_counts.sbatch`, `04_ai_mappability.sbatch`; settings as for liver, AGENTS.md Decided).
  - `ai_fish.sh` now also takes the 2026 gill libraries: dataset BodyMap_gill_2026, and the fish list anywhere in the
    conditions.tsv note.
  - Fish: Brain, Gonad and Muscle 12 each; Gill 6 (J9, J10, J15, J16, J18, A22: the replicates kept by QC).
  - The gonad fish split into the Ovary and Testis models by sex when they are tested.
- **caQTL sets** (`scripts/04_vt_sets.sbatch Liver,Brain,Gonad,Muscle 4 100000 <results>/benchmark/caqtl`):
  salmo-snp's matching (10 controls per lead, same distance-to-gene and public MAF bins, seed 1), in a folder of
  their own so the pilot's liver inputs stay as they were.

  | Tissue | caQTL leads | Matched controls |
  |---|---|---|
  | Liver | 291 | 2,910 |
  | Brain | 469 | 4,690 |
  | Gonad | 208 | 2,080 |
  | Muscle | 125 | 1,250 |

  Plus the same 100,000-SNP background sample as the pilot (same seed).
- **Synchrosmolt gill eQTL sets** (`scripts/04_eqtl_sets.sbatch`, `eqtl_synchrosmolt_sets.py`):
  - source: github.com/celiand/eQTL_WGD_salmo at `0ecaccd` (config.yaml `benchmark.eqtl_commit`);
  - alleles from salmo-snp's `synchrosmolt_af.parquet`, each reference base checked against the genome;
  - likely-causal SNPs (posterior probability >= 0.9) against unlikely ones (< 0.01) in the same fine-mapped genes,
    and the cis lead SNPs with their slopes;
  - the repository has no licence, so this is an internal test until the authors agree.
- **Merged against per-condition, liver:** the Liver_Mature_Female fold 4 model scores the liver test SNPs on fold 4's
  test chromosomes (`04_vt_score.sbatch`, on a GPU the waiting training array left free). Folds 0-2 were scored for the
  DeepFARM comparison, so four of its five folds are covered.
- The training array runs at Nice 1000, so these short GPU jobs go first when a GPU frees up.

### Results of the preparation

**Allelic-imbalance sites** (het in at least one fish, at least 10 reads in that fish's library, passing the mapping
check):

| Tissue | Fish | Fish-sites with >= 10 reads | Sites checked | Sites kept |
|---|---|---|---|---|
| Liver (step 4) | 12 | 57,035 | 23,091 | 22,279 (96.5%) |
| Brain | 12 | 140,036 | 54,672 | 52,476 (96.0%) |
| Gonad | 12 | 28,811 | 16,858 | 16,216 (96.2%) |
| Muscle | 12 | 14,538 | 8,115 | 7,769 (95.7%) |
| Gill | 6 | 1,935 | 1,545 | 1,513 (97.9%) |

The test needs reads, so it follows each tissue's ATAC signal: brain has the most sites, and gill, with its weak
libraries, very few.

**Synchrosmolt gill eQTL sets** (`<results>/benchmark/eqtl_synchrosmolt/summary.tsv`):
- All but 43 of the 168,600 fine-mapping rows have alleles in salmo-snp's table. salmo-snp's `start` is 0-based (the
  reference base matches the genome at start+1 for 100% of a sample), and no SNP's reference base differs from the
  genome.
- 996 genes have a SNP at posterior probability >= 0.9: 3,305 likely rows and 75,562 unlikely rows (< 0.01) in those
  genes; 36,106 rows in between are left out.
- 7,425 of the 7,431 cis lead SNPs have alleles.
- 72,179 SNPs to score.

**Liver_Mature_Female fold 4:** 24,177 SNPs scored, so folds 0, 1, 2 and 4 of the per-condition liver model are ready
for the comparison.

## The benchmark SNP list and its scoring

- `scripts/06_bench_lists.sh`: one list for all six BodyMap and gill models, so each tissue's test can also be run with
  the other tissues' models (does the matching tissue predict best?). It is the union of every tissue's
  allelic-imbalance sites, the caQTL sets and background, and the eQTL SNPs: 241,881 SNPs, 43,606-52,923 per fold
  (`<results>/benchmark/lists/`).
- DeepFARM scores it on CPU (job 1542971; `<results>/benchmark/deepfarm/all.tsv.gz`).
- `scripts/06_bench_submit.sh 1542671`: 30 scoring jobs (jobs 1542973-1543002), one per model and fold, each waiting for
  its training task, then scoring that fold's held-out SNPs with active-allele quantiles. About 25 GPU-hours in all.

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1542815, 1542817, 1542819, 1542821 | `04_ai_counts.sbatch` Brain, Gonad, Muscle (arrays 1-12), Gill (1-6) | completed, about 1-2 min per fish |
| 1542816, 1542818, 1542820, 1542822 | `04_ai_mappability.sbatch` Brain, Gonad, Muscle, Gill (after their counts) | completed in 6 s to 2 min: the table above |
| 1542826 | `04_vt_score.sbatch Liver_Mature_Female 4 main` (liver test SNPs on fold 4's test chromosomes) | completed in 25 min: 24,177 SNPs |
| 1542827 | `04_vt_sets.sbatch Liver,Brain,Gonad,Muscle 4 100000 <results>/benchmark/caqtl` | completed: the caQTL table above |
| 1542848 | `04_eqtl_sets.sbatch` | completed in 1 min: the eQTL sets above |
| 1542971 | `04_deepfarm.sbatch score` (the benchmark list, 241,881 SNPs) | moved to the GPU partition's spare CPUs (the CPU nodes were out of memory for others' queued jobs); running |
| 1542973-1543002 | `04_vt_score.sbatch <model> <fold> tissue`, each after its training task | cancelled with the first training array (re-ordered); queued again below |

## The benchmark and release pipeline (2026-11-24, G: "go ahead and write the benchmark tests")

Everything is queued behind each model's training, so each model is scored, tested and packaged as soon as its five
folds finish (`scripts/06_bench_submit.sh <agreement-list job> <DeepFARM job>`; job IDs in
`<results>/benchmark/chain_jobs.tsv`).

| Step | Script | What it does |
|---|---|---|
| held-out scoring | `04_vt_score.sbatch` | each fold scores the benchmark SNPs on its test chromosomes (with active-allele quantiles), after that fold's training task |
| agreement scoring | `04_vt_score.sbatch` with `VT_PEAKS=0` | every fold scores the 11,715 agreement SNPs (`06_bench_agreement_list.sbatch`: allelic-imbalance sites with binomial p < 0.01 in a fish, caQTL leads, likely-causal eQTL SNPs) |
| tests | `06_bench_model.sbatch` (`bench_model.py`) | allelic imbalance in the model's own fish (Ovary and Testis by sex), with DeepFARM on the same fish-sites (all chromosomes and 21+25); caQTL leads against matched controls, everywhere and in peaks, with region-only controls, DeepFARM and salmo-snp's chromatin layer, motif rule and tier <= 1; Synchrosmolt eQTLs (likely against unlikely SNPs within genes; cis-lead direction); fold agreement; per-fold QC |
| cross-model | `06_bench_cross.sbatch` (`bench_cross.py`) | one row per model; tissue specificity (each tissue's significant fish-sites scored by every model); merged Liver against per-condition Liver_Mature_Female; QC of all 70 fold models |
| release | `07_release.sbatch` (`release_card.py`) | `<results>/release/v1/<model>/`: the five fold models, training peaks, QC, TF-MoDISco summary, benchmark tables, MODEL_CARD.md, SHA256SUMS; after the tests and the fold-4 TF-MoDISco job |

Head kidney and DevMap models get the release only (QC and motifs): their fish have no genotypes, and DevMap's
samples are embryo pools.

**Test on existing scores** (job 1543306): `bench_model.py` on the per-condition Liver_Mature_Female model's held-out
scores (folds 0, 1, 2 and 4), with the Liver model's fish (`--as-model Liver`), in
`<results>/benchmark/results/Liver_Mature_Female_as_Liver/`. These are also the per-condition side of the
merged-against-per-condition check.
- Allelic imbalance: 12 fish, 55,149 fish-sites, 2,949 significant, as in step 4. Direction agreement 66.9%
  (64.9-68.8%) at the 2,240 fish-sites with a score, from 49% in the smallest quarter of |logFC| to 89% in the
  largest; Pearson r 0.35. On chromosome 25 (21 has no fold-3 model): 78.6% of 56.
- caQTL leads (217 with scores): |logFC| AUC 0.54 (0.50-0.59), top 10% 1.5x; |logFC| x JSD x quantile AUC 0.61;
  the region-only control (predicted openness) AUC 0.66, 3.2x; salmo-snp's chromatin layer 3.7x and liver tier <= 1
  22x. Within peaks (62 leads): |logFC| AUC 0.56 (0.46-0.65).
- The eQTL and fold-agreement parts ran too but had little data here (these old score lists hold few eQTL SNPs, and
  this model has no all-fold scores).
- One fix found by the test: the image has no parquet reader (an earlier check had picked up a user-site package), so
  `04_vt_sets.sbatch` now writes TSV copies of the caQTL sets and background, which the tests read.

| Job | Script | Outcome |
|---|---|---|
| 1543203 | `06_bench_agreement_list.sbatch` | failed on the parquet read; fixed |
| 1543305 | `06_bench_agreement_list.sbatch` (GPU-node CPUs) | completed in 18 s: 11,715 SNPs |
| 1543210, 1543306 | `06_bench_model.sbatch Liver_Mature_Female --as-model Liver --run main` (test) | failed on the parquet read; then completed in 17 s |
| 1543308 | `06_bench_cross.sbatch` (test) | completed |
| 1543214-1543300 | the queued chain (`06_bench_submit.sh 1543203 1542971`; agreement jobs moved to 1543305) | waiting for training. First to start, 22:56: Gill fold 2's agreement scoring (1543219, completed in 3 min, 11,715 SNPs) and held-out scoring (1543218, completed 23:30 in 34 min, 45,217 SNPs). Gill fold 3's from 00:53: agreement scoring (1543221) completed in 3 min; held-out scoring (1543220) completed 01:28 in 35 min, 50,636 SNPs. Gill fold 0's from 02:01: agreement scoring (1543215) completed in 3 min; held-out scoring (1543214) completed 02:36 in 35 min, 52,923 SNPs. Gill folds 4 and 1 from 03:05 and 03:07: agreement scoring (1543223, 1543217) completed in 3 min each; held-out scoring (1543222, 1543216) completed 03:37 and 03:43 (32 and 36 min). Brain fold 0's from 11:04: agreement scoring (1543242) completed in 3 min, 11,715 SNPs; held-out scoring (1543241) completed 11:45 in 42 min, 52,923 SNPs. Liver fold 3's from 18:03: agreement scoring (1543235) completed in 3 min, 11,715 SNPs; held-out scoring (1543234) completed 18:57 in 53 min, 50,636 SNPs. Liver fold 2's from 20:08: agreement scoring (1543233) completed in 3 min, 11,715 SNPs; held-out scoring (1543231) completed 21:01 in 52 min, 45,217 SNPs. Liver fold 0's from 20:15: agreement scoring (1543228) completed in 3 min, 11,715 SNPs; held-out scoring (1543227) completed 21:09 in 54 min, 52,923 SNPs. Brain fold 1's from 20:29: held-out scoring (1543243) completed 21:12 in 44 min, 49,499 SNPs; agreement scoring (1543244), which waited for a GPU outside gn-2, completed 21:04 in 3 min, 11,715 SNPs. Liver fold 1's from 00:13 on 26 November: held-out scoring (1543229) completed 01:08 in 54 min, 49,499 SNPs; agreement scoring (1543230) completed 01:11 in 3 min, 11,715 SNPs. Liver fold 4's from 04:10: agreement scoring (1543237) completed in 3 min, 11,715 SNPs; held-out scoring (1543236) completed 05:04 in 54 min, 43,606 SNPs. Testis fold 0's from 10:51: agreement scoring (1543255) completed in 4 min, 11,715 SNPs; held-out scoring (1543254) completed 11:32 in 40 min, 52,923 SNPs. Testis fold 1's from 14:01: agreement scoring (1543257) completed in 3 min, 11,715 SNPs; held-out scoring (1543256) completed 14:42 in 40 min, 49,499 SNPs. Brain fold 4's from 15:08: agreement scoring (1543250) completed in 3 min, 11,715 SNPs; held-out scoring (1543249) completed 15:49 in 41 min, 43,606 SNPs. Testis fold 2's from 15:11: agreement scoring (1543259) completed in 3 min, 11,715 SNPs; held-out scoring (1543258) completed 15:51 in 40 min, 45,217 SNPs. Brain fold 2's from 15:59: agreement scoring (1543246) completed in 3 min, 11,715 SNPs; held-out scoring (1543245) completed 16:40 in 41 min, 45,217 SNPs. Testis fold 3's from 16:20: agreement scoring (1543261) completed in 3 min, 11,715 SNPs; held-out scoring (1543260) completed 17:00 in 40 min, 50,636 SNPs. Testis fold 4's from 23:18: agreement scoring (1543263) completed in 3 min, 11,715 SNPs; held-out scoring (1543262) completed 23:57 in 40 min, 43,606 SNPs. Brain fold 3's from 04:27 on gn-3: agreement scoring (1543248) completed in 3 min, 11,715 SNPs; held-out scoring (1543247) completed 05:09 in 42 min, 50,636 SNPs. Ovary fold 2's from 05:59 on gn-3: agreement scoring (1543272) completed in 3 min; held-out scoring (1543271) completed 06:59 in 59 min, 45,217 SNPs. Ovary fold 0's from 08:59 on gn-3: agreement scoring (1543268) completed in 3 min; held-out scoring (1543267) completed 10:00 in 61 min, 52,923 SNPs. Ovary fold 3's from 09:41: agreement scoring (1543274, gn-2) completed in 3 min; held-out scoring (1543273, gn-1) completed 10:41 in 59 min, 50,636 SNPs. Ovary fold 1's from 12:31 on gn-3: agreement scoring (1543270) completed in 3 min; held-out scoring (1543269) completed 13:31 in 61 min, 49,499 SNPs. Ovary fold 4's from 02:49 on 28 November: agreement scoring (1543276, gn-0) completed in 3 min; held-out scoring (1543275, gn-2) completed 03:48 in 58 min, 43,606 SNPs. Ovary's tests (1543277, 2 min), cross-model test (1543278) and scorer files (1547339) completed 03:50-03:53; TF-MoDISco (1543187) 04:18; release (1547340) 04:19; scorer tests on the release (1556665) passed 04:27. Muscle fold 4's from 07:17 on gn-1: agreement scoring (1543289) completed in 3 min; held-out scoring (1543288) completed 08:34 in 77 min, 43,606 SNPs. Muscle fold 3's from 08:57 on gn-1: agreement scoring (1543287) completed in 3 min; held-out scoring (1543286) completed 10:15 in 78 min, 50,636 SNPs. Muscle fold 0's from 16:44 on gn-0: agreement scoring (1543281) completed in 3 min; held-out scoring (1543280) completed 18:03 in 79 min, 52,923 SNPs. Muscle fold 1's on gn-0: held-out scoring (1543282) completed 19:23 in 79 min, 49,499 SNPs; agreement scoring (1543283) after it, 3 min. Muscle fold 2's on gn-1: held-out scoring (1543284) completed 21:00 in 80 min; agreement scoring (1543285) after it, 3 min. Muscle's tests (1543290, 2 min), cross-model test (1543291), scorer files (1547341) and release (1547342) completed 21:03-21:05; scorer tests on the release (1557020) passed 21:14 |
| 1543224 | `06_bench_model.sbatch Gill` | completed 03:45 (1 min 51 s): next section |
| 1543225 | `06_bench_cross.sbatch` | completed 03:45 (3 s): Gill's rows in `<results>/benchmark/results/cross/`; the merged-against-per-condition table waits for the Liver model |
| 1543226 | `07_release.sbatch Gill` | completed 04:17 (6 s), but with the script as it was at submission (15:55): no LICENSE (next section). Rebuilt with the fixed script as 1547180, and after its commit as 1547181 (04:26) |
| 1543238 | `06_bench_model.sbatch Liver` | completed 05:06 on 26 November (2 min 18 s): "Liver, the second model through the tests" |
| 1543239 | `06_bench_cross.sbatch` | completed 05:06 (4 s): the merged-against-per-condition table and tissue specificity (Liver section) |
| 1543264 | `06_bench_model.sbatch Testis` | completed 00:00 on 27 November (1 min 54 s): "Testis, the third model through the tests" |
| 1543265 | `06_bench_cross.sbatch` | completed 00:00 (4 s): Testis's rows in tissue specificity (Testis section) |
| 1543186 | `04_modisco.sbatch Testis` (fold 4) | completed 01:31 (2 h 12 min, cn-33): "Testis's release" |
| 1547338 | `07_release.sbatch Testis` | completed 01:31 (8 s): "Testis's release" |
| 1552972 | `predict_test.sbatch Testis` | completed 01:41 (5 min 39 s, cn-33): all four scorer tests pass ("Testis's release") |
| 1543251 | `06_bench_model.sbatch Brain` | completed 05:10 on 27 November (1 min 33 s, cn-37): "Brain, the fourth model through the tests" |
| 1543252 | `06_bench_cross.sbatch` | completed 05:11 (5 s): Brain's rows in tissue specificity (Brain section) |
| 1547336 | `07_release.sbatch Brain` | completed 05:14 (7 s): "Brain's release" |
| 1553650 | `predict_test.sbatch Brain` | completed 05:21 (6 min 3 s, cn-37): all four scorer tests pass ("Brain's release") |
| 1554256-1554259 | Testis without A22's testis library (G, 2026-11-27): `06_bench_model.sbatch Testis`, `06_bench_cross.sbatch`, `07_release.sbatch Testis`, `predict_test.sbatch Testis`, chained | submitted 09:02; the first waited for a CPU slot behind larger jobs (none can be backfilled without a time limit). Limits set at 10:00 (next row), but it still could not start: every CPU node's memory was fully booked (0-19 GB unallocated each) and it asked for 24 GB. Its memory request was lowered to 8 GB (it used at most 1 GB in five runs), and it started at 10:01 on cn-34. Tests done 10:03 (1 min 58 s), cross tables 10:03 (8 s), release 10:04 (21 s); scorer tests 10:41-10:49 on cn-32, all four pass ("Testis without A22's testis library") |
| 34 queued jobs | time limits (G, 2026-11-27 about 09:55: "You can add time to jobs where appropriate to fit them in the queue faster. But for long jobs where we don't want to risk them stopping, leave out the time"), `scontrol update jobid=<id> TimeLimit=<t>` at 10:00 | tests (`bench_model`) 1 h, cross tables 30 min, releases (11) 1 h, scorer files (2) 1 h, scorer tests 1 h, held-out scoring (7) 6 h, agreement scoring (7) 1 h: each well above its longest run so far (2 min, 5 s, 10 s, 7 min, 6 min, 1 h, 4 min). TF-MoDISco (8 jobs) and training stay without a limit. The scripts carry the same limits from now on (AGENTS.md, How to work). Memory requests lowered at the same time, in the queued jobs and the scripts: tests 24 to 8 GB (at most 1 GB used), cross tables and releases 8 to 4 GB |
| 1543184 | `04_modisco.sbatch Liver` (fold 4) | completed 07:19 (3 h 15 min, cn-37): "Liver's release" |
| 1547334 | `07_release.sbatch Liver` | completed 07:19 (10 s): "Liver's release" |
| 1547182-1547194 | `07_release.sbatch <model>` for the other 13 models, resubmitted with the fixed script and the same dependencies (`chain_jobs.tsv`); their old jobs 1543240, 1543253, 1543266, 1543279, 1543292, 1543293, 1543294, 1543295, 1543296, 1543297, 1543298, 1543299 and 1543300 cancelled | queued |

## Gill, the first model through the tests (2026-11-25 03:45)

`<results>/benchmark/results/Gill/` (`summary.tsv`, `ai.tsv`, `eqtl.tsv`, `folds.tsv`, `qc.tsv`): 241,881
benchmark SNPs, each scored by the fold that held its chromosome out. There is no gill caQTL set (the caQTL sets are
liver, brain, gonad and muscle).

| Test | n | ChromBPNet | Other scores |
|---|---|---|---|
| Allelic imbalance, 6 fish: direction agreement at significant fish-sites (q < 0.1) | 10 of 1,899 fish-sites tested | 0.50 (0.24-0.76) | DeepFARM 0.50 |
| Allelic imbalance: Pearson r with the observed log2 ratio, all tested fish-sites | 1,899 | 0.074 (p 0.001); Spearman 0.060 | |
| Synchrosmolt eQTL: likely-causal against unlikely SNPs of the same genes, AUC | 765 genes; 2,554 likely, 75,560 unlikely | \|logFC\| 0.523 (0.515-0.534); \|logFC\| x JSD x quantile 0.552 | no-allele control 0.559; DeepFARM 0.547 (gill tracks), 0.563 (largest of 48 ATAC tracks) |
| the same, in the model's training peaks | 48 genes; 53 likely, 221 unlikely | \|logFC\| 0.641 (0.576-0.719) | control 0.625; DeepFARM 0.712 (0.614-0.784), 0.561 |
| eQTL cis leads: sign of logFC equals the sign of the slope (slope taken per ALT allele) | 7,425 | 0.493 (0.481-0.504) | |
| Fold agreement on the 11,715 agreement SNPs: pairwise r of logFC | 11,715 | 0.674 (0.646-0.728) | held-out fold against the mean of the other four: r 0.773, same sign 73% |

- **Allelic imbalance** can't test gill's direction: its libraries are weak (1,935 fish-sites with at least 10 reads,
  against 140,036 in brain), and only 10 fish-sites are significant. Over all 1,899 tested fish-sites, ChromBPNet's
  logFC goes with the observed allele ratio, but weakly (r 0.07).
- **eQTL:** the allele effect (|logFC|) barely ranks the likely-causal SNPs above the unlikely ones of the same gene
  (AUC 0.52). The no-allele control (predicted openness at the reference allele) does better (0.56), and so does DeepFARM
  (0.55-0.56). A gene's top-scoring SNP is a likely one in 17.7% of genes, as expected by chance (18.1%).
  - In the model's training peaks the allele effect separates them better (0.64), but DeepFARM's gill tracks do better
    still (0.71). These are only 48 genes, so the intervals are wide.
  - Cis-lead direction is at chance (49.3%; 50.6% of the 346 in training peaks).
- **Fold agreement** is fair: the five folds' logFC correlate at 0.65-0.73 on the same SNPs.
- So the gill model predicts accessibility well (counts r 0.60 in test peaks, against 0.03 for the bias model), but its
  variant effects find little signal in these tests. The pilot liver model was similar: caQTL |logFC| AUC 0.54,
  against 0.66 for the region-only control.

## Gill's release (built 2026-11-25 04:26; on salmobase 07:39)

`<results>/release/v1/Gill/`: 497 MB, 20 files: the five fold models (bias-free, and with the bias model), the
training peaks, `qc.tsv`, `motifs_fold4.txt`, `benchmark/`, LICENSE, MODEL_CARD.md and SHA256SUMS.

- **TF-MoDISco** on fold 4 (1543177, 1 h 12 min on 4 CPUs): 57 motifs from 19,676 seqlets in 30,000 test peaks, 3% of
  them in a Tn5-like motif (pattern 10). The largest, by their best known match: SP/KLF (3,869 seqlets), CTCF (1,804),
  ETS (ERG, ETS1; 1,639), NFY (1,479), two grainyhead patterns (GRHL1/2; 629 and 519) and a p53-family one (435).
  Patterns 1, 5, 9 and 11 (386-3,771 seqlets) have no good match.
- **Fixes before publishing** (commit 8e5d2d8):
  - LICENSE: SLURM keeps a job's script as it was at submission. The chain was submitted at 15:55, before the licence
    copy was added to `07_release.sbatch` (16:12), so the first build (1543226) had no LICENSE, though its card linked
    one. Gill's release was rebuilt, and the other 13 release jobs were resubmitted (table above). No other queued job
    has an outdated script: the stored scripts of the scoring, tests, cross-model, TF-MoDISco and training jobs match
    the repository.
  - The Synchrosmolt eQTL results stay out of releases (config.yaml `release.include_eqtl: false`): AGENTS.md keeps
    them an internal test until the authors agree. They stay in `<results>/benchmark/results/Gill/`.
  - The card is public: no notes from `models.tsv` (they quote internal decisions) and no Orion paths. The `|logFC|`
    row had broken its table (pipes now escaped). The Ss4R columns show LORe, AORe and no homeologous block, with a
    note on how to read them. Tables with no rows (Gill's caQTL) are left out.
- **Dry run** of `scripts/08_salmobase_sync.sh Gill` (login-03, 04:29): checksums OK; 20 files, 521 MB, all new, to
  `salmobase:datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/`; nothing deleted; the server has 1.2 TB free.
  (The script, and three other `.sh` scripts, weren't executable; now they are.)
- **Uploaded** (G, 2026-11-25: "You can upload gill release to salmobase"): `MODE=run scripts/08_salmobase_sync.sh
  Gill` on login-03 as a background task, 07:39 (log `<results>/logs/salmobase_sync_Gill_20261125_0739.log`).
  - Staged in the salmobase share (`/mnt/project/ELIXIR/salmobase/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/`),
    then 521 MB sent to the server; its copy matches SHA256SUMS. Files are 644 and directories 755; nothing outside
    `datasets/chrombpnet/` was touched, and nothing was deleted.
  - Public at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Gill/>: MODEL_CARD.md, LICENSE
    and fold 0's bias-free model, downloaded over HTTPS, match their checksums, and SHA256SUMS is identical to
    Orion's. A second dry run sends nothing.

## Liver, the second model through the tests (2026-11-26 05:06)

`<results>/benchmark/results/Liver/`: 241,881 benchmark SNPs, each scored by the fold that held its chromosome out
(tests 1543238, cross-model tables 1543239).

| Test | n | ChromBPNet | Other scores |
|---|---|---|---|
| Allelic imbalance, 12 fish: direction agreement at significant fish-sites (q < 0.1) | 2,949 of 55,149 fish-sites tested | 0.701 (0.684-0.717); largest quarter of \|logFC\| 0.885 (0.860-0.906) | DeepFARM (each fish's condition) 0.597 (0.579-0.614); paired, exact McNemar p 8e-20 |
| the same, chromosomes 21 and 25 (DeepFARM held them out too) | 116 | 0.716 (0.628-0.790) | DeepFARM 0.552 (0.461-0.639); McNemar p 0.011 |
| Allelic imbalance: Pearson r with the observed log2 ratio | 2,949 significant; 55,149 tested | 0.355; 0.202 | DeepFARM 0.116 (significant) |
| Liver caQTL leads against matched controls, AUC | 291 leads, 2,910 controls | \|logFC\| 0.574 (0.539-0.611); \|logFC\| x JSD x quantile 0.643 (0.608-0.678) | no-allele control 0.683 (0.650-0.719); DeepFARM 0.635 (the model's tracks), 0.607 (largest of 48) |
| the same, enrichment in the top 10% | 291 leads, 2,910 controls | \|logFC\| 1.97x (1.50-2.59); \|logFC\| x JSD x quantile 2.53x | control 3.09x; salmo-snp chromatin layer 4.0x, motif change 5.9x, tier <= 1 (liver) 33x |
| the same, in the model's training peaks | 88 leads, 167 controls | \|logFC\| 0.613 (0.536-0.684); \|logFC\| x JSD x quantile 0.651 | control 0.636; DeepFARM 0.616 |
| Synchrosmolt eQTL (gill): likely-causal against unlikely SNPs of the same genes, AUC | 765 genes | \|logFC\| 0.524 (0.514-0.535) | control 0.553; DeepFARM 0.559 (liver tracks), 0.563 |
| eQTL cis leads: sign of logFC equals the sign of the slope | 7,425 | 0.494 (0.483-0.506) | |
| Fold agreement on the 11,715 agreement SNPs: pairwise r of logFC | 11,715 | 0.749 (0.727-0.772) | held-out fold against the mean of the other four: r 0.834, same sign 73% |

Merged against per-condition (`<results>/benchmark/results/cross/merged_vs_condition.tsv`): the 2,240 significant
fish-sites on the chromosomes that Liver_Mature_Female's four per-condition folds (0, 1, 2 and 4) held out.

| Model | Direction agreement | Pearson r |
|---|---|---|
| merged Liver | 0.708 (0.689-0.727) | 0.370 |
| per-condition Liver_Mature_Female | 0.669 (0.649-0.688) | 0.346 |

Paired: only the merged model is right at 345 fish-sites, only the per-condition one at 257 (exact McNemar p 0.0004).

- **Allelic imbalance, the primary test, is a clear yes.** The predicted direction is right at 70.1% of the
  significant fish-sites, and more often the larger the predicted effect: 57.8% in the smallest quarter of |logFC|,
  88.5% in the largest. It beats DeepFARM (59.7%), also on the two chromosomes DeepFARM held out. The pilot liver
  model's held-out result was the same (68.8%; largest quarter 89.0%).
- **Merging the four liver conditions helped:** on the same fish-sites the merged model is right more often than the
  per-condition Liver_Mature_Female model (70.8% against 66.9%). This supports the per-tissue decision.
- **The effects are tissue-specific:** on liver's fish-sites the Gill model is right at only 57.5% (r 0.15, against
  Liver's 0.36; `tissue_specificity.tsv`).
- **caQTL:** allele effects are only modestly enriched among liver caQTL leads (|logFC| AUC 0.57; with JSD and the
  active-allele quantile 0.64), as in the pilot (0.56 and 0.64). How open the region is (the no-allele control, 0.68)
  and salmo-snp's chromatin layer (4.0x in the top 10%) do better. Inside the model's training peaks |logFC| reaches
  0.61.
- **Synchrosmolt eQTL** are gill eQTL, so a liver model is not expected to find them: AUC 0.52, cis-lead direction at
  chance. They stay an internal test (not in releases).
- **Fold agreement** is good: the five folds' logFC correlate at 0.73-0.77 (Gill 0.65-0.73).

## Liver's release (built 2026-11-26 07:19; on salmobase 11:20)

`<results>/release/v1/Liver/` (job 1547334, 10 s, after TF-MoDISco): 627 MB, 32 files: the five fold models (bias-free,
and with the bias model), the training peaks (392,222), `qc.tsv`, `motifs_fold4.txt`, `benchmark/` (ai, caqtl,
folds, qc, summary), `scorer/` (11 files, from job 1547333), LICENSE, MODEL_CARD.md and SHA256SUMS.

- **TF-MoDISco** on fold 4 (1543184, 3 h 15 min on cn-37, against Gill's 1 h 12 min): 67 motifs from 34,769 seqlets in
  30,000 test peaks, 3% of them in Tn5-like motifs. The largest, by their best known match: CTCF (4,382 seqlets), NFY
  (1,578; and a weaker NFY-like one, 1,704), HNF4 (1,454), SP/KLF (1,422), FOXA (1,230), NFI (1,164), MAZ (1,100) and
  ETS (958). HNF4 and FOXA are the hepatocyte regulators expected in liver. Patterns 1 and 10 (4,153 and 910
  seqlets) have no good match.
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names in the tables, card or manifest; LICENSE
  equals `LICENSE_MODELS`, and `scorer/chrombpnet_predict.py` equals the repository's copy. The card lists the four
  merged conditions with their fish, the five folds' quality and the benchmark (allelic imbalance, caQTL, fold
  agreement).
- **Scorer tests on the release** (`predict_test.sbatch Liver`, job 1548096, 5 min 30 s): all four pass (self-test in
  Python 3.13 without TensorFlow; table and VCF give the same scores; salmo-snp's reader; 1,000 SNPs on 16 cores in
  167 s). Details in `reports/step7_scorer.md`.
- **Dry run** of `scripts/08_salmobase_sync.sh Liver` (login-03, 07:25): checksums OK; 32 files, 657 MB, all new, to
  `salmobase:datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Liver/`; nothing deleted; the server has 1.2 TB free.
- **Uploaded** (G, 2026-11-26: "Yes upload it"): `MODE=run scripts/08_salmobase_sync.sh Liver` on login-03, as a
  background task in its own session (`setsid -w`, so a hang-up can't cut rsync off), 11:19-11:20. The log is
  `<results>/logs/salmobase_sync_Liver_20261126_1119.log`.
  - Staged in the salmobase share, then 657 MB sent (57 MB/s); the server's copy matches SHA256SUMS. Files are 644
    and directories 755; nothing outside `datasets/chrombpnet/` was touched, and nothing was deleted.
  - Public at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Liver/>: MODEL_CARD.md, LICENSE,
    `scorer/manifest.json` and fold 0's bias-free model, downloaded over HTTPS, match their checksums, and SHA256SUMS
    is identical to Orion's. A second dry run sends nothing.
  - The upload ran from the login node, as Gill's did. The file-transfer node `filemanager.orion.nmbu.no` (G's
    suggestion for large transfers) is untested here: the script only runs on login nodes, and SSH to the salmobase
    servers from that node has not been checked.

## The LD-expanded gill eQTL test (G, 2026-11-26: "Yes, build it"; on hold from 16:50; run 2026-12-08)

Why: the Synchrosmolt cis fine-mapping (github.com/celiand/eQTL_WGD_salmo at 0ecaccd, the source of the current
eQTL test) saw only the 366,437 SNPs imputed in the offspring, about one per 8 kb. In G's chr14 hub file the parents
carry 900 SNPs in 50.0-51.5 Mb where the panel has 53 (58 in its SNP list), and of the 80 SNPs at r2 >= 0.8 with
the top SNP, 62 were never tested. A "likely causal" SNP (PIP >= 0.9) is therefore usually a marker. ChromBPNet
scores the base itself, so the current test (likely against unlikely SNPs of the same gene; Gill AUC 0.52) mostly
measures how often the marker happens to be the cause.

Design (config.yaml `benchmark.eqtl_ld_*`; AGENTS.md, Evaluation 5b):

- LD blocks from the 112 whole-genome sequenced parents (`MOWI_synchro_phased_parents_wgs.vcf.gz`, 3,993,949
  SNPs, Beagle-phased; salmo-snp's private data, read in place; PLINK's genotype files stay in scratch and are
  deleted; results internal): each fine-mapped SNP with the parent SNPs at r2 >= 0.8 within 1 Mb (parent MAF >= 0.05).
  The offspring descend from these parents, so the parents' LD is the right reference.
- Likely blocks: a gene's PIP >= 0.9 SNPs with their partners (merged when they share a SNP). Controls: PIP < 0.01
  SNPs of the same gene, at r2 < 0.2 with every likely SNP, sharing no SNP with the likely blocks, with 1/2 to 2
  times the likely block's SNPs; up to 5 per likely block, the closest in size first.
- Every block SNP scored with its held-out fold (`scripts/predict.sh --gpu --models Gill,Liver --no-plots`), Liver
  as a wrong-tissue comparison.
- Within-gene AUC of the likely block against its controls (genes resampled, 1,000 times) for: the fine-mapped SNP
  alone (the current test on these genes), the block's largest |logFC| (all SNPs; in gill peaks), the combined score,
  a size-adjusted largest |logFC| (1 - q^n), openness alone (any SNP in a peak); and the share of blocks with a SNP
  in a peak whose |logFC| is in the top 1% of 100,000 random public SNPs.
- Limits: LD from 112 fish is noisy for rare SNPs (hence the MAF cut); a block can't say which SNP is causal; causal
  variants that are indels or act through coding, splicing or rare cell types are invisible to an accessibility
  model, so even a perfect test gives a modest result.

| Job | Script | Outcome |
|---|---|---|
| 1549745 | `04_eqtl_ld_sets.sbatch` (PLINK 1.9, BCFtools 1.18; 8 CPUs) | completed 16:49 in 35 s: the blocks (below); its scratch folder with PLINK's genotype files deleted |
| 1549750 | `10_predict.sbatch eqtl_ld/sets/candidates.tsv eqtl_ld/scores Gill,Liver --no-plots` (GPU, afterok 1549745) | cancelled by ID at 16:50, 40 s in, before any scores were written (G: hold off) |
| 1549751 | `06_eqtl_ld_test.sbatch Gill,Liver` (afterok 1549750) | cancelled by ID at 16:50, before it started |

The blocks (`<results>/benchmark/eqtl_ld/sets/`: blocks.tsv, members.tsv, candidates.tsv, summary.tsv; internal):

- Parents: 3,808,426 SNPs at MAF >= 0.05 (185,523 rarer ones left out). Fine-mapped likely or unlikely SNPs: 67,541,
  65,816 at the MAF cut; 4,684,927 LD pairs at r2 >= 0.8.
- 756 genes with likely and unlikely SNPs; 13,811 unlikely SNPs left out as controls for r2 >= 0.2 with a likely SNP
  of their gene.
- 1,193 likely blocks in 632 genes have at least one size-matched control (4,795 control blocks). Another 1,158
  likely blocks found none within 1/2 to 2 times their size and were left out (the builder does not keep them).
- Likely blocks have a median of 9 SNPs (1-235), controls 11 (1-276). Only 43% of the likely blocks' SNPs were in the
  offspring panel, so 57% of the candidates were never tested by the eQTL analysis.
- SNPs to score: 60,119.

**What we can do (G, 16:50: "Just record what we can do"):**

1. **Run the built test** (about 1 GPU-hour for Gill and Liver, then minutes on CPU):
   `scripts/predict.sh --gpu --models Gill,Liver --no-plots <results>/benchmark/eqtl_ld/sets/candidates.tsv
   <results>/benchmark/eqtl_ld/scores`, then `scripts/submit.sh scripts/06_eqtl_ld_test.sbatch Gill,Liver`.
   Rerun `04_eqtl_ld_sets.sbatch` first if the fine-mapping, the parents' file or the settings change (it takes a
   minute).
2. **Recover the 1,158 unmatched likely blocks** by widening the size ratio (`benchmark.eqtl_ld_size_ratio`) or
   taking controls from other genes nearby, at the cost of a looser match.
3. **The better test, the authors' to do:** rerun the fine-mapping on offspring genotypes imputed to the parents'
   3.99 million SNPs (accurate here, since every offspring's chromosomes are copies of its sequenced parents'). The
   causal variant would then usually be among the candidates, and the existing within-gene test would become fair.
   Ask also which allele the eQTL slopes refer to, for a direction test.
4. Whatever the design, eQTLs stay a secondary test of an accessibility model; the direct test is allelic imbalance
   in ATAC reads (gill's libraries were too weak for it).

**The run (2026-12-08; G lifted the hold: "if there's room on the cluster do the LD-expanded gill eQTL test too").**
Item 1 above, as built on 2026-11-26 (no set rebuilt). Internal, like every Synchrosmolt result.

| Job | Script | Outcome |
|---|---|---|
| 1582042 | `10_predict.sbatch eqtl_ld/sets/candidates.tsv eqtl_ld/scores Gill,Liver --no-plots` (GPU, gn-1, after the tracks' timing array) | completed 12:36 in 25 min 53 s: 120,238 scores (60,119 SNPs, two models), none failed; each SNP by its held-out fold (scorer 1.2.0, Keras on the GPU) |
| 1582043 | `06_eqtl_ld_test.sbatch Gill,Liver` | completed 12:37 in 10 s: `<results>/benchmark/eqtl_ld/test/eqtl_ld.tsv` |

1,193 likely blocks in 632 genes against 4,795 size-matched control blocks, every member SNP scored (123,024 block
memberships). AUC of the likely block against its controls, 95% intervals from 1,000 resamples of genes:

| Statistic | Gill | Liver (wrong tissue) |
|---|---|---|
| the fine-mapped SNP alone, \|logFC\| (the current test, on these genes) | 0.524 (0.504-0.546) | 0.506 (0.485-0.528) |
| the block's largest \|logFC\| | 0.504 (0.480-0.530) | 0.495 (0.467-0.521) |
| the largest \|logFC\| among its SNPs in training peaks (0 if none) | 0.489 (0.472-0.506) | 0.483 (0.463-0.503) |
| the largest \|logFC\| x JSD x active-allele quantile | 0.488 (0.461-0.513) | 0.488 (0.464-0.515) |
| the largest \|logFC\|, size-adjusted (-(1 - q^n)) | 0.514 (0.489-0.539) | 0.513 (0.486-0.537) |
| openness, no allele: a SNP in a training peak | 0.487 (0.473-0.501) | 0.480 (0.466-0.494) |
| a SNP in a training peak with \|logFC\| in the random SNPs' top 1% | 0.497 (0.494-0.500) | 0.498 (0.493-0.503) |

| Share of blocks | Gill, likely | Gill, control | Liver, likely | Liver, control |
|---|---|---|---|---|
| with a SNP in a training peak | 27.5% | 31.1% | 43.8% | 50.1% |
| with a strong effect in a peak (top 1%) | 0.3% | 1.0% | 1.9% | 2.5% |
| likely blocks whose largest-\|logFC\| SNP was in the offspring panel | 52.5% | | 53.6% | |

- **The LD expansion adds nothing.** Every block statistic is at chance with both models. Gill's fine-mapped SNP alone
  gives 0.524 on these 632 genes, the same as the current test on all 765 (0.524, 0.514-0.535), and Liver less
  (0.506).
- **Likely blocks are a little less often in a peak than their controls** (Gill 27.5% against 31.1%). The controls
  are slightly larger (a median of 11 SNPs against 9), which gives them more chances; the size-adjusted statistic,
  meant to remove that, is at chance too (0.514).
- So the parents' LD partners did not bring causal variants within the model's reach in a way this design can see:
  a block's largest \|logFC\| is mostly set by its non-causal SNPs. Item 3 (fine-mapping on offspring genotypes
  imputed to the parents' SNPs) remains the test worth having; nothing more is planned here.


## Testis, the third model through the tests (2026-11-27 00:00)

`<results>/benchmark/results/Testis/`: 241,881 benchmark SNPs, each scored by the fold that held its chromosome out
(tests 1543264, 00:00, 2 min; held-out scoring done 23:57). The allelic-imbalance test uses the six male gonad fish.

| Test | n | ChromBPNet | Other scores |
|---|---|---|---|
| Allelic imbalance, 6 fish: direction agreement at significant fish-sites (q < 0.1) | 1,494 of 14,295 fish-sites tested | 0.531 (0.505-0.556); largest quarter of \|logFC\| 0.626 (0.576-0.673) | DeepFARM (each fish's condition) 0.554 (0.528-0.579); paired, exact McNemar p 0.18 |
| the same, chromosomes 21 and 25 (DeepFARM held them out too) | 101 | 0.525 (0.428-0.619) | DeepFARM 0.574 (0.477-0.666); McNemar p 0.53 |
| Allelic imbalance: Pearson r with the observed log2 ratio | 1,494 significant; 14,295 tested | 0.084; 0.063 | DeepFARM 0.080 (significant) |
| Gonad caQTL leads against matched controls, AUC | 208 leads, 2,080 controls | \|logFC\| 0.466 (0.423-0.508); \|logFC\| x JSD x quantile 0.563 (0.521-0.603) | no-allele control 0.646 (0.602-0.686); DeepFARM 0.631 (the model's tracks), 0.622 (largest of 48) |
| the same, enrichment in the top 10% | 208 leads, 2,080 controls | \|logFC\| 0.69x (0.41-1.16); \|logFC\| x JSD x quantile 1.61x | control 2.65x; salmo-snp chromatin layer 3.1x, motif change 3.6x, tier <= 1 (gonad) 6.7x |
| the same, in the model's training peaks | 44 leads, 93 controls | \|logFC\| 0.436 (0.323-0.547); \|logFC\| x JSD x quantile 0.483 | control 0.657; DeepFARM 0.561 |
| Synchrosmolt eQTL (gill): likely-causal against unlikely SNPs of the same genes, AUC | 765 genes | \|logFC\| 0.521 (0.511-0.530) | control 0.555; DeepFARM 0.557 (gonad tracks), 0.563 |
| eQTL cis leads: sign of logFC equals the sign of the slope | 7,425 | 0.497 (0.486-0.508) | |
| Fold agreement on the 11,715 agreement SNPs: pairwise r of logFC | 11,715 | 0.666 (0.649-0.680) | held-out fold against the mean of the other four: r 0.752, same sign 71% |

- **Allelic imbalance is weak in Testis: 53.1%, against Liver's 70.1%.** It rises with the predicted effect (50.0% in
  the smallest quarter of |logFC|, 62.6% in the largest), and DeepFARM is about as weak (55.4%).
- **One library does not match its fish.** Fish A22's testis library (`AtlanticSalmon_ATAC_Gonad_Mature_Male_R3`)
  gives 1,043 of the 1,494 significant fish-sites. Most of them are not allele effects.
  - At A22's heterozygous sites (DR2 >= 0.8, GP het >= 0.9, at least 10 reads), the reads show only one allele at 49%
    of them, against 0.3-4.2% in every other gonad and liver library (A22's own liver: 2.9%). A22's testis reads are
    also 64.8% reference, against 51-55% elsewhere.
  - Its reads fit none of the 12 genotyped fish: at these 2,195 sites, each fish's imputed genotype matches the reads
    at 39-54% of them, A22's at 51%. A20's testis library, checked the same way, matches A20 at 96% (72 sites). So
    the library most likely comes from a fish outside the 12, or the fish was mislabelled.
  - The check is mine (allele counts in `<results>/allelic_imbalance/Gonad/counts/` and the 12 fish's genotypes),
    not part of the pipeline. The ovary libraries (J8, J9, J10, A14, A15, A24) pass it.
- **Without A22 (the same check's numbers, not a pipeline result), Testis is still weaker than Liver:** 0.539
  (0.492-0.586) at 451 significant fish-sites of 12,183, and 0.681 (0.587-0.766) in the largest quarter of |logFC|
  (Liver 0.885); r 0.133 (Liver 0.355); DeepFARM 0.559.
- **The library was also in training and in salmo-snp's gonad caQTL.** In training it only adds testis reads from
  another fish, so the model is unlikely to suffer; the QC is good (counts r 0.653-0.680). salmo-snp's caQTL were called
  by nf-RASQUAL on the 12 BodyMap fish, which reads allele-specific reads at each fish's heterozygous sites, so its
  gonad caQTL probably used this library with A22's genotypes.
- **caQTL:** allele effects are not enriched among gonad caQTL leads (|logFC| AUC 0.47, below Liver's 0.57). How open
  the region is (the no-allele control, 0.65), DeepFARM (0.63) and salmo-snp's layers do better.
- **Synchrosmolt eQTL** (gill eQTL; internal only): AUC 0.52, cis-lead direction at chance, as for Liver.
- **Fold agreement** 0.65-0.68, like Gill's (0.65-0.73) and below Liver's (0.73-0.77).
- **Tissue specificity** (`cross/tissue_specificity.tsv`, job 1543265): on Liver's fish-sites the Testis model is
  right at 58.2% (Gill 57.5%, Liver 70.1%). On Testis's fish-sites Gill and Liver do as well as Testis (53.6% and
  52.9%), so these sites do not separate the models.
- **Testis's release** (job 1547338) follows TF-MoDISco (job 1543186, cn-33, from 23:18) and the scorer files (job
  1547337). Its `benchmark/` tables include A22's fish-sites as they are. Whether to leave this library out of the
  allelic-imbalance test, and so rerun Testis's tests (2 min) and the release, is G's call.

## Testis's release (built 2026-11-27 01:31; replaced at 10:04 by the release without A22, next section)

`<results>/release/v1/Testis/` (job 1547338, 8 s, after TF-MoDISco): 624 MB, 32 files: the five fold models (bias-free,
and with the bias model), the training peaks (263,642), `qc.tsv`, `motifs_fold4.txt`, `benchmark/` (ai, caqtl, folds,
qc, summary), `scorer/` (11 files, from job 1547337), LICENSE, MODEL_CARD.md and SHA256SUMS.

- **TF-MoDISco** on fold 4 (1543186, 2 h 12 min on cn-33): 54 motifs from 28,565 seqlets in 30,000 test peaks, 2% of
  them in Tn5-like motifs. The largest, by their best known match: SP/KLF (6,291 seqlets), CTCF (3,808), SP2 (2,282),
  NFY (1,947), NR5A2 (1,552) and DMRT1 (829, q 2e-6). Pattern 2 (3,187 seqlets) has no good match (NRF1 at q 1).
  DMRT1 and the NR5A family (SF-1, LRH-1) are the gonad regulators expected in testis.
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names in the tables, card or manifest; LICENSE
  equals `LICENSE_MODELS`, and `scorer/chrombpnet_predict.py` equals the repository's copy. The card lists the two
  merged conditions with their fish, the five folds' quality and the benchmark (allelic imbalance, caQTL, fold
  agreement).
- **The A22 library is in it as it stands.** The card's data table gives Gonad_Mature_Male R3 as fish A22, and its
  benchmark (allelic imbalance 0.531) includes A22's fish-sites (Testis's tests section).
- **Scorer tests on the release** (`predict_test.sbatch Testis`, job 1552972, 5 min 39 s): all four pass (self-test
  in Python 3.13 without TensorFlow; table and VCF give the same scores; salmo-snp's reader; 1,000 SNPs on 16 cores in
  182 s). Details in `reports/step7_scorer.md`.
- **Dry run** (`scripts/08_salmobase_sync.sh Testis`, 01:40): 32 files, 653 MB, to
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Testis/`; nothing deleted; the server's disk has 1.2 TB free.
  Not uploaded: G chose to leave the A22 library out of the tests first (next section).

## Testis without A22's testis library (G, 2026-11-27; uploaded 10:06)

G (08:58): "Rerun the tests without the A22 testis sample, then upload that. We'll just give warnings for how well the
models work in the end, how much they can be trusted."

- **How:** config.yaml `allelic_imbalance.exclude_libraries` lists `Gonad_Mature_Male:R3` with its reason. With it,
  `bench_model.py --ai-exclude` drops that library from the test's fish and adds an "allelic imbalance: libraries left
  out" row to `summary.tsv`, so the card's benchmark table names it. Training keeps the library: its reads are still
  testis ATAC. Only the allelic-imbalance test changes; the caQTL (AUC 0.466), eQTL (0.521), fold agreement (0.666)
  and QC rows are as before.
- **Jobs:** tests 1554256 (cn-34, 10:01-10:03, 1 min 58 s, after the wait for memory in the jobs table); cross tables
  1554257 (8 s); release 1554258 (21 s); scorer tests 1554259 (cn-32, 10:41-10:49, after 40 min waiting for memory).

| Allelic imbalance, Testis | With A22's library (00:00) | Without it (10:03) |
|---|---|---|
| Fish | 6 | 5: J15, J16, J18, A19, A20 |
| Fish-sites tested | 14,295 (reference read share 0.532) | 12,183 (0.516) |
| Significant fish-sites (q < 0.1) | 1,494 (1,043 of them A22's) | 336 |
| ChromBPNet direction agreement | 0.531 (0.505-0.556) | 0.545 (0.491-0.597) |
| the same, by quarter of \|logFC\|, smallest to largest | 0.500, 0.448, 0.550, 0.626 | 0.488, 0.500, 0.536, 0.655 (0.548-0.748) |
| Pearson r with the observed log2 ratio, significant | 0.084 | 0.135 |
| DeepFARM direction agreement (same fish-sites) | 0.554 | 0.542; McNemar p 1 (71 against 70) |

- **Testis is still the weakest model on this test.** 54.5%, and its interval includes 50%; only the largest quarter
  of |logFC| is clearly above chance (65.5%; Liver 88.5%, Brain 79.8%). DeepFARM does the same (54.2%).
- My earlier check without A22 (451 significant fish-sites, 0.539) kept the q-values of the run with A22. A22's many
  small p-values loosened Benjamini-Hochberg's threshold for every fish-site; computed without them, 336 pass.
- **Tissue specificity** (`cross/tissue_specificity.tsv`, job 1554257): on Testis's 336 fish-sites, Brain is right at
  57.7%, Testis 54.5%, Gill 53.0% and Liver 51.8%, all with overlapping intervals. These sites still do not separate
  the models.
- **The release** (`<results>/release/v1/Testis/`, job 1554258, rebuilt 10:04): 624 MB, 32 files, as before except
  `benchmark/` and the card. Checks: checksums OK; no eQTL results and no Orion paths or user names in the tables,
  card or manifest; LICENSE equals `LICENSE_MODELS`; `scorer/chrombpnet_predict.py` equals the repository's copy; the
  card's benchmark table names the library left out and the 5 fish (code commit fbf4197). The card's data table still
  gives Gonad_Mature_Male as R1-R3 (fish A19, A20, A22): the training data, which keep the library under its AQUA-FAANG
  label. The trust warnings that G asked for at the end will say what is known about it.
- **Scorer files:** `scorer/` is identical (`diff -r`) to the files that passed all four scorer tests in job 1552972
  (01:35-01:41). The release changed only in `benchmark/`, the card and SHA256SUMS, so it was uploaded without waiting
  for job 1554259, which repeated the tests on the new folder once memory was free: all four pass (10:41-10:49;
  `reports/step7_scorer.md`).
- **Dry run** (10:05): 32 files, 653 MB, all new, to `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Testis/`;
  nothing deleted.
- **Uploaded** (G: "then upload that"): `MODE=run scripts/08_salmobase_sync.sh Testis` on login-03, as a background
  task in its own session (`setsid -w`), 10:05-10:06. The log is `<results>/logs/salmobase_sync_Testis_20261127_1005.log`.
  - 653 MB sent (69 MB/s); the server's copy matches SHA256SUMS; its 32 files are 644 and its directories 755.
  - Public at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Testis/>: MODEL_CARD.md, LICENSE,
    `scorer/manifest.json`, `benchmark/summary.tsv` (with the "libraries left out" row) and fold 0's bias-free model,
    downloaded over HTTPS, match their checksums, and SHA256SUMS is identical to Orion's. A second dry run sends
    nothing.

## Brain, the fourth model through the tests (2026-11-27 05:10)

`<results>/benchmark/results/Brain/`: 241,881 benchmark SNPs, each scored by the fold that held its chromosome out
(tests 1543251, 05:10, 1 min 33 s; held-out scoring done 05:09). The allelic-imbalance test uses all 12 fish's brain
libraries. DeepFARM has no brain tracks (its 48 ATAC tracks are gill, gonad, liver and muscle), so it has no column
here.

| Test | n | ChromBPNet | Other scores |
|---|---|---|---|
| Allelic imbalance, 12 fish: direction agreement at significant fish-sites (q < 0.1) | 5,769 of 134,748 fish-sites tested | 0.619 (0.606-0.631); largest quarter of \|logFC\| 0.798 (0.776-0.818) | |
| the same, chromosomes 21 and 25 | 234 | 0.586 (0.522-0.647) | |
| the same, per site (reads pooled over fish) | 3,671 | 0.622 (0.607-0.638) | |
| Allelic imbalance: Pearson r with the observed log2 ratio | 5,769 significant; 134,748 tested | 0.205; 0.142 | |
| Brain caQTL leads against matched controls, AUC | 469 leads, 4,690 controls | \|logFC\| 0.499 (0.470-0.524); \|logFC\| x JSD x quantile 0.634 (0.606-0.662) | no-allele control 0.682 (0.655-0.709) |
| the same, enrichment in the top 10% | 469 leads, 4,690 controls | \|logFC\| 1.15x (0.89-1.49); \|logFC\| x JSD x quantile 2.57x | control 3.23x; salmo-snp chromatin layer 3.3x, motif change 4.3x, tier <= 1 (brain) 7.5x |
| the same, in the model's training peaks | 126 leads, 264 controls | \|logFC\| 0.519 (0.454-0.579); \|logFC\| x JSD x quantile 0.551 | control 0.580 |
| Synchrosmolt eQTL (gill): likely-causal against unlikely SNPs of the same genes, AUC | 765 genes | \|logFC\| 0.521 (0.509-0.530); in training peaks 0.586 (0.536-0.637; 157 genes) | control 0.561 |
| eQTL cis leads: sign of logFC equals the sign of the slope | 7,425 | 0.488 (0.476-0.499) | |
| Fold agreement on the 11,715 agreement SNPs: pairwise r of logFC | 11,715 | 0.774 (0.751-0.799) | held-out fold against the mean of the other four: r 0.840, same sign 75% |

- **Allelic imbalance: 61.9%, between Liver (70.1%) and Testis (53.1%).** It rises steeply with the predicted effect:
  53.2% and 54.1% in the two smallest quarters of |logFC|, 60.5% in the third and 79.8% in the largest (Liver 88.5%).
  Brain has the most fish-sites of any model so far (134,748 tested; Liver 55,149), and the 12 fish range from 58.3%
  to 65.5%.
- **All 12 brain libraries match their fish.** With the check used for Testis (mine, not part of the pipeline), the
  reads show only one allele at 1.0-1.6% of each fish's tested heterozygous sites, and are 51.6-52.1% reference. That
  includes A22's brain library (1.6%; 821 significant fish-sites, 62.1% right), so A22's mismatch is in its testis
  library only.
- **caQTL:** the allele effect alone is not enriched among brain caQTL leads (|logFC| AUC 0.50, Liver 0.57). With
  the effect weighted by how open the active allele is (|logFC| x JSD x quantile), the AUC is 0.63, but the no-allele
  control does better (0.68), as do salmo-snp's layers in the top 10%. As with Liver and Testis, these leads mostly
  mark open regions.
- **Synchrosmolt eQTL** (gill eQTL; internal only): AUC 0.52 overall and 0.59 in Brain's training peaks (Liver 0.61,
  Testis 0.55); cis-lead direction at chance (48.8%).
- **Fold agreement is the highest so far:** pairwise r 0.75-0.80 (Liver 0.73-0.77, Testis 0.65-0.68, Gill
  0.65-0.73).
- **Tissue specificity** (`cross/tissue_specificity.tsv`, job 1543252): on Brain's fish-sites the Brain model is
  right at 61.9%, against Testis 58.0%, Liver 56.2% and Gill 56.1%, so the brain-specific model helps here. On
  Liver's fish-sites Brain gives 56.8% (Liver 70.1%).

## Brain's release (built 2026-11-27 05:14; uploaded 08:59)

`<results>/release/v1/Brain/` (job 1547336, 7 s, after the scorer files, job 1547335): 624 MB, 32 files: the five
fold models (bias-free, and with the bias model), the training peaks (275,643), `qc.tsv`, `motifs_fold4.txt`,
`benchmark/` (ai, caqtl, folds, qc, summary), `scorer/` (11 files), LICENSE, MODEL_CARD.md and SHA256SUMS.

- **TF-MoDISco** on fold 4 (job 1543185, cn-34, 16:14-17:44 on 26 November, 1 h 30 min): 40 motifs from 21,107
  seqlets in 30,000 test peaks, 4% in a Tn5-like motif. The largest, by their best known match: CTCF, VEZF1/MAZ, NFY,
  NEUROD1, a CTCFL-like one, RFX, SP1, NFI, ASCL1 (a weak match) and NRF1. NEUROD1, ASCL1 and RFX are the neural
  regulators expected in brain (`reports/step5_tissue_models.md`).
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names in the tables, card or manifest; LICENSE
  equals `LICENSE_MODELS`, and `scorer/chrombpnet_predict.py` equals the repository's copy. The card lists the four
  merged brain conditions with their fish (all 12, each library matching its fish; Brain's tests section), the five
  folds' quality and the benchmark (allelic imbalance 0.619, caQTL, fold agreement).
- **Scorer files** (job 1547335): ONNX within 5.7e-6 of Keras, and the self-test passes with both backends (logFC
  within 8.2e-6; `reports/step7_scorer.md`).
- **Scorer tests on the release** (`predict_test.sbatch Brain`, job 1553650, 6 min 3 s): all four pass (self-test
  in Python 3.13 without TensorFlow; table and VCF give the same scores; salmo-snp's reader; 1,000 SNPs on 16 cores in
  174 s).
- **Dry run** (`scripts/08_salmobase_sync.sh Brain`, 05:20): 32 files, 654 MB, to
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Brain/`; nothing deleted; the server's disk has 1.2 TB free.
- **Uploaded** (G, 2026-11-27: "Go ahead and upload brain to salmobase"): `MODE=run scripts/08_salmobase_sync.sh
  Brain` on login-03, as a background task in its own session (`setsid -w`), 08:59 (about 10 s). The log is
  `<results>/logs/salmobase_sync_Brain_20261127_0859.log`.
  - Staged in the salmobase share, then 654 MB sent (69 MB/s); the server's copy matches SHA256SUMS. Files are 644
    and directories 755; nothing outside `datasets/chrombpnet/` was touched, and nothing was deleted.
  - Public at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Brain/>: MODEL_CARD.md, LICENSE,
    `scorer/manifest.json` and fold 0's bias-free model, downloaded over HTTPS, match their checksums, and SHA256SUMS
    is identical to Orion's. A second dry run sends nothing.

## Ovary, the fifth model through the tests (2026-11-28 03:50)

`<results>/benchmark/results/Ovary/`: 241,881 benchmark SNPs, each scored by the fold that held its chromosome out
(tests 1543277, 03:48-03:50, 1 min 59 s; held-out scoring done 03:48). The allelic-imbalance test uses the six ovary
libraries (Gonad_Immature_Female J8, J9, J10; Gonad_Mature_Female A14, A15, A24).

| Test | n | ChromBPNet | Other scores |
|---|---|---|---|
| Allelic imbalance, 6 fish: direction agreement at significant fish-sites (q < 0.1) | 82 of 13,525 fish-sites tested | 0.671 (0.563-0.763); quarters of \|logFC\| 0.667, 0.800, 0.550, 0.667 (20-21 sites each) | DeepFARM (each fish's condition) 0.524 (0.418-0.629); paired: only ChromBPNet right 19, only DeepFARM right 7, exact McNemar p 0.029 |
| the same, chromosomes 21 and 25 (DeepFARM held them out too) | 4 | 0.50 | DeepFARM 0.25 |
| the same, per site (reads pooled over fish) | 78 | 0.654 (0.543-0.750) | |
| Allelic imbalance: Pearson r with the observed log2 ratio | 82 significant; 13,525 tested | 0.208; 0.102 | DeepFARM 0.118 (significant) |
| Gonad caQTL leads against matched controls, AUC | 208 leads, 2,080 controls | \|logFC\| 0.539 (0.499-0.577); \|logFC\| x JSD x quantile 0.623 (0.582-0.662) | no-allele control 0.636 (0.591-0.680); DeepFARM 0.612 (the model's tracks), 0.622 (largest of 48) |
| the same, enrichment in the top 10% | 208 leads, 2,080 controls | \|logFC\| 0.87x (0.54-1.39); \|logFC\| x JSD x quantile 1.73x | control 2.43x; DeepFARM 2.47x; salmo-snp chromatin layer 3.1x, motif change 3.6x, tier <= 1 (gonad) 6.7x |
| the same, in the model's training peaks | 47 leads, 130 controls | \|logFC\| 0.568 (0.465-0.659); \|logFC\| x JSD x quantile 0.630 | control 0.669; DeepFARM 0.559 |
| Synchrosmolt eQTL (gill): likely-causal against unlikely SNPs of the same genes, AUC | 765 genes | \|logFC\| 0.522 (0.513-0.530); in training peaks 0.534 (0.494-0.577; 142 genes) | control 0.561; DeepFARM 0.557 (gonad tracks), 0.563 |
| eQTL cis leads: sign of logFC equals the sign of the slope | 7,425 | 0.490 (0.478-0.501) | |
| Fold agreement on the 11,715 agreement SNPs: pairwise r of logFC | 11,715 | 0.716 (0.695-0.736) | held-out fold against the mean of the other four: r 0.808, same sign 73% |

- **Allelic imbalance: 67.1%, but on only 82 significant fish-sites**, so the interval is wide (56.3-76.3%). That is
  between Brain (61.9%) and Liver (70.1%), and well above Testis (54.5%). The quarters by |logFC| (20-21 sites each)
  are too small to show a trend. Over all 13,525 tested fish-sites the predicted effect correlates with the observed
  ratio at r 0.10 (p 2e-32; Testis 0.08, Brain 0.14, Liver 0.20).
- **Why so few significant fish-sites:** the ovary libraries have the shallowest coverage at the tested sites (median
  13 reads, 90th percentile 26; Testis 15 and 34, Liver 17 and 51, Brain 18 and 62). So only 0.6% of the fish-sites
  reach q < 0.1 (Testis 2.8%, Brain 4.3%, Liver 5.3%).
- **The six ovary libraries match their fish** (the check in Testis's section, done on 27 November).
- **ChromBPNet beats DeepFARM on the same fish-sites:** 67.1% against 52.4%; of the sites where they disagree,
  ChromBPNet is right at 19 and DeepFARM at 7 (exact McNemar p 0.029).
- **The failed Tn5 check** (all five folds, `reports/step5_tissue_models.md`) does not show up as a weak
  allelic-imbalance result. It goes on Ovary's card as a warning (G, 2026-11-27).
- **caQTL:** the same 208 gonad caQTL leads as Testis's. The allele effect alone is barely enriched (|logFC| AUC
  0.54; Testis 0.47); the no-allele control (0.64), DeepFARM (0.61-0.62) and salmo-snp's layers do better. As with
  the other models, these leads mostly mark open regions.
- **Synchrosmolt eQTL** (gill eQTL; internal only): AUC 0.52 overall and 0.53 in Ovary's training peaks; cis-lead
  direction at chance (49.0%).
- **Fold agreement:** pairwise r 0.69-0.74, between Testis (0.65-0.68) and Liver (0.73-0.77).
- **Tissue specificity** (`cross/tissue_specificity.tsv`, job 1543278): on Ovary's 82 fish-sites the two gonad models
  do best (Ovary and Testis both 67.1%; Liver 61.0%, Gill 59.8%, Brain 57.3%), but the intervals overlap. On the other
  tissues' fish-sites Ovary is second to the tissue's own model on Brain's (58.3% against 61.9%) and Liver's (58.9%
  against 70.1%), and on Testis's it gives 55.4% (Testis 54.5%, Brain 57.7%).

## Ovary's release (built 2026-11-28 04:19; uploaded 18:29)

`<results>/release/v1/Ovary/` (job 1547340, 9 s, after TF-MoDISco): 629 MB, 32 files: the five fold models (bias-free,
and with the bias model), the training peaks (441,527), `qc.tsv`, `motifs_fold4.txt`, `benchmark/` (ai, caqtl, folds,
qc, summary), `scorer/` (11 files, from job 1547339), LICENSE, MODEL_CARD.md and SHA256SUMS.

- **TF-MoDISco** on fold 4 (1543187, 1 h 29 min on cn-37): 43 motifs from 22,622 seqlets in 30,000 test peaks, **22% of them in Tn5-like motifs** (Gill and Liver 3%, Brain 4%, Testis 2%). The second-largest pattern (3,809 seqlets; TN5_2,
  q 0.09) and the sixth (1,159; TN5_1, q 0.009) are Tn5-like. With the failed Tn5 check in all five folds, this is
  clear evidence that the bias-free model kept part of Tn5's sequence preference. The others include SP/VEZF1, CTCF,
  NR5A2, NFY, GATA4 and ETS (`reports/step5_tissue_models.md`).
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names in the tables, card or manifest; LICENSE
  equals `LICENSE_MODELS`, and `scorer/chrombpnet_predict.py` equals the repository's copy. The card lists the two
  merged conditions with their fish, the five folds' quality (Tn5 "uncorrected" in all five) and the benchmark
  (allelic imbalance 0.671, caQTL, fold agreement).
- **The card has no warning yet.** As for the other models, the trust and warnings section is written at the end (G,
  2026-11-27). Two things to fix then, in every card: its Tn5 note says "mean response", but ChromBPNet's test takes
  each motif's largest response (of the footprint averaged over regions), rounded to three decimals; and Ovary's fold
  0 reads "uncorrected (at most 0.003)", which needs the rounding explained.
- **Scorer tests on the release** (`predict_test.sbatch Ovary`, job 1556665, 5 min 14 s): all four pass (self-test
  in Python 3.13 without TensorFlow; table and VCF give the same scores; salmo-snp's reader; 1,000 SNPs on 16 cores in
  168 s). Details in `reports/step7_scorer.md`.
- **Dry run** (`scripts/08_salmobase_sync.sh Ovary`, 04:25): 32 files, 658 MB, to
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Ovary/`; nothing deleted.
- **Uploaded** (G, 2026-11-28: "Upload both", Ovary and head kidney (pbs)): `MODE=run scripts/08_salmobase_sync.sh
  Ovary` on login-03, as a background task in its own session (`setsid -w`), 18:29 (20 s). The output is in
  `<results>/logs/salmobase_sync_Ovary_HeadKidney_invivo_pbs_20261128_1828.log`.
  - Staged in the salmobase share, then 658 MB (63 MB/s) sent; the server's copy matches SHA256SUMS. Nothing outside
    `datasets/chrombpnet/` was touched, and nothing was deleted.
  - Public at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Ovary/>: MODEL_CARD.md, LICENSE,
    `scorer/manifest.json` and fold 0's bias-free model, downloaded over HTTPS, match their checksums, and SHA256SUMS is
    identical to Orion's. A second dry run sends nothing.
  - It went up with the card as built, without a Tn5 warning yet: G chose to upload it after the TF-MoDISco result (22%
    Tn5-like seqlets), so the warning comes with the other cards' trust sections at the end.

## Head kidney (pbs)'s release (built 2026-11-28 16:44; uploaded 18:29)

`<results>/release/v1/HeadKidney_invivo_pbs/` (job 1547343, 6 s, after its last fold): 496 MB, 16 files: the five fold
models (bias-free, and with the bias model; fold 4 is the pilot's), the training peaks (144,326), `qc.tsv`,
`motifs_fold4.txt`, LICENSE, MODEL_CARD.md and SHA256SUMS. No `benchmark/` and no `scorer/`: head kidney has no
genotyped fish or caQTL, and scorer files need the benchmark's held-out scores.

- **Quality:** counts r 0.645-0.681 in test peaks (bias model alone 0.162-0.202), profile JSD 0.529-0.532 (bias model
  0.547-0.551), Tn5 corrected in all five folds (at most 0.002), no sign of Ss4R leakage. TF-MoDISco (the pilot's,
  fold 4): 64 motifs from 35,364 seqlets, 1% Tn5-like; ETS, CTCF and SP/KLF among the largest.
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names; LICENSE equals `LICENSE_MODELS`. The
  card lists the condition (ImmunoMap, Aberdeen, R1-R6) and the five folds' quality.
- **Card wording to fix at the end:** its licence line says "The models and the scorer", but this release has no
  scorer.
- **Dry run** (`scripts/08_salmobase_sync.sh HeadKidney_invivo_pbs`, 16:50): 16 files, 519 MB, to
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/HeadKidney_invivo_pbs/`; nothing deleted.
- **Uploaded** (G, 2026-11-28: "Upload both", Ovary and head kidney (pbs)): `MODE=run scripts/08_salmobase_sync.sh
  HeadKidney_invivo_pbs` on login-03, as a background task in its own session (`setsid -w`), 18:29, after Ovary (13 s).
  The output is in `<results>/logs/salmobase_sync_Ovary_HeadKidney_invivo_pbs_20261128_1828.log`.
  - Staged in the salmobase share, then 519 MB (80 MB/s) sent; the server's copy matches SHA256SUMS. Nothing outside
    `datasets/chrombpnet/` was touched, and nothing was deleted.
  - Public at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/HeadKidney_invivo_pbs/>:
    MODEL_CARD.md, LICENSE and the bias-free models of folds 0 and 4, downloaded over HTTPS, match their checksums, and
    SHA256SUMS is identical to Orion's. A second dry run sends nothing.

## Muscle, the sixth model through the tests (2026-11-28 21:05)

`<results>/benchmark/results/Muscle/`: 241,881 benchmark SNPs, each scored by the fold that held its chromosome out
(tests 1543290, 21:03-21:05, 2 min 11 s; held-out scoring done 21:00). The allelic-imbalance test uses all 12 fish's
muscle libraries.

| Test | n | ChromBPNet | Other scores |
|---|---|---|---|
| Allelic imbalance, 12 fish: direction agreement at significant fish-sites (q < 0.1) | 282 of 13,985 fish-sites tested | 0.617 (0.559-0.672); quarters of \|logFC\| 0.578, 0.500, 0.653, 0.742 (66-75 sites each) | DeepFARM (each fish's condition) 0.511 (0.453-0.568); paired: only ChromBPNet right 78, only DeepFARM right 48, exact McNemar p 0.0095 |
| the same, chromosomes 21 and 25 (DeepFARM held them out too) | 4 | 0.75 | DeepFARM 0.50 |
| the same, per site (reads pooled over fish) | 234 | 0.633 (0.569-0.692) | |
| Allelic imbalance: Pearson r with the observed log2 ratio | 282 significant; 13,985 tested | 0.241; 0.097 | DeepFARM 0.043 (significant) |
| Muscle caQTL leads against matched controls, AUC | 125 leads, 1,250 controls | \|logFC\| 0.505 (0.454-0.558); \|logFC\| x JSD x quantile 0.603 (0.552-0.652) | no-allele control 0.635 (0.582-0.686); DeepFARM 0.609 (the model's tracks), 0.620 (largest of 48) |
| the same, enrichment in the top 10% | 125 leads, 1,250 controls | \|logFC\| 1.42x (0.87-2.31); \|logFC\| x JSD x quantile 1.67x | control 2.54x; DeepFARM 1.90x and 2.70x; salmo-snp chromatin layer 2.0x, motif change 5.7x, tier <= 1 (muscle) 10x (0.6-159) |
| the same, in the model's training peaks | 37 leads, 123 controls | \|logFC\| 0.548 (0.430-0.661); \|logFC\| x JSD x quantile 0.601 | control 0.657; DeepFARM 0.561 |
| Synchrosmolt eQTL (gill): likely-causal against unlikely SNPs of the same genes, AUC | 765 genes | \|logFC\| 0.515 (0.503-0.524); in training peaks 0.585 (0.553-0.627; 170 genes) | control 0.553; DeepFARM 0.554 (muscle tracks), 0.563 |
| eQTL cis leads: sign of logFC equals the sign of the slope | 7,425 | 0.496 (0.484-0.507) | |
| Fold agreement on the 11,715 agreement SNPs: pairwise r of logFC | 11,715 | 0.591 (0.548-0.614) | held-out fold against the mean of the other four: r 0.699, same sign 71% |

- **Allelic imbalance: 61.7%, about Brain's (61.9%),** below Liver (70.1%) and Ovary (67.1%, on 82 sites), above
  Testis (54.5%). It rises with the predicted effect: 57.7%, 50.0%, 65.3% and 74.2% over the quarters of |logFC|
  (largest quarter: Brain 79.8%, Liver 88.5%).
- **Few significant fish-sites:** 282 of 13,985 (2.0%; Brain 4.3%, Liver 5.3%). One fish, A19, gives 145 of them.
- **All 12 muscle libraries match their fish** (the check from Testis's section, mine, not part of the pipeline): the
  reads show one allele only at 0-1.4% of each fish's tested heterozygous sites, and are 50.9-52.3% reference. That
  includes A22's muscle library (0.8%), so A22's mismatch is in its testis library only.
- **ChromBPNet beats DeepFARM on the same fish-sites:** 61.7% against 51.1%; of the sites where they disagree,
  ChromBPNet is right at 78 and DeepFARM at 48 (exact McNemar p 0.0095).
- **caQTL:** the allele effect alone is at chance among the 125 muscle caQTL leads (|logFC| AUC 0.51); the no-allele
  control (0.64), DeepFARM (0.61-0.62) and salmo-snp's layers do better. As with the other models, these leads mostly
  mark open regions.
- **Synchrosmolt eQTL** (gill eQTL; internal only): AUC 0.51 overall and 0.58 in Muscle's training peaks;
  cis-lead direction at chance (49.6%).
- **Fold agreement is the lowest so far:** pairwise r 0.55-0.61 (Testis 0.65-0.68, Gill 0.65-0.73, Ovary 0.69-0.74).
  With the lowest counts r of the tissues (0.562-0.628) and the Tn5 results (`reports/step5_tissue_models.md`), the
  five Muscle folds agree least on a SNP's effect.
- **Tissue specificity** (`cross/tissue_specificity.tsv`, job 1543291): on Muscle's 282 fish-sites the Muscle model
  is right at 61.7%, against Testis 57.1%, Ovary 56.7%, Brain 55.3%, Gill 50.0% and Liver 49.3%, so the
  muscle-specific model helps here. On the other tissues' fish-sites it gives 57.1% (Brain's), 59.3% (Liver's), 57.1%
  (Testis's; Testis itself 54.5%) and 56.1% (Ovary's).

## Muscle's release (built 2026-11-28 21:05; uploaded 2026-11-29 00:18)

`<results>/release/v1/Muscle/` (job 1547342, 8 s, after the tests and the scorer files): 634 MB, 32 files: the five
fold models (bias-free, and with the bias model), the training peaks (624,196), `qc.tsv`, `motifs_fold4.txt`,
`benchmark/` (ai, caqtl, folds, qc, summary), `scorer/` (11 files, from job 1547341), LICENSE, MODEL_CARD.md and
SHA256SUMS.

- **TF-MoDISco** on fold 4 (1543188, 1 h 15 min on cn-37, done 08:32): 36 motifs from 20,618 seqlets in 30,000 test
  peaks, **30% of them in Tn5-like motifs** (Ovary 22%; Gill, Liver, Brain and Testis 2-4%), although fold 4 passes
  the Tn5 footprint check. MYOG, MEF2 and SIX1, the muscle regulators expected, are among the rest
  (`reports/step5_tissue_models.md`).
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names in the tables, card or manifest; LICENSE
  equals `LICENSE_MODELS`, and `scorer/chrombpnet_predict.py` equals the repository's copy. The card lists the four
  merged conditions with their fish (all 12), the five folds' quality (Tn5 "uncorrected" in folds 0-3) and the
  benchmark (allelic imbalance 0.617, caQTL, fold agreement).
- **Card wording to fix at the end, with the trust sections:** besides the Tn5 note (Ovary's release, above), its
  data section says "ChromBPNet's GC-matched non-peak regions per fold", but Muscle's background is matched to a
  sample of 60,000 of its training peaks (Liver, Testis and Ovary 150,000; `reports/step5_tissue_models.md`).
- **Scorer files** (job 1547341): ONNX within 3.8e-6 of Keras, and the self-test passes with both backends (logFC
  within 1.3e-5; `reports/step7_scorer.md`).
- **Scorer tests on the release** (`predict_test.sbatch Muscle`, job 1557020, 4 min 58 s): all four pass (self-test
  in Python 3.13 without TensorFlow; table and VCF give the same scores; salmo-snp's reader; 1,000 SNPs on 16 cores in
  151 s). Details in `reports/step7_scorer.md`.
- **Dry run** (`scripts/08_salmobase_sync.sh Muscle`, 21:08): 32 files, 664 MB, to
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Muscle/`; nothing deleted.
- **Uploaded** (G, 2026-11-28: "Yes, upload it"): `MODE=run scripts/08_salmobase_sync.sh Muscle` on login-03, as a
  background task in its own session (`setsid -w`), 00:18 on 29 November (21 s). The output is in
  `<results>/logs/salmobase_sync_Muscle_20261129_0018.log`.
  - Staged in the salmobase share, then 664 MB sent (63 MB/s); the server's copy matches SHA256SUMS. Nothing outside
    `datasets/chrombpnet/` was touched, and nothing was deleted.
  - Public at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/Muscle/>: MODEL_CARD.md, LICENSE,
    `scorer/manifest.json` and fold 0's bias-free model, downloaded over HTTPS, match their checksums, and SHA256SUMS is
    identical to Orion's. A second dry run sends nothing.
  - As with Ovary, it went up with the card as built: its Tn5 warning, weak accuracy and fold agreement go into the
    trust section at the end.

## Head kidney (polyIC)'s release (built 2026-11-29 07:59; uploaded 14:10)

`<results>/release/v1/HeadKidney_invivo_polyIC/` (job 1547344, 7 s, after its TF-MoDISco): 496 MB, 16 files: the five
fold models (bias-free, and with the bias model), the training peaks (149,491), `qc.tsv`, `motifs_fold4.txt`, LICENSE,
MODEL_CARD.md and SHA256SUMS. No `benchmark/` and no `scorer/`, as for head kidney (pbs).

- **Quality:** counts r 0.655-0.676 in test peaks (bias model alone 0.198-0.250), profile JSD 0.515-0.520, Tn5
  corrected in all five folds (at most 0.002), no sign of Ss4R leakage.
- **TF-MoDISco** (fold 4, job 1543189, 2 h 57 min on cn-37): 62 motifs from 37,555 seqlets, none in Tn5-like motifs.
  - ETS is the largest (7,132 seqlets); CTCF, EGR/SP, ATF/AP-1, NFY and CEBP are among the next, as in pbs.
  - An IRF motif (ISRE-like, GAAAGTGAAACT; best match IRF1, q 5e-06) is pattern 9, with 747 seqlets (2%). Pbs's
    three IRF patterns are smaller (297, 125 and 52 seqlets; 1% together). This fits poly(I:C)'s interferon response,
    but it rests on one TF-MoDISco run per condition.
  - Two large patterns (3,749 and 1,024 seqlets) match no known motif well (best NHLH1, q 1 and 0.4). Pbs's largest
    pattern (5,415 seqlets) matches nothing either.
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names; LICENSE equals `LICENSE_MODELS`. The
  card lists the condition (ImmunoMap, Aberdeen, R1-R6; 250,731,408 reads) and the five folds' quality.
- **Card wording to fix at the end:** as for pbs, its licence line says "The models and the scorer", but this release
  has no scorer.
- **Dry run** (`scripts/08_salmobase_sync.sh HeadKidney_invivo_polyIC`, 08:06): 16 files, 519 MB, to
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/HeadKidney_invivo_polyIC/`; nothing deleted. The salmobase share
  has 1.2 TB free (89% used).
- **Upload:** G (09:45): "Wait till all head kidney results are ready, then upload them". So it went up with head
  kidney (vibrio)'s release at 14:10, once that was built, checked and dry-run (next section).

## Head kidney (vibrio)'s release (built 2026-11-29 14:07; uploaded 14:10)

`<results>/release/v1/HeadKidney_invivo_vibrio/` (job 1547345, 6 s, after its TF-MoDISco): 496 MB, 16 files: the five
fold models (bias-free, and with the bias model), the training peaks (130,987), `qc.tsv`, `motifs_fold4.txt`, LICENSE,
MODEL_CARD.md and SHA256SUMS. No `benchmark/` and no `scorer/`, as for the other head kidney models.

- **Quality:** counts r 0.653-0.674 in test peaks (bias model alone 0.203-0.244), profile JSD 0.519-0.523, Tn5
  corrected in all five folds (at most 0.002), no sign of Ss4R leakage.
- **TF-MoDISco** (fold 4, job 1543194, 2 h 52 min on cn-37): 50 motifs from 35,896 seqlets, none in Tn5-like motifs.
  - ETS is the largest (7,331 seqlets); ATF/CREB, SP/KLF, CTCF and NFY are among the next, as in pbs and polyIC.
  - IRF: two patterns (best matches IRF8 and IRF1; 379 and 190 seqlets, 1.6% together), between pbs (1.3%) and
    polyIC (2.0%). CEBP: three patterns (736 seqlets, 2%).
  - One large pattern (2,690 seqlets) matches no known motif well (best HTF4, q 1).
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names; LICENSE equals `LICENSE_MODELS`. The
  card lists the condition (ImmunoMap, Aberdeen, R1-R6; 220,176,668 reads) and the five folds' quality.
- **Card wording to fix at the end:** as for pbs and polyIC, its licence line says "The models and the scorer", but
  this release has no scorer.
- **Dry run** (with polyIC's, 14:09): 16 files, 519 MB, to
  `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/HeadKidney_invivo_vibrio/`; nothing deleted.
- **Uploaded with polyIC's** (G, 09:45: "Wait till all head kidney results are ready, then upload them"): `MODE=run
  scripts/08_salmobase_sync.sh HeadKidney_invivo_polyIC HeadKidney_invivo_vibrio` on login-03, as a background task
  in its own session (`setsid -w`), 14:10 (done 14:10:41). The output is in
  `<results>/logs/salmobase_sync_HeadKidney_invivo_polyIC_HeadKidney_invivo_vibrio_20261129_1410.log`.
  - Each staged in the salmobase share, then 519 MB sent (55 and 69 MB/s); both server copies match their SHA256SUMS.
    Nothing outside `datasets/chrombpnet/` was touched, and nothing was deleted.
  - Public at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/HeadKidney_invivo_polyIC/> and
    <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/HeadKidney_invivo_vibrio/>: for each,
    MODEL_CARD.md, LICENSE and the bias-free models of folds 0 and 4, downloaded over HTTPS, match their checksums,
    and SHA256SUMS is identical to Orion's. A second dry run sends nothing.
  - All three head kidney models (pbs, polyIC, vibrio) are now on salmobase, with Gill, Liver, Brain, Testis, Ovary
    and Muscle: 9 of the 14 models. The five DevMap models are left.

## MidGastrulation's release (built 2026-11-29 20:59)

`<results>/release/v1/MidGastrulation/` (job 1547347, 6 s, right after fold 3): 495 MB, 16 files: the five fold models
(bias-free, and with the bias model), the training peaks (87,681), `qc.tsv`, `motifs_fold4.txt`, LICENSE, MODEL_CARD.md
and SHA256SUMS. No `benchmark/` and no `scorer/`, as for the other DevMap models (no variant tests for embryos).

- **Quality:** counts r 0.629-0.653 in test peaks (bias model alone 0.196-0.244), profile JSD 0.549-0.559, Tn5
  corrected in all five folds (at most 0.002). No sign of Ss4R leakage in folds 0-3; fold 4 (the pilot's) has a weak
  LORe hint, as Brain's folds 2 and 4: LORe +0.035 (0.011 to 0.057), AORe +0.004, no block +0.011.
- **TF-MoDISco** (fold 4, the pilot's, run 2026-11-23): 47 motifs from 21,834 seqlets, none in Tn5-like motifs. CTCF
  is the largest (4,525 seqlets), then SP/KLF, NFY, AP-1, ETS, SOX, NRF1 and USF; one large pattern (1,664) matches no
  known motif well (best ZBED1, q 0.9).
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names; LICENSE equals `LICENSE_MODELS`. The
  card lists the condition (DevMap, Roslin, R1-R3 embryo pools; 86,480,480 reads) and the five folds' quality.
- **Card wording to fix at the end:** as for the head kidney models, its licence line says "The models and the
  scorer", but this release has no scorer.
- **Dry run** (21:03): 16 files, 518 MB, to `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/MidGastrulation/`; nothing
  deleted. G (21:09), asked whether to upload it now: "Wait for all DevMap". So the five DevMap releases go up together
  once all five are built, checked and dry-run, as head kidney's did; ask G again if a check fails.

## LateBlastulation's release (built 2026-11-29 23:45)

`<results>/release/v1/LateBlastulation/` (job 1547346, 5 s, after its TF-MoDISco): 495 MB, 16 files: the five fold
models (bias-free, and with the bias model), the training peaks (91,294), `qc.tsv`, `motifs_fold4.txt`, LICENSE,
MODEL_CARD.md and SHA256SUMS. No `benchmark/` and no `scorer/`, as for the other DevMap models.

- **Quality:** counts r 0.615-0.641 in test peaks (bias model alone 0.230-0.290), profile JSD 0.580-0.586, Tn5
  corrected in all five folds (at most 0.002). No clear sign of Ss4R leakage: fold 4's LORe +0.027 (0.005 to 0.048)
  is about level with its no-block +0.022.
- **TF-MoDISco** (fold 4, job 1543195, 1 h 33 min on cn-37): 39 motifs from 24,200 seqlets, none in Tn5-like motifs.
  SP/KLF is the largest (4,891 seqlets), then CTCF, a pattern that matches ZIC only weakly (2,618; q 0.7), NFY, AP-1,
  T-box (TBX, 701), HOX/ISL, ETS, NRF1 and SOX.
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names; LICENSE equals `LICENSE_MODELS`. The
  card lists the condition (DevMap, Roslin, R1-R3 embryo pools; 80,369,576 reads) and the five folds' quality.
- **Card wording to fix at the end:** as for MidGastrulation and the head kidney models, its licence line says "The
  models and the scorer", but this release has no scorer.
- **Dry run** (23:50): 16 files, 518 MB, to `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/LateBlastulation/`;
  nothing deleted. It goes up with the other DevMap releases (G, 21:09: "Wait for all DevMap").

## EarlySomitogenesis's release (built 2026-11-30 09:03)

`<results>/release/v1/EarlySomitogenesis/` (job 1547348, 6 s, after its TF-MoDISco): 495 MB, 16 files: the five fold
models (bias-free, and with the bias model), the training peaks (124,487), `qc.tsv`, `motifs_fold4.txt`, LICENSE,
MODEL_CARD.md and SHA256SUMS. No `benchmark/` and no `scorer/`, as for the other DevMap models.

- **Quality:** counts r 0.613-0.638 in test peaks (bias model alone 0.146-0.180), profile JSD 0.600-0.606 (the
  highest of the DevMap models so far), Tn5 corrected in all five folds (at most 0.002). No sign of Ss4R leakage in
  any fold.
- **TF-MoDISco** (fold 4, job 1543196, 1 h 18 min on cn-37): 44 motifs from 20,852 seqlets, 2% in a motif whose best
  match is Tn5 (one pattern of 316 seqlets, a weak match, q 0.1). CTCF is the largest (5,423 seqlets), then SP/KLF
  (5,287), NFY (3,326), a second CTCF-like pattern, AP-1, ETS, ZNF143, NRF1 and USF/TFE3.
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names; LICENSE equals `LICENSE_MODELS`. The
  card lists the condition (DevMap, Roslin, R1-R3 embryo pools; 63,759,378 reads) and the five folds' quality.
- **Card wording to fix at the end:** as for the other releases without a scorer, its licence line says "The models
  and the scorer".
- **Dry run** (09:06): 16 files, 519 MB, to `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/EarlySomitogenesis/`;
  nothing deleted. It goes up with the other DevMap releases (G, 21:09 on 29 November: "Wait for all DevMap").

## MidSomitogenesis's release (built 2026-11-30 17:42)

`<results>/release/v1/MidSomitogenesis/` (job 1547349, 7 s, after its TF-MoDISco): 495 MB, 16 files: the five fold
models (bias-free, and with the bias model), the training peaks (123,990), `qc.tsv`, `motifs_fold4.txt`, LICENSE,
MODEL_CARD.md and SHA256SUMS. No `benchmark/` and no `scorer/`, as for the other DevMap models.

- **Quality:** counts r 0.588-0.634 in test peaks (bias model alone 0.134-0.169), profile JSD 0.592-0.599, Tn5
  corrected in all five folds (at most 0.002). No sign of Ss4R leakage in any fold. Folds 1, 2 and 4 (0.588-0.600)
  are below EarlySomitogenesis on the same test chromosomes (0.613-0.636): one for the card's warnings.
- **TF-MoDISco** (fold 4, job 1543197, 1 h 23 min on cn-34): 44 motifs from 21,910 seqlets, 2% in a motif whose best
  match is Tn5 (one pattern of 346 seqlets, a weak match, q 1). SP/KLF is the largest (6,086 seqlets), then CTCF
  (4,668), NFY (2,992), a weak SOX-like pattern (1,272, q 0.8), NR2F/NR2C2 (600), ETS (417), AP-1 (360) and ZNF143
  (282): much as EarlySomitogenesis's.
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names; LICENSE equals `LICENSE_MODELS`. The
  card lists the condition (DevMap, Roslin, R1-R3 embryo pools; 57,122,146 reads) and the five folds' quality.
- **Card wording to fix at the end:** as for the other releases without a scorer, its licence line says "The models
  and the scorer".
- **Dry run** (17:50): 16 files, 519 MB, to `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/MidSomitogenesis/`;
  nothing deleted. It goes up with the other DevMap releases (G, 21:09 on 29 November: "Wait for all DevMap"): four of
  the five are ready, LateSomitogenesis's release (1547350) follows its training.

## LateSomitogenesis's release (built 2026-12-01 02:24)

`<results>/release/v1/LateSomitogenesis/` (job 1547350, 6 s, after its TF-MoDISco): 496 MB, 16 files: the five fold
models (bias-free, and with the bias model), the training peaks (125,576), `qc.tsv`, `motifs_fold4.txt`, LICENSE,
MODEL_CARD.md and SHA256SUMS. No `benchmark/` and no `scorer/`, as for the other DevMap models.

- **Quality:** counts r 0.608-0.634 in test peaks (bias model alone 0.138-0.170), profile JSD 0.568-0.574 (the best of
  the three somitogenesis models), Tn5 corrected in all five folds (at most 0.002). No sign of Ss4R leakage in any
  fold. Fold 3 (0.608) is below Early- and MidSomitogenesis on the same test chromosomes (0.633-0.634): one for the
  card's warnings.
- **TF-MoDISco** (fold 4, job 1543198, 1 h 14 min on cn-37): 35 motifs from 21,470 seqlets, none in a motif whose best
  match is Tn5. SP/KLF is the largest (5,865 seqlets), then CTCF (5,178), NFY (2,607), a weak NRF1-like pattern
  (1,346, q 1), bHLH (TCF12/BHLHA15, 918), AP-1 (607), ETS (530), AP-2 (489), NRF1 (372) and NR2F/NR2C2 (368): much
  as Early- and MidSomitogenesis's, with bHLH and AP-2 among the larger ones.
- **Checks:** checksums OK; no eQTL results and no Orion paths or user names; LICENSE equals `LICENSE_MODELS`. The
  card lists the condition (DevMap, Roslin, R1-R3 embryo pools; 52,169,054 reads) and the five folds' quality; its
  leakage values equal the step 5 report's.
- **Card wording to fix at the end:** as for the other releases without a scorer, its licence line says "The models
  and the scorer".
- **Dry run** (02:28): 16 files, 519 MB, to `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/LateSomitogenesis/`;
  nothing deleted.

## The five DevMap releases on salmobase (2026-12-01)

G (21:09 on 29 November, asked whether to upload MidGastrulation's release then): "Wait for all DevMap": the five go
up together once all are built, checked and dry-run, as head kidney's did. All five were (LateBlastulation,
MidGastrulation, EarlySomitogenesis, MidSomitogenesis, LateSomitogenesis; checks above). A joint dry run at 02:29
(`scripts/08_salmobase_sync.sh LateBlastulation MidGastrulation EarlySomitogenesis MidSomitogenesis
LateSomitogenesis`): checksums OK for each; 80 files, 2.59 GB, all new; nothing deleted. The upload started at 02:29
on the login node (`setsid -w env MODE=run scripts/08_salmobase_sync.sh <the five>`, log
`<results>/logs/salmobase_sync_DevMap5_20261201_0229.log`).

- **Uploaded 02:29-02:30:35** (exit 0): each release staged in `/mnt/project/ELIXIR/salmobase/datafiles/...` and sent
  (about 519 MB each); the server's copy of each matches its SHA256SUMS.
- **Public** at <https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/v1/<model>/> for all five:
  MODEL_CARD.md, LICENSE and fold 0's bias-free model, downloaded over HTTPS at 02:31, match their checksums, and each
  SHA256SUMS is identical to Orion's. A second dry run sends nothing and deletes nothing.
- **All 14 models are on salmobase now** (Gill, Liver, Brain, Testis, Ovary, Muscle, the three head kidney
  conditions and the five DevMap stages; each one's SHA256SUMS answers over HTTPS). Left for the releases: the cards'
  trust and warnings sections and the wording fixes (G, 27 November: "We'll just give warnings for how well the models
  work in the end"), then a re-upload with G's go-ahead; and, if G wants them published, the p-value files (step 11
  report).
- **When** (G, 08:25 on 1 December): "Wait until all the nulls are finished". The trust and warnings sections are
  drafted for G's review after the last null (Ovary, about 13:45) and Ovary's summary and scorer files.
- **Drafted** (13:59 on 1 December, after Ovary's scorer files at 13:48): `reports/step12_card_trust.md`, for G's
  review. Nothing on salmobase changes until G has reviewed it and given the go-ahead for the upload.
- **Built and on salmobase** (G: "Yes, build them", then ENA accessions added, then "Yes, upload them"): the 14
  cards with their trust sections, wording fixes and ENA library tables, uploaded 14:57-15:01 on 1 December with the
  README (step 12 report).

## The chrombpnet folder's README on salmobase (2026-12-01)

G (11:00): "add to the chrombpnet folder on salmobase a README that describes clearly and briefly the 'project' here
and the data, and importantly link to the now open github repo. Put useful info for people discovering this data,
but not too long ... Push this to salmobase."

- Source `salmobase/README.md` (102 lines): what the models are, a table of the 14 (AQUA-FAANG samples, training
  peaks, mean held-out counts r), what each model folder holds, scoring your own SNPs in five commands, how they were
  made, licence and citation; the GitHub repository (public; checked) linked at the top and throughout.
- `scripts/08_salmobase_readme.sh` renders it with pandoc 3.1.11 in the AQUA-FAANG README's style (the share's
  `datasets/Aqua-Faang/readme.css`, embedded) and sends README.md and README.html, only these two, to
  `datafiles/datasets/chrombpnet/` (rsync -rlt --chmod=D755,F644, no --delete), staged in the share first. The
  server's directory listing shows README.html under the file list, as for Aqua-Faang.
- Dry run, then sent 11:18 (`logs/salmobase_readme_20261201_1118.log`). The licence link had a trailing slash
  (polyformproject.org answers 404 to it); fixed and sent again 11:19 (`salmobase_readme_20261201_1119.log`). Both
  files match the share's over HTTPS, and every link in the page answers (GitHub, salmo-snp, ChromBPNet, the DOIs,
  the licence, the AQUA-FAANG README, `AtlanticSalmon/v1/`).

## The head kidney and DevMap models: benchmark scoring and scorer files (2026-12-01)

G (2026-12-01 evening): "make sure all the release data is the same for every model". The three head kidney and five
DevMap releases had only QC and motifs (no `benchmark/`, `scorer/` or null), since `06_bench_submit.sh` scored only the
BodyMap and gill models. Now they get the same steps:

- **Scoring** (`scripts/06_bench_array.sbatch`, one GPU array so a throttle keeps ours at six GPUs): each model's five
  folds score their held-out part of the same benchmark list (241,881 SNPs; with the peaks, for active-allele
  quantiles and the scorer's peak predictions), then the 11,715 agreement SNPs with every fold (no peaks).
- **Tests** (`06_bench_model.sbatch`): there are no genotyped fish (only the 12 BodyMap fish are genotyped) and no caQTL
  for head kidney or embryos, so the tests are fold agreement and per-fold QC; their held-out scores of the other
  tissues' allelic-imbalance sites go into the cross-model tables (`06_bench_cross.sbatch`, after all eight).
- **Scorer files** (`09_scorer_bundle.sbatch`), then the release with both (`07_release.sbatch`; not uploaded: the nulls
  follow, step 11 report).
- Submitted 20:20 by `scripts/15_catchup_submit.sh <eight models>`: scoring array 1566829 (80 tasks, at %1 while
  Muscle's five nulls run), null array 1566830 (40 tasks, after the scoring array); per model (tests, scorer, release,
  null summary, null scorer):

  | Model | Tests | Scorer | Release | Null summary | Null scorer |
  |---|---|---|---|---|---|
  | HeadKidney_invivo_pbs | 1566831 | 1566832 | 1566833 | 1566834 | 1566835 |
  | HeadKidney_invivo_polyIC | 1566836 | 1566837 | 1566838 | 1566839 | 1566840 |
  | HeadKidney_invivo_vibrio | 1566841 | 1566842 | 1566843 | 1566844 | 1566845 |
  | LateBlastulation | 1566846 | 1566847 | 1566848 | 1566849 | 1566850 |
  | MidGastrulation | 1566851 | 1566852 | 1566853 | 1566854 | 1566855 |
  | EarlySomitogenesis | 1566856 | 1566857 | 1566858 | 1566859 | 1566860 |
  | MidSomitogenesis | 1566861 | 1566862 | 1566863 | 1566864 | 1566865 |
  | LateSomitogenesis | 1566866 | 1566867 | 1566868 | 1566869 | 1566870 |

  Cross-model tables 1566871 after every model's tests.
- Task 1 (HeadKidney_invivo_pbs fold 0, held-out: 52,923 SNPs, 144,311 peaks) done 20:49 on gn-0 in 28 min 43 s,
  with its variant and peak scores; task 2 started on gn-3.
- 21:23: Muscle's nulls ended, so the scoring array went up to six at once.
- **HeadKidney_invivo_pbs** done 21:53:
  - Tests (1566831, 1 min): 241,881 held-out scores from all five folds; fold agreement r 0.696 (0.649-0.734; held-out
    fold against the mean of the other four, r 0.780); counts r 0.664.
  - Scorer files (1566832, 4 min): ONNX and Keras both PASS (largest difference 4.7e-6).
  - Release (1566833): `benchmark/` (folds.tsv, qc.tsv, summary.tsv; no eQTL rows) and `scorer/`; no private paths.
    Its card still carries the old trust text ("no scorer"), until the nulls are done.
- **HeadKidney_invivo_polyIC** done 22:18:
  - Tests (1566836, 1 min): fold agreement r 0.721 (0.687-0.744; held-out fold against the other four, r 0.805);
    counts r 0.667.
  - Scorer files (1566837, 5 min): both backends PASS (largest difference 6.7e-6).
  - Release (1566838): `benchmark/` and `scorer/`; checksums OK; no private paths.
- **HeadKidney_invivo_vibrio** done 22:42:
  - Tests (1566841, 1 min): fold agreement r 0.717 (0.695-0.742; held-out fold against the other four, r 0.804);
    counts r 0.667.
  - Scorer files (1566842, 6 min): both backends PASS (largest difference 1.5e-5).
  - Release (1566843): `benchmark/` and `scorer/`; checksums OK; no private paths. All three head kidney models
    are done; scoring stood at 38 of 80 tasks.
- **LateBlastulation** done 22:52:
  - Tests (1566846, 1 min): fold agreement r 0.780 (0.766-0.795; held-out fold against the other four, r 0.842), the
    highest so far (Brain 0.77); counts r 0.631.
  - Scorer files (1566847, 5 min): both backends PASS (largest difference 1.1e-5).
  - Release (1566848): `benchmark/` and `scorer/`; checksums OK; no private paths.
- **MidGastrulation** done 23:13:
  - Tests (1566851, 1 min): fold agreement r 0.758 (0.726-0.781; held-out fold against the other four, r 0.844);
    counts r 0.641.
  - Scorer files (1566852, 5 min): both backends PASS (largest difference 1.1e-5).
  - Release (1566853): `benchmark/` and `scorer/`; checksums OK; no private paths. Scoring at 53 of 80 tasks.
- **EarlySomitogenesis** done 23:36:
  - Tests (1566856, 1 min): fold agreement r 0.754 (0.730-0.784; held-out fold against the other four, r 0.830);
    counts r 0.629.
  - Scorer files (1566857, 5 min): both backends PASS (largest difference 8.0e-6).
  - Release (1566858): `benchmark/` and `scorer/`; checksums OK; no private paths. Scoring at 62 of 80 tasks.
- **MidSomitogenesis** done 00:01 on 2 December:
  - Tests (1566861, 1 min): fold agreement r 0.760 (0.744-0.775; held-out fold against the other four, r 0.842);
    counts r 0.608.
  - Scorer files (1566862, 5 min): both backends PASS (largest difference 8.2e-6).
  - Release (1566863): `benchmark/` and `scorer/`; checksums OK; no private paths. Scoring at 72 of 80 tasks.
- **LateSomitogenesis** done 00:24 on 2 December:
  - Tests (1566866, 1 min): fold agreement r 0.781 (0.756-0.810; held-out fold against the other four, r 0.844), the
    highest of the 14 models; counts r 0.620.
  - Scorer files (1566867, 5 min): both backends PASS (largest difference 8.0e-6).
  - Release (1566868): `benchmark/` and `scorer/`; checksums OK; no private paths.
- All 80 scoring tasks done 00:19 (20:20 to 00:19; none failed). The null array 1566830 started 00:19, six at once.
- **Cross-model tables** (1566871, 00:21; `<results>/benchmark/results/cross/`): the eight models' held-out scores on
  the BodyMap tissues' significant allelic-imbalance fish-sites (direction agreement, 95% interval):

  | Fish-sites of (n) | Own model | Head kidney (3) | DevMap (5) |
  |---|---|---|---|
  | Brain (5,769) | 0.619 | 0.548-0.568 | 0.543-0.576 |
  | Liver (2,949) | 0.701 | 0.561-0.570 | 0.551-0.594 |
  | Muscle (282) | 0.617 | 0.521-0.571 | 0.447-0.528 |
  | Testis (336) | 0.545 | 0.506-0.539 | 0.506-0.554 |
  | Ovary (82) | 0.671 | 0.573-0.646 | 0.537-0.646 |

  - On the two large site sets (brain and liver), every head kidney and DevMap model is right more often than chance:
    each interval lies above 0.5, about 0.53-0.61.
  - Every one falls below the matching tissue's own model. This is the only allele-level check these eight models
    have: there are no genotyped fish or caQTL of their own.
  - Gill's 10 sites are too few to read.

## Licence and serving (G, 2026-11-24)

- Licence of the released models (G: "PolyForm NC, as salmo-snp"): PolyForm Noncommercial 1.0.0 with NMBU's Required
  Notice. `LICENSE_MODELS` is a byte-identical copy of salmo-snp's LICENSE; `07_release.sbatch` puts it in every release
  folder as LICENSE, and the model card states the terms (commercial use needs NMBU's permission, as for salmo-snp).
- Serving (G: "the data produce we'll serve by uploading to the salmobase server datafiles location"):
  `scripts/08_salmobase_sync.sh` uploads release folders to the salmobase server's datafiles, one model at a time.
  - It checks each release against its SHA256SUMS. `MODE=dry` (the default) shows what would be sent;
    `MODE=run` stages the release in the salmobase share on Orion, sends it with `rsync -rlt --chmod=D755,F644` (never
    `--delete`), and checks the server's copy against SHA256SUMS.
  - It runs on a login node (compute nodes can't reach the servers), as a background task, and only with G's go-ahead
    per upload.
  - Place: `datafiles/datasets/chrombpnet/AtlanticSalmon/v1/<model>/` (G, 2026-11-24: "Put it under
    datasets/ChromBPNet instead" of the proposed datasets/Aqua-Faang/chrombpnet, "or you can use lowercase for this",
    "Add to the path AtlanticSalmon before a model version"; config.yaml `release.salmobase_dir`). The server had
    1.2 TB free on 2026-11-24; the 14 models need about 7 GB.
