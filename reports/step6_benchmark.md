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

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1542815, 1542817, 1542819, 1542821 | `04_ai_counts.sbatch` Brain, Gonad, Muscle (arrays 1-12), Gill (1-6) | running |
| 1542816, 1542818, 1542820, 1542822 | `04_ai_mappability.sbatch` Brain, Gonad, Muscle, Gill (after their counts) | queued |
| 1542826 | `04_vt_score.sbatch Liver_Mature_Female 4 main` (liver test SNPs on fold 4's test chromosomes) | running |
| 1542827 | `04_vt_sets.sbatch Liver,Brain,Gonad,Muscle 4 100000 <results>/benchmark/caqtl` | completed: the table above |
| 1542848 | `04_eqtl_sets.sbatch` | queued |
