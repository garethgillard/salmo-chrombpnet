# Step 1: inventory and condition BAMs (2026-11-21)

## Summary

- **All 27 conditions have their BAMs on Orion,** including the 2026 gill run and the ImmunoMap, the two that
  salmobase no longer has. Nothing is missing, so nothing was downloaded.
- **All 90 replicate BAMs are on Ensembl Ssal_v3.1** (87 used, plus the 3 gill replicates left out): the same 4,011
  sequence names and lengths as the Ensembl `.fai`. The FASTA they were aligned to has the same sequences as the
  salmobase Ensembl FASTA (`samtools dict` MD5 of every sequence).
- **Reads:** 3.54 G filtered reads (both mates) in the replicates used. Every replicate's count from `samtools
  idxstats` equals nf-core's flagstat, and every condition's total matches the table in AGENTS.md.
- **samples.tsv** is written (one row per condition). `reports/step1_replicates.tsv` has every replicate.
- **Condition BAMs, without copying** (G: don't duplicate AQUA-FAANG files in the ELIXIR folder):
  `<results>/bams/<condition>.bam` is a link to nf-core's merged-replicate BAM for 25 conditions (it holds exactly
  the chosen replicates) and a link to the replicate BAM for Gill_Mature_Male (R3 only). Gill_Immature_Female (R2 and
  R3 of 3) is the one real merge, 4.2 GB. `<results>/bams/` uses 4.0 GB instead of about 200 GB.

## Where the BAMs are

All under `/mnt/project/Aqua-Faang/nfcore/AtlanticSalmon/`, nf-core/atacseq 1.2.1, in
`<run>/results/bwa/mergedLibrary/AtlanticSalmon_ATAC_<condition>_R<n>.mLb.clN.sorted.bam` (with `.bai`):

| Run | Conditions | BAMs | Made |
|---|---|---|---|
| `BodyMap/ATAC/Brain` | 4 | 12 | 2023-06-03 |
| `BodyMap/ATAC/Gonad`, `Liver`, `Muscle` | 12 | 36 | 2023-02-12 |
| `BodyMap/ATAC/Gill` (2026 libraries) | 3 used (Mature Female left out) | 12, of which 6 used | 2026-10-13 |
| `ImmunoMap/ATAC` | 3 (in vivo) | 18 used of 36 (the 18 in vitro are not used) | 2026-11-17 |
| `DevMap/ATAC` | 5 | 15 | 2023-02-26 |

- The 2026 gill run is the re-made libraries only: its `design.csv` reads the FASTQs in
  `/mnt/labfiles/LiceRESIST/coho_tissue_panel/atac/fastq/` (the old 2022 run, `design_AF.csv`, is not used).
- If these BAMs were ever lost, they could be remade from the FASTQs on Orion: the gill FASTQs above (not in ENA),
  and the ImmunoMap FASTQs in `ImmunoMap/ATAC/seq_data/` (also ENA PRJEB50077). BodyMap and DevMap BAMs are also on
  salmobase.
- Don't confuse these with `/mnt/project/Aqua-Faang/fSalSal1/`: that is the remap to the new fSalSal1 genome, a
  different assembly.
- Some `.bai` files are a few minutes older than their BAMs (samtools warns), from copying when the runs were
  published. The counts from the indexes equal nf-core's flagstat, and the read counts of the linked merged-replicate BAMs equal the sums of their replicates.

## Reference

- Every BAM's `@SQ` lines hold exactly the 4,011 name and length pairs of the Ensembl `.fai`
  (`Salmo_salar.Ssal_v3.1.dna_sm.toplevel.fa.gz.fai` on salmobase): chromosomes "1" to "29" and 3,982 unplaced
  scaffolds (`CAJNNT02…`). There is no MT sequence in this genome.
- The `@PG` lines show `bwa mem` against `BWAIndex/Salmo_salar-GCA_905237065.2-softmasked.fa`, which is
  `/mnt/project/Aqua-Faang/nfcore/AtlanticSalmon/genome/Salmo_salar-GCA_905237065.2-softmasked.fa` (Ensembl's file
  name for GCA_905237065.2 = Ssal_v3.1; the run commands in `pipeline_info` name it).
- Job 1533772 downloaded the salmobase Ensembl FASTA to `<results>/genome/` and compared the two FASTAs with
  `samtools dict`: the same names, lengths and upper-case MD5 for all 4,011 sequences. Only the soft-masking could
  differ, and ChromBPNet upper-cases sequence before one-hot encoding.
  - salmobase file: 773,957,574 bytes, md5 `3f812e15d24cbc86fc12fe8642cb8eac`, sha256
    `cef01cae16aa2c55559559afaa5d8e4d36f969a6b3d7d4b190d123bd057580eb` (pinned in `<results>/genome/genome_check.txt`).
- **Order:** the BAMs list the sequences by length (1, 9, 10, 13, 11, …), as the nf-core FASTA does; the salmobase
  FASTA lists them 1, 2, 3, … All 90 BAMs share one order, so merging is safe (the merge job checks again). Later
  steps must look sequences up by name, not by index.
- 97.6% of the reads are on chromosomes 1-29 (96.2% to 98.5% per replicate); the rest are on unplaced scaffolds.

## QC

From nf-core's own outputs for each replicate (the MultiQC report's sources):
- TSS enrichment: ataqv (`mergedLibrary/ataqv/narrowPeak/*.ataqv.json`, `tss_enrichment`). MultiQC 1.2.1 doesn't
  show ataqv, but this is the TSS enrichment that the AQUA-FAANG README quotes (gill median 1.3).
- FRiP and peak count: MACS2 narrowPeak (`mergedLibrary/macs/narrowPeak/qc/*_mqc.tsv`, the "MACS2 peak FRiP score"
  in MultiQC).
- Peaks per condition: nf-core's merged-replicate MACS2 narrowPeak file (`nfcore_peaks` in samples.tsv).

| Condition | Replicates | Reads (M) | TSS enrichment | FRiP | nf-core peaks |
|---|---|---|---|---|---|
| Brain_Immature_Female | R1,R2,R3 | 159.8 | 3.80, 3.86, 3.98 (median 3.86) | 0.498, 0.536, 0.543 (median 0.536) | 214857 |
| Brain_Immature_Male | R1,R2,R3 | 176.6 | 3.81, 4.50, 3.79 (median 3.81) | 0.555, 0.644, 0.529 (median 0.555) | 243471 |
| Brain_Mature_Female | R1,R2,R3 | 153.5 | 3.69, 3.52, 3.60 (median 3.60) | 0.510, 0.439, 0.508 (median 0.508) | 243020 |
| Brain_Mature_Male | R1,R2,R3 | 151.0 | 3.72, 3.43, 4.15 (median 3.72) | 0.380, 0.332, 0.633 (median 0.380) | 206770 |
| Gonad_Immature_Female | R1,R2,R3 | 137.6 | 2.61, 1.66, 1.41 (median 1.66) | 0.160, 0.049, 0.065 (median 0.065) | 194437 |
| Gonad_Immature_Male | R1,R2,R3 | 116.1 | 2.78, 2.20, 2.84 (median 2.78) | 0.181, 0.063, 0.228 (median 0.181) | 161621 |
| Gonad_Mature_Female | R1,R2,R3 | 137.8 | 1.93, 2.01, 2.20 (median 2.01) | 0.206, 0.172, 0.179 (median 0.179) | 388502 |
| Gonad_Mature_Male | R1,R2,R3 | 126.4 | 2.45, 1.09, 2.07 (median 2.07) | 0.139, 0.037, 0.092 (median 0.092) | 205094 |
| Liver_Immature_Female | R1,R2,R3 | 138.6 | 3.50, 3.11, 3.40 (median 3.40) | 0.313, 0.200, 0.358 (median 0.313) | 179854 |
| Liver_Immature_Male | R1,R2,R3 | 141.2 | 3.39, 3.50, 3.29 (median 3.39) | 0.313, 0.281, 0.261 (median 0.281) | 204593 |
| Liver_Mature_Female | R1,R2,R3 | 163.8 | 3.00, 3.28, 2.92 (median 3.00) | 0.213, 0.328, 0.210 (median 0.213) | 206617 |
| Liver_Mature_Male | R1,R2,R3 | 132.7 | 2.43, 3.64, 3.47 (median 3.47) | 0.099, 0.293, 0.282 (median 0.282) | 182923 |
| Muscle_Immature_Female | R1,R2,R3 | 121.2 | 2.02, 1.97, 1.82 (median 1.97) | 0.148, 0.094, 0.108 (median 0.108) | 293922 |
| Muscle_Immature_Male | R1,R2,R3 | 117.3 | 2.08, 1.60, 2.15 (median 2.08) | 0.085, 0.052, 0.123 (median 0.085) | 249475 |
| Muscle_Mature_Female | R1,R2,R3 | 133.1 | 1.71, 1.83, 1.12 (median 1.71) | 0.127, 0.104, 0.051 (median 0.104) | 306078 |
| Muscle_Mature_Male | R1,R2,R3 | 158.2 | 2.83, 1.33, 1.64 (median 1.64) | 0.213, 0.025, 0.069 (median 0.069) | 192480 |
| Gill_Immature_Female | R2,R3 | 72.8 | 1.53, 1.63 (median 1.58) | 0.040, 0.027 (median 0.034) | 70073 |
| Gill_Immature_Male | R1,R2,R3 | 120.2 | 1.31, 1.40, 1.50 (median 1.40) | 0.015, 0.025, 0.028 (median 0.025) | 101903 |
| Gill_Mature_Male | R3 | 37.5 | 2.00 (median 2.00) | 0.053 (median 0.053) | 68987 |
| HeadKidney_invivo_pbs | R1,R2,R3,R4,R5,R6 | 238.3 | 1.46, 2.60, 2.38, 2.73, 2.11, 2.04 (median 2.25) | 0.026, 0.141, 0.122, 0.171, 0.069, 0.073 (median 0.098) | 173923 |
| HeadKidney_invivo_polyIC | R1,R2,R3,R4,R5,R6 | 250.7 | 2.62, 2.58, 2.28, 2.63, 2.17, 2.56 (median 2.57) | 0.137, 0.146, 0.117, 0.164, 0.085, 0.121 (median 0.129) | 177205 |
| HeadKidney_invivo_vibrio | R1,R2,R3,R4,R5,R6 | 220.2 | 3.01, 2.55, 2.94, 2.71, 2.44, 2.32 (median 2.63) | 0.253, 0.142, 0.178, 0.197, 0.106, 0.109 (median 0.160) | 154146 |
| LateBlastulation | R1,R2,R3 | 80.4 | 2.23, 1.88, 1.96 (median 1.96) | 0.183, 0.083, 0.122 (median 0.122) | 108097 |
| MidGastrulation | R1,R2,R3 | 86.5 | 1.93, 2.07, 2.37 (median 2.07) | 0.194, 0.141, 0.272 (median 0.194) | 101174 |
| EarlySomitogenesis | R1,R2,R3 | 63.8 | 2.45, 2.79, 2.24 (median 2.45) | 0.198, 0.194, 0.144 (median 0.194) | 143944 |
| MidSomitogenesis | R1,R2,R3 | 57.1 | 2.82, 2.58, 2.67 (median 2.67) | 0.222, 0.218, 0.262 (median 0.222) | 139142 |
| LateSomitogenesis | R1,R2,R3 | 52.2 | 3.21, 2.94, 3.12 (median 3.12) | 0.391, 0.169, 0.386 (median 0.386) | 138060 |

Notes (no action taken; the biology calls are G's):
- **Gill:** the chosen replicates have TSS enrichment 1.31 to 2.00 and FRiP 0.015 to 0.053. The three left out have
  1.08 to 1.32 and FRiP 0.008 to 0.012. Gill's `nfcore_peaks` come from all three replicates of each group; step 2
  calls the gill peaks again from the chosen replicates only, as planned.
- **Weak replicates elsewhere,** in the range of the gill replicates that were left out: Gonad_Mature_Male R2 (TSS
  1.09, FRiP 0.037), Muscle_Mature_Female R3 (1.12, 0.051) and Muscle_Mature_Male R2 (1.33, 0.025). Also below 1.5:
  Gonad_Immature_Female R3 (1.41) and HeadKidney_invivo_pbs R1 (1.46, known from the ImmunoMap QC). The table in
  AGENTS.md uses all replicates of these conditions, so they stay in the condition BAMs as listed.
- LateSomitogenesis R2 has only 6.2 M reads (R1 and R3: 23 M), but good QC (TSS 2.94).

## samples.tsv

One row per condition, in the order of `conditions.tsv`, made by `scripts/01_inventory.sbatch`:

| Column | Content |
|---|---|
| condition, dataset, lab | from `conditions.tsv` (salmo-snp's condition names) |
| replicates | the replicates used |
| bams | their nf-core BAMs, comma-separated |
| reads, reads_per_replicate | filtered reads (records, both mates; halve for fragments) |
| tss_enrichment, tss_median, frip, frip_median | per replicate used, and the median |
| nfcore_peaks, nfcore_peaks_file | nf-core's merged-replicate narrowPeak file and its peak count |
| merged_bam | the condition's BAM, `<results>/bams/<condition>.bam` |
| merged_bam_from | what that is: a link to an nf-core BAM (its path), or `samtools merge` |
| note | fish, pools, gill choice; the 2026 gill libraries were made at CIGENE, NMBU (G) |

## Condition BAMs

G asked not to copy AQUA-FAANG files into the ELIXIR project folder but to link to them. nf-core already made a
merged-replicate BAM per condition (`mergedReplicate/AtlanticSalmon_ATAC_<condition>.mRp.clN.sorted.bam`: Picard
merge of the replicates' `mLb.clN` BAMs, then MarkDuplicates with `REMOVE_DUPLICATES=true`, which removed nothing).
The inventory checks each one (`reports/step1_merged_replicate_bams.tsv`): its read groups, its read count and its
`@SQ` list.

| Condition BAM | Conditions | Stored in `<results>` |
|---|---|---|
| link to nf-core's merged-replicate BAM: same replicates as chosen, same read count as their sum, `@SQ` identical to Ensembl | 25: all but two gill conditions | nothing |
| link to the one replicate BAM used | Gill_Mature_Male (R3) | nothing |
| `samtools merge` of the chosen replicates (nf-core's merge has all three) | Gill_Immature_Female (R2, R3): 72,834,682 reads, 4.2 GB | 4.2 GB |

- `scripts/01_condition_bams.sh` makes the links from samples.tsv (`merged_bam_from`), including links for the
  indexes, and submits `scripts/01_merge.sbatch` where a merge is needed.
  - The merge job checks that its inputs share one `@SQ` list, merges in scratch, copies the result to
    `<results>/bams/` and indexes the copy (which reads all of it).
  - It then checks the read count against samples.tsv and writes `<condition>.bam.txt` (inputs, reads, job).
- `<results>/bams/replicates/<condition>_R<n>.bam` links to the 87 replicate BAMs used; they will be needed per fish
  for allelic imbalance. There are no broken links.
- The links need the AQUA-FAANG nf-core results to stay where they are. If they move, rerun the inventory and
  `scripts/01_condition_bams.sh`.
- First I had submitted a `samtools merge` for every condition (jobs 1533775-1533801). After G's request I cancelled
  all but Gill_Immature_Female, before any finished its checks, and removed their partial files (one 6.2 GB copy of
  Gonad_Immature_Male in `<results>/bams/`, 34 GB in scratch).

## Jobs

| Job | Script | Outcome |
|---|---|---|
| 1533772 | `01_genome.sbatch` | completed in 3 min 47 s |
| 1533773 | `01_inventory.sbatch` | failed after 1 s: exit 141 (SIGPIPE from `cut … \| head` under `pipefail`); fixed by using awk |
| 1533774 | `01_inventory.sbatch` | completed in 59 s |
| 1533775-1533790, 1533792-1533801 | `01_merge.sbatch`, one per condition | cancelled: nf-core's merged BAMs are linked instead (see above) |
| 1533791 | `01_merge.sbatch Gill_Immature_Female` | completed in 4 min 37 s; 72,834,682 reads = R2 + R3 |
| 1533802 | `01_inventory.sbatch` (gill lab, merged-replicate check) | completed |
