#!/bin/bash
#SBATCH --job-name=tn5_check
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --array=1-27%14
# Step 3 (before training bias models): the Tn5 insertion bias of one condition (array task i = row i of
# samples.tsv), measured directly from its reads, so the four labs and protocols can be compared.
#   - Reads: a 20% sample (seed 42) of the condition BAM's reads on chromosome 1 inside the common background
#     (scripts/03_tn5_regions.sbatch: no peak of any condition within 1057 bp; closed chromatin, where the reads
#     mostly show the enzyme's preference). Every condition is measured in the same sequence.
#   - Cut site: each read's 5' end, shifted as ChromBPNet does for ATAC (+4 on the plus strand, -4 on the minus).
#   - Output: base counts at each position from -10 to +10 around the cut, on the read's strand, in
#     <results>/qc/tn5/<condition>.tsv. Compare with scripts/03_tn5_summary.sbatch.
# Needs 03_tn5_regions. Submit: scripts/submit.sh --output=<results>/logs/tn5_check-%A_%a.out scripts/03_tn5_check.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

i=${SLURM_ARRAY_TASK_ID:?run as an array job}
cond=$(awk -F'\t' -v i="$i" 'NR == i + 1 { print $1 }' "$REPO/samples.tsv")
bam=$RESULTS/bams/$cond.bam
fa=$RESULTS/$(cfg genome.fasta_plain)
p=$(cfg genome.prefix)
out=$RESULTS/qc/tn5
work=$TMPDIR/tn5
mkdir -p "$out" "$work"

# the common background on chromosome 1, in the BAM's names ("1")
awk -F'\t' -v OFS='\t' '{ print "1", $2, $3 }' "$out/common_background.chr1.bed" > "$work/bg.bed"

in_image bash -c '
  samtools view -u -s 42.2 -L "$1" "$2" 1 | bedtools bamtobed -i stdin |
  awk -F"\t" -v OFS="\t" -v p="$4" "{
      if (\$6 == \"+\") c = \$2 + 4; else c = \$3 - 5;   # 0-based cut position after the +4/-4 shift
      if (c >= 10) print p \$1, c - 10, c + 11, \".\", 0, \$6 }" |
  bedtools getfasta -fi "$3" -bed stdin -s -tab |
  awk -F"\t" -v OFS="\t" "{ s = toupper(\$2); if (length(s) != 21) next; n++
      for (j = 1; j <= 21; j++) cnt[j, substr(s, j, 1)]++ }
    END { print \"position\", \"A\", \"C\", \"G\", \"T\", \"reads\"
          for (j = 1; j <= 21; j++) print j - 11, cnt[j, \"A\"] + 0, cnt[j, \"C\"] + 0, cnt[j, \"G\"] + 0, cnt[j, \"T\"] + 0, n }"
' _ "$work/bg.bed" "$bam" "$fa" "$p" > "$work/$cond.tsv"
mv "$work/$cond.tsv" "$out/$cond.tsv"
echo "$cond: $(awk 'NR == 2 { print $6 }' "$out/$cond.tsv") reads in the common background on chromosome 1"
rm -rf "$work"
