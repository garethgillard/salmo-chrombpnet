#!/bin/bash
#SBATCH --job-name=tn5_regions
#SBATCH --partition=orion
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
# Step 3 (before training bias models): the common background on chromosome 1, used by
# scripts/03_tn5_check.sbatch so that every condition's Tn5 bias is measured in the same sequence:
#   chromosome 1 minus every condition's training peaks and minus the blacklist, each widened by 1057 bp
#   (regions.flank); pieces shorter than 2114 bp are dropped.
# Output: <results>/qc/tn5/common_background.chr1.bed. Submit: scripts/submit.sh scripts/03_tn5_regions.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

p=$(cfg genome.prefix)
flank=$(cfg regions.flank)
sizes=$RESULTS/$(cfg genome.chrom_sizes)
out=$RESULTS/qc/tn5
work=$TMPDIR/tn5_regions
mkdir -p "$out" "$work"
awk -v c="${p}1" '$1 == c' "$sizes" > "$work/chr1.sizes"

{
  awk -F'\t' -v OFS='\t' -v c="${p}1" '$1 == c { print $1, $2, $3 }' "$RESULTS"/peaks/*.narrowPeak
  awk -F'\t' -v OFS='\t' -v c="${p}1" '$1 == c { print $1, $2, $3 }' "$RESULTS/$(cfg regions.blacklist_chr)"
} > "$work/exclude_raw.bed"
in_image bash -c '
  bedtools slop -i "$1/exclude_raw.bed" -g "$1/chr1.sizes" -b "$2" | sort -k1,1 -k2,2n | bedtools merge -i stdin > "$1/exclude.bed"
  bedtools complement -i "$1/exclude.bed" -g "$1/chr1.sizes" | awk "\$3 - \$2 >= 2114" > "$1/common.bed"
' _ "$work" "$flank"
mv "$work/common.bed" "$out/common_background.chr1.bed"
awk -v n="$(ls "$RESULTS"/peaks/*.narrowPeak | wc -l)" -v len="$(cut -f2 "$work/chr1.sizes")" '{ s += $3 - $2 }
  END { printf "common background on chromosome 1: %d pieces, %.1f Mb of %.1f Mb (no peak of %d conditions within 1057 bp)\n",
        NR, s / 1e6, len / 1e6, n }' "$out/common_background.chr1.bed" | tee "$out/common_background.chr1.txt"
rm -rf "$work"
