#!/bin/bash
#SBATCH --job-name=peaks
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Step 2: training peaks for every condition, <results>/peaks/<condition>.narrowPeak (samples.tsv column peaks),
# from samples.tsv's peaks_from (MACS2 narrowPeak with summits in column 10, called on exactly the chosen
# replicates):
#   1. keep chromosomes 1-29 and name them chr1-chr29 (genome.prefix; see 02_reference.sbatch);
#   2. drop peaks within 1057 bp of the AQUA-FAANG blacklist, as ChromBPNet's preprocessing does
#      (bedtools slop -b 1057 on the blacklist, then bedtools intersect -v);
#   3. sort by chromosome and start.
# Writes reports/step2_peaks.tsv (counts at each stage). Submit: scripts/submit.sh scripts/02_peaks.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

sizes=$RESULTS/$(cfg genome.chrom_sizes)
bl=$RESULTS/$(cfg regions.blacklist_chr)
p=$(cfg genome.prefix)
flank=$(cfg regions.flank)
work=$SCRATCH/work/peaks
mkdir -p "$work" "$RESULTS/peaks"
in_image bedtools slop -i "$bl" -g "$sizes" -b "$flank" > "$work/blacklist_slop.bed"

table=$REPO/reports/step2_peaks.tsv
printf 'condition\tpeaks_from\tpeaks_in\tchr1_29\tnear_blacklist\tpeaks\tmedian_width\n' > "$table"
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) f[$i] = i; next } { print $f["condition"] "\t" $f["peaks_from"] "\t" $f["peaks"] }' \
  "$REPO/samples.tsv" |
while IFS=$'\t' read -r cond from out; do
  [ -s "$from" ] || { echo "FAIL: no peaks file $from for $cond" >&2; exit 1; }
  n_in=$(wc -l < "$from")
  awk -F'\t' -v OFS='\t' -v p="$p" 'NR == FNR { keep[$1] = 1; next } (p $1) in keep { $1 = p $1; print }' "$sizes" "$from" \
    > "$work/$cond.chr.narrowPeak"
  n_chr=$(wc -l < "$work/$cond.chr.narrowPeak")
  in_image bedtools intersect -v -a "$work/$cond.chr.narrowPeak" -b "$work/blacklist_slop.bed" |
    sort -k1,1 -k2,2n > "$work/$cond.narrowPeak"
  n_out=$(wc -l < "$work/$cond.narrowPeak")
  width=$(awk '{ print $3 - $2 }' "$work/$cond.narrowPeak" | sort -n | awk '{ a[NR] = $1 } END { print a[int((NR + 1) / 2)] }')
  cp "$work/$cond.narrowPeak" "$out.part"
  mv "$out.part" "$out"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$cond" "$from" "$n_in" "$n_chr" "$((n_chr - n_out))" "$n_out" "$width" >> "$table"
done
rm -rf "$work"
column -t -s $'\t' "$table" | sed -E 's#/mnt/project/Aqua-Faang/nfcore/AtlanticSalmon/##'
