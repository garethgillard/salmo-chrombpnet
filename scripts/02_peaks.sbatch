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
# The filter is training_peaks in scripts/lib.sh, also used for the bias model's pooled peaks.
# Writes reports/step2_peaks.tsv (counts at each stage). Submit: scripts/submit.sh scripts/02_peaks.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

mkdir -p "$RESULTS/peaks"
table=$REPO/reports/step2_peaks.tsv
printf 'condition\tpeaks_from\tpeaks_in\tchr1_29\tnear_blacklist\tpeaks\tmedian_width\n' > "$table"
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) f[$i] = i; next } { print $f["condition"] "\t" $f["peaks_from"] "\t" $f["peaks"] }' \
  "$REPO/samples.tsv" |
while IFS=$'\t' read -r cond from out; do
  [ -s "$from" ] || { echo "FAIL: no peaks file $from for $cond" >&2; exit 1; }
  counts=$(training_peaks "$from" "$out" < /dev/null)
  width=$(awk '{ print $3 - $2 }' "$out" | sort -n | awk '{ a[NR] = $1 } END { print a[int((NR + 1) / 2)] }')
  printf '%s\t%s\t%s\t%s\n' "$cond" "$from" "$counts" "$width" >> "$table"
done
column -t -s $'\t' "$table" | sed -E 's#/mnt/project/Aqua-Faang/nfcore/AtlanticSalmon/##'
