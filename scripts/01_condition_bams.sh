#!/bin/bash
# Step 1: make each condition's BAM in <results>/bams/ without copying AQUA-FAANG files (G's rule):
#   - <condition>.bam and .bai: a symbolic link to the file in samples.tsv's merged_bam_from (nf-core's
#     merged-replicate BAM, or the one replicate BAM used), or, where it says "samtools merge", a merge job
#     (scripts/01_merge.sbatch) that stores a new file;
#   - replicates/<condition>_R<n>.bam and .bai: links to every replicate BAM used.
# Only makes links and submits jobs, so it can run on the login node. Skips merges already done and checked
# (<condition>.bam.txt). Run after scripts/01_inventory.sbatch. Usage: scripts/01_condition_bams.sh [condition ...]
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/lib.sh
mkdir -p "$RESULTS/bams/replicates"

link() {  # link <target> <link name>: a symbolic link for the BAM and one for its index
  [ -s "$1" ] && [ -s "$1.bai" ] || { echo "missing $1 or its .bai" >&2; return 1; }
  ln -sfn "$1" "$2"
  ln -sfn "$1.bai" "$2.bai"
}

awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) f[$i] = i; next }
            { print $f["condition"] "\t" $f["bams"] "\t" $f["merged_bam"] "\t" $f["merged_bam_from"] }' samples.tsv |
while IFS=$'\t' read -r cond bams merged from; do
  if [ $# -gt 0 ] && [[ " $* " != *" $cond "* ]]; then continue; fi
  IFS=, read -r -a reps <<< "$bams"
  for b in "${reps[@]}"; do
    r=$(basename "$b" .mLb.clN.sorted.bam); r=${r##*_}
    link "$b" "$RESULTS/bams/replicates/${cond}_$r.bam"
  done
  if [ "$from" = "samtools merge" ]; then
    if [ -s "$merged.txt" ] && [ ! -L "$merged" ]; then echo "$cond: merged and checked already"; continue; fi
    id=$(scripts/submit.sh --job-name="merge_$cond" scripts/01_merge.sbatch "$cond" < /dev/null)
    echo "$cond: merge job $id"
  else
    rm -f "$merged.txt"
    link "$from" "$merged"
    echo "$cond: link to $from"
  fi
done
