#!/bin/bash
#SBATCH --job-name=merge
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
# Step 1: merge one condition's chosen replicate BAMs (samples.tsv, column bams) with samtools merge.
# Works in scratch, then puts <condition>.bam, its index and a note (<condition>.bam.txt) in <results>/bams/.
# Checks: all inputs share one @SQ list (names, lengths and order); the copy in results indexes cleanly;
# its read count equals samples.tsv's reads (the sum of the inputs).
# Submit all conditions with scripts/01_merge_all.sh, or one: scripts/submit.sh scripts/01_merge.sbatch <condition>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
use_module samtools

cond=${1:?usage: 01_merge.sbatch <condition>}
col() {  # col <column name>: this condition's value in samples.tsv
  awk -F'\t' -v c="$cond" -v k="$1" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == k) f = i; next }
                                    $1 == c && f { print $f; n++ } END { exit n != 1 }' "$REPO/samples.tsv"
}
bams_csv=$(col bams)
IFS=, read -r -a bams <<< "$bams_csv"
expected=$(col reads)
final=$(col merged_bam)
echo "condition $cond: ${#bams[@]} BAMs, $expected reads expected -> $final"
printf '  %s\n' "${bams[@]}"

n_sq=$(for b in "${bams[@]}"; do samtools view -H --no-PG "$b" | grep '^@SQ' | md5sum; done | sort -u | wc -l)
if [ "$n_sq" != 1 ]; then echo "FAIL: the inputs have $n_sq different @SQ lists" >&2; exit 1; fi

work=$SCRATCH/work/merge/$cond
mkdir -p "$work" "$(dirname "$final")"
rm -f "$work/$cond.bam"
samtools merge -@ "${SLURM_CPUS_PER_TASK:-4}" -o "$work/$cond.bam" "${bams[@]}"
samtools quickcheck "$work/$cond.bam"

rm -f "$final" "$final.bai"
cp "$work/$cond.bam" "$final.part"
mv "$final.part" "$final"
samtools index -@ "${SLURM_CPUS_PER_TASK:-4}" "$final"     # reads the whole copy
got=$(samtools idxstats "$final" | awk '{ s += $3 } END { print s }')
if [ "$got" != "$expected" ]; then echo "FAIL: $final has $got reads, expected $expected" >&2; exit 1; fi

{
  echo "condition: $cond"
  echo "made: $(date '+%F %T') by job ${SLURM_JOB_ID:-none} with $(samtools --version | awk 'NR == 1')"
  echo "reads (records, both mates): $got"
  echo "bytes: $(stat -c %s "$final")"
  echo "inputs:"
  printf '  %s\n' "${bams[@]}"
} > "$final.txt"
rm -rf "$work"
echo "done: $final ($got reads)"
