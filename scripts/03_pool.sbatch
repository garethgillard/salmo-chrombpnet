#!/bin/bash
#SBATCH --job-name=bias_pool
#SBATCH --partition=orion
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
# Step 3: the pooled dataset for the standard bias model: the same number of reads from every condition of the
# datasets in config.yaml (bias.pool_datasets).
#   - Per condition: reads on chromosomes 1-29, sampled with samtools view --subsample (seed bias.seed) down to
#     bias.reads_per_condition; mates stay together. Written as a BAM (for MACS2) and as a tagAlign with the
#     chromosomes named chr1-chr29 (for ChromBPNet's reads_to_bigwig).
#   - The pool is these pieces together. It is on scratch (<scratch>/work/bias_pool/): it can be remade from the
#     seed, so nothing is copied into the project folder except the table <results>/<bias.dir>/pool.tsv.
# Submit: scripts/submit.sh scripts/03_pool.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

target=$(cfg bias.reads_per_condition)
seed=$(cfg bias.seed)
p=$(cfg genome.prefix)
work=$SCRATCH/work/bias_pool
out=$RESULTS/$(cfg bias.dir)
rm -rf "$work"
mkdir -p "$work/pieces" "$out"

awk -F'\t' -v keep=",$(cfg bias.pool_datasets)," 'NR > 1 && index(keep, "," $2 ",") { print $1 }' "$REPO/samples.tsv" > "$work/conditions.txt"
echo "pooling $(wc -l < "$work/conditions.txt") conditions, $target reads each"

one_condition='
  set -euo pipefail
  cond=$1; bam=$2; target=$3; seed=$4; p=$5; out=$6
  chroms=$(samtools view -H "$bam" | awk -F"\t" "/^@SQ/ { sn = substr(\$2, 4); if (sn ~ /^([1-9]|[12][0-9])\$/) printf \"%s \", sn }")
  n=$(samtools idxstats "$bam" 2> /dev/null | awk "\$1 ~ /^([1-9]|[12][0-9])\$/ { s += \$3 } END { print s }")
  frac=$(awk -v t="$target" -v n="$n" "BEGIN { f = t / n; if (f > 1) f = 1; printf \"%.6f\", f }")
  samtools view -b -@ 1 --subsample "$frac" --subsample-seed "$seed" "$bam" $chroms 2> /dev/null > "$out/$cond.bam"
  bedtools bamtobed -i "$out/$cond.bam" | awk -v OFS="\t" -v p="$p" "{ print p \$1, \$2, \$3, \"N\", 1000, \$6 }" > "$out/$cond.tagAlign"
  printf "%s\t%s\t%s\t%s\n" "$cond" "$n" "$frac" "$(wc -l < "$out/$cond.tagAlign")" > "$out/$cond.txt"
'
running=0
while read -r cond; do
  in_image bash -c "$one_condition" _ "$cond" "$RESULTS/bams/$cond.bam" "$target" "$seed" "$p" "$work/pieces" < /dev/null &
  running=$((running + 1))
  if [ "$running" -ge 8 ]; then wait -n; running=$((running - 1)); fi
done < "$work/conditions.txt"
wait

{
  printf 'condition\treads_chr1_29\tfraction\treads_sampled\n'
  while read -r cond; do
    [ -s "$work/pieces/$cond.txt" ] || { echo "FAIL: no sample for $cond" >&2; exit 1; }
    cat "$work/pieces/$cond.txt"
  done < "$work/conditions.txt"
} > "$out/pool.tsv"
while read -r cond; do cat "$work/pieces/$cond.tagAlign"; done < "$work/conditions.txt" > "$work/pool.tagAlign"
rm -f "$work"/pieces/*.tagAlign
total=$(awk -F'\t' 'NR > 1 { s += $4 } END { print s }' "$out/pool.tsv")
[ "$(wc -l < "$work/pool.tagAlign")" = "$total" ] || { echo "FAIL: pool.tagAlign does not have $total reads" >&2; exit 1; }
column -t -s $'\t' "$out/pool.tsv"
echo "pool: $total reads from $(($(wc -l < "$out/pool.tsv") - 1)) conditions; BAM pieces and pool.tagAlign in $work"
