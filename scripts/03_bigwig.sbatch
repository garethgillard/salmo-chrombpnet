#!/bin/bash
#SBATCH --job-name=bigwig
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
# Steps 3 to 5: the cut-site bigwig of one dataset, made once with ChromBPNet's own reads_to_bigwig (it detects
# the reads' shift and moves the 5' ends to the Tn5 cut site, +4/-4). The pipelines would otherwise remake it in
# every fold's job; scripts/chrombpnet_with_bigwig.py makes them use this one.
#   <name> pool            the bias pool's reads (<scratch>/work/bias_pool/pool.tagAlign from 03_pool.sbatch)
#   <name> <bam>           a BAM with chromosomes named 1-29 (a condition BAM): its reads on chromosomes 1-29 are
#                          first written as a tagAlign with chr1-chr29 on scratch, because ChromBPNet drops reads
#                          whose chromosome is not in its FASTA
# Output: <results>/<bigwigs.dir>/<name>_unstranded.bw and <name>.log (with the detected shift).
# Submit: scripts/submit.sh scripts/03_bigwig.sbatch <name> pool|<bam>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

name=${1:?usage: 03_bigwig.sbatch <name> pool|<bam>}
src=${2:?usage: 03_bigwig.sbatch <name> pool|<bam>}
out=$RESULTS/$(cfg bigwigs.dir)
work=$SCRATCH/work/bigwig/$name
rm -rf "$work"
mkdir -p "$out" "$work/tmp"

if [ "$src" = pool ]; then
  tag=$SCRATCH/work/bias_pool/pool.tagAlign
else
  tag=$work/$name.tagAlign
  in_image bash -c '
    set -euo pipefail
    chroms=$(samtools view -H "$1" | awk -F"\t" "/^@SQ/ { sn = substr(\$2, 4); if (sn ~ /^([1-9]|[12][0-9])\$/) printf \"%s \", sn }")
    samtools view -u "$1" $chroms 2> /dev/null | bedtools bamtobed -i stdin |
      awk -v OFS="\t" -v p="$2" "{ print p \$1, \$2, \$3, \"N\", 1000, \$6 }" > "$3"
  ' _ "$src" "$(cfg genome.prefix)" "$tag"
fi
echo "$name: $(wc -l < "$tag") reads in $tag"

in_image python -m chrombpnet.helpers.preprocessing.reads_to_bigwig -itag "$tag" -d ATAC \
  -g "$RESULTS/$(cfg genome.fasta_plain)" -c "$RESULTS/$(cfg genome.chrom_sizes)" \
  -op "$work/$name" --tmpdir "$work/tmp" 2>&1 | grep -v -E '^(WARNING|INFO)' | tee "$work/$name.log"
[ -s "$work/${name}_unstranded.bw" ] || { echo "FAIL: no bigwig" >&2; exit 1; }
grep -q 'Current estimated shift' "$work/$name.log" || { echo "FAIL: no shift estimate in the log" >&2; exit 1; }

cp "$work/${name}_unstranded.bw" "$out/${name}_unstranded.bw.part"
mv "$out/${name}_unstranded.bw.part" "$out/${name}_unstranded.bw"
cp "$work/$name.log" "$out/$name.log"
rm -rf "$work"
echo "done: $out/${name}_unstranded.bw ($(stat -c %s "$out/${name}_unstranded.bw") bytes)"
