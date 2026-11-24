#!/bin/bash
#SBATCH --job-name=vt_speed
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
# Step 4: variant-scorer's speed at several batch sizes, to plan the full scoring (question 4). The pilot run
# (scripts/04_vt_score.sbatch, batch 512) reached about 290 sequences/s on an RTX 8000. variant-scorer calls
# model.predict once per batch and strand, so a larger batch may run much faster.
# The SNPs: every fifth line of <results>/variant_tests/fold_<k>/variants.tsv (about 20,000 on all chromosomes); no peaks
# (-p left out), so only the SNP predictions are timed. Same model, settings and image as the pilot scoring otherwise.
# Output: <results>/variant_tests/fold_<k>/speed/batch_<n>.log and speed.tsv (batch, SNPs, seconds, ms per SNP) and a
# check that the scores do not depend on the batch size.
# Submit: scripts/submit.sh scripts/04_vt_speed.sbatch <condition> <fold> <run> [batch sizes, default "512 2048 8192"]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
cond=${1:?usage: 04_vt_speed.sbatch <condition> <fold> <run> [batch sizes]}
fold=${2:?usage}
run=${3:?usage}
batches=${4:-512 2048 8192}
model=$RESULTS/models/$run/$cond/fold_$fold
vs=$RESULTS/$(cfg tools.variant_scorer)
out=$RESULTS/variant_tests/fold_$fold/speed
mkdir -p "$out"
awk 'NR % 5 == 1' "$RESULTS/variant_tests/fold_$fold/variants.tsv" > "$out/variants.tsv"
n=$(wc -l < "$out/variants.tsv")
IMAGE_ENV=("PYTHONPATH=$REPO/scripts/pyshim" "TF_FORCE_GPU_ALLOW_GROWTH=true" "PYTHONUNBUFFERED=1")
echo "speed test on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}', $n SNPs, $(date '+%F %T')"
printf 'batch\tsnps\tseconds\tms_per_snp\n' > "$out/speed.tsv"
for b in $batches; do
  rm -f "$out/batch_$b".*
  in_image python "$vs/src/variant_scoring.per_chrom.py" -l "$out/variants.tsv" -sc chrombpnet \
    -g "$RESULTS/$(cfg genome.fasta_plain)" -s "$RESULTS/$(cfg genome.chrom_sizes)" \
    -m "$model/models/chrombpnet_nobias.h5" -o "$out/batch_$b" --no_hdf5 -n 0 --merge -bs "$b" 2>&1 |
    awk 'BEGIN { RS = "[\r\n]+" } !/[0-9]+%\|/ && NF { print systime(), $0; fflush() }' > "$out/batch_$b.log"
  t1=$(awk '/Final variants table shape/ { print $1; exit }' "$out/batch_$b.log")
  t2=$(awk '/Merging all per-chromosome/ { print $1; exit }' "$out/batch_$b.log")
  awk -v b="$b" -v n="$n" -v s="$((t2 - t1))" 'BEGIN { printf "%d\t%d\t%d\t%.2f\n", b, n, s, 1000 * s / n }' >> "$out/speed.tsv"
  tail -n 1 "$out/speed.tsv"
done
# the scores must not depend on the batch size
first=$(set -- $batches; echo "$1")
for b in $batches; do
  paste <(cut -f5,8 "$out/batch_$first.variant_scores.tsv") <(cut -f5,8 "$out/batch_$b.variant_scores.tsv") |
    awk -F'\t' -v b="$b" 'NR > 1 { d = $2 - $4; if (d < 0) d = -d; if (d > m) m = d; if ($1 != $3) bad++ }
      END { printf "batch %d: largest logFC difference from the first batch size %.2g, ids out of order %d\n", b, m, bad }'
done
column -t "$out/speed.tsv"
