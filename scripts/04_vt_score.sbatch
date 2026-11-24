#!/bin/bash
#SBATCH --job-name=vt_score
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
# Step 4, variant tests: score a SNP list with one model, using variant-scorer (config.yaml tools.variant_scorer,
# pinned commit) as the full run will:
#   - variant_scoring.per_chrom.py with the bias-free model (models/chrombpnet_nobias.h5), --no_hdf5, --merge;
#   - both strands averaged (variant-scorer's default);
#   - active-allele quantiles against the model's own peaks (auxiliary/filtered.peaks.bed);
#   - no shuffled nulls (-n 0): the background sample of scripts/caqtl_sets.py is the reference instead.
# Every log line gets a Unix time stamp, so the time per SNP can be read off (scripts/caqtl_test.py does).
# The image lacks pybedtools, which variant-scorer imports but never uses for scoring: scripts/pyshim stands in.
# Output: <out dir>/<condition>.variant_scores.tsv and <out dir>/<condition>.log.
# Submit: scripts/submit.sh scripts/04_vt_score.sbatch <condition> <fold> <run> <variants.tsv> <out dir>
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
cond=${1:?usage: 04_vt_score.sbatch <condition> <fold> <run> <variants.tsv> <out dir>}
fold=${2:?usage}
run=${3:?usage}
list=${4:?usage}
out=${5:?usage}
model=$RESULTS/models/$run/$cond/fold_$fold
vs=$RESULTS/$(cfg tools.variant_scorer)
[ -s "$model/models/chrombpnet_nobias.h5" ] || { echo "no model in $model" >&2; exit 1; }
case "$(cat "$vs/.git/HEAD")" in "$(cfg tools.variant_scorer_commit)"*) ;; *) false ;; esac ||   # no git on compute nodes
  { echo "variant-scorer is not at commit $(cfg tools.variant_scorer_commit)" >&2; exit 1; }
mkdir -p "$out"

IMAGE_ENV=("PYTHONPATH=$REPO/scripts/pyshim" "TF_FORCE_GPU_ALLOW_GROWTH=true" "PYTHONUNBUFFERED=1")  # unbuffered: true time stamps
echo "$(date +%s) scoring $(wc -l < "$list") SNPs with $model on $(hostname), GPU '${CUDA_VISIBLE_DEVICES:-none}'" |
  tee "$out/$cond.log"
in_image python "$vs/src/variant_scoring.per_chrom.py" -l "$list" -sc chrombpnet \
  -g "$RESULTS/$(cfg genome.fasta_plain)" -s "$RESULTS/$(cfg genome.chrom_sizes)" \
  -m "$model/models/chrombpnet_nobias.h5" -p "$model/auxiliary/filtered.peaks.bed" \
  -o "$out/$cond" --no_hdf5 -n 0 --merge 2>&1 |
  awk 'BEGIN { RS = "[\r\n]+" } !/[0-9]+%\|/ && NF { print systime(), $0; fflush() }' | tee -a "$out/$cond.log" | tail -n 30
[ -s "$out/$cond.variant_scores.tsv" ] || { echo "FAIL: no $out/$cond.variant_scores.tsv" >&2; exit 1; }
echo "$(date +%s) done: $out/$cond.variant_scores.tsv ($(($(wc -l < "$out/$cond.variant_scores.tsv") - 1)) SNPs)" | tee -a "$out/$cond.log"
