#!/bin/bash
#SBATCH --job-name=deepfarm
#SBATCH --partition=orion
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
# Step 4, DeepFARM baseline: run scripts/deepfarm_score.py (DeepFARM's scoring, reimplemented) in the ChromBPNet image
# on CPU, with DeepFARM's pretrained salmon model (config.yaml tools.deepfarm_weights, checked against its sha256).
#   check <condition> <chrom> [n, default 2000]: AUROC of DeepFARM's liver ATAC tracks for windows on <condition>'s
#     training-peak summits against random windows at least 1 kb from those peaks, on <chrom>, next to the test
#     AUROC DeepFARM reports (tools.deepfarm_eval). DeepFARM's test chromosome is 25.
#     Output: <results>/variant_tests/deepfarm/check_<condition>_<chrom>.tsv
#   score <variants.tsv> <out prefix>: DeepFARM's scores for a SNP list in variant-scorer's format.
#     Output: <out prefix>.tsv.gz and <out prefix>.delta.npy
#   chrombpnet_cpu <condition> <fold> <chrom>: ChromBPNet's scores (variant-scorer as in scripts/04_vt_score.sbatch,
#     run main) for the comparison's SNPs on one chromosome of the fold's test set, on CPU and without the peaks, so
#     without active-allele quantiles. For when no GPU is free (2026-11-24).
#     Output: <results>/variant_tests/deepfarm/chrombpnet_cpu/fold_<fold>/<condition>.variant_scores.tsv
# Submit: scripts/submit.sh scripts/04_deepfarm.sbatch check Liver_Mature_Female chr25
#         scripts/submit.sh scripts/04_deepfarm.sbatch score <variants.tsv> <out prefix>
#         scripts/submit.sh scripts/04_deepfarm.sbatch chrombpnet_cpu Liver_Mature_Female 2 chr25
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
mode=${1:?usage: 04_deepfarm.sbatch check <condition> <chrom> [n] | score <variants.tsv> <out prefix>}
weights=$RESULTS/$(cfg tools.deepfarm_weights)
cols=$RESULTS/$(cfg tools.deepfarm)/data/col_files/salmon_colnames.txt
fasta=$RESULTS/$(cfg genome.fasta_plain)
(cd "$(dirname "$weights")" && sha256sum -c "$(basename "$weights").sha256")
IMAGE_ENV=("TF_ENABLE_ONEDNN_OPTS=1")
echo "$(date '+%F %T') DeepFARM $mode on $(hostname), $(nproc) CPUs"
case $mode in
  check)
    cond=${2:?usage}; chrom=${3:?usage}; n=${4:-2000}
    peaks=$(awk -F'\t' -v c="$cond" 'NR > 1 && $1 == c { print $17 }' "$REPO/samples.tsv")
    [ -s "$peaks" ] || { echo "no training peaks for $cond" >&2; exit 1; }
    eval_csv=$RESULTS/$(cfg tools.deepfarm_eval)
    [ -s "$eval_csv" ] || curl -sS --fail -L --retry 3 -o "$eval_csv" "$(cfg tools.deepfarm_eval_url)"
    out=$RESULTS/variant_tests/deepfarm/check_${cond}_$chrom.tsv
    mkdir -p "$(dirname "$out")"
    in_image python -I -u "$REPO/scripts/deepfarm_score.py" check "$weights" "$cols" "$fasta" "$peaks" "$chrom" "$n" \
      "$out" "$eval_csv" 2>&1 | grep -v -E "tensorflow/|rebuild TensorFlow"
    ;;
  score)
    list=${2:?usage}; out=${3:?usage}
    mkdir -p "$(dirname "$out")"
    in_image python -I -u "$REPO/scripts/deepfarm_score.py" score "$weights" "$cols" "$fasta" "$list" "$out" 2>&1 |
      grep -v -E "tensorflow/|rebuild TensorFlow"
    [ -s "$out.tsv.gz" ] || { echo "FAIL: no $out.tsv.gz" >&2; exit 1; }
    ;;
  chrombpnet_cpu)
    cond=${2:?usage}; fold=${3:?usage}; chrom=${4:?usage}
    model=$RESULTS/models/main/$cond/fold_$fold
    vs=$RESULTS/$(cfg tools.variant_scorer)
    out=$RESULTS/variant_tests/deepfarm/chrombpnet_cpu/fold_$fold
    mkdir -p "$out"
    awk -F'\t' -v c="$chrom" '$1 == c' "$RESULTS/variant_tests/deepfarm/chrombpnet/fold_$fold.variants.tsv" > "$out/$cond.variants.tsv"
    echo "$(wc -l < "$out/$cond.variants.tsv") SNPs on $chrom, model $model"
    rm -f "$out/$cond".*.variant_scores.tsv  # variant-scorer resumes from earlier per-chromosome files
    IMAGE_ENV=("PYTHONPATH=$REPO/scripts/pyshim" "PYTHONUNBUFFERED=1" "TF_ENABLE_ONEDNN_OPTS=1")
    in_image python "$vs/src/variant_scoring.per_chrom.py" -l "$out/$cond.variants.tsv" -sc chrombpnet \
      -g "$fasta" -s "$RESULTS/$(cfg genome.chrom_sizes)" -m "$model/models/chrombpnet_nobias.h5" \
      -o "$out/$cond" --no_hdf5 -n 0 --merge 2>&1 | grep -v -E "tensorflow/|rebuild TensorFlow|[0-9]+%\|" | tail -n 5
    [ -s "$out/$cond.variant_scores.tsv" ] || { echo "FAIL: no $out/$cond.variant_scores.tsv" >&2; exit 1; }
    echo "$(date '+%F %T') done: $(($(wc -l < "$out/$cond.variant_scores.tsv") - 1)) SNPs"
    ;;
  *) echo "unknown mode $mode" >&2; exit 1 ;;
esac
