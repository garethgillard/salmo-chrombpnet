#!/bin/bash
#SBATCH --job-name=predict
#SBATCH --partition=orion
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
# Score your own SNPs with released models, on Orion (scripts/chrombpnet_predict.py; README.md, "Score your own SNPs").
#   - CPU (the default): onnxruntime in the ChromBPNet image, on 16 cores;
#   - GPU (scripts/predict.sh --gpu adds --partition=GPU --gres=gpu:1): the Keras models with TensorFlow on the GPU.
# Both give variant-scorer's scores (checked by scripts/09_scorer_bundle.sbatch on each release's test SNPs).
# Submit with scripts/predict.sh, which checks the inputs: scripts/predict.sh [options] <variants> <out dir>
# Arguments: <variants> <out dir> <models, comma-separated> [chrombpnet_predict.py options]
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
variants=${1:?usage: 10_predict.sbatch <variants> <out dir> <models> [options]}
out=${2:?usage}
models=${3:?usage}
shift 3
version=$(cfg release.version)
args=()
for m in ${models//,/ }; do args+=(--model "$RESULTS/release/$version/$m"); done
backend=(--backend onnx)
if [ -n "${CUDA_VISIBLE_DEVICES:-}" ]; then backend=(--backend keras --gpu); fi
IMAGE_ENV=("PYTHONPATH=$RESULTS/$(cfg tools.onnx_py39)" "PYTHONUNBUFFERED=1" "TF_CPP_MIN_LOG_LEVEL=2"
  "TF_FORCE_GPU_ALLOW_GROWTH=true")
echo "$(date '+%F %T') $models ($version) on $variants -> $out; $(hostname), ${SLURM_CPUS_PER_TASK:-1} CPUs," \
  "GPU '${CUDA_VISIBLE_DEVICES:-none}'"
in_image python "$REPO/scripts/chrombpnet_predict.py" "${args[@]}" --genome "$RESULTS/$(cfg genome.fasta_plain)" \
  --variants "$variants" --out "$out" "${backend[@]}" --threads "${SLURM_CPUS_PER_TASK:-1}" "$@"
echo "$(date '+%F %T') done: $out (README.txt explains the files)"
