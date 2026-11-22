#!/bin/bash
#SBATCH --job-name=gpu_test
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
# Step 0: GPU type, driver and CUDA version on a GPU node; can it see the project folders and the internet?
# Submit: scripts/submit.sh scripts/00_gpu_test.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

echo "host: $(hostname)  job: $SLURM_JOB_ID  CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}"
grep PRETTY_NAME /etc/os-release
uname -r
echo
nvidia-smi
echo
nvidia-smi --query-gpu=index,name,driver_version,memory.total,compute_cap --format=csv
nvidia-smi | grep -o -E 'CUDA( UMD)? Version: *[0-9.]+' || echo "no CUDA version line in nvidia-smi's output"
echo
echo "folders seen from the GPU node:"
ls -ld "$RESULTS" "$SCRATCH" "$(cfg data.nfcore)"
echo
bash "$REPO/scripts/00_network_check.sh"
