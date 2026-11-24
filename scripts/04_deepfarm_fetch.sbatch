#!/bin/bash
#SBATCH --job-name=deepfarm_fetch
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Step 4, DeepFARM baseline (G, 2026-11-24: "Next we need to do a comparison to deepfarm"): fetch DeepFARM and its
# pretrained salmon model, and check that the model loads.
#   - The code: github.com/datngu/DeepFARM at config.yaml tools.deepfarm_commit, as a tarball (no git on compute
#     nodes), into <results>/tools/deepfarm/DeepFARM. Only read: its column names (data/col_files) and its scoring
#     method (bin/predict_impact_vcf.py), which scripts/deepfarm_score.py reimplements.
#   - The model: salmon_DanQ.h5 (tools.deepfarm_weights_url), with its sha256 written next to it.
#   - scripts/deepfarm_inspect.py lists its layers (and refuses a Lambda layer), loads it in the ChromBPNet image's
#     TensorFlow 2.8 and runs it once.
# Submit: scripts/submit.sh scripts/04_deepfarm_fetch.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
code=$RESULTS/$(cfg tools.deepfarm)
weights=$RESULTS/$(cfg tools.deepfarm_weights)
commit=$(cfg tools.deepfarm_commit)
mkdir -p "$(dirname "$code")"
if [ ! -s "$code/.commit" ] || [ "$(cat "$code/.commit")" != "$commit" ]; then
  rm -rf "$code" "$code.tmp" && mkdir -p "$code.tmp"
  curl -sS --fail -L --retry 3 "https://github.com/datngu/DeepFARM/archive/$commit.tar.gz" |
    tar -xz -C "$code.tmp" --strip-components=1
  echo "$commit" > "$code.tmp/.commit"
  mv "$code.tmp" "$code"
fi
echo "code: $code at $(cat "$code/.commit")"; ls "$code" "$code/bin" "$code/data/col_files"
if [ ! -s "$weights" ]; then
  curl -sS --fail -L --retry 3 -o "$weights.part" "$(cfg tools.deepfarm_weights_url)"
  mv "$weights.part" "$weights"
  (cd "$(dirname "$weights")" && sha256sum "$(basename "$weights")" > "$(basename "$weights").sha256")
fi
ls -la "$weights"; cat "$weights.sha256"
in_image python -I "$REPO/scripts/deepfarm_inspect.py" "$weights" "$code/data/col_files/salmon_colnames.txt" 2>&1 |
  grep -v -E "^[0-9 :.-]+: [IW] tensorflow" || { echo "FAIL: the model did not load in the image" >&2; exit 1; }
