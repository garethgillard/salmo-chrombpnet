#!/bin/bash
#SBATCH --job-name=pull_image
#SBATCH --partition=orion
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
# Step 0: pull the ChromBPNet Docker image, pinned to the digest in config.yaml, as an Apptainer SIF.
# Builds in scratch, then copies the SIF and a record of it (checksum, labels, versions) to
# <results>/containers/. Submit: scripts/submit.sh scripts/00_pull_image.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

ref="docker://$(cfg image.repository)@$(cfg image.digest)"
if [ -s "$SIF" ]; then echo "already there: $SIF"; exit 0; fi
work=$SCRATCH/work/image
mkdir -p "$work" "$(dirname "$SIF")"
sif_tmp=$work/$(basename "$SIF")
rm -f "$sif_tmp"

echo "pulling $ref on $(hostname) at $(date '+%F %T')"
apptainer pull "$sif_tmp" "$ref"
echo "pulled at $(date '+%F %T')"

info=$work/$(basename "$SIF" .sif).info.txt
{
  echo "image: $ref"
  echo "tag when pulled: $(cfg image.tag)"
  echo "pulled: $(date '+%F %T') with $(apptainer --version)"
  echo "sif sha256: $(sha256sum "$sif_tmp" | cut -d' ' -f1)"
  echo "sif size: $(stat -c %s "$sif_tmp") bytes"
  echo
  echo "== apptainer inspect"
  apptainer inspect "$sif_tmp"
  echo
  echo "== versions inside the image"
  SIF=$sif_tmp in_image bash "$REPO/scripts/00_image_versions.sh"
} > "$info" 2>&1
cat "$info"

cp "$sif_tmp" "$SIF.part"
mv "$SIF.part" "$SIF"
cp "$info" "$(dirname "$SIF")/"
cmp "$sif_tmp" "$SIF" && rm -f "$sif_tmp"
echo "done: $SIF"
