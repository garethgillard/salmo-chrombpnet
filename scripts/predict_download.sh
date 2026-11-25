#!/bin/bash
# Download a released model from salmobase for scripts/chrombpnet_predict.py, checking every file against the
# release's SHA256SUMS (for use outside Orion; on Orion the releases are in <results>/release/).
# Usage: scripts/predict_download.sh <model> [destination=chrombpnet_models] [version=v1]
#   Gets everything the ONNX scorer needs: scorer/, training_peaks.narrowPeak.gz, MODEL_CARD.md, LICENSE, the QC
#   and benchmark tables. KERAS=1 adds the Keras bias-free models (folds/fold_<k>/chrombpnet_nobias.h5, for
#   --backend keras); ALL=1 everything, also the models with the bias model (folds/fold_<k>/chrombpnet.h5).
# Rerunning it fetches only what is missing or changed. Needs curl and sha256sum (or shasum on macOS).
set -euo pipefail
model=${1:?usage: predict_download.sh <model> [destination] [version]}
version=${3:-v1}
dest=${2:-chrombpnet_models}/$version/$model
url=https://salmobase.org/datafiles/datasets/chrombpnet/AtlanticSalmon/$version/$model
sum() { if command -v sha256sum > /dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -d' ' -f1; }
mkdir -p "$dest"
curl -fsS -o "$dest/SHA256SUMS" "$url/SHA256SUMS" || { echo "no release $version/$model at $url" >&2; exit 1; }
grep -q ' \./scorer/manifest\.json$' "$dest/SHA256SUMS" ||
  echo "warning: release $version/$model has no scorer files yet; chrombpnet_predict.py needs them" >&2
n=0
while read -r want path; do
  f=${path#./}
  case $f in
    folds/*/chrombpnet.h5) [ "${ALL:-0}" = 1 ] || continue ;;
    folds/*/chrombpnet_nobias.h5) [ "${ALL:-0}" = 1 ] || [ "${KERAS:-0}" = 1 ] || continue ;;
  esac
  if [ -s "$dest/$f" ] && [ "$(sum "$dest/$f")" = "$want" ]; then continue; fi
  mkdir -p "$dest/$(dirname "$f")"
  curl -fsS -o "$dest/$f" "$url/$f"
  [ "$(sum "$dest/$f")" = "$want" ] || { echo "checksum mismatch: $dest/$f" >&2; exit 1; }
  n=$((n + 1))
  echo "  $f"
done < "$dest/SHA256SUMS"
echo "$model ($version) in $dest: $n file(s) fetched, all checked against SHA256SUMS"
