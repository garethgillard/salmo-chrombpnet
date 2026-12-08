#!/bin/bash
#SBATCH --job-name=release
#SBATCH --partition=orion
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G  # was 8G; it only copies files (2026-11-27)
#SBATCH --time=1:00:00  # short (longest run so far 10 s): a limit lets SLURM backfill it (G, 2026-11-27)
# Step 7, release (G, 2026-11-24: "publish the models as we go in steps"): one model's release folder,
# <results>/release/<release.version>/<model>/, once its five folds are trained:
#   - folds/fold_<k>/chrombpnet_nobias.h5 and chrombpnet.h5 (copies; the pilot's linked folds are copied too);
#   - training_peaks.narrowPeak.gz; qc.tsv (per fold); motifs_fold4.txt (TF-MoDISco summary, scripts/model_qc_table.py,
#     without Orion paths);
#   - benchmark/ (the model's scripts/bench_model.py results, when it has them; tables with no rows left out). The
#     Synchrosmolt eQTL results only with release.include_eqtl: true (an internal test until its authors agree);
#   - LICENSE: PolyForm Noncommercial 1.0.0 with NMBU's Required Notice, as salmo-snp (LICENSE_MODELS; G, 2026-11-24);
#   - scorer/: the files of scripts/chrombpnet_predict.py, the scorer of your own SNPs (ONNX models, references, test
#     SNPs; 09_scorer_bundle.sbatch), when the model has them;
#   - scores/: the model's scores of the public SNPs (chrombpnet_<key>.tsv.gz and .parquet, 18_public_merge.sbatch),
#     each with its .sha256 (salmo-snp reads the layer there), when the model has them;
#   - tracks/: the model's contribution-score track (chrombpnet_<key>.contrib_counts.bw and its .sha256,
#     20_contrib_merge.sbatch), when it has one;
#   - MODEL_CARD.md (scripts/release_card.py) and SHA256SUMS.
# Nothing leaves Orion here: publishing (salmobase, Zenodo) waits for G's go-ahead.
# Submit: scripts/submit.sh [--dependency=afterok:<bench and TF-MoDISco jobs>,afterany:<scorer job>] scripts/07_release.sbatch <model>
# SLURM keeps the script as it was at submission: after changing this file, resubmit the queued release jobs.
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
model=${1:?usage: 07_release.sbatch <model>}
run=$(cfg train.run)
version=$(cfg release.version)
src=$RESULTS/models/$run/$model
rel=$RESULTS/release/$version/$model
for k in 0 1 2 3 4; do [ -s "$src/fold_$k/done.txt" ] || { echo "fold $k of $model is not finished" >&2; exit 1; }; done
rm -rf "$rel.part" && mkdir -p "$rel.part/folds"
for k in 0 1 2 3 4; do
  mkdir -p "$rel.part/folds/fold_$k"
  cp -L "$src/fold_$k/models/chrombpnet_nobias.h5" "$src/fold_$k/models/chrombpnet.h5" "$rel.part/folds/fold_$k/"
done
gzip -c "$RESULTS/peaks/$model.narrowPeak" > "$rel.part/training_peaks.narrowPeak.gz"
cp "$REPO/LICENSE_MODELS" "$rel.part/LICENSE"
bench=$RESULTS/$(cfg benchmark.dir)/results/$model
if [ -s "$bench/summary.tsv" ]; then
  mkdir -p "$rel.part/benchmark"
  eqtl=$(cfg release.include_eqtl)
  tests="ai caqtl folds qc"
  [ "$eqtl" = true ] && tests="$tests eqtl"
  for t in $tests; do
    if [ -f "$bench/$t.tsv" ] && [ "$(wc -l < "$bench/$t.tsv")" -gt 1 ]; then cp "$bench/$t.tsv" "$rel.part/benchmark/"; fi
  done
  if [ "$eqtl" = true ]; then
    cp "$bench/summary.tsv" "$rel.part/benchmark/"
  else
    awk -F'\t' '$1 !~ /^eQTL/' "$bench/summary.tsv" > "$rel.part/benchmark/summary.tsv"
  fi
  bench=$rel.part/benchmark
else
  bench=-
fi
scorer=$RESULTS/$(cfg scorer.dir)/$version/$model
if [ -s "$scorer/manifest.json" ]; then cp -r "$scorer" "$rel.part/scorer"; fi
key=$(tr ',' '\n' <<< "$(cfg public.keys)" | awk -F= -v m="$model" '$1 == m { print $2 }')
pub=$RESULTS/$(cfg public.dir)/$version/scores
if [ -n "$key" ] && [ -s "$pub/chrombpnet_$key.SHA256SUMS" ]; then
  (cd "$pub" && sha256sum -c --quiet "chrombpnet_$key.SHA256SUMS") || { echo "$pub: chrombpnet_$key fails its checksums" >&2; exit 1; }
  mkdir -p "$rel.part/scores"
  for f in "chrombpnet_$key.tsv.gz" "chrombpnet_$key.parquet"; do
    cp "$pub/$f" "$rel.part/scores/"
    (cd "$rel.part/scores" && sha256sum "$f" > "$f.sha256")
  done
fi
trk=$RESULTS/$(cfg tracks.dir)/$version/$model
if [ -n "$key" ] && [ -s "$trk/chrombpnet_$key.contrib_counts.bw.sha256" ]; then
  (cd "$trk" && sha256sum -c --quiet "chrombpnet_$key.contrib_counts.bw.sha256") || { echo "$trk: chrombpnet_$key.contrib_counts.bw fails its checksum" >&2; exit 1; }
  mkdir -p "$rel.part/tracks"
  cp "$trk/chrombpnet_$key.contrib_counts.bw" "$trk/chrombpnet_$key.contrib_counts.bw.sha256" "$rel.part/tracks/"
fi
in_image python "$REPO/scripts/model_qc_table.py" "$src/fold_$(cfg train.motif_fold)/qc" 2>&1 | sed "s|$RESULTS/models/$run/||" \
  > "$rel.part/motifs_fold4.txt" || true
# the repository commit, without git (none on compute nodes)
head=$(cat "$REPO/.git/HEAD")
case $head in
  ref:*) ref=${head#ref: }; commit=$(cat "$REPO/.git/$ref" 2>/dev/null || awk -v r="$ref" '$2 == r { print $1 }' "$REPO/.git/packed-refs") ;;
  *) commit=$head ;;
esac
in_image python "$REPO/scripts/release_card.py" "$REPO" "$RESULTS" "$run" "$model" "$rel.part" "$version" "${commit:0:7}" \
  "$(cfg image.repository)@$(cfg image.digest)" "$bench" "$(cfg public.release)" > "$rel.part/MODEL_CARD.md"
(cd "$rel.part" && find . -type f ! -name SHA256SUMS | sort | xargs sha256sum > SHA256SUMS)
rm -rf "$rel" && mv "$rel.part" "$rel"
echo "release $version/$model: $(du -sh "$rel" | cut -f1), $(wc -l < "$rel/SHA256SUMS") files"
head -n 40 "$rel/MODEL_CARD.md"
