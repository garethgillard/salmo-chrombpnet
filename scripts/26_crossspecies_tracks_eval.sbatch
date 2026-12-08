#!/bin/bash
#SBATCH --job-name=xs_tracks_eval
#SBATCH --partition=orion
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Predicted tracks (reports/step15_crossspecies.md, "Predicted tracks"), step 2: the predicted tracks against the
# observed ones, within each species and between them (scripts/crossspecies_tracks.py eval). Observed: each model's
# salmon cut-site bigWig and training peaks; the trout bigWig and peaks of each pilot tissue (crossspecies.tissues).
# Output: <results>/<crossspecies.dir>/tracks/ (settings.json, bins.tsv, peaks.tsv, contrast.tsv, specificity.tsv,
# blocks.tsv, blocks_signal.tsv.gz, results.json, results.md, tracks.png, match.png, specificity.png, scatter.png).
# Submit: scripts/submit.sh --nice=1000 --time=1:00:00 [--dependency=afterok:<25 job>] scripts/26_crossspecies_tracks_eval.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
top=$RESULTS/$(cfg crossspecies.dir)
out=$top/tracks
IFS=, read -r -a M <<< "$(cfg crossspecies.track_models)"
IFS=, read -r -a TT <<< "$(cfg crossspecies.tissues)"
# json_map <printf pattern with one %s> <names...>: {"name": "path", ...}
json_map() {
  local fmt=$1 sep="" t
  shift
  printf '{'
  for t in "$@"; do
    # shellcheck disable=SC2059
    printf '%s"%s": "%s"' "$sep" "$t" "$(printf "$fmt" "$t")"
    sep=", "
  done
  printf '}'
}
models_json=$(printf '"%s", ' "${M[@]}")
cat > "$out/settings.json" <<EOF
{"out": "$out", "models": [${models_json%, }], "fold": $(cfg crossspecies.track_fold),
 "windows": "$top/pairs/windows.tsv.gz",
 "species": {
  "salmon": {"region": "$(cfg crossspecies.track_salmon)",
             "observed": $(json_map "$RESULTS/$(cfg bigwigs.dir)/%s_unstranded.bw" "${M[@]}"),
             "peaks": $(json_map "$RESULTS/peaks/%s.narrowPeak" "${M[@]}"),
             "blacklist": "$RESULTS/$(cfg regions.blacklist_chr)"},
  "trout": {"region": "$(cfg crossspecies.track_trout)",
            "observed": $(json_map "$top/trout/bigwigs/%s_unstranded.bw" "${TT[@]}"),
            "peaks": $(json_map "$top/trout/peaks/%s.narrowPeak" "${TT[@]}"),
            "blacklist": "$top/trout/genome/RainbowTrout_blacklist.chr.bed"}}}
EOF
echo "$(date '+%F %T') predicted tracks against observed on $(hostname)"
in_image python "$REPO/scripts/crossspecies_tracks.py" eval "$out/settings.json"
echo "$(date '+%F %T') done"
