#!/bin/bash
#SBATCH --job-name=model_inputs
#SBATCH --partition=orion
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
# Step 5, models per tissue (G, 2026-11-24): the inputs of one merged model, array task i = row i of models.tsv
# (config.yaml train.models; only rows with more than one member condition need this):
#   1. its cut-site bigwig, <results>/<bigwigs.dir>/<model>_unstranded.bw: the sum of its conditions' bigwigs
#      (scripts/sum_bigwigs.py; no merged BAM);
#   2. its peaks: MACS2 on its conditions' BAMs together, with nf-core/atacseq 1.2.1's exact command and container (as
#      scripts/02_call_peaks.sbatch), <results>/peaks/macs2/<model>/;
#   3. its training peaks, <results>/peaks/<model>.narrowPeak: the same filter as every condition's (lib.sh
#      training_peaks: chromosomes 1-29 renamed chr1-chr29, peaks within 1,057 bp of the blacklist dropped);
#   4. its GC-matched background regions for each fold, <results>/nonpeaks/<model>/ (scripts/02_nonpeaks.sbatch).
#      Models with a number in models.tsv's nonpeaks column: matched to that many of the training peaks
#      (peaks_matched.narrowPeak, sampled with bias.seed), avoiding all the model's MACS2 peaks and the blacklist
#      (exclude.bed), as the bias pool (scripts/03_pool_peaks.sbatch): two regions for each of their peaks need more
#      closed sequence of their GC content than the genome has. Every training peak is still trained on.
# Steps 1 and 2 run side by side. Resumable: finished outputs are kept.
# Submit: scripts/submit.sh --array=1-6 scripts/05_model_inputs.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"
i=${SLURM_ARRAY_TASK_ID:?run as an array job}
models=$REPO/$(cfg train.models)
read -r model members < <(awk -F'\t' -v i="$i" 'NR == i + 1 { print $1, $3 }' "$models") || true
[ -n "${members:-}" ] || { echo "no row $i in $models" >&2; exit 1; }
IFS=, read -r -a conds <<< "$members"
[ "${#conds[@]}" -gt 1 ] || { echo "$model has one condition: its inputs are the condition's own" >&2; exit 1; }
echo "model $model: ${conds[*]}; $(hostname), $(date '+%F %T')"
bw=$RESULTS/$(cfg bigwigs.dir)/${model}_unstranded.bw
macs=$RESULTS/peaks/macs2/$model
peaks=$RESULTS/peaks/$model.narrowPeak
bams=(); bws=()
for c in "${conds[@]}"; do
  bams+=("$RESULTS/bams/$c.bam"); bws+=("$RESULTS/$(cfg bigwigs.dir)/${c}_unstranded.bw")
done
for f in "${bams[@]}" "${bws[@]}"; do [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }; done

# 1. bigwig (in the background)
if [ ! -s "$bw" ]; then
  in_image python "$REPO/scripts/sum_bigwigs.py" "$RESULTS/$(cfg genome.chrom_sizes)" "$bw" "${bws[@]}" \
    > "$TMPDIR/sum_bigwigs_$model.log" 2>&1 &
  bw_pid=$!
fi

# 2. peaks: MACS2 on all the conditions' reads
if [ ! -s "$macs/${model}_peaks.narrowPeak" ]; then
  work=$SCRATCH/work/macs2/$model
  rm -rf "$work" && mkdir -p "$work" "$macs"
  apptainer exec --cleanenv --env PYTHONNOUSERSITE=1 --env "TMPDIR=$TMPDIR" "$(cfg peaks.nfcore_image)" \
    "$(cfg peaks.macs2)" callpeak -t "${bams[@]}" -f BAMPE -g "$(cfg peaks.macs_gsize)" -n "$model" \
    --outdir "$work" --keep-dup all --nomodel 2>&1 | tail -n 5
  cp "$work/${model}_peaks.narrowPeak" "$work/${model}_summits.bed" "$work/${model}_peaks.xls" "$macs/"
  rm -rf "$work"
fi
echo "MACS2: $(wc -l < "$macs/${model}_peaks.narrowPeak") peaks, $(date '+%F %T')"

# 3. training peaks
if [ ! -s "$peaks" ]; then
  printf 'peaks in\ton chr1-29\tnear blacklist\tkept\n'
  training_peaks "$macs/${model}_peaks.narrowPeak" "$peaks"
fi

if [ -n "${bw_pid:-}" ]; then
  wait "$bw_pid" || { cat "$TMPDIR/sum_bigwigs_$model.log" >&2; echo "FAIL: bigwig" >&2; exit 1; }
  tail -n 2 "$TMPDIR/sum_bigwigs_$model.log"
fi
[ -s "$bw" ] || { echo "FAIL: no $bw" >&2; exit 1; }

# 4. background regions, every fold
np=$RESULTS/nonpeaks/$model
match=$(awk -F'\t' -v m="$model" 'NR == 1 { for (j = 1; j <= NF; j++) f[$j] = j; next }
                                  $1 == m && ("nonpeaks" in f) { print $f["nonpeaks"] }' "$models")
case $match in *[!0-9]*) echo "models.tsv nonpeaks of $model must be a number of peaks, or empty" >&2; exit 1 ;; esac
if [ -n "$match" ]; then
  n_all=$(wc -l < "$peaks")
  n=$(( match < n_all ? match : n_all ))
  mkdir -p "$np"
  if [ ! -s "$np/peaks_matched.narrowPeak" ] || [ "$(wc -l < "$np/peaks_matched.narrowPeak")" != "$n" ]; then
    rm -f "$np"/fold_*   # background matched to another sample
    in_image python -c '
import sys
import numpy as np
lines = open(sys.argv[1]).read().splitlines()
n = min(int(sys.argv[2]), len(lines))
keep = np.sort(np.random.RandomState(int(sys.argv[3])).choice(len(lines), n, replace=False))
sys.stdout.write("\n".join(lines[i] for i in keep) + "\n")
' "$peaks" "$n" "$(cfg bias.seed)" > "$np/peaks_matched.narrowPeak.part"
    mv "$np/peaks_matched.narrowPeak.part" "$np/peaks_matched.narrowPeak"
  fi
  # the blacklist and all the model's MACS2 peaks on chr1-29 (ChromBPNet's bedtools calls need chrom.sizes names)
  {
    cut -f1-3 "$RESULTS/$(cfg regions.blacklist_chr)"
    awk -F'\t' -v OFS='\t' -v p="$(cfg genome.prefix)" 'NR == FNR { ok[$1]; next } (p $1) in ok { print p $1, $2, $3 }' \
      "$RESULTS/$(cfg genome.chrom_sizes)" "$macs/${model}_peaks.narrowPeak"
  } > "$np/exclude.bed"
  echo "background matched to $(wc -l < "$np/peaks_matched.narrowPeak") of $(wc -l < "$peaks") training peaks; exclude.bed: $(wc -l < "$np/exclude.bed") regions"
  bash "$REPO/scripts/02_nonpeaks.sbatch" "$model" "$np/peaks_matched.narrowPeak" "$np" "" "$np/exclude.bed"
  # no background region may touch any training peak (not only the matched ones)
  for k in $(seq 0 $(($(cfg folds.n) - 1))); do
    n_bad=$(in_image bedtools intersect -u -a "$np/fold_${k}_negatives.bed" -b "$peaks" | wc -l)
    [ "$n_bad" = 0 ] || { echo "FAIL: fold $k: $n_bad background regions overlap training peaks" >&2; exit 1; }
  done
  echo "no background region overlaps a training peak"
else
  bash "$REPO/scripts/02_nonpeaks.sbatch" "$model" "$peaks" "$np"
fi
echo "done: $model, $(date '+%F %T')"
